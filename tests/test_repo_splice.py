"""Repository edits go through the splice engine (v3.2).

* The ids of sequences, views (with their soft-mask layers) and assemblies after chains of random
  edits are exactly those of the v3.1 list-based editor: the golden digest below was computed with
  the v3.1 code on the same random chains (150 states).
* Every edited sequence equals a full rebuild of its letters.
* The skeleton a repository derives from a splice's level segments equals the skeleton read back
  from the store, and the leaf changes it derives rebuild the new leaf list from the old one.
"""
import hashlib
import os
import random
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import repo as RP  # noqa: E402
from gl1seq import tree as T  # noqa: E402

GOLDEN_V31 = "8e70b7d40de5df588b202818ed30c719be52d5a7490d75ad60226b057e84cd62"


def chains(r, seed, check=None):
    """The random edit chains of the differential check against v3.1 (same draws, same order)."""
    rng = random.Random(seed)

    def rnd(n, alpha="ACGT"):
        return "".join(rng.choice(alpha) for _ in range(n))
    out = []
    for case in range(6):
        parts = []
        for _ in range(rng.randint(3, 9)):
            k = rng.random()
            if k < 0.6:
                parts.append(rnd(rng.randint(2000, 60000)))
            elif k < 0.8:
                parts.append(rnd(rng.randint(500, 9000)).lower())
            elif k < 0.9:
                parts.append("N" * rng.randint(100, 30000))
            else:
                parts.append("a" * rng.randint(50, 20000))
        text = "".join(parts)
        res = r.add_text(text, 1, name="s%d" % case)
        vid = res.get("view_id") or res["id"]
        ents = [{"name": "s%d" % case, "id": res["id"], "n": res["n"], "mask": res.get("mask_id")},
                {"name": "t%d" % case, "id": res["id"], "n": res["n"], "mask": res.get("mask_id")}]
        aid = r.put_assembly(ents)
        for step in range(25):
            n = r.seq_info(r.view_parts(vid)[0] if r.kind_of(vid) == "view" else vid)["n"]
            eds = []
            last = -2
            for p in sorted(rng.sample(range(0, max(1, n - 50)), rng.randint(1, 4))):
                if p <= last + 1:
                    continue
                dl = rng.choice([0, 1, 1, 2, 40, 0])
                ins = A.normalize(rnd(rng.choice([0, 1, 3, 200]), "ACGTN"), 1)[0]
                if dl == 0 and not ins:
                    ins = b"\x02"
                if p + dl > n:
                    dl = 0
                eds.append(DL.Edit(p, dl, ins))
                last = p + dl
            before = vid
            vid = r.edit_view(vid, eds) if r.kind_of(vid) == "view" else r.edit(vid, eds)
            aid = r.edit_assembly(aid, "t%d" % case, eds)
            if check:
                check(before, vid, eds)
            out.append(vid.hex() + " " + aid.hex())
    return out


class TestRepoSplice(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.r = RP.Repo(os.path.join(self.d, "x.gsq"))

    def tearDown(self):
        self.r.close()
        shutil.rmtree(self.d)

    def test_same_ids_as_v31(self):
        lines = chains(self.r, 1)
        self.assertEqual(len(lines), 150)
        self.assertEqual(hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest(), GOLDEN_V31)

    def test_rebuild_and_skeletons(self):
        r = self.r

        def seq_of(x):
            return r.view_parts(x)[0] if r.kind_of(x) == "view" else x

        def check(before, after, eds):
            old, new = seq_of(before), seq_of(after)
            codes = bytearray(r.codes(old))
            for e in reversed(DL.canonicalize(eds, len(codes))):
                codes[e.pos:e.pos + e.dellen] = e.ins
            self.assertEqual(T.build(bytes(codes), 1).id, new)
            cached = r._skeletons.get(new)
            if cached is not None:
                seen[0] += 1
                fresh = RP.Repo(os.path.join(self.d, "x.gsq"))      # empty caches: reads the store
                walked = fresh.skeleton(new)
                fresh.close()
                self.assertEqual(cached.levels, walked.levels)
                self.assertEqual(list(cached.cuts), list(walked.cuts))
        seen = [0]
        chains(r, 4, check)
        self.assertGreater(seen[0], 100)              # skeletons were derived from splices

    def test_leaf_changes_rebuild_the_leaf_list(self):
        r = self.r
        rng = random.Random(9)
        text = "".join(rng.choice("ACGT") for _ in range(400000))
        sid = r.add_text(text, 1)["id"]
        old = r.skeleton(sid)
        for _ in range(20):
            p = rng.randrange(1, old.n - 100)
            eds = DL.canonicalize([DL.Edit(p, rng.choice([0, 1, 5]), b"\x04\x02")], old.n)
            t, res, new, changes = r._edit_tree(sid, eds, need_leaves=True)
            self.assertIs(t, old)
            self.assertEqual(T.splice(old.levels[0], changes), new.levels[0])

    def test_editing_a_lazy_sequence_stores_it_whole(self):
        """An edit of a claimed (unmaterialized) derivation stores every object of the result, so a
        fresh process reads it; a substitution by the same base leaves the lazy sequence readable
        (3.2 review: only the new objects were stored, and the result was registered as stored)."""
        r = self.r
        rng = random.Random(21)
        text = "".join(rng.choice("ACGT") for _ in range(300000))
        sid = r.add_text(text, 1)["id"]
        lazy = r.apply_delta(sid, [DL.Edit(1000, 1, b"\x04")], materialize=False)["output"]
        self.assertFalse(r.seq_info(lazy)["materialized"])
        codes = bytearray(A.normalize(text, 1)[0])
        codes[1000] = 4
        changed = r.edit(lazy, [DL.Edit(200000, 0, b"\x02\x02")])
        want_changed = bytes(codes[:200000] + b"\x02\x02" + codes[200000:])
        same = r.edit(lazy, [DL.Edit(5000, 1, bytes([codes[5000]]))])          # same base: same sequence
        self.assertEqual(same, lazy)
        self.assertEqual(T.build(want_changed, 1).id, changed)
        r.close()
        self.r = fresh = RP.Repo(os.path.join(self.d, "x.gsq"))             # nothing cached
        self.assertEqual(fresh.codes(changed), want_changed)
        self.assertEqual(fresh.codes(lazy), bytes(codes))
        fresh.prove(changed, 0, 10)


if __name__ == "__main__":
    unittest.main()
