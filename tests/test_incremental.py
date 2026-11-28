"""Incremental edits must give exactly the canonical tree of the edited sequence.

Property tests against full rebuilds: random and repetitive sequences, single edits and edit
batches (insertions at both ends, deletions spanning leaves, insertions longer than Lmax), all
three segmentation families, record trees, and the repository's lazy edit/diff paths."""
import os
import random
import sys
import tempfile
import shutil
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.leafcodec import decode_leaf  # noqa: E402

R = random.Random(20261023)
NUC = bytes([1, 2, 4, 8])          # A C G T codes


def rand_dna(n, rng=R):
    return bytes(rng.choice(NUC) for _ in range(n))


def repetitive(n, rng=R):
    unit = rand_dna(rng.randrange(1, 40), rng)
    out = bytearray()
    while len(out) < n:
        if rng.random() < 0.3:
            out += bytes([rng.choice(NUC)]) * rng.randrange(100, 20000)    # homopolymer: Lmax cuts
        elif rng.random() < 0.5:
            out += unit * rng.randrange(10, 300)                          # tandem repeat
        else:
            out += rand_dna(rng.randrange(500, 9000), rng)
    return bytes(out[:n])


def rand_script(n, rng, count, alphabet=NUC):
    eds, pos = [], 0
    for _ in range(count):
        if pos > n:
            break
        p = rng.randrange(pos, min(n, pos + max(1, 2 * n // max(1, count))) + 1)
        kind = rng.random()
        if kind < 0.4:
            d, ins = (1, bytes([rng.choice(alphabet)])) if p < n else (0, bytes([rng.choice(alphabet)]))
        elif kind < 0.6:
            d, ins = 0, bytes(rng.choice(alphabet) for _ in range(rng.randrange(1, 50)))
        elif kind < 0.8:
            d, ins = min(n - p, rng.randrange(1, 9000)), b""
        elif kind < 0.9:
            d, ins = min(n - p, rng.randrange(0, 20)), bytes(rng.choice(alphabet) for _ in range(rng.randrange(17000, 40000)))
        else:
            d, ins = min(n - p, rng.randrange(0, 3)), bytes(rng.choice(alphabet) for _ in range(rng.randrange(1, 5)))
        e = DL.Edit(p, d, ins)
        eds.append(e)
        pos = p + d + 1
    return DL.canonicalize(eds, n)


def same_tree(tc, t, ref):
    tc.assertEqual(t.n, ref.n)
    tc.assertEqual(t.cuts, ref.cuts)
    tc.assertEqual(t.levels, ref.levels)
    tc.assertEqual(t.id, ref.id)
    for lvl in t.levels:
        for h, _ in lvl:
            tc.assertEqual(t.objects[h], ref.objects[h])


class TestIncrementalSequence(unittest.TestCase):
    def check(self, codes, eds, profile=A.DNA):
        t = T.build(codes, profile)
        t2, changes = T.edit_many(t, lambda a, b: codes[a:b], [(e.pos, e.dellen, e.ins) for e in eds])
        new = DL.apply(codes, eds)
        same_tree(self, t2, T.build(new, profile))
        # the change list really describes the leaf splice
        self.assertEqual(T.splice(t.leaves, changes), t2.leaves)

    def test_random_single_edits(self):
        for trial in range(40):
            n = R.choice([0, 1, 500, 1023, 1024, 5000, 17000, 60000, 250000])
            codes = rand_dna(n)
            self.check(codes, rand_script(n, R, 1))

    def test_random_batches(self):
        for trial in range(25):
            n = R.choice([3000, 80000, 300000])
            codes = rand_dna(n) if trial % 2 else repetitive(n)
            self.check(codes, rand_script(n, R, R.randrange(2, 40)))

    def test_ends_and_whole(self):
        codes = rand_dna(70000)
        n = len(codes)
        for eds in ([DL.Edit(0, 0, b"\x01")], [DL.Edit(n, 0, rand_dna(5000))], [DL.Edit(0, n, b"")],
                    [DL.Edit(0, n, rand_dna(30000))], [DL.Edit(0, 1, b""), DL.Edit(n - 1, 1, b"")],
                    [DL.Edit(10, 60000, b"")], [DL.Edit(n // 2, 0, rand_dna(100000))]):
            self.check(codes, DL.canonicalize(eds, n))

    def test_depth_changes(self):
        # grow a one-leaf sequence into a multi-level tree and shrink it back
        small = rand_dna(800)
        self.check(small, [DL.Edit(400, 0, rand_dna(1_500_000))])
        big = rand_dna(1_500_000)
        self.check(big, [DL.Edit(1000, 1_499_000, b"")])

    def test_deep_tree_many_edits(self):
        codes = rand_dna(2_000_000)
        self.check(codes, rand_script(len(codes), R, 60))

    def test_protein_and_bytes(self):
        aa = bytes(range(1, 21))
        for profile, alphabet in ((A.PROTEIN, aa), (A.TEXT, bytes(range(32, 127)))):
            codes = bytes(R.choice(alphabet) for _ in range(120000))
            for _ in range(6):
                self.check(codes, rand_script(len(codes), R, R.randrange(1, 12), alphabet), profile)

    def test_edits_at_every_boundary(self):
        """Regression: deleting a tail that starts exactly at a leaf boundary once left an empty
        trailing leaf (a non-canonical tree). Exercise every boundary of a multi-level tree."""
        for codes in (rand_dna(400000), repetitive(300000)):
            t = T.build(codes, A.DNA)
            n = len(codes)
            starts = [0] + t.cuts[:-1]
            for i, c in enumerate(t.cuts[:-1]):
                nxt = t.cuts[i + 1]
                for eds in ([DL.Edit(c, n - c, b"")],                 # tail from a boundary
                            [DL.Edit(0, c, b"")],                     # head up to a boundary
                            [DL.Edit(c, 0, rand_dna(7))],             # insertion at a boundary
                            [DL.Edit(c, nxt - c, b"")],               # one whole leaf
                            [DL.Edit(starts[i], c - starts[i], rand_dna(c - starts[i]))]):
                    self.check(codes, DL.canonicalize(eds, n))

    def test_check_tree_rejects_empty_children(self):
        from gl1seq import leafcodec as LC
        codes = rand_dna(30000)
        t = T.build(codes, A.DNA)
        empty = LC.encode_leaf("nuc", b"")
        with self.assertRaises(ValueError):
            T.encode_node(1, list(t.leaves) + [(LC.leaf_hash(empty), 0)])
        node = bytes([1, 1, len(t.leaves) + 1]) + b"".join(ln.to_bytes(8, "big") + h for h, ln in t.leaves) + \
            (0).to_bytes(8, "big") + LC.leaf_hash(empty)
        objs = dict(t.objects)
        objs[LC.leaf_hash(empty)] = empty
        from gl1seq.hashing import K
        objs[K(node)] = node
        with self.assertRaises(T.TreeError):
            T.check_tree(A.DNA, len(codes), K(node), lambda h, kind: objs.get(h))

    def test_edit_wrapper_prunes(self):
        codes = rand_dna(90000)
        t = T.build(codes, A.DNA)
        t2, c2 = T.edit(t, codes, 45000, 3, b"\x08\x08")
        same_tree(self, t2, T.build(c2, A.DNA))
        live = {h for lvl in t2.levels for h, _ in lvl}
        self.assertEqual(set(t2.objects), live)

    def test_lazy_codes(self):
        codes = repetitive(200000)
        t = T.build(codes, A.DNA)
        lc = T.LazyCodes(t, lambda j: decode_leaf(t.objects[t.leaves[j][0]])[1], max_leaves=3)
        self.assertEqual(len(lc), len(codes))
        for _ in range(200):
            a = R.randrange(len(codes))
            b = R.randrange(a, min(len(codes), a + 30000) + 1)
            self.assertEqual(lc[a:b], codes[a:b])
            self.assertEqual(lc[a], codes[a])
        self.assertEqual(bytes(lc), codes)


class TestIncrementalRecords(unittest.TestCase):
    def test_rtree_edits_at_page_boundaries(self):
        for m in (5, 64, 65, 129, 700):
            recs = [b"r%05d" % i + bytes(R.randrange(0, 40)) for i in range(m)]
            rt = RC.build_rtree(RC.KIND_LIST, recs)
            for b in rt.page_ends[:-1]:
                for ch in ([(b, m, [])], [(0, b, [])], [(b, b, [b"new"])], [(b, min(m, b + 3), [b"x", b"y"])]):
                    got = RC.edit_rtree(rt, ch)
                    ref = RC.build_rtree(RC.KIND_LIST, T.splice(recs, ch))
                    self.assertEqual((got.id, got.page_ends), (ref.id, ref.page_ends))

    def test_rtree_edits_match_rebuild(self):
        for trial in range(30):
            m = R.choice([0, 1, 5, 70, 900, 3000])
            recs = [os.urandom(R.randrange(0, 300)) for _ in range(m)]
            rt = RC.build_rtree(RC.KIND_LIST, recs)
            changes, i = [], 0
            while i <= m and len(changes) < R.randrange(1, 8):
                i0 = R.randrange(i, m + 1)
                i1 = R.randrange(i0, min(m, i0 + 50) + 1)
                new = [os.urandom(R.randrange(0, 300)) for _ in range(R.randrange(0 if i1 > i0 else 1, 60))]
                changes.append((i0, i1, new))
                i = i1 + 1
            new_recs = T.splice(recs, changes)
            rt2 = RC.edit_rtree(rt, changes)
            ref = RC.build_rtree(RC.KIND_LIST, new_recs)
            self.assertEqual(rt2.id, ref.id)
            self.assertEqual(rt2.levels, ref.levels)
            self.assertEqual(rt2.page_ends, ref.page_ends)
            self.assertEqual(rt2.records, new_recs)


class TestDiffInRuns(unittest.TestCase):
    """Edits inside anchor-free runs (all-N leaves cut every Lmax): the diff must stay exact, small
    and fast. A longest-block matcher used to pair a run of identical leaves with a shifted copy of
    itself (megabases of spurious change), and region-wise diffing reported an indel in a run as an
    extra deletion and insertion of N at the run's end."""

    def setUp(self):
        n_code = A.normalize("N", A.DNA)[0][0]
        rng = random.Random(77)
        self.codes = rand_dna(40000, rng) + bytes([n_code]) * 600_000 + rand_dna(50000, rng) + \
            bytes([n_code]) * 200_000 + rand_dna(30000, rng)
        self.t = T.build(self.codes, A.DNA)
        self.rng = rng

    def diff(self, eds):
        c2 = DL.apply(self.codes, eds)
        t2, _ = T.edit_many(self.t, lambda a, b: self.codes[a:b], [(e.pos, e.dellen, e.ins) for e in eds])
        self.assertEqual(t2.id, T.build(c2, A.DNA).id)
        d = DL.diff_trees(self.t, self.codes, t2, c2)
        self.assertEqual(DL.apply(self.codes, d), c2)
        return d

    def test_single_insertion_in_a_run(self):
        for p in (40000 + 5, 40000 + 300_000, 40000 + 599_990):
            d = self.diff([DL.Edit(p, 0, bytes([1, 2]))])
            self.assertEqual(d, [DL.Edit(p, 0, bytes([1, 2]))])

    def test_fast_left_alignment_matches_the_loop(self):
        """Homopolymer indels jump to the start of their run instead of stepping one base at a time;
        the result must equal the step-by-step VCF rule, including a floor `lo` past the edit."""
        def slow(base, e, lo):
            ref, alt, pos = base[e.pos:e.pos + e.dellen], e.ins, e.pos
            while ref and alt and ref[-1] == alt[-1]:
                ref, alt = ref[:-1], alt[:-1]
            while ref and alt and ref[0] == alt[0]:
                ref, alt, pos = ref[1:], alt[1:], pos + 1
            if not ref and alt:
                while pos > lo and base[pos - 1] == alt[-1]:
                    alt, pos = base[pos - 1:pos] + alt[:-1], pos - 1
            elif ref and not alt:
                while pos > lo and base[pos - 1] == base[pos + len(ref) - 1]:
                    pos -= 1
            return DL.Edit(pos, len(ref), alt)
        rng = random.Random(3)
        for _ in range(20000):
            n = rng.randrange(5, 60)
            base = bytes(rng.choice([1, 1, 1, 2, 15, 15]) for _ in range(n))
            p = rng.randrange(0, n)
            k = rng.random()
            if k < 0.4:
                ins = bytes([rng.choice([1, 2, 15])]) * rng.randint(1, 4) if rng.random() < 0.7 else \
                    bytes(rng.choice([1, 2, 15]) for _ in range(rng.randint(1, 4)))
                e = DL.Edit(p, 0, ins)
            elif k < 0.8:
                e = DL.Edit(p, rng.randint(1, min(5, n - p)), b"")
            else:
                e = DL.Edit(p, rng.randint(0, min(5, n - p)), bytes(rng.choice([1, 2, 15]) for _ in range(rng.randint(0, 4))))
            lo = rng.randrange(0, n + 3)
            self.assertEqual(DL.normalize_edit(base, e, lo), slow(base, e, lo), (base, e, lo))

    def test_random_edits_in_and_out_of_runs(self):
        for _ in range(25):
            pos = sorted(self.rng.sample(range(0, len(self.codes) - 10, 3), 6))
            eds = []
            for p in pos:
                k = self.rng.random()
                if k < 0.4:
                    eds.append(DL.Edit(p, 0, rand_dna(self.rng.randint(1, 6), self.rng)))
                elif k < 0.7:
                    eds.append(DL.Edit(p, self.rng.randint(1, 2), b""))
                else:
                    eds.append(DL.Edit(p, 1, bytes([2])))
            eds = DL.canonicalize(eds, len(self.codes))
            d = self.diff(eds)
            self.assertLessEqual(len(d), len(eds))


    def test_large_insertions_far_apart_in_a_run(self):
        """Second review: two 301-bp insertions 40 kb apart in a run of N came back as one 40-kb
        replacement (more indels than Myers' budget, no unique k-mers between them), so a merge with
        an independent edit between them conflicted and strict liftover refused untouched N."""
        n0 = 40000
        for k in (301, 2000):
            eds = [DL.Edit(n0 + 25000, 0, rand_dna(k, self.rng)), DL.Edit(n0 + 65000, 0, rand_dna(k, self.rng))]
            self.assertEqual(self.diff(eds), eds)
        # filling part of a gap: sequence written over N, the rest of the gap shrinks
        eds = [DL.Edit(n0 + 100000, 7000, rand_dna(5000, self.rng))]
        d = self.diff(eds)
        self.assertLessEqual(sum(e.dellen + len(e.ins) for e in d), 7000 + 5000)

    def test_merge_and_liftover_across_a_run(self):
        from gl1seq.repo import Repo
        d = tempfile.mkdtemp()
        try:
            repo = Repo(d)
            n0 = 40000
            base = repo.add_codes(self.codes, A.DNA)["id"]
            ours = repo.add_codes(DL.apply(self.codes, [DL.Edit(n0 + 25000, 0, rand_dna(301, self.rng)),
                                                        DL.Edit(n0 + 65000, 0, rand_dna(301, self.rng))]), A.DNA)["id"]
            theirs = repo.add_codes(DL.apply(self.codes, [DL.Edit(n0 + 45000, 0, rand_dna(10, self.rng))]), A.DNA)["id"]
            m = repo.merge(base, ours, theirs)
            self.assertFalse(m["conflicts"])
            lf = DL.Lifter(repo.diff(base, ours))
            self.assertEqual(lf.interval(n0 + 44000, n0 + 44100), (n0 + 44301, n0 + 44401))
            repo.close()
        finally:
            shutil.rmtree(d)

    def test_random_run_dominated_regions(self):
        """Stretches made of long runs (N, homopolymers) and short islands, with insertions,
        deletions and substitutions in and around the runs: exact, and close to the true cost."""
        rng = random.Random(9)
        for _ in range(60):
            parts = []
            for _ in range(rng.randint(2, 7)):
                parts.append(bytes([rng.choice([1, 2, 4, 8, 15, 15])]) * rng.choice([70, 500, 5000, 20000, 70000]))
                parts.append(rand_dna(rng.choice([0, 1, 20, 300]), rng))
            a = b"".join(parts)
            eds = []
            for p in sorted(rng.sample(range(len(a)), rng.randint(1, 6))):
                t = rng.random()
                if t < 0.4:
                    e = DL.Edit(p, 0, rand_dna(rng.choice([1, 50, 700, 3000]), rng))
                elif t < 0.7:
                    e = DL.Edit(p, min(len(a) - p, rng.choice([1, 30, 2000])), b"")
                else:
                    e = DL.Edit(p, 1, bytes([rng.choice([1, 2, 4, 8, 15])]))
                if not eds or e.pos > eds[-1].pos + eds[-1].dellen:
                    eds.append(e)
            eds = DL.canonicalize(eds, len(a))
            b = DL.apply(a, eds)
            got = DL.diff_trees(T.build(a, A.DNA), a, T.build(b, A.DNA), b)
            self.assertEqual(DL.apply(a, got), b)
            true = sum(e.dellen + len(e.ins) for e in DL.normalize(a, eds))
            self.assertLessEqual(sum(e.dellen + len(e.ins) for e in got), 2 * true + 64, eds)


class TestRepoLazyPaths(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        from gl1seq.repo import Repo
        self.repo = Repo(self.d)

    def tearDown(self):
        self.repo.close()
        shutil.rmtree(self.d)

    def test_edit_diff_mask(self):
        codes = repetitive(400000)
        text = bytearray(A.render_bytes(codes, A.DNA))
        for _ in range(60):                                   # soft-masked runs
            s, ln = R.randrange(len(text) - 3000), R.randrange(1, 3000)
            text[s:s + ln] = bytes(text[s:s + ln]).lower()
        fa = os.path.join(self.d, "x.fa")
        with open(fa, "w") as f:
            f.write(">chrT\n" + text.decode() + "\n")
        res = self.repo.commit_fasta(fa, A.DNA, "import", t=1)
        asm = self.repo.tree_of(res["commit"])
        ent = self.repo.assembly(asm)[0]
        eds = rand_script(len(codes), R, 25)
        new_asm = self.repo.edit_assembly(asm, "chrT", eds)
        new = self.repo.assembly(new_asm)[0]
        # sequence equals the full rebuild of the edited codes
        self.assertEqual(new["id"], T.build(DL.apply(codes, eds), A.DNA).id)
        # the soft mask equals the old mask lifted through the edits, re-expressed per leaf
        runs_old = self.repo.mask_runs(ent["mask"], ent["id"])
        expect = __import__("gl1seq.repo", fromlist=["lift_runs"]).lift_runs(runs_old, eds)
        self.assertEqual(self.repo.mask_runs(new["mask"], new["id"]), expect)
        ref_mask = self.repo.put_mask(new["id"], expect)
        self.assertEqual(new["mask"], ref_mask)
        # the incrementally edited assembly equals a fresh one
        self.assertEqual(new_asm, self.repo.put_assembly([{"name": "chrT", "id": new["id"], "n": new["n"], "mask": ref_mask}]))
        # diff through the lazy path reproduces the edited sequence
        d = self.repo.diff(ent["id"], new["id"])
        self.assertEqual(DL.apply(codes, d), DL.apply(codes, eds))
        # text of a range honours the mask
        full = self.repo.text(new["id"], mask=new["mask"])
        for _ in range(50):
            a = R.randrange(len(full))
            b = R.randrange(a, min(len(full), a + 20000) + 1)
            self.assertEqual(self.repo.text(new["id"], a, b, new["mask"]), full[a:b])

    def test_blame_follows_history(self):
        codes = rand_dna(120000)
        sid = self.repo.put_tree(T.build(codes, A.DNA))
        c = self.repo.commit(sid, "root", [], t=1)
        label = [c] * len(codes)
        cur = codes
        commits = [c]
        for i in range(12):                                   # substitutions only: unambiguous
            pos = sorted(R.sample(range(len(cur)), R.randrange(1, 30)))
            eds = DL.canonicalize([DL.Edit(p, 1, bytes([NUC[(NUC.index(cur[p]) + 1) % 4]])) for p in pos], len(cur))
            sid = self.repo.edit(sid, eds)
            c = self.repo.commit(sid, "edit %d" % i, [c], t=2 + i)
            commits.append(c)
            cur = DL.apply(cur, eds)
            for e in eds:
                label[e.pos] = c
        a, b = 10000, 90000
        segs = self.repo.blame(c, None, a, b)
        self.assertEqual(segs[0][0], a)
        self.assertEqual(segs[-1][1], b)
        got = [None] * (b - a)
        for x, y, cc in segs:
            for q in range(x, y):
                got[q - a] = cc
        self.assertEqual(got, label[a:b])
        # an insertion is blamed on its commit, the rest maps back through the shift
        ins = rand_dna(500)
        sid2 = self.repo.edit(sid, [DL.Edit(50000, 0, ins)])
        c2 = self.repo.commit(sid2, "insert", [c], t=100)
        segs = self.repo.blame(c2, None, 49000, 51500)
        mine = [(x, y) for x, y, cc in segs if cc == c2]
        self.assertEqual(sum(y - x for x, y in mine), 500)
        self.assertTrue(all(49900 <= x and y <= 50600 for x, y in mine))

    def test_search_iupac_both_strands(self):
        import re as _re
        codes = bytearray(rand_dna(200000))
        motif = A.normalize("GAATTC", A.DNA)[0]          # EcoRI, its own reverse complement
        for p in R.sample(range(0, 199000, 7), 40):
            codes[p:p + 6] = motif
        codes = bytes(codes)
        sid = self.repo.put_tree(T.build(codes, A.DNA))
        text = A.render(codes, A.DNA)
        hits = self.repo.search(sid, motif, max_hits=10 ** 6)
        expect = sorted((m.start(), "+") for m in _re.finditer("(?=GAATTC)", text))
        self.assertEqual(hits, expect)                   # palindrome: reported once
        pat = A.normalize("RGCNY", A.DNA)[0]
        fwd = {m.start() for m in _re.finditer("(?=[AG]GC[ACGT][CT])", text)}
        rev = {m.start() for m in _re.finditer("(?=[AG][ACGT]GC[CT])", text)}
        got = self.repo.search(sid, pat, max_hits=10 ** 6)
        self.assertEqual({p for p, st in got if st == "+"}, fwd)
        self.assertEqual({p for p, st in got if st == "-"}, rev)
        self.assertEqual(self.repo.search(sid, pat, 1000, 2000, max_hits=10 ** 6),
                         sorted([(p, "+") for p in fwd if 1000 <= p <= 2000 - 5] + [(p, "-") for p in rev if 1000 <= p <= 2000 - 5]))


if __name__ == "__main__":
    unittest.main()
