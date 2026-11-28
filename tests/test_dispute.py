"""The one-path fraud-proof game (reference model): true claims always survive, false claims are
always refuted by the honest challenger within depth+1 rounds."""
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import dispute as D  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import tree as T  # noqa: E402

R = random.Random(2024)


def dna(n, amb=0.0):
    return A.normalize("".join(R.choice("NRY") if R.random() < amb else R.choice("ACGT") for _ in range(n)), A.DNA)[0]


def variants(base, n_snv, n_indel):
    eds = []
    for p in R.sample(range(len(base) - 50), n_snv + n_indel):
        if len(eds) < n_snv:
            eds.append(DL.Edit(p, 1, bytes([R.choice([c for c in (1, 2, 4, 8) if c != base[p]])])))
        elif R.random() < 0.5:
            eds.append(DL.Edit(p, R.randint(1, 30), b""))
        else:
            eds.append(DL.Edit(p, 0, dna(R.randint(1, 40))))
    out = []
    for e in sorted(eds, key=lambda e: e.pos):           # drop overlapping/adjacent
        if not out or e.pos > out[-1].pos + out[-1].dellen:
            out.append(e)
    return DL.canonicalize(out, len(base))


class TestRanges(unittest.TestCase):
    def test_range_codes_match_full_evaluation(self):
        base = dna(60000, 0.01)
        prot = A.normalize("".join(R.choice(A.AA_LETTERS[1:21]) for _ in range(5000)), A.PROTEIN)[0]
        edits = variants(base, 120, 40)
        recs = DL.to_records(edits, "nuc")
        cases = [
            (DV.OP_SLICE, [(A.DNA, base)], DV.slice_params(1234, 50000)),
            (DV.OP_CONCAT, [(A.DNA, base[:7000]), (A.DNA, base[9000:20000]), (A.DNA, base[:3])], b""),
            (DV.OP_REVCOMP, [(A.DNA, base)], b""),
            (DV.OP_TRANSLATE, [(A.DNA, base)], DV.translate_params(2)),
            (DV.OP_CONVERT, [(A.DNA, base)], bytes([A.RNA])),
            (DV.OP_APPLY, [(A.DNA, base)], b"\x00" * 32),
        ]
        for op, ins, params in cases:
            n = D.claimed_length(op, ins, params, recs)
            if op == DV.OP_APPLY:
                full = DL.apply(base, edits)
            else:
                full = DV.run(op, ins, params)[1]
            self.assertEqual(n, len(full), op)
            for _ in range(40):
                off = R.randrange(0, max(1, n))
                L = R.randrange(0, min(16384, n - off) + 1)
                self.assertEqual(D.range_codes(op, ins, params, off, L, recs), full[off:off + L], (op, off, L))
        self.assertEqual(D.claimed_length(DV.OP_TRANSLATE, [(A.DNA, base)], DV.translate_params(0, 1, True)),
                         len(DV.translate(base, 0, 1, True)))
        self.assertTrue(len(prot) == 5000)

    def test_noncanonical_delta_is_undefined(self):
        base = dna(5000)
        recs = DL.to_records([DL.Edit(100, 1, b"\x01"), DL.Edit(200, 2, b"")], "nuc")
        bad = DL.encode_record(200, 2, 5, 0, b"")              # wrong running shift (should be 0)
        with self.assertRaises(D.ClaimError):
            D.range_codes(DV.OP_APPLY, [(A.DNA, base)], b"", 150, 100, [recs[0], bad])


class TestGame(unittest.TestCase):
    def setUp(self):
        self.base = dna(400000, 0.002)
        self.edits = variants(self.base, 300, 60)
        self.recs = DL.to_records(self.edits, "nuc")
        self.out = DL.apply(self.base, self.edits)
        self.canon = T.build(self.out, A.DNA)

    def claim(self, tree, n=None):
        return D.Claim(DV.OP_APPLY, [(A.DNA, self.base)], b"\x00" * 32, A.DNA, n if n is not None else tree.n,
                       tree.top, tree.objects, self.recs)

    def test_true_claim_survives_every_path(self):
        c = self.claim(self.canon)
        for _ in range(30):                                   # any challenger choice loses
            res = D.play(c, lambda lvl, off, kids: R.randrange(len(kids)))
            self.assertTrue(res.claimant_wins, res.reason)
            self.assertEqual(len(res.path), self.canon.depth + 1)
        self.assertTrue(D.play(c, D.honest_challenger(self.canon)).claimant_wins)

    def test_wrong_symbol_is_refuted(self):
        wrong = bytearray(self.out)
        p = R.randrange(len(wrong))
        wrong[p] = 1 if wrong[p] != 1 else 2
        t = T.build(bytes(wrong), A.DNA)
        res = D.play(self.claim(t), D.honest_challenger(self.canon))
        self.assertFalse(res.claimant_wins)
        self.assertIn("content", res.reason)
        self.assertLessEqual(len(res.path), self.canon.depth + 1)

    def test_noncanonical_shape_is_refuted(self):
        # same content, leaves cut at the wrong place: a locally invalid leaf or node shows up
        leaves = list(self.canon.leaves)
        cuts = [0] + self.canon.cuts
        j = 5
        a, b, c = cuts[j], cuts[j + 1], cuts[j + 2]
        mid = (a + c) // 2 + 7
        objs = dict()
        new_leaves = []
        for k in range(len(leaves)):
            if k in (j, j + 1):
                continue
            new_leaves.append((k, leaves[k]))
        alt = []
        for s, e in ((a, mid), (mid, c)):
            leaf = LC.encode_leaf("nuc", self.out[s:e])
            objs[LC.leaf_hash(leaf)] = leaf
            alt.append((LC.leaf_hash(leaf), e - s))
        items = [x for k, x in new_leaves if k < j] + alt + [x for k, x in new_leaves if k > j + 1]
        for h, _ in items:
            objs.setdefault(h, self.canon.objects.get(h))
        levels = T.build_levels(items, objs)
        t = T.SeqTree(A.DNA, self.canon.n, [], levels, objs)
        res = D.play(self.claim(t), D.honest_challenger(self.canon))
        self.assertFalse(res.claimant_wins)
        self.assertIn(res.reason, ("segmentation rule violated", "grouping rule violated"))

    def test_extra_level_is_refuted(self):
        node = T.encode_node(self.canon.depth + 1, [(self.canon.top, self.canon.n)])
        objs = dict(self.canon.objects)
        objs[__import__("gl1seq").hashing.K(node)] = node
        c = self.claim(self.canon)
        c.top, c.objects = __import__("gl1seq").hashing.K(node), objs
        res = D.play(c, D.honest_challenger(self.canon))
        self.assertFalse(res.claimant_wins)
        self.assertEqual(res.reason, "top: one child, or deeper than any tree")

    def test_withholding_loses(self):
        objs = {h: v for h, v in self.canon.objects.items() if h != self.canon.leaves[3][0]}
        c = self.claim(self.canon)
        c.objects = objs
        target = self.canon.cuts[2]                       # first symbol of the withheld leaf

        def chooser(lvl, off, kids):
            o = off
            for j, (h, ln) in enumerate(kids):
                if o <= target < o + ln:
                    return j
                o += ln
        res = D.play(c, chooser)
        self.assertFalse(res.claimant_wins)
        self.assertIn("timeout", res.reason)

    def test_all_ops_honest(self):
        x = dna(90000, 0.001)
        cases = [(DV.OP_SLICE, [(A.DNA, x)], DV.slice_params(10, 70000), A.DNA),
                 (DV.OP_CONCAT, [(A.DNA, x[:30000]), (A.DNA, x[40000:])], b"", A.DNA),
                 (DV.OP_REVCOMP, [(A.DNA, x)], b"", A.DNA),
                 (DV.OP_TRANSLATE, [(A.DNA, x)], DV.translate_params(1), A.PROTEIN)]
        for op, ins, params, prof in cases:
            t = D.output_tree(op, ins, params, prof)
            c = D.Claim(op, ins, params, prof, t.n, t.top, t.objects)
            for _ in range(5):
                self.assertTrue(D.play(c, lambda lvl, off, kids: R.randrange(len(kids))).claimant_wins)


if __name__ == "__main__":
    unittest.main(verbosity=1)
