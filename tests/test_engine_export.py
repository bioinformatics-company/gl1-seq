"""The plan gl1-seq 4's engine reads (gl1seq/engine.py, `gsq engine-export`): pieces that rebuild the
new sequence from the old one exactly, zones that cover every change, coordinate and order flags,
unchanged sequences, and refusals (a new reference that is not the certificate's output, a
sequence that changed without a certificate, names out of order)."""
import json
import os
import random
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "bench", "home"))

import make_updates as MU  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import engine as EN  # noqa: E402
from gl1seq import splice as S  # noqa: E402

CODES = (1, 2, 4, 8)


def rand_codes(rng, n):
    return bytes(rng.choice(CODES) for _ in range(n))


class EngineExport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-engine-export-")
        rng = random.Random(11)
        cls.a = rand_codes(rng, 120_000)
        cls.b = rand_codes(rng, 60_000)
        cls.old = os.path.join(cls.tmp, "old.fa")
        MU.write_fasta(cls.old, [("seqA", cls.a), ("seqB", cls.b)])

    def write_update(self, name, pieces_of):
        cert, new = MU.certify_pieces(self.a, pieces_of)
        cp = os.path.join(self.tmp, name + ".gsq")
        with open(cp, "wb") as f:
            f.write(BIN.encode_certificate_compact(cert))
        fa = os.path.join(self.tmp, name + ".fa")
        MU.write_fasta(fa, [("seqA", new), ("seqB", self.b)])
        return cp, fa, new

    def check_pieces(self, plan, new):
        s = plan["sequences"][0]
        self.assertTrue(s["changed"])
        self.assertEqual(s["new_len"], len(new))
        for o0, o1, st in s["pieces"]:
            self.assertEqual(new[o0:o1], self.a[st:st + (o1 - o0)], "a piece is not a copy")
        # every base of the new sequence outside the pieces lies in a changed output interval
        covered = [False] * len(new)
        for o0, o1, _ in s["pieces"]:
            for i in range(o0, o1):
                covered[i] = True
        changed = [False] * len(new)
        for a, b in s["changed_output"]:
            for i in range(a, b):
                changed[i] = True
        self.assertTrue(all(c or ch for c, ch in zip(covered, changed)))
        self.assertEqual(plan["sequences"][1], {"name": "seqB", "old_len": len(self.b), "new_len": len(self.b), "changed": False})

    def test_substitutions_keep_coordinates(self):
        edits = [(10_000, 1, [1 if self.a[10_000] != 1 else 2]), (70_000, 1, [4 if self.a[70_000] != 4 else 8])]
        cp, fa, new = self.write_update("snv", MU.pieces_of_edits(edits))
        plan = EN.export_plan([cp], self.old, fa, os.path.join(self.tmp, "snv.plan.json"))
        self.check_pieces(plan, new)
        self.assertTrue(plan["coordinate_preserving"])
        self.assertTrue(plan["order_preserving"])
        s = plan["sequences"][0]
        for p, _, _ in edits:
            self.assertTrue(any(a <= p - 2000 and p + 2000 <= b for a, b in s["old_zones"]), "zones miss a change")
            self.assertTrue(any(a <= p < b for a, b in s["new_zones"]))
        self.assertEqual(s["moved_old"], [])
        with open(os.path.join(self.tmp, "snv.plan.json")) as f:
            self.assertEqual(json.load(f)["format"], "gl1seq-plan/1")

    def test_indel_moves_coordinates(self):
        cp, fa, new = self.write_update("indel", MU.pieces_of_edits([(40_000, 25, []), (90_000, 0, [1, 2, 4, 8, 1])]))
        plan = EN.export_plan([cp], self.old, fa)
        self.check_pieces(plan, new)
        self.assertFalse(plan["coordinate_preserving"])
        self.assertTrue(plan["order_preserving"])
        s = plan["sequences"][0]
        self.assertTrue(any(a <= 40_025 and 90_000 <= b for a, b in s["moved_old"]), "the shifted piece is a moved range")

    def test_moved_block_breaks_order(self):
        def f(T):
            return [S.Ref(T, 0, 20_000), S.Ref(T, 50_000, 80_000), S.Ref(T, 20_000, 50_000), S.Ref(T, 80_000, T.n)]
        cp, fa, new = self.write_update("move", f)
        plan = EN.export_plan([cp], self.old, fa)
        self.check_pieces(plan, new)
        self.assertFalse(plan["coordinate_preserving"])
        self.assertFalse(plan["order_preserving"])

    def test_refusals(self):
        cp, fa, new = self.write_update("snv2", MU.pieces_of_edits([(5_000, 1, [1 if self.a[5_000] != 1 else 2])]))
        bad = os.path.join(self.tmp, "bad.fa")
        wrong = bytearray(new)
        wrong[6_000] = 1 if wrong[6_000] != 1 else 2
        MU.write_fasta(bad, [("seqA", bytes(wrong)), ("seqB", self.b)])
        with self.assertRaises(ValueError):
            EN.export_plan([cp], self.old, bad)
        other = bytearray(self.b)
        other[100] = 1 if other[100] != 1 else 2
        MU.write_fasta(bad, [("seqA", new), ("seqB", bytes(other))])
        with self.assertRaises(ValueError):
            EN.export_plan([cp], self.old, bad)
        MU.write_fasta(bad, [("seqB", self.b), ("seqA", new)])
        with self.assertRaises(ValueError):
            EN.export_plan([cp], self.old, bad)


if __name__ == "__main__":
    unittest.main()
