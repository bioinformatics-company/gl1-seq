"""5.0: the merge's own BAM output. bench/v4/evaluate.compare_bai, which every arm's exactness uses to
compare the engine's index with `samtools index` of the same BAM (the engine's side is tested in
engine/src/bai.rs, bamout.rs and deflate.rs, and on the stand-in against samtools)."""
import os
import struct
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "bench", "v4"))
import evaluate as E  # noqa: E402


def bai(refs, n_no_coor=0, order=None):
    """BAI bytes: refs = [({bin: [(u, v), ...]}, [linear offsets])]; bins written in `order`."""
    b = b"BAI\x01" + struct.pack("<i", len(refs))
    for bins, lin in refs:
        keys = order(list(bins)) if order else sorted(bins)
        b += struct.pack("<i", len(keys))
        for k in keys:
            b += struct.pack("<Ii", k, len(bins[k]))
            for u, v in bins[k]:
                b += struct.pack("<QQ", u, v)
        b += struct.pack("<i", len(lin)) + struct.pack("<%dQ" % len(lin), *lin)
    return b + struct.pack("<Q", n_no_coor)


class CompareBai(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def write(self, name, data):
        p = os.path.join(self.d, name)
        with open(p, "wb") as f:
            f.write(data)
        return p

    def test_bin_order_and_chunk_order_do_not_matter(self):
        meta = [(100 << 16, 300 << 16), (5, 1)]
        a = [({4681: [(100 << 16, 100 << 16 | 900)], 0: [(150 << 16, 150 << 16 | 10), (100 << 16 | 900, 120 << 16)],
               37450: meta}, [100 << 16, 100 << 16 | 900])]
        # the same index as htslib may write it: bins in another order, bin 0's chunks unsorted
        # and not joined where they touch in a block
        b = [({4681: [(100 << 16, 100 << 16 | 900)],
               0: [(150 << 16, 150 << 16 | 10), (100 << 16 | 900, 110 << 16), (110 << 16, 120 << 16)],
               37450: meta}, [100 << 16, 100 << 16 | 900])]
        pa = self.write("a.bai", bai(a))
        pb = self.write("b.bai", bai(b, order=lambda ks: sorted(ks, reverse=True)))
        r = E.compare_bai(pa, pb)
        self.assertTrue(r["equal"], r)
        self.assertFalse(r["bytes_identical"])
        self.assertTrue(E.compare_bai(pa, self.write("c.bai", bai(a)))["bytes_identical"])

    def test_a_chunk_lost_from_bin_0(self):
        # 5.0.0 on references longer than 64 Mb: bin 0 joined its children's chunks unsorted, and a
        # chunk before its own last one was absorbed (htslib 1.21 sorts bin 0 first)
        meta = [(1 << 16, 900 << 16), (7, 0)]
        lin = [1 << 16]
        whole = [({0: [(10 << 16, 11 << 16), (400 << 16, 401 << 16), (800 << 16, 801 << 16)], 37450: meta}, lin)]
        lost = [({0: [(400 << 16, 401 << 16), (800 << 16, 801 << 16)], 37450: meta}, lin)]
        r = E.compare_bai(self.write("w.bai", bai(whole)), self.write("l.bai", bai(lost)))
        self.assertFalse(r["equal"])
        self.assertEqual(r["differences"], ["reference 0: bin 0"])

    def test_differences_are_found(self):
        meta = [(1 << 16, 9 << 16), (3, 0)]
        base = [({4681: [(1 << 16, 2 << 16)], 37450: meta}, [1 << 16])]
        pa = self.write("a.bai", bai(base))
        for other, what in (([({4682: [(1 << 16, 2 << 16)], 37450: meta}, [1 << 16])], "bins"),
                            ([({4681: [(1 << 16, 3 << 16)], 37450: meta}, [1 << 16])], "bin 4681"),
                            ([({4681: [(1 << 16, 2 << 16)], 37450: [(1 << 16, 9 << 16), (2, 1)]}, [1 << 16])], "bin 37450"),
                            ([({4681: [(1 << 16, 2 << 16)], 37450: meta}, [2 << 16])], "linear index")):
            r = E.compare_bai(pa, self.write("o.bai", bai(other)))
            self.assertFalse(r["equal"])
            self.assertIn(what, " ".join(r["differences"]))
        r = E.compare_bai(pa, self.write("n.bai", bai(base, n_no_coor=4)))
        self.assertFalse(r["equal"])
        self.assertIn("n_no_coor", r["differences"][0])

    def test_not_a_bai(self):
        p = self.write("x.bai", b"CSI\x01")
        with self.assertRaises(ValueError):
            E.read_bai(p)


if __name__ == "__main__":
    unittest.main()
