"""The v4 campaign's evaluation helpers (bench/v4/evaluate.py): the check every VCF passes before
rtg leaves out exactly the records whose genotype names an allele the record does not have (as
CrossMap 0.7.x writes after lifting a deletion with two ALT alleles), and keeps everything else
byte for byte."""
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import evaluate as EV  # noqa: E402

HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n")


class RtgCheck(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="gsq-v4-eval-")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def check(self, records):
        src, dst = os.path.join(self.tmp, "in.vcf"), os.path.join(self.tmp, "out.vcf")
        with open(src, "w") as f:
            f.write(HEADER + "".join(records))
        rep = EV._valid_for_rtg(src, dst)
        with open(dst) as f:
            return rep, f.read()

    def test_keeps_valid_records(self):
        recs = ["chr1\t10\t.\tA\tG\t50\t.\tDP=3\tGT:PL\t0/1:1,0,1\n",
                "chr1\t20\t.\tCAA\tC,CA\t50\t.\tAC=1,1\tGT:PL\t1/2:1,1,1,1,0,1\n",     # two ALT alleles, GT 1/2: valid
                "chr1\t30\t.\tA\tG\t50\t.\t.\tGT\t1|1\n",
                "chr1\t40\t.\tA\t.\t50\t.\t.\tGT\t0/0\n",                               # no ALT, reference genotype
                "chr1\t50\t.\tA\tG\t50\t.\t.\tGT\t./.\n"]
        rep, out = self.check(recs)
        self.assertEqual(out, HEADER + "".join(recs))
        self.assertEqual((rep["records_kept"], rep["records_left_out"]), (5, 0))

    def test_leaves_out_crossmap_lifted_deletion(self):
        good = "chr1\t10\t.\tA\tG\t50\t.\tDP=3\tGT:PL\t0/1:1,0,1\n"
        bad = "chr1\t20\t.\tC\tCA\t50\t.\tAC=1,1\tGT:PL:DP:AD\t1/2:148,57,51,96,0,93:3:0,2,1\n"   # CrossMap's output
        bad2 = "chr1\t25\t.\tA\tG\t50\t.\t.\tGT\t0|2\n"
        rep, out = self.check([good, bad, bad2, good.replace("\t10\t", "\t30\t")])
        self.assertEqual(out, HEADER + good + good.replace("\t10\t", "\t30\t"))
        self.assertEqual((rep["records_kept"], rep["records_left_out"]), (2, 2))
        self.assertTrue(rep["examples"][0].startswith("chr1\t20\t.\tC\tCA\t1/2"))


if __name__ == "__main__":
    unittest.main()
