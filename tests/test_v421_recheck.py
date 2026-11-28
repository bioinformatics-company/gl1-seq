"""bench/v4/recheck_arm.py: the logged pipeline rewritten for another engine and output folder."""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "bench", "v4"))
import recheck_arm as R  # noqa: E402

OLD = "/home/pc/gsq/gl1seq/gl1-seq-4.1.3/engine/target/release/gl1seq"
NEW = "/home/pc/gsq/gl1seq/gl1-seq-4.2.1/engine/target/release/gl1seq"
W = "/data/gsq/v41/NA12878/rearrange/gl1seq.tie-free"
CMD = (OLD + " classify --plan /data/gsq/v41/updates/rearrange/plan.json --rule tie-free --ties /data/gsq/v41/NA12878/original/NA12878.ties "
       "--r1 /data/gsq/reads/NA12878_1.fq.gz --out " + W + ".classify --fifo1 " + W + ".fifo/r1.fq --fifo2 " + W + ".fifo/r2.fq "
       "--ord-fifo " + W + ".fifo/ord --threads 20 | /tools/minimap2 -ax sr -t 20 '@RG\\tID:NA12878' new.mmi " + W + ".fifo/r1.fq "
       + W + ".fifo/r2.fq | " + OLD + " tag --ord-stream " + W + ".fifo/ord | /tools/samtools sort -@ 20 -m 409M -T "
       "/home/pc/gsq/sorttmp/v41/NA12878.rearrange.gl1seq.tie-free -u -o - - | " + OLD + " merge --old-bam "
       "/data/gsq/v41/NA12878/original/NA12878.old.bam --classify " + W + ".classify --out - --report " + W + ".merge.json | "
       "/tools/samtools view -b -o '" + W + ".bam##idx##" + W + ".bam.bai' --write-index -")


class Rewrite(unittest.TestCase):
    def test_engine_outputs_and_scratch(self):
        out = R.rewrite(CMD, W, "/data/gsq/diag/recheck/gl1seq.tie-free", NEW)
        self.assertNotIn(OLD, out)
        self.assertNotIn(W, out)
        self.assertEqual(out.count(NEW), 3)
        self.assertIn("-T /home/pc/gsq/sorttmp/v41/recheck.NA12878.rearrange.gl1seq.tie-free ", out)
        # inputs untouched
        for x in ("/data/gsq/v41/updates/rearrange/plan.json", "/data/gsq/v41/NA12878/original/NA12878.ties",
                  "/data/gsq/reads/NA12878_1.fq.gz", "/data/gsq/v41/NA12878/original/NA12878.old.bam"):
            self.assertIn(x, out)
        self.assertIn("'/data/gsq/diag/recheck/gl1seq.tie-free.bam##idx##/data/gsq/diag/recheck/gl1seq.tie-free.bam.bai'", out)

    def test_refusals(self):
        with self.assertRaises(SystemExit):
            R.rewrite("/x/minimap2 -ax sr", W, "/o/a", NEW)              # not a gl1-seq arm's pipeline
        with self.assertRaises(SystemExit):
            R.rewrite(CMD, "/data/gsq/v41/NA12878/major/gl1seq", "/o/a", NEW)   # another arm's outputs
        with self.assertRaises(SystemExit):
            R.rewrite(CMD.replace("-T /home", "-T /a -T /home"), W, "/o/a", NEW)


if __name__ == "__main__":
    unittest.main()
