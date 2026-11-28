"""4.2's batched calls (call/bcftools-mpileup/5): which tiles share a bcftools run, how vcf-assemble
reads the runs' VCFs, and the bcftools patch that makes a run call each region as if alone."""
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))
ENGINE = os.path.join(ROOT, "engine", "target", "release", "gl1seq")

import arms  # noqa: E402
from runner import Runner  # noqa: E402

HEADER = ["##fileformat=VCFv4.2",
          "##bcftoolsCommand=mpileup -f ref.fa -a AD,DP %s -Ou aln.bam",
          "##contig=<ID=c1,length=100000>",
          "##contig=<ID=c2,length=50000>",
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]


def ctx(tmp, **C):
    base = {"tools": {"samtools": "samtools", "bcftools": "bcftools", "minimap2": "minimap2", "gl1seq": ENGINE,
                      "python": sys.executable}, "root": ROOT, "threads": 4, "work": tmp, "sort_tmp": tmp}
    base.update(C)
    return arms.Ctx(base, Runner(os.path.join(tmp, "state"), os.path.join(tmp, "logs")))


class Composition(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="gsq-v42-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def check(self, X, n, which):
        bs = X.call_batches(n, which)
        flat = sorted(i for b in bs for i in b)
        self.assertEqual(flat, sorted(range(n) if which is None else which))    # every tile, once
        for b in bs:
            self.assertEqual(b, sorted(b))
            self.assertTrue(all(y - x >= 2 for x, y in zip(b, b[1:])))         # no two touch
            self.assertLessEqual(len(b), int(X.C.get("call_batch_max", 4000)))
        return bs

    def test_all_and_some(self):
        X = ctx(self.tmp, call_batch=True)
        bs = self.check(X, 116414, None)
        self.assertGreaterEqual(len(bs), 4 * 6)          # about 6 runs per job slot, 4 slots
        rng = random.Random(3)
        self.check(X, 116414, rng.sample(range(116414), 30776))
        self.check(X, 10, [3, 4, 5])
        self.assertEqual(self.check(X, 10, []), [])
        X = ctx(self.tmp, call_batch=True, call_batch_max=3)
        self.check(X, 1000, None)

    def test_regions_file(self):
        X = ctx(self.tmp, call_batch=True, tools={"samtools": "s", "bcftools": "b", "bcftools_gsq": "/x/bcftools",
                                                     "minimap2": "m", "gl1seq": ENGINE, "python": sys.executable})
        tiles = [("c1", 0, 1000), ("c1", 1000, 2500), ("c1", 2500, 4000), ("c2", 0, 700)]
        jobs, vcfs, lst = X.batch_jobs_for("ref.fa", "aln.bam", os.path.join(self.tmp, "p"), tiles, [[0, 2], [1, 3]])
        with open(os.path.join(self.tmp, "p", "b000000.regions")) as f:
            self.assertEqual(f.read(), "c1\t1\t1000\nc1\t2501\t4000\n")        # 1-based, inclusive
        with open(lst) as f:
            self.assertEqual(f.read(), "b000000.vcf\t0,2\nb000001.vcf\t1,3\n")
        self.assertEqual(jobs[0][0].argv[:2], ["/x/bcftools", "mpileup"])
        self.assertIn("-R", jobs[0][0].argv)


@unittest.skipUnless(os.path.exists(ENGINE), "engine not built")
class Assemble(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="gsq-v42-asm-")
        self.tiles = [("c1", 0, 30000), ("c1", 30000, 60000), ("c1", 60000, 100000), ("c2", 0, 25000), ("c2", 25000, 50000)]
        with open(os.path.join(self.tmp, "ref.tiles"), "w") as f:
            f.write("#gl1seq-tiles/1\tmean=30000\tk=32\tfasta_sha256=0\n")
            for t in self.tiles:
                f.write("%s\t%d\t%d\n" % t)
        rng = random.Random(5)
        self.recs = {}
        for i, (c, s, e) in enumerate(self.tiles):
            ps = sorted(rng.sample(range(s + 1, e + 1), 4)) if i != 3 else []     # tile 3 has no record
            self.recs[i] = ["%s\t%d\t.\tA\tG\t50\t.\tDP=9\tGT\t0/1\n" % (c, p) for p in ps]

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write_batch(self, d, name, tl, region_opt):
        with open(os.path.join(d, name), "w") as f:
            for h in HEADER:
                f.write((h % region_opt if "%s" in h else h) + "\n")
            for i in tl:
                f.writelines(self.recs[i])

    def run_asm(self, d, extra):
        out = os.path.join(d, "out.vcf")
        p = subprocess.run([ENGINE, "vcf-assemble", "--tiles", os.path.join(self.tmp, "ref.tiles"), "--out", out] + extra,
                           capture_output=True, text=True)
        return p, out

    def test_batches_equal_parts(self):
        # per tile
        pd = os.path.join(self.tmp, "parts")
        os.makedirs(pd)
        for i in range(len(self.tiles)):
            self.write_batch(pd, "t%06d.vcf" % i, [i], "-r %s:%d-%d" % (self.tiles[i][0], self.tiles[i][1] + 1, self.tiles[i][2]))
        p, a = self.run_asm(pd, ["--parts", pd])
        self.assertEqual(p.returncode, 0, p.stderr)
        # in two batches of non-adjacent tiles, the second listing c2 before c1 (mpileup's order)
        bd = os.path.join(self.tmp, "batches")
        os.makedirs(bd)
        self.write_batch(bd, "b000000.vcf", [0, 2, 4], "-R b000000.regions")
        self.write_batch(bd, "b000001.vcf", [3, 1], "-R b000001.regions")
        with open(os.path.join(bd, "batches.tsv"), "w") as f:
            f.write("b000000.vcf\t0,2,4\nb000001.vcf\t1,3\n")
        p, b = self.run_asm(bd, ["--batches", os.path.join(bd, "batches.tsv")])
        self.assertEqual(p.returncode, 0, p.stderr)
        with open(a) as f, open(b) as g:
            self.assertEqual(f.read(), g.read())

    def test_refusals(self):
        bd = os.path.join(self.tmp, "b")
        os.makedirs(bd)
        self.write_batch(bd, "b000000.vcf", [0, 1, 2, 3, 4], "-R x")
        lst = os.path.join(bd, "batches.tsv")
        cases = {
            "b000000.vcf\t0,1,2,3\n": "in no",                     # tile 4 called but in no batch
            "b000000.vcf\t0,1,2,3,4,4\n": "two batches",
            "b000000.vcf\t0,1,2,3,9\n": "beyond",
        }
        for text, why in cases.items():
            self.write_batch(bd, "b000000.vcf", [0, 1, 2, 3] if why == "in no" else [0, 1, 2, 3, 4], "-R x")
            with open(lst, "w") as f:
                f.write(text)
            p, _ = self.run_asm(bd, ["--batches", lst])
            self.assertNotEqual(p.returncode, 0)
            self.assertIn(why, p.stderr + p.stdout, text)
        # a record outside the batch's tiles
        with open(lst, "w") as f:
            f.write("b000000.vcf\t0,1,2,3,4\n")
        with open(os.path.join(bd, "b000000.vcf"), "a") as f:
            f.write("c3\t5\t.\tA\tG\t50\t.\tDP=9\tGT\t0/1\n")
        p, _ = self.run_asm(bd, ["--batches", lst])
        self.assertNotEqual(p.returncode, 0)
        # records of one tile split by another tile's
        self.write_batch(bd, "b000000.vcf", [0, 1, 2, 3, 4], "-R x")
        with open(os.path.join(bd, "b000000.vcf"), "a") as f:
            f.write(self.recs[0][0])
        p, _ = self.run_asm(bd, ["--batches", lst])
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("contiguous", p.stderr + p.stdout)


def low_open_file_limit(n):
    """A preexec_fn: the child may hold at most n open files (the hard limit is left as it is)."""
    import resource

    def lower():
        hard = resource.getrlimit(resource.RLIMIT_NOFILE)[1]
        resource.setrlimit(resource.RLIMIT_NOFILE, (n if hard == resource.RLIM_INFINITY else min(n, hard), hard))
    return lower


@unittest.skipUnless(os.path.exists(ENGINE), "engine not built")
class AssembleManyBatches(unittest.TestCase):
    """5.9.1: more batch files than the process may hold open (streamed calls write thousands on a
    whole genome; 5.9.0 opened them all at once and stopped at the usual limit of 1,024). Each batch
    holds two tiles far apart, so a batch is read, closed and opened again later; the result must
    equal the per-tile assembly, under a limit of 100 open files for 150 batches."""
    N = 300                                   # tiles of 300 bases on c1; batch j holds tiles j and j + N/2

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="gsq-v591-asm-")
        self.tiles = [("c1", 300 * i, 300 * (i + 1)) for i in range(self.N)]
        with open(os.path.join(self.tmp, "ref.tiles"), "w") as f:
            f.write("#gl1seq-tiles/1\tmean=300\tk=32\tfasta_sha256=0\n")
            for t in self.tiles:
                f.write("%s\t%d\t%d\n" % t)
        rng = random.Random(591)
        self.recs = {}
        for i, (c, s, e) in enumerate(self.tiles):
            ps = sorted(rng.sample(range(s + 1, e + 1), rng.randint(0, 3)))
            self.recs[i] = ["%s\t%d\t.\tA\tG\t%d\t.\tDP=9\tGT\t0/1\n" % (c, p, 20 + i % 40) for p in ps]

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write(self, path, tl, region_opt):
        with open(path, "w") as f:
            for h in HEADER:
                f.write((h % region_opt if "%s" in h else h) + "\n")
            for i in tl:
                f.writelines(self.recs[i])

    def assemble(self, name, extra, limit=None):
        out = os.path.join(self.tmp, name)
        p = subprocess.run([ENGINE, "vcf-assemble", "--tiles", os.path.join(self.tmp, "ref.tiles"), "--out", out] + extra,
                           capture_output=True, text=True, preexec_fn=low_open_file_limit(limit) if limit else None)
        return p, out

    def test_more_batches_than_open_files(self):
        pd = os.path.join(self.tmp, "parts")
        os.makedirs(pd)
        for i, (c, s, e) in enumerate(self.tiles):
            self.write(os.path.join(pd, "t%06d.vcf" % i), [i], "-r %s:%d-%d" % (c, s + 1, e))
        p, a = self.assemble("parts.vcf", ["--parts", pd])
        self.assertEqual(p.returncode, 0, p.stderr)
        bd = os.path.join(self.tmp, "batches")
        os.makedirs(bd)
        half = self.N // 2
        with open(os.path.join(bd, "batches.tsv"), "w") as lst:
            for j in range(half):
                name = "b%06d.vcf" % j
                # the later tile first in the file, as mpileup may list a batch's regions
                self.write(os.path.join(bd, name), [j + half, j], "-R b%06d.regions" % j)
                lst.write("%s\t%d,%d\n" % (name, j, j + half))
        p, b = self.assemble("batches.vcf", ["--batches", os.path.join(bd, "batches.tsv")], limit=100)
        self.assertEqual(p.returncode, 0, p.stderr)
        with open(a) as f, open(b) as g:
            got = g.read()
            self.assertEqual(f.read(), got)
        self.assertEqual(sum(1 for l in got.splitlines() if not l.startswith("#")), sum(len(v) for v in self.recs.values()))


class Patch(unittest.TestCase):
    """apply_batch_patch.py on the two places it edits (the anchors as bcftools 1.21 has them)."""

    def test_applies_once(self):
        tmp = tempfile.mkdtemp(prefix="gsq-v42-patch-")
        try:
            with open(os.path.join(tmp, "Makefile"), "w") as f:
                f.write("include config.mk\n\nPACKAGE_VERSION = 1.21\n\n")
            with open(os.path.join(tmp, "version.h"), "w") as f:
                f.write('#define BCFTOOLS_VERSION "1.21"\n')
            with open(os.path.join(tmp, "mpileup.c"), "w") as f:
                f.write("static int mpileup_reg(mplp_conf_t *conf, uint32_t beg, uint32_t end)\n{\n    return 0;\n}\n"
                        "static int mpileup(mplp_conf_t *conf)\n{\n        do\n        {\n"
                        "            ret = mpileup_reg(conf,conf->reg_itr->beg,conf->reg_itr->end);\n"
                        "            if ( ret<0 ) break;\n        }\n        while ( regitr_loop(conf->reg_itr) );\n}\n"
                        "int main_mpileup(int argc, char *argv[])\n{\n    hts_srand48(0);\n    switch (c) {\n"
                        "        case 13: hts_srand48(atoi(optarg)); break;\n    }\n}\n")
            pa = os.path.join(ROOT, "bench", "bcftools_gsq", "apply_batch_patch.py")
            p = subprocess.run([sys.executable, "-I", pa, tmp], capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            with open(os.path.join(tmp, "mpileup.c")) as f:
                s = f.read()
            self.assertIn("static void gsq_reset_call_state(bcf_call_t *bc)", s)
            self.assertLess(s.index("gsq_reset_call_state(&conf->bc);"), s.index("ret = mpileup_reg(conf,conf->reg_itr"))
            for fld in ("mwu_bq", "mwu_mqs", "mwu_pos", "mwu_mq", "mwu_sc", "vdb", "seg_bias", "strand_bias",
                        "hts_srand48(gsq_seed);"):
                self.assertIn(fld, s)
            self.assertIn("case 13: gsq_seed = atoi(optarg); hts_srand48(gsq_seed);", s)   # --seed kept
            with open(os.path.join(tmp, "Makefile")) as f:
                self.assertIn("PACKAGE_VERSION = 1.21-gsq-b1", f.read())
            self.assertFalse(os.path.exists(os.path.join(tmp, "version.h")))
            p = subprocess.run([sys.executable, "-I", pa, tmp], capture_output=True, text=True)
            self.assertNotEqual(p.returncode, 0)                       # not twice
            self.assertIn("not a pristine bcftools 1.21 tree", p.stderr + p.stdout)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
