"""The whole-genome kit's parts that need no outside program (bench/home): wg_reuse.py's genome-wide
chain for lift-over tools, per-sequence digests through the .fai index, the read-by-read comparison
of a lift-over arm, resuming from finished steps, step measurement, index parameters, streamed VCF
comparison and the removal of bcftools' stale indel fields; campaign.py's helpers; make_updates.py
end to end on a small reference (successive updates included); fetch.py's handling of broken
transfers and pinned listings; bio_readout.py's gene and cohort counts."""
import gzip
import hashlib
import http.server
import importlib.util
import io
import json
import os
import random
import struct
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from contextlib import redirect_stdout
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


HOME = os.path.join(ROOT, "bench", "home")


def _load(name="wg_reuse"):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HOME, name + ".py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


WG = _load()
CAMP = _load("campaign")
FETCH = _load("fetch")
BIO = _load("bio_readout")


def write_fasta(path, seqs, width=60):
    fai = []
    with open(path, "wb") as f:
        for name, s in seqs:
            f.write(b">" + name.encode() + b" some description\n")
            off = f.tell()
            for i in range(0, len(s), width):
                f.write(s[i:i + width] + b"\n")
            fai.append("%s\t%d\t%d\t%d\t%d\n" % (name, len(s), off, width, width + 1))
    with open(path + ".fai", "w") as f:
        f.writelines(fai)


def rand_seq(rng, n):
    return bytes(rng.choice(b"ACGT") for _ in range(n))


class TestGenomeChain(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.TemporaryDirectory()
        self.rng = random.Random(7)
        self.a, self.b = rand_seq(self.rng, 1000), rand_seq(self.rng, 2345)

    def tearDown(self):
        self.d.cleanup()

    def p(self, x):
        return os.path.join(self.d.name, x)

    def test_seq_digest_through_fai(self):
        seqs = [("s%d" % n, rand_seq(self.rng, n)) for n in (1, 59, 60, 61, 120, 1001)]
        for width in (60, 7):
            write_fasta(self.p("x.fa"), seqs, width)
            for name, s in seqs:
                self.assertEqual(WG.seq_digest(self.p("x.fa"), name), hashlib.sha256(s).hexdigest())

    def test_identity_chains_for_unchanged_sequences(self):
        write_fasta(self.p("old.fa"), [("chrA", self.a), ("chrB", self.b)])
        write_fasta(self.p("new.fa"), [("chrA", self.a), ("chrB", self.b)], width=70)
        path = WG.genome_chain(None, {"certificates": []}, self.p("old.fa"), self.p("new.fa"), self.p("g.chain"), [])
        with open(path) as f:
            text = f.read()
        self.assertEqual(text, "chain 1000 chrA 1000 + 0 1000 chrA 1000 + 0 1000 1\n1000\n\n"
                               "chain 2345 chrB 2345 + 0 2345 chrB 2345 + 0 2345 2\n2345\n\n")

    def test_changed_sequence_without_certificate_is_refused(self):
        b2 = self.b[:100] + (b"A" if self.b[100:101] != b"A" else b"C") + self.b[101:]
        write_fasta(self.p("old.fa"), [("chrA", self.a), ("chrB", self.b)])
        write_fasta(self.p("new.fa"), [("chrA", self.a), ("chrB", b2)])
        with self.assertRaises(SystemExit):
            WG.genome_chain(None, {"certificates": []}, self.p("old.fa"), self.p("new.fa"), self.p("g.chain"), [])
        self.assertFalse(os.path.exists(self.p("g.chain")))

    def test_dropped_sequence_gets_no_chain(self):
        write_fasta(self.p("old.fa"), [("chrA", self.a), ("chrB", self.b)])
        write_fasta(self.p("new.fa"), [("chrA", self.a)])
        path = WG.genome_chain(None, {"certificates": []}, self.p("old.fa"), self.p("new.fa"), self.p("g.chain"), [])
        with open(path) as f:
            self.assertNotIn("chrB", f.read())


class TestReadComparison(unittest.TestCase):
    @staticmethod
    def rec(flag=99, rname=b"chr1", pos=b"100", mapq=b"60", cigar=b"150M", rnext=b"=", pnext=b"300", tlen=b"350"):
        return [str(flag).encode(), rname, pos, mapq, cigar, rnext, pnext, tlen]

    def test_pair_kind(self):
        r = self.rec
        base = {0x40: r(), 0x80: r(flag=147, pos=b"300", tlen=b"-350")}
        self.assertEqual(WG.pair_kind(base, dict(base)), "equal")
        self.assertEqual(WG.pair_kind(base, {0x40: r(mapq=b"3"), 0x80: base[0x80]}), "mapq_only")
        self.assertEqual(WG.pair_kind(base, {0x40: r(pos=b"101"), 0x80: base[0x80]}), "placement")
        self.assertEqual(WG.pair_kind(base, {0x40: r(cigar=b"75M75S", mapq=b"3"), 0x80: base[0x80]}), "placement")
        self.assertEqual(WG.pair_kind(base, {0x40: r(flag=101), 0x80: base[0x80]}), "mapped_unmapped")
        self.assertEqual(WG.pair_kind(base, {0x40: r(tlen=b"351"), 0x80: base[0x80]}), "other")
        self.assertEqual(WG.pair_kind(base, {0x40: r()}), "other")
        # the most serious kind among the segments wins
        self.assertEqual(WG.pair_kind(base, {0x40: r(mapq=b"0"), 0x80: r(flag=147, pos=b"301", tlen=b"-350")}),
                         "placement")

    def test_primary_groups_skip_secondary_and_supplementary(self):
        lines = [b"a\t99\tchr1\t100\t60\t150M\t=\t300\t350\tACGT\tIIII\n",
                 b"a\t2147\tchr2\t5\t0\t50M100H\t=\t300\t0\tAC\tII\n",
                 b"a\t147\tchr1\t300\t60\t150M\t=\t100\t-350\tACGT\tIIII\n",
                 b"b\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
                 b"b\t141\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"]
        got = list(WG._primary_groups(iter(lines)))
        self.assertEqual([g[0] for g in got], [b"a", b"b"])
        self.assertEqual(sorted(got[0][1]), [0x40, 0x80])
        self.assertEqual(got[0][1][0x40][1], b"chr1")
        self.assertEqual(got[1][1][0x80][0], b"141")

    def test_join_by_name(self):
        a = [("r1", 1), ("r2", 2), ("r4", 4), ("r6", 6)]
        b = [("r1", 10), ("r3", 30), ("r4", 40), ("r5", 50), ("r6", 60), ("r7", 70)]
        missing = [0]
        self.assertEqual(list(WG.join_by_name(iter(a), iter(b), missing)), [(1, 10), (4, 40), (6, 60)])
        self.assertEqual(missing[0], 4)                 # r2, r3, r5, r7
        missing = [0]
        self.assertEqual(list(WG.join_by_name(iter(b), iter(a), missing)), [(10, 1), (40, 4), (60, 6)])
        self.assertEqual(missing[0], 4)


class TestResume(unittest.TestCase):
    """wg_reuse.py resumes only from outputs a finished step marked, keeps the step's time, and frees
    intermediates without losing what later comparisons need."""

    def setUp(self):
        self.d = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.d.cleanup()

    def p(self, x):
        return os.path.join(self.d.name, x)

    def test_markers_and_consume(self):
        out = self.p("a.sam")
        with open(out, "w") as f:
            f.write("partial")                      # written by a step that was cut off: no marker
        self.assertFalse(WG.finished(out))
        WG.save_marker(out, {"step": "map", "log": {"s": 1.5}})
        self.assertTrue(WG.finished(out))
        WG.consume(out)                              # removed on purpose: still finished
        self.assertFalse(os.path.exists(out))
        self.assertTrue(WG.finished(out))
        self.assertTrue(WG.load_marker(out)["consumed"])
        os.remove(out + ".done")                     # removed by hand to redo it
        self.assertFalse(WG.finished(out))
        WG.consume(self.p("never_written.sam"))      # nothing to consume: no marker appears
        self.assertIsNone(WG.load_marker(self.p("never_written.sam")))

    def test_runner_skips_only_finished_steps(self):
        import sys
        log = {}
        r = WG.Runner({"work": self.d.name}, log)
        out = self.p("x.txt")
        rec = r.run("echo", [sys.executable, "-c", "print('done')"], out, (out,))
        with open(out) as f:
            self.assertEqual(f.read(), "done\n")
        self.assertFalse(os.path.exists(out + ".part"))
        log2 = {}
        r2 = WG.Runner({"work": self.d.name}, log2)
        self.assertEqual(r2.run("echo", [sys.executable, "-c", "raise SystemExit(1)"], out, (out,)), rec)
        self.assertEqual(log2["echo"], rec)          # a resumed run reports the first run's time
        os.remove(out + ".done")
        with self.assertRaises(SystemExit):          # no marker: the step runs again (and here fails)
            r2.run("echo", [sys.executable, "-c", "raise SystemExit(1)"], out, (out,))

    def test_record_multiset_kept_in_marker(self):
        bam = self.p("merged.bam")
        WG.save_marker(bam, {"step": "sort", "multiset": [12, "00000000000000ab"], "consumed": True})
        self.assertEqual(WG.record_multiset(None, bam), (12, "00000000000000ab"))
        with self.assertRaises(SystemExit):
            WG.record_multiset(None, self.p("gone.bam"))


class TestMeasure(unittest.TestCase):
    """Each step's record: the whole process tree's peak memory, the bytes written, gsq's exit 3
    accepted where asked, the standard error kept; a step whose input changed is redone."""

    def setUp(self):
        self.d = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.d.cleanup()

    def p(self, x):
        return os.path.join(self.d.name, x)

    def test_runner_records(self):
        log = {}
        r = WG.Runner({"work": self.d.name}, log)
        out = self.p("y.txt")
        code = "import sys, time; b = bytearray(60 << 20); time.sleep(0.6); print('x' * 99); sys.exit(3)"
        rec = r.run("alloc", [sys.executable, "-c", code], out, (out,), ok=(0, 3))
        self.assertEqual(rec["exit"], 3)
        self.assertEqual(rec["bytes"], 100)
        self.assertGreater(rec["peak_tree_mb"], 40)
        self.assertGreater(rec["peak_rss_mb"], 40)
        self.assertIn("work", rec["disk_growth_gb"])
        self.assertTrue(os.path.exists(os.path.join(self.d.name, "logs", "alloc.err")))
        with self.assertRaises(SystemExit):           # 3 is a failure unless the step accepts it
            r.run("strict", [sys.executable, "-c", "raise SystemExit(3)"], None, (self.p("z"),))

    def test_tree_memory_counts_shared_pages_once(self):
        code = ("import os, time; b = bytearray(200 << 20); b[::4096] = b'x' * len(b[::4096]); kids = []\n"
                "for _ in range(4):\n"
                "    pid = os.fork()\n"
                "    if pid == 0:\n"
                "        time.sleep(1.5); os._exit(0)\n"
                "    kids.append(pid)\n"
                "time.sleep(1.5)\n"
                "for k in kids: os.waitpid(k, 0)\n")
        log = {}
        r = WG.Runner({"work": self.d.name}, log)
        rec = r.run("fork", [sys.executable, "-c", code], None, (self.p("f"),))
        self.assertGreater(rec["peak_tree_mb"], 150)
        self.assertLess(rec["peak_tree_mb"], 500)          # five processes map 200 MB; resident sizes would add to ~1 GB

    def test_changed_input_redoes_the_step(self):
        src, out = self.p("in.txt"), self.p("out.txt")
        with open(src, "w") as f:
            f.write("a")
        r = WG.Runner({"work": self.d.name}, {})
        copy = [sys.executable, "-c", "import sys; sys.stdout.write(open(sys.argv[1]).read())", src]
        r.run("copy", copy, out, (out,), inputs=(src,))
        self.assertFalse(WG.newer_inputs((out,), (src, self.p("never_there"))))
        with open(src, "w") as f:
            f.write("b")
        later = time.time() + 5
        os.utime(src, (later, later))
        self.assertTrue(WG.newer_inputs((out,), (src,)))
        r.run("copy", copy, out, (out,), inputs=(src,))
        with open(out) as f:
            self.assertEqual(f.read(), "b")

    def test_index_parameters(self):
        mmi = self.p("r.mmi")
        with open(mmi, "wb") as f:
            f.write(b"MMI\x02" + struct.pack("<5I", 11, 21, 14, 3, 0) + b"rest")
        self.assertEqual(WG.index_parameters(mmi), {"w": 11, "k": 21, "b": 14, "flag": 0, "sequences": 3})
        with open(self.p("x.mmi"), "wb") as f:
            f.write(b">chr1\nACGT\n" * 4)
        with self.assertRaises(SystemExit):
            WG.index_parameters(self.p("x.mmi"))

    def test_vcf_bodies_equal(self):
        hdr = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        recs = ["chr1\t%d\t.\tA\tC\t30\t.\tDP=3\n" % i for i in range(1, 6)]
        for name, body in (("a", recs), ("b", recs), ("c", recs[:2] + [recs[2].replace("30", "31")] + recs[3:]),
                           ("d", recs[:4])):
            with open(self.p(name + ".vcf"), "w") as f:
                f.write(("##other\n" if name == "b" else "") + hdr + "".join(body))
        self.assertEqual(WG.vcf_bodies_equal(self.p("a.vcf"), self.p("b.vcf")), (True, 5, None))
        self.assertEqual(WG.vcf_bodies_equal(self.p("a.vcf"), self.p("c.vcf")), (False, 5, 3))
        self.assertEqual(WG.vcf_bodies_equal(self.p("a.vcf"), self.p("d.vcf")), (False, 5, 5))

    def test_strip_stale_indel_fields(self):
        src, dst = self.p("s.vcf"), self.p("t.vcf")
        with open(src, "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                    "chr1\t5\t.\tCA\tCAA\t30\t.\tINDEL;IDV=2;SGB=-0.4;MQSBZ=0;BQBZ=0;MQ0F=0\tGT\t1/1\n"
                    "chr1\t9\t.\tC\tT\t30\t.\tDP=3;MQSBZ=1.2;BQBZ=-0.3\tGT\t0/1\n"
                    "chr1\t20\t.\tCA\tC\t30\t.\tINDEL;IDV=1;MQ0F=0\tGT\t0/1\n")
        self.assertEqual(WG.strip_stale(src, dst), 1)
        with open(dst) as f:
            lines = f.read().splitlines()
        self.assertEqual(sum(x.startswith("##gsq_caller=") for x in lines), 1)
        recs = [x for x in lines if not x.startswith("#")]
        self.assertEqual(recs[0].split("\t")[7], "INDEL;IDV=2;SGB=-0.4;MQ0F=0")
        self.assertEqual(recs[1].split("\t")[7], "DP=3;MQSBZ=1.2;BQBZ=-0.3")   # SNVs keep their own tests
        self.assertEqual(recs[2].split("\t")[7], "INDEL;IDV=1;MQ0F=0")

    def fake(self, name, code):
        path = self.p(name)
        with open(path, "w") as f:
            f.write("#!" + sys.executable + "\nimport sys\n" + code)
        os.chmod(path, 0o755)
        return path

    def test_calls_without_depth_cap_and_whole_chromosomes(self):
        """bcftools mpileup runs with no depth cap (3.3a6: the cap picks reads by their order); the
        chromosomes in `whole` are called whole, the others on their BED lines; a call made with other
        options is redone, its parts too."""
        bt = self.fake("bcftools", "a = sys.argv[1:]\n"
                       "if a[0] == 'mpileup':\n    print('##ARGS ' + ' '.join(a))\n"
                       "elif a[0] == 'call':\n    open(a[a.index('-o') + 1], 'w').write(sys.stdin.read())\n"
                       "elif a[0] == 'concat':\n    i = a.index('-o')\n"
                       "    open(a[i + 1], 'w').write(''.join(open(p).read() for p in a[i + 2:]))\n")
        bam, bed, out = self.p("m.bam"), self.p("c.bed"), self.p("c.vcf")
        open(bam, "w").close()
        with open(bed, "w") as f:
            f.write("chrA\t10\t20\nchrB\t5\t9\n")
        cfg = {"work": self.d.name, "bcftools": bt, "call_jobs": 2}
        log = {}
        r = WG.Runner(cfg, log)
        WG.call_per_chromosome(r, cfg, "region call", "ref.fa", bam, out, ["chrA", "chrB", "chrC"], bed=bed,
                               whole=["chrB"])
        with open(out) as f:
            args = [x for x in f.read().splitlines() if x.startswith("##ARGS")]
        self.assertEqual(len(args), 2)                    # chrC has no region
        self.assertTrue(all(" -d 2147483647 " in x for x in args))
        self.assertTrue(any(" -R " in x and x.endswith("chrA.bed -Ou " + bam) for x in args))
        self.assertTrue(any(" -r chrB -Ou " in x for x in args))
        self.assertEqual(log["region call"]["caller"]["whole"], ["chrB"])
        self.assertEqual(log["region call"]["whole_chromosomes"], 1)
        t = os.path.getmtime(out)
        WG.call_per_chromosome(r, cfg, "region call", "ref.fa", bam, out, ["chrA", "chrB", "chrC"], bed=bed,
                               whole=["chrB"])
        self.assertEqual(os.path.getmtime(out), t)        # the same options: kept
        cfg["call_max_depth"] = 250
        WG.call_per_chromosome(r, cfg, "region call", "ref.fa", bam, out, ["chrA", "chrB", "chrC"], bed=bed,
                               whole=["chrB"])
        with open(out) as f:
            args = [x for x in f.read().splitlines() if x.startswith("##ARGS")]
        self.assertEqual(len(args), 2)
        self.assertTrue(all(" -d 250 " in x for x in args))     # redone, the parts too

    def test_deep_sequences(self):
        """The sequences whose regions hold a column of more than 255 reads, in the merged BAM or the
        old one (the old one over the whole sequence when its coordinates moved), are called whole;
        audit windows holding one on the other sequences are left out of the call audit."""
        st = self.fake("samtools", "a = sys.argv[1:]\n"
                       "reg, bam = a[a.index('-r') + 1], a[-1]\n"
                       "deep = (bam.endswith('m.bam') and reg.startswith('chrA')) or (bam.endswith('o.bam') and reg == 'chrB' and '-b' not in a)"
                       " or (bam.endswith('m.bam') and reg.startswith('chrC:'))\n"
                       "print('%s\\t1\\t%d' % (reg.split(':')[0], 300 if deep else 12))\n"
                       "print('%s\\t2\\t255' % reg.split(':')[0])\n")
        merged, old, rbed = self.p("m.bam"), self.p("o.bam"), self.p("r.bed")
        for x in (merged, old):
            open(x, "w").close()
        with open(rbed, "w") as f:
            f.write("chrA\t10\t20\nchrB\t5\t9\nchrD\t1\t4\n")
        cfg = {"work": self.d.name, "samtools": st, "call_jobs": 2}
        log = {}
        r = WG.Runner(cfg, log)
        windows = {"chrC": [[0, 100]], "chrA": [[500, 600]], "chrD": [[50, 60]]}
        res = WG.deep_sequences(r, cfg, "deep columns", rbed, merged, old, {"chrB"}, windows, self.p("deep.json"))
        self.assertEqual(res["whole"], ["chrA", "chrB"])
        self.assertEqual((res["deep_in_merged"], res["deep_in_old"]), (["chrA"], ["chrB"]))
        self.assertEqual(res["audit_windows_skipped"], [["chrC", 0, 100]])   # chrA's window: on a whole sequence
        self.assertEqual(log["deep columns"]["whole_chromosomes"], 2)
        again = WG.deep_sequences(r, cfg, "deep columns", rbed, merged, old, {"chrB"}, windows, self.p("deep.json"))
        self.assertEqual(again, res)                      # kept
        res2 = WG.deep_sequences(r, cfg, "deep columns", rbed, merged, old, set(), {}, self.p("deep2.json"))
        self.assertEqual(res2["whole"], ["chrA"])          # chrB's coordinates kept: its old regions are shallow
        os.remove(old)
        res3 = WG.deep_sequences(r, cfg, "deep columns", rbed, merged, old, set(), {}, self.p("deep3.json"))
        self.assertEqual(res3["whole"], ["chrA", "chrB", "chrD"])     # no old BAM to count: all called whole
        cfg["deep_column"] = 300
        with self.assertRaises(SystemExit):
            WG.deep_limit(cfg)

    def test_successive_update_order(self):
        WG.check_updates({"updates": [{"name": "a"}, {"name": "a+b", "after": "a"}]})
        with self.assertRaises(SystemExit):
            WG.check_updates({"updates": [{"name": "a+b", "after": "a"}, {"name": "a"}]})


class TestCampaign(unittest.TestCase):
    """campaign.py's helpers: update order, settings, state, inputs from the lock, the configurations
    it writes for wg_reuse.py, the identity check and the cohort's clean-up."""

    def setUp(self):
        self.d = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.d.cleanup()

    def p(self, *x):
        return os.path.join(self.d.name, *x)

    def config(self):
        C = {k: self.p(k) for k in ("tools", "ref", "sort_tmp", "downloads", "reads", "work")}
        for v in C.values():
            os.makedirs(v, exist_ok=True)
        C.update({"threads": 4, "moving_rules": {"rearrange": ["stationary", "tie-free"]}, "minimap2_ht3": "/x/mm2-ht3",
                  "samtools": "samtools", "bcftools": "bcftools", "min_free_gb": {}})
        return C

    def test_with_bases(self):
        self.assertEqual(CAMP.with_bases(["fixitfelix+major-snv", "major"]), ["fixitfelix", "fixitfelix+major-snv", "major"])
        self.assertEqual(CAMP.with_bases(["a", "a+b", "a+b+c"]), ["a", "a+b", "a+b+c"])

    def test_init(self):
        path = self.p("campaign.json")
        with redirect_stdout(io.StringIO()):
            CAMP.init(self.p("home"), self.p("data"), path)
        with open(path) as f:
            C = json.load(f)
        self.assertEqual(C["sort_tmp"], os.path.join(self.p("home"), "sorttmp"))
        self.assertEqual(C["work"], os.path.join(self.p("data"), "work"))
        self.assertEqual(C["updates"][:2], ["fixitfelix", "fixitfelix+major-snv"])   # successive right after its base
        self.assertEqual(C["updates"][-1], "major")
        with self.assertRaises(SystemExit):
            CAMP.init(self.p("home"), self.p("data"), path)   # never overwrites edited settings

    def test_stage_state(self):
        C = self.config()
        S = CAMP.State(C)
        calls = []

        def fn(C_, log, x):
            calls.append(x)
            return {"x": x}
        with redirect_stdout(io.StringIO()):
            self.assertEqual(CAMP.stage(C, S, "s:1", fn, 7), {"x": 7})
            self.assertEqual(CAMP.stage(C, CAMP.State(C), "s:1", fn, 8), {"x": 7})   # done: skipped, from the state file
            self.assertEqual(calls, [7])

            def bad(C_, log):
                raise CAMP.StageError("no disk")
            with self.assertRaises(CAMP.StageError):
                CAMP.stage(C, S, "s:2", bad)
        self.assertEqual(CAMP.State(C).d["s:2"]["status"], "failed")

    def test_one_campaign_per_work_folder(self):
        C = self.config()
        S = CAMP.State(C)
        S.d["run:X"] = {"status": "running", "start": "2026-10-27 02:30:22"}
        S.save()
        lock = CAMP.lock_work(C)
        try:
            with self.assertRaises(SystemExit) as e:
                CAMP.lock_work(C)                    # a second campaign on the same folder stops
            self.assertIn("PID %d" % os.getpid(), str(e.exception))
            self.assertIn("PID %d" % os.getpid(), CAMP.lock_holder(C))
            self.assertEqual(CAMP.mark_interrupted(CAMP.State(C)), 1)   # under the lock, "running" was cut off
            self.assertEqual(CAMP.State(C).d["run:X"]["status"], "interrupted")
        finally:
            lock.close()
        self.assertIsNone(CAMP.lock_holder(C))       # released with its file (or its process)
        CAMP.lock_work(C).close()

    def test_lock_paths_and_wg_config(self):
        C = self.config()
        present = self.p("downloads", "x", "a.cram")
        os.makedirs(os.path.dirname(present))
        open(present, "w").close()
        lock = {"u1": {"path": present, "source": "sample", "sample": "S1"},
                "u2": {"path": self.p("gone.cram"), "source": "sample", "sample": "S1"},
                "u3": {"path": present, "source": "sample", "sample": "S2"}}
        with open(self.p("downloads", "sources.lock.json"), "w") as f:
            json.dump(lock, f)
        self.assertEqual(CAMP.lock_paths(C, "sample", "S1", ".cram"), [present])
        ups = {"old_reference": self.p("ref", "old.fa"), "updates": {
            "fixitfelix": {"certificates": ["f/chr1.gsq"], "new_reference": "f/new.fa"},
            "fixitfelix+major-snv": {"certificates": ["fm/chr1.gsq"], "new_reference": "fm/new.fa", "after": "fixitfelix"},
            "rearrange": {"certificates": ["r/chr1.gsq"], "new_reference": "r/new.fa"}}}
        with open(self.p("ref", "updates.json"), "w") as f:
            json.dump(ups, f)
        cfg = CAMP.wg_config(C, self.p("work", "main"), {"S1": ["a", "b"]}, ["fixitfelix+major-snv", "rearrange"])
        self.assertFalse(cfg["keep_old_sam"])
        self.assertTrue(CAMP.wg_config(dict(C, keep_old_sam=True), self.p("work", "main"), {"S1": ["a", "b"]},
                                       ["fixitfelix"])["keep_old_sam"])   # the campaign's setting reaches the runs
        self.assertEqual([u["name"] for u in cfg["updates"]], ["fixitfelix", "fixitfelix+major-snv", "rearrange"])
        self.assertEqual(cfg["updates"][1]["after"], "fixitfelix")
        self.assertEqual(cfg["updates"][1]["moving_rules"], ["stationary"])
        self.assertEqual(cfg["updates"][2]["moving_rules"], ["stationary", "tie-free"])
        self.assertEqual(cfg["minimap2"], "/x/mm2-ht3")
        self.assertTrue(cfg["pipe_full"] and cfg["block_cache"])
        self.assertNotIn("liftover", cfg)               # no LevioSAM2 configured
        with self.assertRaises(CAMP.StageError):
            CAMP.wg_config(C, self.p("w"), {}, ["major"])   # not built

    def test_head_pairs_and_identity(self):
        f1, f2 = self.p("r_1.fq.gz"), self.p("r_2.fq.gz")
        for path, mate in ((f1, 1), (f2, 2)):
            with gzip.open(path, "wt") as f:
                for i in range(10):
                    f.write("@r%d\n%s\n+\n%s\n" % (i, "ACGT" * mate, "IIII" * mate))
        self.assertEqual(CAMP.head_pairs(f1, f2, self.p("a.fq"), self.p("b.fq"), 3), 3)
        with open(self.p("b.fq")) as f:
            self.assertEqual(f.read().count("\n"), 12)
        self.assertEqual(CAMP.head_pairs(f1, f2, self.p("c.fq"), self.p("d.fq"), 50), 10)
        stock, ht = self.p("s.sam"), self.p("h.sam")
        with open(stock, "w") as f:
            f.write("@PG\tID:minimap2\tVN:2.28-r1209\nr1\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n")
        with open(ht, "w") as f:
            f.write("@PG\tID:minimap2\tVN:2.28-r1209-gsq-ht3\nr1\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\tht:i:0\n")
        self.assertTrue(CAMP.identity(stock, ht)["identical_without_ht"])
        with open(ht, "a") as f:
            f.write("r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
        self.assertFalse(CAMP.identity(stock, ht)["identical_without_ht"])

    def test_clean_keeps_markers(self):
        C = self.config()
        os.makedirs(self.p("work", "main"))
        bam = self.p("work", "main", "S1.fixitfelix.full.bam")
        open(bam, "w").close()
        WG.save_marker(bam, {"step": "sort", "multiset": [3, "00ab"]})
        other = self.p("work", "main", "S2.old.bam")
        open(other, "w").close()
        f1, f2 = CAMP.fastq_paths(C, "S1")
        for x in (f1, f2):
            open(x, "w").close()
        CAMP.st_clean(C, self.p("log"), "S1")
        self.assertFalse(os.path.exists(bam) or os.path.exists(f1) or os.path.exists(f2))
        self.assertTrue(WG.finished(bam))                 # consumed: its record digest stays
        self.assertTrue(os.path.exists(other))            # another sample's files stay


class TestMakeUpdates(unittest.TestCase):
    """make_updates.py end to end on two 150-kb sequences: masks, a scaled rearrangement, major alleles
    with indels, and a successive update whose certificates take the masked sequences as inputs."""

    def test_panel_sites_from_call_set_files(self):
        MU = _load("make_updates")
        sys.modules["make_updates"] = MU             # the worker processes find the function by name
        with tempfile.TemporaryDirectory() as d:
            data, work = os.path.join(d, "data"), os.path.join(d, "work")
            os.makedirs(work)
            lock = {}
            rows = {"chr1": ["chr1\t101\t.\tA\tG\t50\tPASS\tAC=5;AF=0.75;AN=6",       # taken
                             "chr1\t201\t.\tC\tT\t50\tVQSRTrancheSNP99.80to100.00\tAF=0.9",  # filtered out
                             "chr1\t301\t.\tG\tA,C\t50\tPASS\tAF=0.6,0.3",                  # two ALTs
                             "chr1\t401\t.\tT\tTA\t50\tPASS\tMLEAF=0.9;AF=0.4"],            # AF 0.4, not MLEAF
                    "chr2": ["chr2\t11\t.\tAC\tA\t50\t.\tAC=4;AN=6",                     # from AC/AN
                             "chr2\t21\t.\tA\tN\t50\tPASS\tAF=0.9"]}                        # not ACGT
            for i, (nm, lines) in enumerate(sorted(rows.items())):
                dd = os.path.join(data, "panel_sites_%d_x_0" % i)
                os.makedirs(dd)
                path = os.path.join(dd, nm + ".vcf.gz")
                with gzip.open(path, "wt") as f:
                    f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                    f.writelines(x + "\n" for x in lines)
                lock["u%d" % i] = {"path": path, "sha256": "%d" % i, "source": "panel_sites"}
            with open(os.path.join(data, "sources.lock.json"), "w") as f:
                json.dump(lock, f)
            self.assertEqual(MU.panel_sites(data, work), [("chr1", 100, "A", "G"), ("chr2", 10, "AC", "A")])

    def test_updates(self):
        sys.path.insert(0, ROOT)
        from gl1seq import binary as BIN
        from gl1seq.api import verify_certificate
        rng = random.Random(5)
        with tempfile.TemporaryDirectory() as d:
            data, work = os.path.join(d, "data"), os.path.join(d, "work")
            for x in ("ref", "ffx", "panel"):
                os.makedirs(os.path.join(data, x))
            seqs = {"chr1": rand_seq(rng, 150_000), "chr2": rand_seq(rng, 150_000)}
            ref = os.path.join(data, "ref", "ref.fa.gz")
            with gzip.open(ref, "wb") as f:
                for nm, s in seqs.items():
                    f.write(b">" + nm.encode() + b" test\n" + s.lower() + b"\n")   # soft-masked, one line
            bed = os.path.join(data, "ffx", "duplicated.bed")
            with open(bed, "w") as f:
                f.write("chr1\t10000\t12000\nchr1\t11500\t13000\nchr2\t50000\t51000\n")   # two overlapping masks
            sites = []
            for p in range(20000, 140000, 997):
                r = chr(seqs["chr1"][p])
                if 11000 <= p < 14000:
                    continue
                if p % 3 == 0:
                    sites.append((p, r, r + "G"))
                else:
                    sites.append((p, r, "ACGT"[("ACGT".index(r) + 1) % 4]))
            sites.append((12500, chr(seqs["chr1"][12500]), "ACGT"[("ACGT".index(chr(seqs["chr1"][12500])) + 1) % 4]))
            panel = os.path.join(data, "panel", "p.vcf.gz")
            with gzip.open(panel, "wt") as f:
                f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                for p, r, a in sorted(sites):
                    f.write("chr1\t%d\t.\t%s\t%s\t.\tPASS\tAC=7;AN=10\n" % (p + 1, r, a))
            lock = {u: {"path": path, "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest(), "source": src,
                        "sample": None} for u, path, src in (("r", ref, "reference"), ("f", bed, "fixitfelix"),
                                                             ("p", panel, "panel_sites"))}
            with open(os.path.join(data, "sources.lock.json"), "w") as f:
                json.dump(lock, f)
            cmd = [sys.executable, "-I", os.path.join(HOME, "make_updates.py"), data, work,
                   "fixitfelix+major-snv", "rearrange", "fixitfelix", "major"]
            p = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr[-2000:])
            with open(os.path.join(work, "updates.json")) as f:
                U = json.load(f)
            self.assertEqual(set(U["updates"]), {"fixitfelix", "fixitfelix+major-snv", "rearrange", "major"})

            def read(fa):
                out, nm = {}, None
                with open(fa) as f:
                    for line in f:
                        line = line.strip()
                        if line.startswith(">"):
                            nm = line[1:]
                            out[nm] = []
                        else:
                            self.assertLessEqual(len(line), 80)
                            out[nm].append(line)
                return {k: "".join(v) for k, v in out.items()}
            old = read(U["old_reference"])
            self.assertEqual(old["chr1"], seqs["chr1"].decode().upper())
            ffx = read(U["updates"]["fixitfelix"]["new_reference"])
            self.assertEqual(ffx["chr1"][10000:13000], "N" * 3000)
            self.assertEqual(ffx["chr1"][:10000] + ffx["chr1"][13000:], old["chr1"][:10000] + old["chr1"][13000:])
            self.assertEqual(ffx["chr2"][50000:51000], "N" * 1000)
            chained = U["updates"]["fixitfelix+major-snv"]
            self.assertEqual(chained["after"], "fixitfelix")
            self.assertEqual(chained["old_reference"], U["updates"]["fixitfelix"]["new_reference"])
            fm = read(chained["new_reference"])
            expect = list(ffx["chr1"])
            for pos, r, a in sites:
                if len(r) == len(a) and expect[pos] == r:     # the SNV inside the mask no longer matches its REF
                    expect[pos] = a
            self.assertEqual(fm["chr1"], "".join(expect))
            self.assertEqual(fm["chr1"][12500], "N")
            st = chained["stats"]
            self.assertTrue(st["coordinates_kept"])
            self.assertEqual(st["certificates"], 1)          # only chr1 changes
            self.assertFalse(U["updates"]["major"]["stats"]["coordinates_kept"])
            ra = read(U["updates"]["rearrange"]["new_reference"])
            self.assertEqual(len(ra["chr1"]), 150_000 - 200 + 5000)   # the scaled layout: a 200-base gap, 5 kb inserted
            for name, e in U["updates"].items():
                for cert in e["certificates"]:
                    with open(cert, "rb") as f:
                        pr = BIN.decode(f.read(), max_bytes=10 ** 9)
                    self.assertTrue(verify_certificate(pr, max_symbols=10 ** 9, max_steps=10 ** 8)["valid"], cert)
            # the successive update's certificate takes the masked chr1 as its input
            with open(chained["certificates"][0], "rb") as f:
                pr = BIN.decode(f.read(), max_bytes=10 ** 9)
            res = verify_certificate(pr, max_symbols=10 ** 9, max_steps=10 ** 8)
            ffx_id = U["updates"]["fixitfelix"]["stats"]["chromosomes"]["chr1"]["output"]
            self.assertEqual(res["inputs"][0] if isinstance(res["inputs"][0], str) else res["inputs"][0].get("id"), ffx_id)
            p = subprocess.run(cmd, capture_output=True, text=True)    # a second run keeps what is built
            self.assertEqual(p.returncode, 0, p.stderr[-2000:])
            self.assertEqual(p.stdout.count("have "), 4)
            with gzip.open(os.path.join(work, "panel_af50.tsv.gz"), "rt") as f:   # the panel, read once
                self.assertTrue(f.readline().startswith("#gsq-panel-af50 key="))
                self.assertEqual(sum(1 for _ in f), len(sites))
            p = subprocess.run(cmd + ["--force"], capture_output=True, text=True)  # rebuilt from the cached sites
            self.assertEqual(p.returncode, 0, p.stderr[-2000:])
            with open(os.path.join(work, "updates.json")) as f:
                again = json.load(f)
            for u in ("major", "fixitfelix+major-snv"):
                self.assertEqual(again["updates"][u]["stats"]["bytes"], U["updates"][u]["stats"]["bytes"])
                self.assertEqual(read(again["updates"][u]["new_reference"]), read(U["updates"][u]["new_reference"]))


class _Short(http.server.BaseHTTPRequestHandler):
    def do_GET(self):
        self.send_response(200)
        self.send_header("Content-Length", "1000")
        self.end_headers()
        self.wfile.write(b"x" * 10)

    def log_message(self, *a):
        pass


BODY = bytes(range(256)) * 400                       # 102,400 bytes


class _Breaks(http.server.BaseHTTPRequestHandler):
    """Sends half the file and closes; asked again with a Range, sends the rest."""
    def do_GET(self):
        rng = self.headers.get("Range")
        if rng:
            a = int(rng.split("=")[1].rstrip("-"))
            self.send_response(206)
            self.send_header("Content-Range", "bytes %d-%d/%d" % (a, len(BODY) - 1, len(BODY)))
            self.send_header("Content-Length", str(len(BODY) - a))
            self.end_headers()
            self.wfile.write(BODY[a:])
        else:
            self.send_response(200)
            self.send_header("Content-Length", str(len(BODY)))
            self.end_headers()
            self.wfile.write(BODY[:len(BODY) // 2])
        self.wfile.flush()

    def log_message(self, *a):
        pass


class TestFetch(unittest.TestCase):
    def test_short_transfer_is_removed(self):
        srv = http.server.HTTPServer(("127.0.0.1", 0), _Short)
        t = threading.Thread(target=srv.handle_request, daemon=True)
        t.start()
        with tempfile.TemporaryDirectory() as d:
            dest = os.path.join(d, "x_0")
            with self.assertRaises(Exception):
                FETCH.download("http://127.0.0.1:%d/file.bin" % srv.server_port, dest, timeout=10, resumes=0)
            self.assertFalse(os.path.exists(dest))        # nothing half-written is left for a retry to meet
        t.join(5)
        srv.server_close()

    def test_broken_transfer_resumes(self):
        srv = http.server.HTTPServer(("127.0.0.1", 0), _Breaks)

        def serve():
            for _ in range(2):
                srv.handle_request()
        t = threading.Thread(target=serve, daemon=True)
        t.start()
        saved, FETCH.PAUSE = FETCH.PAUSE, 0
        try:
            with tempfile.TemporaryDirectory() as d:
                path, sha, n = FETCH.download("http://127.0.0.1:%d/f.bin" % srv.server_port, os.path.join(d, "x_0"),
                                              timeout=10, resumes=2)
                with open(path, "rb") as f:
                    self.assertEqual(f.read(), BODY)
                self.assertEqual((sha, n), (hashlib.sha256(BODY).hexdigest(), len(BODY)))
        finally:
            FETCH.PAUSE = saved
            t.join(5)
            srv.server_close()

    def test_ebi_over_https_first(self):
        self.assertEqual(FETCH.candidates("ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR1/S.cram"),
                         ["https://ftp.sra.ebi.ac.uk/vol1/run/ERR1/S.cram", "ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR1/S.cram"])
        self.assertEqual(FETCH.candidates("https://example.org/x"), ["https://example.org/x"])
        # a 1000 Genomes CRAM: its AWS copies first (the main and the related samples' folders), then EBI
        c = FETCH.candidates("ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram")
        self.assertEqual(c[:2], [FETCH.S3 + "1000G_2504_high_coverage/data/ERR3239334/NA12878.final.cram",
                                 FETCH.S3 + "1000G_2504_high_coverage/additional_698_related/data/ERR3239334/NA12878.final.cram"])
        self.assertEqual(c[2], "https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram")
        self.assertEqual(FETCH.candidates("http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/R.fa")[0],
                         FETCH.S3 + "technical/reference/R.fa")

    def test_listing_falls_back(self):
        class Index(http.server.BaseHTTPRequestHandler):
            def do_GET(self):
                body = {"/good.index": b"#ENA_FILE_PATH\tMD5SUM\nftp://x/vol1/run/ERR1/ERR11/S1.final.cram\t"
                                       + b"a" * 32 + b"\tERR11\tS1\n"}.get(self.path)
                self.send_response(200 if body else 404)
                self.send_header("Content-Length", str(len(body or b"")))
                self.end_headers()
                self.wfile.write(body or b"")

            def log_message(self, *a):
                pass
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Index)
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        base = "http://127.0.0.1:%d/" % srv.server_port
        saved = FETCH.candidates
        FETCH.candidates = lambda u: [base + "gone.index", base + "good.index"] if u.endswith("a.index") else [u]
        try:
            with redirect_stdout(io.StringIO()):
                entry = {"listing": [base + "a.index", base + "missing.index"], "page": "p",
                         "pattern": "^(?P<url>\\S+\\.cram)\\t.*\\b{SAMPLE}\\b"}
                # the first listing from its second address; the second listing missing everywhere
                self.assertEqual(FETCH.resolve(entry, "S1"), ["ftp://x/vol1/run/ERR1/ERR11/S1.final.cram"])
                self.assertEqual(FETCH.EXPECTED_MD5["ftp://x/vol1/run/ERR1/ERR11/S1.final.cram"], "a" * 32)
                with self.assertRaises(SystemExit):
                    FETCH.resolve(dict(entry, listing=[base + "missing.index"]), "S1")
        finally:
            FETCH.candidates = saved
            srv.shutdown()
            srv.server_close()

    def test_parallel_download_and_refusals(self):
        class Ranges(http.server.BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def do_GET(self):
                body = {"/big.bin": BODY * 30, "/empty.bin": b""}.get(self.path)
                if body is None:
                    self.send_response(404)
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                rng = self.headers.get("Range")
                a, b = 0, len(body) - 1
                if rng and body:
                    x, y = rng.split("=")[1].split("-")
                    a, b = int(x), (int(y) if y else len(body) - 1)
                    self.send_response(206)
                    self.send_header("Content-Range", "bytes %d-%d/%d" % (a, b, len(body)))
                else:
                    self.send_response(200)
                self.send_header("Content-Length", str(b - a + 1 if body else 0))
                self.send_header("Accept-Ranges", "bytes")
                self.end_headers()
                try:
                    self.wfile.write(body[a:b + 1])
                except (BrokenPipeError, ConnectionResetError):
                    pass                             # the first response of a parallel download is closed unread

            def log_message(self, *a):
                pass
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Ranges)
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        saved = FETCH.PARALLEL_MIN
        FETCH.PARALLEL_MIN = 1 << 20
        base = "http://127.0.0.1:%d/" % srv.server_port
        try:
            with tempfile.TemporaryDirectory() as d, redirect_stdout(io.StringIO()):
                big = BODY * 30
                path, sha, n = FETCH.download(base + "big.bin", os.path.join(d, "a"), timeout=10,
                                              md5=hashlib.md5(big).hexdigest())
                self.assertEqual((sha, n), (hashlib.sha256(big).hexdigest(), len(big)))   # 8 connections
                for name, md5 in (("empty.bin", None), ("gone.bin", None), ("big.bin", "0" * 32)):
                    with self.assertRaises(FETCH.Refused):   # a placeholder, a missing file, another file
                        FETCH.download(base + name, os.path.join(d, name), timeout=10, md5=md5)
                    self.assertFalse(os.path.exists(os.path.join(d, name)))
        finally:
            FETCH.PARALLEL_MIN = saved
            srv.shutdown()
            srv.server_close()

    def test_new_dir_and_pinned_listing(self):
        with tempfile.TemporaryDirectory() as d:
            a = FETCH.new_dir(d, "sample", "S1", 0)
            os.makedirs(a)
            b = FETCH.new_dir(d, "sample", "S1", 0)
            self.assertNotEqual(a, b)
            path = os.path.join(a, "S1.cram")
            open(path, "w").close()
            with open(os.path.join(d, "sources.lock.json"), "w") as f:
                json.dump({"http://x/S1.cram": {"path": path, "sha256": "0", "source": "sample", "sample": "S1"}}, f)
            saved, argv = FETCH.resolve, sys.argv
            FETCH.resolve = lambda *a: self.fail("the listing was read again")
            try:
                sys.argv = ["fetch.py", d, "sample:S1"]
                out = io.StringIO()
                with redirect_stdout(out):
                    FETCH.main()
                self.assertIn("from the lock", out.getvalue())
            finally:
                FETCH.resolve, sys.argv = saved, argv


class TestBioCounts(unittest.TestCase):
    def test_bed_with_spaces_or_tabs(self):
        with tempfile.TemporaryDirectory() as d:
            for name, sep in (("s.bed", " "), ("t.bed", "\t")):
                with open(os.path.join(d, name), "w") as f:
                    f.write("track name=x\n" + sep.join(["chr11", "1944210", "2040431"]) + "\n"
                            + sep.join(["chr11", "2040000", "2050000"]) + "\n")
                self.assertEqual(BIO.read_bed(os.path.join(d, name)), {"chr11": [(1944210, 2050000)]})

    def test_genes_and_counts(self):
        with tempfile.TemporaryDirectory() as d:
            gtf = os.path.join(d, "g.gtf.gz")
            with gzip.open(gtf, "wt") as f:
                f.write('chr1\tX\tgene\t101\t200\t.\t+\t.\tgene_id "G1"; gene_type "protein_coding"; gene_name "AAA";\n'
                        'chr1\tX\texon\t101\t150\t.\t+\t.\tgene_id "G1"; gene_name "AAA";\n'
                        'chr1\tX\tgene\t1001\t1100\t.\t-\t.\tgene_id "G2"; gene_type "lncRNA"; gene_name "BBB";\n')
            genes = BIO.read_genes(gtf)
            self.assertEqual(genes["chr1"][0][:3], (100, 200, "AAA"))
            regs, info = BIO.gene_regions(genes, {"chr1": [(150, 300)]}, None)
            self.assertEqual(list(info.values())[0]["overlap_bases"], 50)
            self.assertEqual(len(regs), 1)                # BBB lies outside the partner regions
            regs_b, _ = BIO.gene_regions(genes, {"chr1": [(150, 300)]}, {"chr1": [(180, 190)]})
            self.assertEqual(list(regs_b.values())[0], {"chr1": [(180, 190)]})
            first = {"chr1": {(160, "A", "C"), (170, "G", "T")}}
            second = {"chr1": {(160, "A", "C"), (175, "C", "A"), (400, "A", "G")}}
            c = BIO.count(second, {"chr1": [(150, 300)]}, first)
            self.assertEqual((c["calls"], c["gained"], c["lost"], c["shared"]), (2, 1, 1, 1))


if __name__ == "__main__":
    unittest.main()
