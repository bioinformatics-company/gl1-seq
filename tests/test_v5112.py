"""5.11.2: every call set normalised before it is scored (evaluate.rtg_input), the scores of an
earlier pass kept beside the new ones, and what the stage after the aligner waited for
(runner.StageWatch). bcftools is stood in for by a small script; no external program is needed."""
import gzip
import json
import os
import stat
import sys
import tempfile
import time
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "bench", "home"))
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import campaign as CA  # noqa: E402
import evaluate as EV  # noqa: E402
import report60 as R60  # noqa: E402
import runner as RU  # noqa: E402
import stagewatch as SW  # noqa: E402

# a stand-in for the three bcftools commands rtg_input runs: norm (alleles trimmed on the right, a
# record whose REF starts with a letter the "reference" does not allow left out, bcftools' own
# summary line on standard error), view -Oz (gzip) and index -t (an empty index file)
FAKE = r'''#!%(py)s
import gzip, sys
a = sys.argv[1:]
def opt(k):
    return a[a.index(k) + 1]
if a[0] == "norm":
    assert "-f" in a and a[a.index("-c") + 1] == "x" and "-m" not in a, a
    bad = open(opt("-f")).read().strip()        # the letter no REF may start with
    total = changed = removed = 0
    with open(a[-1]) as f, open(opt("-o"), "w") as w:
        for line in f:
            if line.startswith("#"):
                w.write(line)
                continue
            t = line.rstrip("\n").split("\t")
            total += 1
            if t[3].startswith(bad):
                removed += 1
                continue
            ref, alts = t[3], t[4].split(",")
            while len(ref) > 1 and all(len(x) > 1 and x[-1] == ref[-1] for x in alts):
                ref, alts = ref[:-1], [x[:-1] for x in alts]
            if ref != t[3]:
                changed += 1
            t[3], t[4] = ref, ",".join(alts)
            w.write("\t".join(t) + "\n")
    if "%(summary)s" == "yes":
        sys.stderr.write("Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:\t%%d/0/0/%%d/%%d/0/0\n" %% (total, changed, removed))
elif a[0] == "view":
    with open(a[-1], "rb") as f, gzip.open(opt("-o"), "wb") as w:
        w.write(f.read())
elif a[0] == "index":
    open(a[-1] + ".tbi", "w").close()
else:
    sys.exit("unexpected: " + " ".join(a))
'''

VCF = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
       "chr1\t10\t.\tA\tG\t50\t.\t.\tGT\t0/1\n"
       "chr1\t20\t.\tCAAAAAAA\tCAAAAAA\t50\t.\t.\tGT\t0/1\n"          # a deletion written with its repeat
       "chr1\t40\t.\tGTT\tGT,GTTT\t50\t.\t.\tGT\t1/2\n"                # two alleles, one record
       "chr1\t60\t.\tTACAC\tTACACAC\t50\t.\t.\tGT\t1/1\n"
       "chr1\t80\t.\tC\tT\t50\t.\t.\tGT\t1/3\n"                        # names an allele it does not have
       "chr1\t90\t.\tNG\tN\t50\t.\t.\tGT\t0/1\n")                      # its REF is not the reference's


class Ctx:
    """A campaign context as rtg_input uses it: a real step runner and the stand-in bcftools."""

    def __init__(self, d, summary=True):
        self.exe = os.path.join(d, "bcftools")
        with open(self.exe, "w") as f:
            f.write(FAKE % {"py": sys.executable, "summary": "yes" if summary else "no"})
        os.chmod(self.exe, os.stat(self.exe).st_mode | stat.S_IXUSR)
        self.R = RU.Runner(os.path.join(d, "state"), os.path.join(d, "logs"))

    def bt(self, *a):
        return [self.exe] + [str(x) for x in a]


def records(gz):
    with gzip.open(gz, "rt") as f:
        return [line.split("\t")[:5] for line in f if not line.startswith("#")]


class Normalised(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name
        self.vcf = os.path.join(self.d, "arm.vcf")
        with open(self.vcf, "w") as f:
            f.write(VCF)
        self.fa = os.path.join(self.d, "ref.fa")
        with open(self.fa, "w") as f:
            f.write("N\n")

    def tearDown(self):
        self.t.cleanup()

    def test_the_summary_line_of_any_version(self):
        s = EV.norm_summary("[W::x] something\nLines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:\t9/0/0/4/1/0/0\n")
        self.assertEqual(s, {"total": 9, "split": 0, "joined": 0, "realigned": 4, "mismatch_removed": 1, "dup_removed": 0, "skipped": 0})
        self.assertEqual(EV.norm_summary("Lines   total/split/realigned/skipped:\t7/0/2/0\n"), {"total": 7, "split": 0, "realigned": 2, "skipped": 0})
        self.assertIsNone(EV.norm_summary("nothing of the kind\n"))
        self.assertIsNone(EV.norm_summary(""))
        self.assertIsNone(EV.norm_summary("Lines   total/split: 1/2/3\n"))       # names and numbers do not pair up

    def test_rewritten_line_against_line(self):
        a, b = os.path.join(self.d, "a.vcf"), os.path.join(self.d, "b.vcf")
        with open(a, "w") as f:
            f.write("##h\nc\t1\t.\tAC\tA\tq\nc\t5\t.\tG\tT\tq\nc\t9\t.\tTAA\tTA\tq\n")
        with open(b, "w") as f:
            f.write("##h\n##another header line\nc\t1\t.\tAC\tA\tq2\nc\t5\t.\tG\tT\tq\nc\t9\t.\tTA\tT\tq\n")
        self.assertEqual(EV._rewritten(a, b), 1)            # a later column is not an allele
        with open(b, "a") as f:
            f.write("c\t11\t.\tG\tC\tq\n")
        self.assertIsNone(EV._rewritten(a, b))              # not the same number of records

    def test_checked_normalised_compressed_indexed(self):
        X = Ctx(self.d)
        gz, r = EV.rtg_input(X, "S u arm", self.vcf, self.fa)
        self.assertEqual(gz, self.vcf + ".rtg.vcf.gz")
        self.assertTrue(os.path.exists(gz + ".tbi"))
        # the record that names a missing allele went first (the check), the one whose REF is not
        # the reference's in the normalisation; the repeats are trimmed, the two-allele record stays one
        self.assertEqual(records(gz), [["chr1", "10", ".", "A", "G"], ["chr1", "20", ".", "CA", "C"],
                                       ["chr1", "40", ".", "GT", "G,GTT"], ["chr1", "60", ".", "T", "TAC"]])
        self.assertEqual((r["records_kept"], r["records_left_out"]), (5, 1))
        self.assertTrue(r["normalised"])
        n = r["norm"]
        self.assertEqual((n["records_in"], n["records_out"], n["left_out"], n["rewritten"]), (5, 4, 1, 3))
        self.assertEqual(n["lines"]["realigned"], 3)
        self.assertEqual(n["reference"], EV._sig(self.fa))
        # nothing is left behind, and the report on disk is the one returned
        left = sorted(os.listdir(self.d))
        self.assertNotIn("arm.vcf.rtg.vcf", left)
        self.assertNotIn("arm.vcf.rtg.norm.vcf", left)
        with open(gz + ".check.json") as f:
            self.assertEqual(json.load(f), json.loads(json.dumps(r)))
        # a second call finds it done: the same file, untouched
        m = os.stat(gz).st_mtime_ns
        gz2, r2 = EV.rtg_input(X, "S u arm", self.vcf, self.fa)
        self.assertEqual((gz2, os.stat(gz).st_mtime_ns), (gz, m))
        self.assertEqual(r2["norm"]["rewritten"], 3)

    def test_a_copy_made_as_written_is_made_again_and_so_is_one_of_another_reference(self):
        X = Ctx(self.d)
        gz, r = EV.rtg_input(X, "S u arm", self.vcf)                    # as 5.11.1 made it
        self.assertFalse(r["normalised"])
        self.assertNotIn("norm", r)
        self.assertEqual(records(gz)[1], ["chr1", "20", ".", "CAAAAAAA", "CAAAAAA"])
        self.assertEqual(len(records(gz)), 5)
        # a report of 5.11.1 has no such field at all
        with open(gz + ".check.json") as f:
            old = json.load(f)
        del old["normalised"]
        with open(gz + ".check.json", "w") as f:
            json.dump(old, f)
        gz, r = EV.rtg_input(X, "S u arm", self.vcf, self.fa)
        self.assertTrue(r["normalised"])
        self.assertEqual(records(gz)[1], ["chr1", "20", ".", "CA", "C"])
        # the reference changed (here: which REF it refuses): normalised again
        m = os.stat(gz).st_mtime_ns
        time.sleep(0.01)
        with open(self.fa, "w") as f:
            f.write("G\n")
        os.utime(self.fa, ns=(os.stat(self.fa).st_atime_ns, os.stat(self.fa).st_mtime_ns + 1_000_000))
        gz, r = EV.rtg_input(X, "S u arm", self.vcf, self.fa)
        self.assertNotEqual(os.stat(gz).st_mtime_ns, m)
        self.assertEqual([x[1] for x in records(gz)], ["10", "20", "60", "90"])
        # and back to as written when asked (score_as_written)
        gz, r = EV.rtg_input(X, "S u arm", self.vcf)
        self.assertFalse(r["normalised"])
        self.assertEqual(len(records(gz)), 5)

    def test_without_bcftools_own_count_the_records_are_counted_here(self):
        X = Ctx(self.d, summary=False)
        gz, r = EV.rtg_input(X, "S u arm", self.vcf, self.fa)
        self.assertIsNone(r["norm"]["lines"])
        self.assertIsNone(r["norm"]["rewritten"])           # a record was left out: the lines do not pair
        with open(self.fa, "w") as f:
            f.write("X\n")                                  # no REF refused
        gz, r = EV.rtg_input(X, "S u arm", self.vcf, self.fa)
        self.assertEqual((r["norm"]["left_out"], r["norm"]["rewritten"]), (0, 3))

    def test_which_records_were_scored_as_written(self):
        new = {"full": {"rtg_input": {"records_kept": 9, "normalised": True, "norm": {}}, "vs_full": {"f1": 1.0}},
               "gl1seq": {"rtg_input": {"records_kept": 9, "normalised": True}, "identical_to_full": True}}
        old = {"full": {"rtg_input": {"records_kept": 9, "records_left_out": 0}, "vs_full": {"f1": 0.98}},
               "crossmap_vcf": {"error": "x"}}
        self.assertFalse(CA.scored_as_written(new))
        self.assertTrue(CA.scored_as_written(old))
        self.assertTrue(CA.scored_as_written({"full": {"rtg_input": {"normalised": False}}}))
        for nothing in (None, {}, {"error": "rtg failed"}, {"full": {"error": "x"}}):
            self.assertFalse(CA.scored_as_written(nothing))
        self.assertIn("normalised", CA.RTG_INPUT_KEYS)


class Stage(unittest.TestCase):
    def test_rates_between_two_readings(self):
        a = {"t": 100.0, "dev": {"nvme0n1": [10, 0, 1000, 50, 20, 0, 4000, 400, 0, 300, 450, 0, 0, 0, 0, 0, 0],
                                 "sda": [5, 0, 10, 1, 0, 0, 0, 0, 0, 1, 1]},
             "cpu": [1000, 0, 100, 5000, 50, 0, 0, 0], "psi": {"io": {"some": 1_000_000, "full": 500_000}}}
        b = {"t": 110.0, "dev": {"nvme0n1": [110, 0, 201000, 100, 1020, 0, 2004000, 2400, 3, 5300, 20450, 0, 0, 0, 0, 0, 0],
                                 "sda": [5, 0, 10, 1, 0, 0, 0, 0, 0, 1, 1], "sdb": [1, 0, 8, 1, 0, 0, 0, 0, 0, 1, 1]},
             "cpu": [1000 + 2 * SW.CLK * 10, 0, 100 + SW.CLK * 10, 5000 + 28 * SW.CLK * 10, 50 + SW.CLK * 5, 0, 0, 0],
             "psi": {"io": {"some": 4_000_000, "full": 1_500_000}, "memory": {"some": 7, "full": 7}}}
        r = SW.stage_rates(a, b)
        self.assertEqual(list(r["devices"]), ["nvme0n1"])           # no request on sda; sdb was not there before
        d = r["devices"]["nvme0n1"]
        self.assertAlmostEqual(d["read_mb_s"], 200000 * 512 / 1e6 / 10)
        self.assertAlmostEqual(d["write_mb_s"], 2000000 * 512 / 1e6 / 10)
        self.assertAlmostEqual(d["read_ms"], 0.5)
        self.assertAlmostEqual(d["write_ms"], 2.0)
        self.assertAlmostEqual(d["in_flight"], 2.0)
        self.assertAlmostEqual(d["read_kb"], 200000 * 512 / 1024 / 100)
        self.assertAlmostEqual(d["write_kb"], 2000000 * 512 / 1024 / 1000)
        self.assertAlmostEqual(d["busy"], 0.5)
        self.assertAlmostEqual(r["threads_busy"], 3.0)
        self.assertAlmostEqual(r["threads_waiting_for_disk"], 0.5)
        self.assertEqual(r["io_stalled"], {"some": 0.3, "full": 0.1})
        self.assertNotIn("memory_stalled", r)                       # one reading had none
        self.assertAlmostEqual(r["seconds"], 10.0)

    def test_the_busiest_threads(self):
        a = {1: ("sort", 100, True), 2: ("sort", 100, False)}
        b = {1: ("sort", 100 + 9 * SW.CLK, True), 2: ("sort", 100 + 2 * SW.CLK, False), 3: ("bcftools", 5 * SW.CLK, True), 4: ("idle", 0, True)}
        top = SW._busiest(a, b, 10.0)
        self.assertEqual([(r["name"], r["first_thread"], round(r["share"], 2)) for r in top],
                         [("sort", True, 0.9), ("bcftools", True, 0.5), ("sort", False, 0.2)])

    def test_the_counters_of_this_machine_read_without_error(self):
        c = SW.sys_counters()
        self.assertIn("t", c)
        self.assertIsInstance(c["dev"], dict)
        me = SW._thread_ticks(os.getpid())
        if os.path.isdir("/proc/%d/task" % os.getpid()):
            self.assertIn(os.getpid(), me)
            self.assertTrue(me[os.getpid()][2])
        self.assertEqual(SW._thread_ticks(2 ** 22 + 12345), {})       # no such process: nothing, no error
        self.assertIsInstance(SW.kernel_threads(), dict)

    def test_a_pipeline_records_the_stage_after_its_aligner(self):
        with tempfile.TemporaryDirectory() as d:
            R = RU.Runner(os.path.join(d, "state"), os.path.join(d, "logs"))
            busy = "import sys,time\nsys.stdin.read()\nt=time.time()\nwhile time.time()-t<3.2: pass\n"
            rec = R.pipeline("S u full map+sort", [RU.Proc("minimap2", ["sh", "-c", "sleep 0.3; echo x"], stdout="next"),
                                                   RU.Proc("sort", [sys.executable, "-c", busy], stdin="prev")], [])
            st = rec.get("after_aligner")
            self.assertIsInstance(st, dict)
            self.assertTrue(2.5 < st["seconds"] < 8.0, st["seconds"])
            self.assertAlmostEqual(st["seconds"], CA.after_aligner(rec), delta=0.5)
            if st.get("busiest"):                                    # /proc is there
                self.assertEqual(st["busiest"][0]["name"][:6], os.path.basename(sys.executable)[:6])
                self.assertGreater(st["busiest"][0]["share"], 0.5)
                self.assertGreater(st["threads_busy"], 0.5)
            # the arm's record carries it
            t = CA.arm_time({"map": rec})
            self.assertEqual(t["steps"]["map"]["after_aligner"], st)
            self.assertAlmostEqual(t["steps"]["map"]["after_aligner_s"], st["seconds"], delta=0.5)
            # the marker holds it, and a step with no aligner, or with nothing after it, has none
            with open(R.marker_path("S u full map+sort")) as f:
                self.assertIn("after_aligner", json.load(f))
            r2 = R.pipeline("only", [RU.Proc("minimap2", ["sh", "-c", "true"])], [])
            r3 = R.pipeline("none", [RU.Proc("a", ["sh", "-c", "echo x"], stdout="next"), RU.Proc("b", ["cat"], stdin="prev")], [])
            r4 = R.pipeline("last", [RU.Proc("a", ["sh", "-c", "echo x"], stdout="next"), RU.Proc("minimap2", ["cat"], stdin="prev")], [])
            for r in (r2, r3, r4):
                self.assertNotIn("after_aligner", r)
            self.assertNotIn("after_aligner", CA.arm_time({"x": r3})["steps"]["x"])

    def test_a_watch_that_cannot_read_never_fails_a_step(self):
        w = SW.StageWatch()
        self.assertIsNone(w.result())                 # never marked
        w.tick()                                      # nothing to do, no error
        orig = SW.sys_counters
        SW.sys_counters = lambda: (_ for _ in ()).throw(OSError("no /proc"))
        try:
            w.mark()
            self.assertIsNone(w.a)
            self.assertIsNone(w.result())
        finally:
            SW.sys_counters = orig
        w.mark()
        SW.sys_counters = lambda: {"t": "not a number"}
        try:
            self.assertIsNone(w.result())
        finally:
            SW.sys_counters = orig

    def test_the_runner_uses_the_same_watch(self):
        self.assertIs(RU.StageWatch, SW.StageWatch)
        self.assertEqual(SW.CLK, RU.CLK)

    def test_what_a_step_wrote_to_standard_error(self):
        with tempfile.TemporaryDirectory() as d:
            R = RU.Runner(os.path.join(d, "state"), os.path.join(d, "logs"))
            R.pipeline("a [odd] step?", [RU.Proc("sh", ["sh", "-c", "echo first >&2; echo x"], stdout="next"),
                                         RU.Proc("cat", ["sh", "-c", "cat >/dev/null; echo second >&2"], stdin="prev")], [])
            self.assertEqual(R.err_text("a [odd] step?"), "first\n")
            self.assertEqual(R.err_text("a [odd] step?", 1), "second\n")
            self.assertEqual(R.err_text("a [odd] step?", 2), "")
            self.assertEqual(R.err_text("never ran"), "")


FAKE_CAMPAIGN = r"""
import os, subprocess, sys, time
work, aligner = sys.argv[1], sys.argv[2]
with open(os.path.join(work, "campaign.lock"), "w") as f:
    f.write("%d %s\n" % (os.getpid(), time.strftime("%Y-%m-%d %H:%M:%S")))
log = open(os.path.join(work, "campaign.log"), "a")
log.write("=== stage e1 (now)\n[01:02:03] S u gl1seq digest bam                 1.0 s  cpu       1.0 s  tree       1 MB\n")
log.write("[01:02:04] S u full map+sort\nnote: something said while the step runs\n")
log.flush()
busy = "import time\nt=time.time()\nwhile time.time()-t<3.0: pass\n"
a = subprocess.Popen([aligner, "1.2"])
b = subprocess.Popen([sys.executable, "-c", busy])
a.wait(); b.wait()
log.write("[01:02:09] S u full map+sort                  4.0 s  cpu       3.0 s  tree       9 MB\n")
log.flush()
time.sleep(0.8)
"""


class Outside(unittest.TestCase):
    def test_the_step_the_log_says_is_running(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertIsNone(SW.running_step(d))
            p = os.path.join(d, "campaign.log")
            with open(p, "w") as f:
                f.write("=== stage e1 (2026-11-11 11:02:34)\n[01:05:57] NA12878 rearrange gl1seq.stationary reach              153.2 s  cpu     140.2 s  tree     339 MB\n")
            self.assertIsNone(SW.running_step(d))                 # the last step line is a finished one
            with open(p, "a") as f:
                f.write("[01:12:13] NA12878 rearrange gl1seq.tie-free classify+map+merge+calls\n")
            self.assertEqual(SW.running_step(d), "NA12878 rearrange gl1seq.tie-free classify+map+merge+calls")
            with open(p, "a") as f:
                f.write("note: a line that is not a step\n\n")
            self.assertEqual(SW.running_step(d), "NA12878 rearrange gl1seq.tie-free classify+map+merge+calls")

    def test_run_and_arm_of_a_step(self):
        self.assertEqual(SW.run_and_arm("NA12878 rearrange gl1seq.tie-free classify+map+merge+calls"), ("NA12878 rearrange", "gl1seq.tie-free"))
        self.assertEqual(SW.run_and_arm("NA12878 grc-v2.rep2 full map+sort"), ("NA12878 grc-v2.rep2", "full"))
        self.assertEqual(SW.run_and_arm("NA12878 original map+sort"), ("NA12878", "original"))
        self.assertEqual(SW.run_and_arm("NA12878.f0.17 original control map+sort"), ("NA12878.f0.17", "original control"))
        self.assertEqual(SW.run_and_arm(None), ("?", "?"))

    def test_only_a_live_campaign_s_lock_counts(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertIsNone(SW.lock_pid(d))
            with open(os.path.join(d, "campaign.lock"), "w") as f:
                f.write("%d 2026-11-11 03:09:16\n" % os.getpid())      # alive, but not a campaign
            self.assertIsNone(SW.lock_pid(d))
            with open(os.path.join(d, "campaign.lock"), "w") as f:
                f.write("not a number\n")
            self.assertIsNone(SW.lock_pid(d))

    def test_a_campaign_watched_from_outside(self):
        import shutil
        import subprocess
        sleep = shutil.which("sleep")
        if not sleep or not os.path.isdir("/proc/%d/task" % os.getpid()):
            self.skipTest("needs /proc and a sleep program")
        with tempfile.TemporaryDirectory() as d:
            aligner = os.path.join(d, "minimap2-ht5")           # the reporting build's name: it counts as the aligner
            shutil.copy(sleep, aligner)
            script = os.path.join(d, "campaign.py")
            with open(script, "w") as f:
                f.write(FAKE_CAMPAIGN)
            said = []
            out = os.path.join(d, "results", "stage_watch.jsonl")
            O = SW.Outside(d, out, every=0.1, idle=0.1, log=said.append)
            self.assertEqual(O.poll(), 0.1)                     # no campaign yet: nothing, no error
            try:
                p = subprocess.Popen([sys.executable, script, d, aligner])
            except OSError:
                self.skipTest("cannot run a program from the temporary folder")
            t0 = time.time()
            while p.poll() is None and time.time() - t0 < 30:
                time.sleep(O.poll())
            p.wait()
            O.poll()
            rows = SW.read_stages(out)
            self.assertEqual(len(rows), 1, said)
            r = rows[0]
            self.assertEqual((r["format"], r["step"], r["watched_from_outside"]), (SW.FORMAT, "S u full map+sort", True))
            self.assertTrue(1.2 < r["seconds"] < 3.2, r["seconds"])       # the busy process went on about 1.8 s after the aligner
            self.assertGreater(r["busiest"][0]["share"], 0.5)
            self.assertTrue(any("has ended" in x for x in said))
            # the report reads it, for a step that did not record its own stage
            o = {"config": {}, "updates": []}
            R60.collect({"work": d}, o)
            self.assertEqual([(x["run"], x["arm"], x["watched_from_outside"]) for x in o["stage_rows"]], [("S u", "full", True)])
            md = "\n".join(R60.stage_lines(o["stage_rows"]))
            self.assertIn("| S u | full * |", md)
            self.assertIn("read by a watch that ran beside the campaign", md)
            # a half-written last line is left out
            with open(out, "a") as f:
                f.write('{"format": "gl1seq-stage-watch/1", "seconds": 3')
            self.assertEqual(len(SW.read_stages(out)), 1)
            self.assertEqual(SW.main(["--show", d]), 0)


class Report(unittest.TestCase):
    def acc(self, arm, f1, tp, normalised, **k):
        return dict({"sample": "S", "update": "u", "arm": arm, "truth": "truth", "stratum": "all", "bases": 1000,
                     "identical_to_full": False, "reference": "new", "normalised": normalised,
                     "tp_baseline": tp, "tp_call": tp, "fp": 5, "fn": 100 - tp, "precision": 0.9, "recall": 0.9, "f1": f1}, **k)

    def test_the_note_says_how_the_call_sets_were_scored(self):
        n = " ".join(R60.scoring_note([self.acc("full", 0.9, 90, True), self.acc("bcftools_liftover", 0.9, 90, True)]))
        self.assertIn("Every call set was normalised", n)
        n = " ".join(R60.scoring_note([self.acc("full", 0.9, 90, False), self.acc("bcftools_liftover", 0.95, 95, False)]))
        self.assertIn("These call sets were scored as the tools wrote them", n)
        self.assertIn('--stages "e1 e3 report"', n)
        n = " ".join(R60.scoring_note([self.acc("full", 0.9, 90, True), self.acc("full", 0.9, 90, False, sample="T")]))
        self.assertIn("The call sets of T u were scored as the tools wrote them", n)

    def test_as_written_beside_normalised(self):
        now = [self.acc("full", 0.9902, 95, True), self.acc("bcftools_liftover", 0.9902, 95, True),
               self.acc("original", 0.9901, 94, True, reference="old"),
               self.acc("gl1seq", 0.9902, 95, True, identical_to_full=True),
               self.acc("full", 0.97, 9, True, stratum="partner_loci")]
        was = [self.acc("full", 0.9886, 90, False), self.acc("bcftools_liftover", 0.9902, 95, False),
               self.acc("original", 0.9885, 89, False, reference="old"),
               self.acc("gl1seq", 0.9886, 90, False, identical_to_full=True),
               self.acc("full", 0.96, 8, False, stratum="partner_loci"),
               self.acc("crossmap_vcf", 0.88, 80, False)]              # not scored again: no row
        norms = [{"sample": "S", "update": "u", "arm": "full", "rewritten": 777, "left_out": 3},
                 {"sample": "S", "update": "u", "arm": "bcftools_liftover", "rewritten": 0, "left_out": 0}]
        L = R60.written_lines(now, was, norms)
        md = "\n".join(L)
        self.assertIn("### The same call sets, scored as written and after normalisation", md)
        rows = [x for x in L if x.startswith("| S |")]
        self.assertEqual(len(rows), 3)                                 # original, full, the lifted calls; all strata but `all` left out
        self.assertIn("| S | u | original (old reference) | truth | 89 | 5 | 11 | 0.9885 | 94 | 5 | 6 | 0.9901 | – | – |", rows[0])
        self.assertIn("| S | u | full | truth | 90 | 5 | 10 | 0.9886 | 95 | 5 | 5 | 0.9902 | 777 | 3 |", rows[1])
        self.assertIn("| S | u | bcftools_liftover | truth | 95 | 5 | 5 | 0.9902 | 95 | 5 | 5 | 0.9902 | 0 | 0 |", rows[2])
        self.assertEqual(R60.written_lines(now, [], norms), [])
        self.assertEqual(R60.written_lines([], was, norms), [])        # nothing scored again yet

    def test_collect_reads_both_scorings_from_a_record(self):
        m = {"tp_baseline": 90, "tp_call": 90, "fp": 5, "fn": 10, "precision": 0.95, "recall": 0.9, "f1": 0.92}
        m2 = dict(m, tp_baseline=95, fn=5, f1=0.95)
        upd = {"sample": "S", "update": "u", "label": "", "arms": {}, "strata": {"truth": {"all": 1000}},
               "calls_accuracy": {"full": {"rtg_input": {"normalised": True, "norm": {"rewritten": 12, "left_out": 0, "records_in": 100, "records_out": 100}},
                                           "truth": {"truth": {"all": m2}}},
                                  "gl1seq": {"rtg_input": {"normalised": True, "norm": {"rewritten": 12}}, "identical_to_full": True,
                                             "truth": {"truth": {"all": m2}}}},
               "calls_accuracy_as_written": {"full": {"rtg_input": {"records_kept": 100}, "truth": {"truth": {"all": m}}}}}
        o = {"config": {}, "updates": [upd, dict(upd, label=".rep2")]}
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "results"))
            R60.collect({"work": d, "main_sample": "S", "headline_update": "u"}, o)
        self.assertEqual([(r["arm"], r["normalised"], r["f1"]) for r in o["accuracy_rows"]], [("full", True, 0.95), ("gl1seq", True, 0.95)])
        self.assertEqual([(r["arm"], r["normalised"], r["f1"]) for r in o["accuracy_rows_as_written"]], [("full", False, 0.92)])
        self.assertEqual([(n["arm"], n["rewritten"]) for n in o["norm_rows"]], [("full", 12)])     # not the arm that is full's copy
        md = "\n".join(R60.sections(o))
        self.assertIn("Every call set was normalised", md)
        self.assertIn("| S | u | full | truth | 90 | 5 | 10 | 0.9200 | 95 | 5 | 5 | 0.9500 | 12 | 0 |", md)

    def test_the_stage_table(self):
        row = {"run": "S u", "arm": "full", "seconds": 282.0, "threads_busy": 7.4, "threads_waiting_for_disk": 0.3,
               "devices": {"nvme0n1": {"read_mb_s": 320.0, "write_mb_s": 125.0, "read_ms": 0.21, "write_ms": 0.9, "read_kb": 128.0,
                                       "write_kb": 1021.6, "in_flight": 0.6, "busy": 0.4},
                           "sda": {"read_mb_s": 0.1, "write_mb_s": 0.0, "read_ms": 9.0, "write_ms": None, "in_flight": 0.0, "busy": 0.0}},
               "io_stalled": {"some": 0.12, "full": 0.02},
               "busiest": [{"name": "samtools", "first_thread": True, "share": 0.98}, {"name": "samtools", "first_thread": False, "share": 0.5}],
               "kernel_threads": [{"name": "kworker/u64:3+flush-259:0", "first_thread": False, "share": 0.61}]}
        short = dict(row, arm="gl1seq", seconds=12.0, busiest=None, kernel_threads=None, io_stalled=None, devices={})
        L = R60.stage_lines([short, row])
        md = "\n".join(L)
        self.assertIn("### What the stage after the aligner waited for (5.11.2)", md)
        self.assertIn("| S u | full | 4.7 min | 125 MB/s | 0.90 ms (1022 KB) | 320 MB/s | 0.21 ms (128 KB) | 0.6 | 7.4 | 12% | 2% | samtools (first thread) 98% | kworker/u64:3+flush-259:0 61% |", md)
        self.assertIn("| S u | gl1seq | 12.0 s | – | – | – | – | – | 7.4 | – | – | – | – |", md)
        self.assertLess(md.index("| S u | full |"), md.index("| S u | gl1seq |"))          # the longest first
        self.assertIn("Over the 1 stages of 30 s or more: a write request took 0.90 ms (median over the stages); every task with "
                      "work to do was stalled on I/O 2% of the stage (median; 2% at most); the busiest thread used 98% of a core (median).", md)
        self.assertEqual(R60.stage_lines([]), [])
        many = R60.stage_lines([dict(row, arm="a%d" % i, seconds=100.0 + i) for i in range(45)])
        self.assertIn("(The 40 longest of 45 stages", "\n".join(many))

    def test_collect_finds_the_stage_in_the_arms_steps(self):
        st = {"seconds": 40.0, "devices": {}, "threads_busy": 2.0}
        o = {"config": {}, "updates": [{"sample": "S", "update": "u", "label": ".rep2",
                                        "arms": {"full": {"wall_s": 9.0, "steps": {"map": {"wall_s": 8.0, "after_aligner_s": 40.0, "after_aligner": st},
                                                                                     "calls": {"wall_s": 1.0}}},
                                                 "gl1seq": {"error": "x"}, "note": "not an arm",
                                                 "crossmap_bam": {"wall_s": 3.0, "steps": {"lift": {"wall_s": 3.0, "after_aligner": {"seconds": 0.2}}}}}}]}
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "results"))
            R60.collect({"work": d}, o)
        self.assertEqual(o["stage_rows"], [dict({"run": "S u.rep2", "arm": "full"}, **st)])
        # the original analysis' own step and its control's
        o = {"config": {}, "updates": [], "original": {"S": {"map": {"wall_s": 9.0, "after_aligner": st}, "calls": {"wall_s": 1.0},
                                                             "control": {"map": {"wall_s": 8.0, "after_aligner": dict(st, seconds=41.0)}}},
                                                       "T": {"map": {"wall_s": 9.0}}}}
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "results"))
            R60.collect({"work": d}, o)
        self.assertEqual([(r["run"], r["arm"], r["seconds"]) for r in o["stage_rows"]], [("S", "original", 40.0), ("S", "original control", 41.0)])


if __name__ == "__main__":
    unittest.main()


class NoVariantGenotype(unittest.TestCase):
    """5.11.3: a lifted record whose genotype states no variant (REF and ALT swapped, GT 0/0) is not
    a call; it is counted on its own."""

    def test_records_that_state_no_variant_are_left_out_and_counted(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.vcf")
            with open(p, "w") as f:
                f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                        "c\t1\t.\tA\tG\t.\t.\t.\tGT\t0/1\n"
                        "c\t2\t.\tG\tA\t.\t.\t.\tGT\t0/0\n"
                        "c\t3\t.\tC\tT\t.\t.\t.\tGT\t0|0\n"
                        "c\t4\t.\tT\tC\t.\t.\t.\tGT:DP\t./.:3\n"
                        "c\t5\t.\tT\tC\t.\t.\t.\tGT\t1|1\n"
                        "c\t6\t.\tA\t.\t.\t.\t.\tGT\t0/0\n")
            counts = {}
            r = EV._norm_records(p, counts)
            self.assertEqual(r, {("c", "1", "A", "G"): "0/1", ("c", "5", "T", "C"): "1/1"})
            self.assertEqual(counts, {"no_variant_genotype": 3})
            self.assertEqual(len(EV._norm_records(p)), 2)
            self.assertTrue(EV._carries_variant("0/2"))
            self.assertFalse(EV._carries_variant("."))
