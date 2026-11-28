"""5.11.12: campaign v61, run once from the start, and what v60's records showed.

* The lift-over arms on normalised calls sort after their last normalisation (v60: one lifted record
  moved 61.7 kb back left the arm's file out of order; compare-vcf and the index refused it, and the
  arm was never scored on grc-v2), and every call set is sorted for its index when it needs it.
* rtg vcfeval's folder, shared by a replicate run with its full arm, is read as it is (v60: rtg ran
  again into it, which rtg refuses, and E2's evaluations of the rearrangement's replicates failed).
* The verdict over every record (final_report.verdict): on v60's records it names the twelve problems
  its final report did not; in FINAL_REPORT.md, at the end of every run and in the status.
* go.sh: v61 by default; --check-e12, E12 alone on the real data in a campaign of its own (its plans
  made by the stage); --rerun-e12 for v60 only. run.sh: the whole campaign ends with the final report
  and ~/Downloads.
* v60's E12 run again (campaign.py request-rerun e12, go.sh --rerun-e12): the request, the run again
  of a listed inexact arm, its earlier result and logs kept aside, the report's line.
No external program is needed: bcftools and rtg are stand-ins written here."""
import contextlib
import io
import json
import os
import shutil
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import runner  # noqa: E402

WHY = "lost alignment records in a sort that met an earlier attempt's temporary files (the pipeline fault fixed in gl1-seq 5.11.11)"


def v4_campaign():
    import importlib.util
    if "gsq_v4_campaign" not in sys.modules:
        spec = importlib.util.spec_from_file_location("gsq_v4_campaign", os.path.join(ROOT, "bench", "v4", "campaign.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["gsq_v4_campaign"] = m
        spec.loader.exec_module(m)
    return sys.modules["gsq_v4_campaign"]


# a bcftools for the tests: sort, norm (a record whose ID is MOVEBACK is moved 61,733 bases back and
# left where it was in the file, as bcftools norm left v60's lifted record), view -Oz, and index -t,
# which refuses a file out of order with htslib's message and exit status
BCFTOOLS = r'''
import gzip, sys
a = sys.argv[1:]
def opt(k):
    return a[a.index(k) + 1] if k in a else None
def read(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        lines = f.readlines()
    return [l for l in lines if l.startswith("#")], [l for l in lines if not l.startswith("#") and l.strip()]
cmd = a[0]
if cmd == "sort":
    head, body = read(a[-1])
    order = [l.split("ID=", 1)[1].split(",")[0].rstrip(">\n") for l in head if l.startswith("##contig=<ID=")]
    body.sort(key=lambda l: (order.index(l.split("\t")[0]) if l.split("\t")[0] in order else 1 << 30, int(l.split("\t")[1])))
    open(opt("-o"), "w").write("".join(head + body))
elif cmd == "norm":
    head, body = read(a[-1])
    out, moved = [], 0
    for l in body:
        t = l.split("\t")
        if t[2] == "MOVEBACK":
            t[1], t[2] = str(int(t[1]) - 61733), "."
            moved += 1
        out.append("\t".join(t))
    open(opt("-o"), "w").write("".join(head + out))
    sys.stderr.write("Lines   total/split/joined/realigned/removed/skipped:\t%d/0/0/%d/0/0\n" % (len(body), moved))
elif cmd == "view":
    head, body = read(a[-1])
    with gzip.open(opt("-o"), "wt") as g:
        g.write("".join(head + body))
elif cmd == "index":
    head, body = read(a[-1])
    prev = None
    for l in body:
        c, p = l.split("\t")[0], int(l.split("\t")[1])
        if prev and prev[0] == c and p < prev[1]:
            sys.stderr.write("[E::hts_idx_push] Unsorted positions on sequence #1: %d followed by %d\n" % (prev[1], p))
            sys.stderr.write('index: failed to create index for "%s"\n' % a[-1])
            sys.exit(255)
        prev = (c, p)
    open(a[-1] + ".tbi", "w").write("index")
else:
    sys.exit("stand-in bcftools: no %s" % cmd)
'''

# rtg for the tests: vcfeval refuses an output folder that exists (rtg's message) and counts its runs
RTG = r'''
import os, sys
a = sys.argv[1:]
out = a[a.index("-o") + 1]
with open(os.path.join(os.path.dirname(out), "rtg.runs"), "a") as f:
    f.write(out + "\n")
if os.path.exists(out):
    sys.stderr.write('Error: The directory "%s" already exists. Please remove it first or choose a different directory.\n' % out)
    sys.exit(1)
os.makedirs(out)
with open(os.path.join(out, "summary.txt"), "w") as f:
    f.write("Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n")
    f.write("----------------------------------------------------------------------------------------------------\n")
    f.write("     None                100            100          0          0     1.0000       1.0000     1.0000\n")
'''

HEADER = "##fileformat=VCFv4.2\n##contig=<ID=chr21,length=46709983>\n##contig=<ID=chr22,length=50818468>\n" \
         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def vcf(path, rows):
    with open(path, "w") as f:
        f.write(HEADER)
        for c, p, i in rows:
            f.write("%s\t%d\t%s\tA\tC\t50\tPASS\t.\tGT\t0/1\n" % (c, p, i))
    return path


def positions(path):
    with open(path) as f:
        return [(l.split("\t")[0], int(l.split("\t")[1])) for l in f if not l.startswith("#")]


class Stand:
    """A configuration, a runner and a Ctx whose bcftools and rtg are the stand-ins above."""

    def __init__(self, d):
        import arms as A
        self.d = d
        for name, text in (("bcftools", BCFTOOLS), ("rtg", RTG)):
            with open(os.path.join(d, name), "w") as f:
                f.write("#!%s\n%s" % (sys.executable, text))
            os.chmod(os.path.join(d, name), 0o755)
        self.C = {"tools": {"samtools": "samtools", "bcftools": os.path.join(d, "bcftools"),
                            "minimap2": "minimap2", "gl1seq": "gl1seq", "python": sys.executable},
                  "competitors": {"rtg": os.path.join(d, "rtg")},
                  "root": ROOT, "threads": 2, "work": d, "sort_tmp": os.path.join(d, "sorttmp")}
        self.R = runner.Runner(os.path.join(d, "state"), os.path.join(d, "logs"))
        self.X = A.Ctx(self.C, self.R)


class OrderBreaks(unittest.TestCase):
    def test_counts_what_an_index_refuses(self):
        import evaluate as EV
        with tempfile.TemporaryDirectory() as d:
            ok = vcf(os.path.join(d, "ok.vcf"), [("chr21", 5, "."), ("chr21", 5, "."), ("chr21", 9, "."), ("chr22", 1, ".")])
            self.assertEqual(EV.vcf_order_breaks(ok), (0, []))
            # v60's case: one record moved 61,733 bases back, left where it was
            bad = vcf(os.path.join(d, "bad.vcf"), [("chr22", 6377000, "."), ("chr22", 6438991, "."), ("chr22", 6377258, "."),
                                                   ("chr22", 6500000, ".")])
            self.assertEqual(EV.vcf_order_breaks(bad), (1, ["chr22:6377258 after chr22:6438991"]))
            back = vcf(os.path.join(d, "back.vcf"), [("chr21", 5, "."), ("chr22", 1, "."), ("chr21", 9, ".")])
            self.assertEqual(EV.vcf_order_breaks(back)[0], 1, "a sequence whose records come back")


class LiftNormSort(unittest.TestCase):
    def test_the_normalised_lifted_calls_are_sorted_and_counted(self):
        import arms as A
        with tempfile.TemporaryDirectory() as d:
            S = Stand(d)
            normed = vcf(os.path.join(d, "x_norm.normed.vcf"), [("chr22", 1000, "."), ("chr22", 65000, "."), ("chr22", 8267, "."),
                                                                ("chr22", 80000, ".")])
            out = os.path.join(d, "x_norm.vcf")
            rec = A._sort_normalised(S.X, "S grc-v2 x_norm sort normalised", normed, out)
            self.assertEqual([p for _, p in positions(out)], [1000, 8267, 65000, 80000])
            self.assertEqual(rec["out_of_order"], {"records": 1, "examples": ["chr22:8267 after chr22:65000"]})
            # resumed: the marker keeps the count after the normalised file is gone
            os.remove(normed)
            self.assertEqual(A._sort_normalised(S.X, "S grc-v2 x_norm sort normalised", normed, out)["out_of_order"]["records"], 1)

    def test_both_arms_sort_after_their_last_normalisation(self):
        import inspect
        import arms as A
        self.assertTrue(A.LIFT_NORM_RULE.endswith("on the lifted calls; bcftools sort"))
        for fn in (A.arm_crossmap_vcf_norm, A.arm_bcftools_liftover_norm):
            src = inspect.getsource(fn)
            i, j = src.index('"normalize_output"'), src.index('_sort_normalised(X, step + " sort normalised", normed, vcf)')
            self.assertLess(i, j, fn.__name__)
            self.assertIn('_norm_step(X, step + " normalize output", srt, new_fa, normed, "w")', src)
            self.assertIn('X.consume(step + " normalize output", normed)', src)


class RtgInputOrder(unittest.TestCase):
    def test_a_call_set_out_of_order_is_sorted_for_its_index(self):
        import evaluate as EV
        with tempfile.TemporaryDirectory() as d:
            S = Stand(d)
            fa = os.path.join(d, "new.fa")
            with open(fa, "w") as f:
                f.write(">chr22\nACGT\n")
            # the normalisation moves a record far back (the stand-in norm, as v60's): without the sort
            # the index refuses the file, as v60's did
            calls = vcf(os.path.join(d, "arm.vcf"), [("chr22", 1000, "."), ("chr22", 65000, "."), ("chr22", 70000, "MOVEBACK"),
                                                     ("chr22", 80000, ".")])
            gz, r = EV.rtg_input(S.X, "S grc-v2 arm", calls, fa)
            self.assertTrue(os.path.exists(gz + ".tbi"))
            self.assertEqual(r["sorted_for_index"]["records_out_of_order"], 1)
            self.assertFalse(any(os.path.exists(calls + x) for x in (".rtg.vcf", ".rtg.norm.vcf", ".rtg.sorted.vcf")))
            # a call set in order is indexed as it is, with no sort and no note
            ok = vcf(os.path.join(d, "ok.vcf"), [("chr21", 5, "."), ("chr22", 9, ".")])
            gz2, r2 = EV.rtg_input(S.X, "S grc-v2 ok", ok, fa)
            self.assertTrue(os.path.exists(gz2 + ".tbi"))
            self.assertNotIn("sorted_for_index", r2)
            self.assertIsNone(S.R.done("S grc-v2 ok rtg sort"))


class VcfevalFolder(unittest.TestCase):
    def test_a_replicate_reads_its_full_arms_evaluation(self):
        import evaluate as EV
        with tempfile.TemporaryDirectory() as d:
            S = Stand(d)
            base, calls = os.path.join(d, "full.vcf.gz"), os.path.join(d, "arm.vcf.gz")
            for p in (base, calls):
                with open(p, "w") as f:
                    f.write("x")
            out = os.path.join(d, "full.vcfeval_full")
            runs = os.path.join(d, "rtg.runs")
            first = EV.vcfeval(S.X, "S rearrange full vs full", base, calls, "sdf", out)
            self.assertEqual(first["f1"], 1.0)
            # v60: E2's replicates of the rearrangement evaluated full against full in the full arm's
            # folder under step names of their own, and rtg refused the folder
            for rep in ("rep2", "rep3"):
                self.assertEqual(EV.vcfeval(S.X, "S rearrange.%s full vs full" % rep, base, calls, "sdf", out), first)
            with open(runs) as f:
                self.assertEqual(len(f.readlines()), 1, "rtg ran once")
            # inputs that changed: the folder goes and rtg runs again
            os.utime(calls, ns=(1, 1))
            EV.vcfeval(S.X, "S rearrange.rep2 full vs full", base, calls, "sdf", out)
            # a folder an interrupted run left (no summary): it goes and rtg runs again
            os.remove(os.path.join(out, "summary.txt"))
            self.assertEqual(EV.vcfeval(S.X, "S rearrange full vs full", base, calls, "sdf", out)["f1"], 1.0)
            with open(runs) as f:
                self.assertEqual(len(f.readlines()), 3)


def update_record(sample, upd, label="", arms=None, **extra):
    r = {"sample": sample, "update": upd, "label": label, "engine": {"version": "gl1seq 5.8.0", "sha256": "ab" * 32},
         "arms": arms if arms is not None else {
             "full": {"wall_s": 10.0, "digests": {"bam": "x"}},
             "gl1seq": {"wall_s": 2.0, "exactness": {"exact": True}},
             "bcftools_liftover": {"wall_s": 1.0, "exactness": {"calls": {"equal": False}}},
             "airlift": {"skipped": "AirLift runs on the updates of airlift_updates (grc-v2, rearrange)"}},
         "calls_accuracy": {"full": {"f1": 0.99}}}
    r.update(extra)
    return r


class Verdict(unittest.TestCase):
    STAGE_FILES = {"check.json": {}, "smoke.json": {"cases": 2, "exact": 2, "errors": 0}, "plans.json": {},
                   "pilot.json": {"verdict": {"inexact": [], "problems": [], "fraction": 0.01}},
                   "original_S.json": {}, "reports_S.json": {}, "e9_planner.json": {}, "e2_replicates.json": {},
                   "e6_successive.json": {}, "e5_coverage.json": {}, "e4_threads.json": {}, "e10_cram.json": {"updates": {}},
                   "e12_moves.json": {"steps": {"rearrange": {}, "rearrange+rearrange2 stationary": {}}}, "e11_assembly.json": {"run": {}},
                   "e3_cohort.json": {}, "e7_adversarial.json": {"cases": 3, "exact": 3, "not_exact": 0, "errors": 0},
                   "e7_targeted.json": {"cases": 4, "must_be_exact": 2, "exact_of_those": 2, "failed": [], "errors": 0}}

    def setUp(self):
        import final_report as FR
        self.FR = FR
        self.tmp = tempfile.TemporaryDirectory()
        self.W = self.tmp.name
        self.d = os.path.join(self.W, "results")
        os.makedirs(self.d)
        for f, o in self.STAGE_FILES.items():
            self.put(f, o)
        for upd in ("grc-v2", "rearrange"):
            self.put("update_S_%s.json" % upd, update_record("S", upd))
        self.put("update_S.f0.17_rearrange.e12.json", update_record("S.f0.17", "rearrange", ".e12", arms={
            "full": {"wall_s": 1.0}, "gl1seq.stationary": {"wall_s": 1.0, "exactness": {"exact": True}},
            "gl1seq.tie-free": {"wall_s": 1.0, "exactness": {"exact": True}}}))
        with open(os.path.join(self.W, "hardware.json"), "w") as f:
            json.dump({"first": {"cpu": "c"}, "also": []}, f)
        self.C = {"work": self.W, "main_sample": "S", "e1_updates": ["grc-v2", "rearrange"]}

    def tearDown(self):
        self.tmp.cleanup()

    def put(self, name, obj):
        with open(os.path.join(self.d, name), "w") as f:
            json.dump(obj, f)

    def edit(self, name, fn):
        with open(os.path.join(self.d, name)) as f:
            o = json.load(f)
        fn(o)
        self.put(name, o)

    def test_a_perfect_campaign(self):
        v = self.FR.verdict(self.C)
        self.assertTrue(v["perfect"], v["problems"])
        self.assertEqual((v["runs"], v["gl1seq_arms"], v["gl1seq_exact"]), (3, 4, 4))
        self.assertIn("airlift: AirLift runs on the updates of airlift_updates (grc-v2, rearrange)", v["left_out_by_design"])
        self.assertTrue(self.FR.verdict_lines(v)[0].startswith("PERFECT: 3 update runs"))

    def test_every_kind_of_problem_is_named(self):
        def gl1_inexact(o):
            o["arms"]["gl1seq"]["exactness"] = {"exact": False}
        cases = [
            ("update_S_grc-v2.json", gl1_inexact, "S grc-v2 gl1seq: not exact"),
            ("update_S_grc-v2.json", lambda o: o["arms"]["gl1seq"].update(check_failed=True), "S grc-v2 gl1seq: not exact"),
            ("update_S_grc-v2.json", lambda o: o["arms"].update(leviosam2={"error": "step S grc-v2 leviosam2 lift failed: x\nmore"}),
             "S grc-v2 leviosam2 failed: step S grc-v2 leviosam2 lift failed: x"),
            ("update_S_grc-v2.json", lambda o: o["arms"].update(crossmap_vcf={"skipped": "crossmap is not installed"}),
             "S grc-v2 crossmap_vcf left out: crossmap is not installed"),
            ("update_S_grc-v2.json", lambda o: o["calls_accuracy"].update(bcftools_liftover_norm={"error": "step S tabix failed: unsorted"}),
             "S grc-v2: calls_accuracy/bcftools_liftover_norm did not finish: step S tabix failed: unsorted"),
            ("update_S_grc-v2.json", lambda o: o["arms"]["bcftools_liftover"]["exactness"].update(error="step S compare-vcf failed"),
             "S grc-v2: arms/bcftools_liftover/exactness did not finish: step S compare-vcf failed"),
            ("update_S_grc-v2.json", lambda o: o["arms"]["gl1seq"].update(pairs={"skipped": "full recomputation's BAM was removed"}),
             "S grc-v2 gl1seq: read pairs not compared (full recomputation's BAM was removed)"),
            ("update_S.f0.17_rearrange.e12.json", lambda o: o.update(full_confirm={"x": 1}),
             "S.f0.17 rearrange.e12: full recomputation run once more to confirm a difference"),
            ("update_S_rearrange.json", lambda o: o.update(full_restored=[{"equal": True}]),
             "S rearrange: full recomputation's BAM made again for an arm that ran after it was removed"),
            ("update_S.f0.17_rearrange.e12.json", lambda o: o["arms"]["gl1seq.stationary"].update(exactness_again={"exact": True}),
             "S.f0.17 rearrange.e12 gl1seq.stationary: its first result was confirmed or run again"),
            ("update_S_rearrange.json", lambda o: o.update(superseded=[{"arm": "gl1seq", "why": "not exact with engine 5.0.0"}]),
             "S rearrange gl1seq: run again (not exact with engine 5.0.0)"),
            ("update_S_rearrange.json", lambda o: o.update(engine={"version": "gl1seq 5.8.0", "sha256": "cd" * 32}),
             "more than one engine build"),
            ("smoke.json", lambda o: o.update(exact=1), "smoke: 1 of 2 cases exact, 0 errors"),
            ("pilot.json", lambda o: o["verdict"]["problems"].append("grc-v2 region_remap_wide: failed"),
             "pilot: grc-v2 region_remap_wide: failed"),
            ("e7_adversarial.json", lambda o: o.update(exact=2, not_exact=1), "E7: 2 of 3 adversarial updates exact, 0 errors"),
            ("e7_targeted.json", lambda o: o.update(exact_of_those=1, failed=["x"]), "E7 targeted cases: 1 of 2 that must be exact are"),
            ("e12_moves.json", lambda o: o["steps"].update({"rearrange+rearrange2 tie-free": {"skipped": "the first step's arm left no outputs"}}),
             "E12 rearrange+rearrange2 tie-free: not run (the first step's arm left no outputs)"),
            ("e11_assembly.json", lambda o: o.update(skipped="e11.update is not set"), "E11: e11.update is not set"),
        ]
        for name, fn, expect in cases:
            with self.subTest(expect=expect):
                with open(os.path.join(self.d, name)) as f:
                    keep = f.read()
                self.edit(name, fn)
                v = self.FR.verdict(self.C)
                self.assertFalse(v["perfect"])
                self.assertTrue(any(p.startswith(expect) for p in v["problems"]), v["problems"])
                with open(os.path.join(self.d, name), "w") as f:
                    f.write(keep)
        self.assertTrue(self.FR.verdict(self.C)["perfect"])

    def test_stage_errors_missing_stages_and_machines(self):
        self.put("stage_errors.json", {"e9": {"error": "ValueError: bad\nline two"}})
        os.remove(os.path.join(self.d, "e3_cohort.json"))
        os.remove(os.path.join(self.d, "update_S_rearrange.json"))
        with open(os.path.join(self.W, "hardware.json"), "w") as f:
            json.dump({"first": {"cpu": "c"}, "also": [{"cpu": "d"}]}, f)
        v = self.FR.verdict(self.C)
        for p in ("stage e9 stopped on an error: ValueError: bad", "e3: no result", "E1 rearrange: no result",
                  "the campaign ran on more than one machine (hardware.json)"):
            self.assertIn(p, v["problems"])
        # so far (the status while the campaign runs): stages not yet run are not counted
        sofar = self.FR.verdict(self.C, final=False)
        self.assertNotIn("e3: no result", sofar["problems"])
        # some stages (go.sh --check-e12): only those are asked for
        os.remove(os.path.join(self.d, "stage_errors.json"))
        with open(os.path.join(self.W, "hardware.json"), "w") as f:
            json.dump({"first": {"cpu": "c"}, "also": []}, f)
        self.assertTrue(self.FR.verdict(self.C, stages=["check", "smoke", "e12"])["perfect"])
        self.assertTrue(self.FR.verdict(self.C, stages=[])["perfect"], "a run of the report alone asks for no stage")

    def test_what_need_not_be_exact(self):
        # the arm without the reach check is an ablation and a dense arm is full recomputation by plan
        # (campaign.gl1seq_inexact passes over both)
        def fn(o):
            o["arms"]["gl1seq.noreach"] = {"wall_s": 1.0, "variant": {"name": "noreach"}, "exactness": {"exact": False}}
            o["arms"]["gl1seq.dense"] = {"wall_s": 1.0, "dense": True}
        self.edit("update_S_grc-v2.json", fn)
        self.assertTrue(self.FR.verdict(self.C)["perfect"])
        CA = v4_campaign()
        with open(os.path.join(self.d, "update_S_grc-v2.json")) as f:
            self.assertEqual(CA.gl1seq_inexact(json.load(f)), [])

    def test_the_final_report_and_the_status_carry_it(self):
        self.edit("update_S_grc-v2.json", lambda o: o["calls_accuracy"].update(x={"error": "step S x vcfeval failed: rtg"}))
        C = dict(self.C, campaign="t", headline_update="grc-v2")
        text = self.FR.build(C)
        self.assertIn("## Verdict\n\nNOT PERFECT: 1 problem(s)", text)
        self.assertIn("* S grc-v2: calls_accuracy/x did not finish: step S x vcfeval failed: rtg", text.split("## Not available to the paper")[1])
        CA = v4_campaign()
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            CA.status(dict(C, sort_tmp=self.W))
        self.assertIn("so far: NOT PERFECT: 1 problem(s)", out.getvalue())


class RerunReason(unittest.TestCase):
    def setUp(self):
        self.CA = v4_campaign()
        self.C = {"rerun_inexact": {"NA12878.f0.17 rearrange.e12": WHY}}

    def test_only_the_listed_run_and_only_an_inexact_result(self):
        rr = self.CA.rerun_reason
        inexact = {"wall_s": 1.0, "exactness": {"exact": False}}
        self.assertEqual(rr(self.C, "NA12878.f0.17", "rearrange", ".e12", inexact), "not exact: " + WHY)
        self.assertIsNone(rr(self.C, "NA12878.f0.17", "rearrange", ".e12", {"wall_s": 1.0, "exactness": {"exact": True}}))
        self.assertIsNone(rr(self.C, "NA12878", "rearrange", "", inexact), "another run is not touched")
        self.assertIsNone(rr(self.C, "NA12878.f0.17", "rearrange+rearrange2", ".e12.stationary", inexact))
        self.assertIsNone(rr({}, "NA12878.f0.17", "rearrange", ".e12", inexact), "nothing requested")
        # a request runs once: the run again carries `rerun`, and is not run a third time
        self.assertIsNone(rr(self.C, "NA12878.f0.17", "rearrange", ".e12", dict(inexact, rerun="not exact: " + WHY)))


class RequestRerun(unittest.TestCase):
    def setUp(self):
        self.CA = v4_campaign()
        self.d = tempfile.mkdtemp(prefix="gsq-51112-")
        self.cfg = os.path.join(self.d, "v60.json")
        with open(self.cfg, "w") as f:
            json.dump({"campaign": "v60", "main_sample": "NA12878", "moves_fraction": 0.17,
                       "moves_chain": ["rearrange", "rearrange+rearrange2"], "threads": 32}, f)

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def C(self):
        with open(self.cfg) as f:
            c = json.load(f)
        c["_path"] = self.cfg
        return c

    def test_the_request_is_written_once_with_a_copy_beside_it(self):
        req = self.CA.request_rerun(self.C(), ["e12"])
        self.assertEqual(list(req), ["NA12878.f0.17 rearrange.e12"])
        with open(self.cfg) as f:
            raw = json.load(f)
        self.assertEqual(raw["rerun_inexact"]["NA12878.f0.17 rearrange.e12"], req["NA12878.f0.17 rearrange.e12"])
        self.assertEqual(raw["threads"], 32, "the rest of the configuration is kept")
        copies = [f for f in os.listdir(self.d) if f.startswith("v60.json.before-rerun-")]
        self.assertEqual(len(copies), 1)
        with open(os.path.join(self.d, copies[0])) as f:
            self.assertNotIn("rerun_inexact", json.load(f))
        # asked again: nothing changes, no second copy
        self.CA.request_rerun(self.C(), ["e12"])
        self.assertEqual(len([f for f in os.listdir(self.d) if f.startswith("v60.json.before-rerun-")]), 1)
        # the key names the run as rerun_reason reads it
        self.assertTrue(self.CA.rerun_reason(self.C(), "NA12878.f0.17", "rearrange", ".e12", {"exactness": {"exact": False}}))

    def test_other_experiments_are_refused(self):
        with self.assertRaises(SystemExit):
            self.CA.request_rerun(self.C(), ["e1"])


class KeepSuperseded(unittest.TestCase):
    def test_reports_and_logs_are_copied_aside_and_nothing_else(self):
        CA = v4_campaign()
        with tempfile.TemporaryDirectory() as d:
            W = os.path.join(d, "NA12878.f0.17", "rearrange.e12")
            os.makedirs(os.path.join(W, "gl1seq.stationary.classify"))
            os.makedirs(os.path.join(W, "gl1seq.tie-free.classify"))
            files = {"gl1seq.stationary.merge.json": "{}", "gl1seq.stationary.diff_reads.json": "{}",
                     "gl1seq.stationary.classify/tag.json": "{}", "gl1seq.stationary.classify/classify.json": "{}",
                     "gl1seq.stationary.bam": "BAM", "gl1seq.stationary.classify/remap.bits": "bits",
                     "gl1seq.tie-free.merge.json": "{}"}
            for rel, body in files.items():
                with open(os.path.join(W, rel), "w") as f:
                    f.write(body)
            R = runner.Runner(os.path.join(d, "state"), os.path.join(d, "logs"))
            step = "NA12878.f0.17 rearrange.e12 gl1seq.stationary"
            logs = ["NA12878.f0.17_rearrange.e12_gl1seq.stationary_classify+map+merge+calls.3.sort.err",
                    "NA12878.f0.17_rearrange.e12_gl1seq.stationary_classify+map+merge+calls.cmd",
                    "NA12878.f0.17_rearrange.e12_gl1seq.tie-free_classify+map+merge+calls.3.sort.err",
                    "NA12878.f0.17_rearrange.e12_full_map+sort.1.sort.err"]
            for name in logs:
                with open(os.path.join(R.log_dir, name), "w") as f:
                    f.write("failed to create")
            X = types.SimpleNamespace(R=R, C={})
            dst = CA.keep_superseded(X, W, "gl1seq.stationary", step)
            got = sorted(os.path.relpath(os.path.join(dp, f), dst) for dp, _, fs in os.walk(dst) for f in fs)
            self.assertEqual(got, ["gl1seq.stationary.classify/classify.json", "gl1seq.stationary.classify/tag.json",
                                   "gl1seq.stationary.diff_reads.json", "gl1seq.stationary.merge.json"])
            kept = os.path.join(R.log_dir, "superseded", os.path.basename(dst))
            self.assertEqual(sorted(os.listdir(kept)), sorted(logs[:2]))
            # the originals stay where they were (the run again writes over them)
            self.assertTrue(os.path.exists(os.path.join(W, "gl1seq.stationary.merge.json")))
            self.assertTrue(os.path.exists(os.path.join(R.log_dir, logs[0])))


class ReportLine(unittest.TestCase):
    def test_the_report_names_the_cause_and_the_run_again(self):
        import report
        o = {"config": {"campaign": "t"}, "generated": "now", "rows": [], "superseded": [
            {"run": "NA12878.f0.17 rearrange.e12", "arm": "gl1seq.stationary", "engine": "gl1seq 5.8.0",
             "why": "not exact: " + WHY, "alignments_identical": False, "calls_equal": True,
             "index_equals_samtools": True, "now_exact": True},
            {"run": "NA12878 grc-v2", "arm": "gl1seq", "engine": "gl1seq 5.0.0", "why": "not exact with engine 5.0.0",
             "alignments_identical": False, "calls_equal": False, "index_equals_samtools": False, "now_exact": True}]}
        lines = [x for x in report.markdown(o).splitlines() if x.startswith("Run again")]
        self.assertEqual(len(lines), 2)
        self.assertTrue(lines[0].startswith("Run again (" + WHY + "): NA12878.f0.17 rearrange.e12, arm gl1seq.stationary"))
        self.assertTrue(lines[0].endswith("the run again: exact True."))
        self.assertTrue(lines[1].startswith("Run again (after an engine fix): NA12878 grc-v2, arm gl1seq"))


class E12Plans(unittest.TestCase):
    def test_e12_alone_makes_the_plans_of_its_two_updates(self):
        CA = v4_campaign()
        with tempfile.TemporaryDirectory() as d:
            made = []

            class Stop(Exception):
                pass

            def update_plan(X, U, old_fa):
                made.append((U["name"], old_fa))
                p = os.path.join(d, "updates", U["name"])
                os.makedirs(p, exist_ok=True)
                with open(os.path.join(p, "plan.json"), "w") as f:
                    f.write("{}")

            def subsample(X, s, f):
                raise Stop()

            U = {"rearrange": {"name": "rearrange", "old_reference": "old.fa"},
                 "rearrange+rearrange2": {"name": "rearrange+rearrange2", "old_reference": "rearrange/new.fa"}}
            saved = (CA.updates, CA.subsample, CA.A.update_plan)
            CA.updates, CA.subsample, CA.A.update_plan = (lambda C: U), subsample, update_plan
            try:
                X = types.SimpleNamespace(C={"work": d, "moves_chain": ["rearrange", "rearrange+rearrange2"], "main_sample": "S"})
                with self.assertRaises(Stop):
                    CA.st_e12(X)
                self.assertEqual(made, [("rearrange", "old.fa"), ("rearrange+rearrange2", "rearrange/new.fa")])
                with self.assertRaises(Stop):     # made once: a whole campaign's plans stage made them first
                    CA.st_e12(X)
                self.assertEqual(len(made), 2)
            finally:
                CA.updates, CA.subsample, CA.A.update_plan = saved


class PilotStop(unittest.TestCase):
    def run_pilot(self, d, C, arms):
        CA = v4_campaign()
        saved = {k: getattr(CA, k) for k in ("updates", "subsample", "original_of", "run_update", "headline_variants", "drop_original")}
        CA.updates = lambda C_: {"grc-v2": {"name": "grc-v2"}}
        CA.subsample = lambda X, s, f: ("r1", "r2")
        CA.original_of = lambda X, smp, r1, r2: {"bam": "x"}
        CA.run_update = lambda X, smp, U, old, arms_, rules, **kw: {"arms": arms}
        CA.headline_variants = lambda C_, nm: []
        CA.drop_original = lambda X, smp, old: None
        try:
            X = types.SimpleNamespace(C=dict(C, work=d, main_sample="S", e1_updates=["grc-v2"]))
            return CA.st_pilot(X)
        finally:
            for k, v in saved.items():
                setattr(CA, k, v)

    def test_a_pilot_problem_stops_a_campaign_that_asks(self):
        CA = v4_campaign()
        failed = {"full": {"wall_s": 1.0}, "gl1seq": {"wall_s": 1.0, "exactness": {"exact": True}},
                  "leviosam2": {"error": "step S grc-v2.pilot leviosam2 lift failed: x"}}
        with tempfile.TemporaryDirectory() as d:
            with contextlib.redirect_stdout(io.StringIO()):
                self.run_pilot(d, {}, failed)          # an older configuration: reported, and the campaign goes on
                with self.assertRaises(SystemExit) as cm:
                    self.run_pilot(d, {"pilot_problems_stop": True}, failed)
            self.assertIn("pilot: 1 problem(s)", str(cm.exception))
            with contextlib.redirect_stdout(io.StringIO()):
                ok = self.run_pilot(d, {"pilot_problems_stop": True}, {"full": {"wall_s": 1.0},
                                                                       "gl1seq": {"wall_s": 1.0, "exactness": {"exact": True}}})
            self.assertEqual(ok["verdict"]["problems"], [])
        # every configuration 5.11.12 writes asks for it
        import inspect
        self.assertIn('"pilot_problems_stop": True,', inspect.getsource(CA.init))


class Scripts(unittest.TestCase):
    def read(self, name):
        with open(os.path.join(ROOT, "bench", "v4", name)) as f:
            return f.read()

    def test_go_sh(self):
        src = self.read("go.sh")
        self.assertIn("DEFAULT_NAME=v62 ", src)          # 5.11.18: v62 (v61 stopped)
        self.assertIn('[ "$MODE" = "--check-e12" ] && DEFAULT_NAME=v62check', src)
        i = src.index("  --check-e12)")
        self.assertIn('STAGES="check smoke references e12"', src[i:i + 400])
        self.assertIn("export GSQ_TO_DOWNLOADS=yes", src[i:i + 400])
        j = src.index("  --rerun-e12)")
        self.assertIn('if [ "$NAME" != v60 ]; then', src[j:j + 100])
        self.assertIn('GSQ_FINAL_STAGES="e12"', src[j:j + 400])
        self.assertIn("GSQ_TO_DOWNLOADS='${GSQ_TO_DOWNLOADS:-no}'", src, "tmux gets the run's settings on its command line")
        self.assertLess(src.index("request-rerun e12"), src.rindex("\nstart"), "the request is written before the pass starts")
        self.assertLess(src.index('c["min_free_gb_work"] = min(150'), src.index('--config "$CFG" check'))

    def test_run_sh_ends_the_whole_campaign_as_the_final_pass(self):
        src = self.read("run.sh")
        self.assertIn('elif [ $# -eq 0 ]; then\n  FINAL=yes', src)
        self.assertIn('[ "$FINAL" = yes ] || [ "${GSQ_TO_DOWNLOADS:-no}" = yes ]', src)
        self.assertIn('final_report.py" "$CFG" --verdict --stages "${*:-all}"', src)

    def test_the_paper_campaign_is_the_default(self):
        CA = v4_campaign()
        self.assertEqual(CA.CAMPAIGN, "v62")        # 5.11.18 (v61 with 5.11.12/13)
        self.assertIn('CFG="${3:-$HOME_DIR/v62.json}"', self.read("setup.sh"))

    def test_the_shell_scripts_parse(self):
        import subprocess
        for name in ("go.sh", "run.sh", "setup.sh", "fresh_start.sh"):
            self.assertEqual(subprocess.run(["bash", "-n", os.path.join(ROOT, "bench", "v4", name)]).returncode, 0, name)

    def test_a_failed_comparison_of_lifted_calls_is_kept(self):
        import inspect
        CA = v4_campaign()
        src = inspect.getsource(CA.run_update)
        self.assertIn('r["exactness"]["error"] = cmp_err', src)


if __name__ == "__main__":
    unittest.main()
