"""5.11.18: campaign v62, and the two things v61's records showed.

* The lift-over arms' calls are compared record by record in the order compare-vcf walks them
  (evaluate.order_as). CrossMap writes its ##contig lines in name order (chr1, chr10, chr11,
  chr11_KI270721v1_random, chr12, ...) and bcftools sort follows a file's own header, so in v61's
  pilot no CrossMap arm on the calls was compared: "the VCF records are not sorted by position".
  Only the comparison's copy is ordered; the arm's file, its time and its other evaluations stay.
* The pilot stops on everything the final verdict names in the records so far, not only on an arm's
  own error: in v61 the CrossMap comparisons failed inside the arms' records, passed the pilot, and
  the campaign ran on although it could no longer end perfect.
* The paper's campaign is v62 (go.sh, campaign.py init, setup.sh).
The comparison tests run the engine of this tree when it is built (engine/target/release/gl1seq)."""
import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import evaluate as EV  # noqa: E402
import final_report as FR  # noqa: E402
import runner  # noqa: E402

ENGINE = os.path.join(ROOT, "engine", "target", "release", "gl1seq")

# the new reference's order (full recomputation's header) and CrossMap's (name order)
REF_ORDER = ["chr1", "chr2", "chr10", "chr11", "chr12", "chr11_KI270721v1_random"]
NAME_ORDER = sorted(REF_ORDER)


def v4_campaign():
    import importlib.util
    if "gsq_v4_campaign" not in sys.modules:
        spec = importlib.util.spec_from_file_location("gsq_v4_campaign", os.path.join(ROOT, "bench", "v4", "campaign.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["gsq_v4_campaign"] = m
        spec.loader.exec_module(m)
    return sys.modules["gsq_v4_campaign"]


def write_vcf(path, contigs, records):
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        for c in contigs:
            f.write("##contig=<ID=%s,length=1000000>\n" % c)
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
        for c, p, ref, alt in records:
            f.write("%s\t%d\t.\t%s\t%s\t50\tPASS\t.\tGT\t0/1\n" % (c, p, ref, alt))
    return path


# the calls: one or two on each sequence; two records at one position on chr12
CALLS = [("chr1", 100, "A", "G"), ("chr1", 500, "C", "T"), ("chr2", 50, "G", "A"), ("chr10", 70, "T", "C"),
         ("chr11", 90, "A", "C"), ("chr12", 13488, "G", "T"), ("chr12", 13488, "G", "GA"), ("chr12", 20000, "C", "A"),
         ("chr11_KI270721v1_random", 498, "T", "G")]


def in_order(order, records):
    rank = {c: i for i, c in enumerate(order)}
    return sorted(records, key=lambda r: (rank[r[0]], r[1]))      # stable, as a sort by sequence and position


def load(path):
    with open(path) as f:
        return json.load(f)


def data_lines(path):
    with open(path) as f:
        return [l for l in f if not l.startswith("#")]


def header_lines(path):
    with open(path) as f:
        return [l for l in f if l.startswith("#")]


class OrderAs(unittest.TestCase):
    def test_crossmap_order_is_put_in_full_recomputations(self):
        with tempfile.TemporaryDirectory() as d:
            full = write_vcf(os.path.join(d, "full.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS))
            arm = write_vcf(os.path.join(d, "crossmap_vcf.vcf"), NAME_ORDER, in_order(NAME_ORDER, CALLS))
            r = EV.order_as(full, arm, os.path.join(d, "crossmap_vcf.cmp.vcf"))
            self.assertTrue(r["reordered"])
            self.assertEqual(r["path"], os.path.join(d, "crossmap_vcf.cmp.vcf"))
            self.assertEqual(r["records"], len(CALLS))
            # name order puts chr11's random sequence before chr12 and chr2 after chr12: those come back
            self.assertEqual(r["out_of_order"], 4)
            self.assertEqual(r["examples"][0], "chr12:13488 after chr11_KI270721v1_random:498")
            got = data_lines(r["path"])
            want = data_lines(write_vcf(os.path.join(d, "want.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS)))
            self.assertEqual(got, want)
            # the two records at chr12:13488 keep the order the tool wrote them in
            self.assertLess(got.index([l for l in got if "\tGA\t" in l][0]), got.index([l for l in got if "\t20000\t" in l][0]))
            # the header is the arm's, as written; the arm's own file is untouched
            self.assertEqual(header_lines(r["path"]), header_lines(arm))
            self.assertEqual(data_lines(arm), data_lines(write_vcf(os.path.join(d, "a2.vcf"), NAME_ORDER, in_order(NAME_ORDER, CALLS))))

    def test_a_file_already_in_order_is_compared_as_it_is(self):
        with tempfile.TemporaryDirectory() as d:
            full = write_vcf(os.path.join(d, "full.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS))
            arm = write_vcf(os.path.join(d, "bcftools_liftover.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS[:5]))
            out = os.path.join(d, "copy.vcf")
            r = EV.order_as(full, arm, out)
            self.assertFalse(r["reordered"])
            self.assertEqual((r["path"], r["out_of_order"]), (arm, 0))
            self.assertFalse(os.path.exists(out))

    def test_sequences_full_recomputation_does_not_list(self):
        with tempfile.TemporaryDirectory() as d:
            full = write_vcf(os.path.join(d, "full.vcf"), ["chr1", "chr2"], [("chr1", 5, "A", "G"), ("chr2", 5, "A", "G")])
            # chrB is in the arm's header only; chrC and chrA in neither: after full's, then by first appearance
            arm = write_vcf(os.path.join(d, "arm.vcf"), ["chrB", "chr2", "chr1"],
                            [("chrC", 1, "A", "G"), ("chrB", 9, "A", "G"), ("chr2", 5, "A", "G"), ("chr1", 5, "A", "G"),
                             ("chrA", 3, "A", "G"), ("chrC", 2, "A", "G")])
            r = EV.order_as(full, arm, os.path.join(d, "c.vcf"))
            self.assertTrue(r["reordered"])
            self.assertEqual([(l.split("\t")[0], int(l.split("\t")[1])) for l in data_lines(r["path"])],
                             [("chr1", 5), ("chr2", 5), ("chrB", 9), ("chrC", 1), ("chrC", 2), ("chrA", 3)])

    def test_a_line_without_a_position_is_left_for_compare_vcf_to_name(self):
        with tempfile.TemporaryDirectory() as d:
            full = write_vcf(os.path.join(d, "full.vcf"), REF_ORDER, [("chr1", 5, "A", "G")])
            arm = write_vcf(os.path.join(d, "arm.vcf"), NAME_ORDER, [("chr2", 5, "A", "G"), ("chr1", 5, "A", "G")])
            with open(arm, "a") as f:
                f.write("chr1\tX\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
            r = EV.order_as(full, arm, os.path.join(d, "c.vcf"))
            self.assertFalse(r["reordered"])
            self.assertEqual((r["path"], r["unread_lines"]), (arm, 1))
            self.assertFalse(os.path.exists(os.path.join(d, "c.vcf")))


@unittest.skipUnless(os.path.exists(ENGINE), "the engine is not built (cargo build --release in engine/)")
class CompareVcf(unittest.TestCase):
    def compare(self, a, b, rep):
        return subprocess.run([ENGINE, "compare-vcf", "--a", a, "--b", b, "--report", rep], capture_output=True, text=True)

    def test_compare_vcf_refused_crossmaps_order_and_reads_the_ordered_copy(self):
        with tempfile.TemporaryDirectory() as d:
            full = write_vcf(os.path.join(d, "full.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS))
            arm = write_vcf(os.path.join(d, "crossmap_vcf.vcf"), NAME_ORDER, in_order(NAME_ORDER, CALLS))
            p = self.compare(full, arm, os.path.join(d, "r1.json"))
            self.assertEqual(p.returncode, 2)               # v61's pilot, every CrossMap arm on the calls
            self.assertIn("the VCF records are not sorted by position", p.stderr)
            r = EV.order_as(full, arm, os.path.join(d, "c.vcf"))
            p = self.compare(full, r["path"], os.path.join(d, "r2.json"))
            self.assertIn(p.returncode, (0, 3), p.stderr)
            rep = load(os.path.join(d, "r2.json"))
            self.assertEqual((rep["records_a"], rep["records_b"]), (len(CALLS), len(CALLS)))
            self.assertTrue(rep["bodies_equal"])            # the same records, in full recomputation's order
            self.assertFalse(rep["headers_equal"])          # CrossMap's header stays CrossMap's

    def test_the_campaign_compares_the_lifted_calls_and_records_the_order(self):
        CA = v4_campaign()
        import arms as A_mod
        with tempfile.TemporaryDirectory() as d:
            cm = os.path.join(d, "CrossMap")
            open(cm, "w").close()
            C = {"tools": {"samtools": "samtools", "bcftools": os.path.join(d, "no-bcftools"), "minimap2": "minimap2",
                           "gl1seq": ENGINE, "python": sys.executable},
                 "competitors": {"crossmap": cm}, "competitor_arms": ["crossmap_vcf"], "root": ROOT, "threads": 2,
                 "work": d, "sort_tmp": os.path.join(d, "sorttmp"), "settle": False, "disk_settle": False}
            os.makedirs(os.path.join(d, "updates", "grc-v2"))
            with open(os.path.join(d, "updates", "grc-v2", "plan.json"), "w") as f:
                json.dump({"coordinate_preserving": True, "order_preserving": True, "zones_fraction": 0.01, "sequences": []}, f)
            W = os.path.join(d, "S", "grc-v2")
            os.makedirs(W)
            write_vcf(os.path.join(W, "full.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS))

            def lift(X, sample, U, W_, old, label=""):
                write_vcf(os.path.join(W_, "crossmap_vcf.vcf"), NAME_ORDER, in_order(NAME_ORDER, CALLS))
                return {"lift": {"wall_s": 0.5, "cpu_s": 0.4}, "sort": {"wall_s": 0.1, "cpu_s": 0.1}}

            saved = A_mod.arm_crossmap_vcf
            A_mod.arm_crossmap_vcf = lift
            try:
                X = A_mod.Ctx(C, runner.Runner(os.path.join(d, "state"), os.path.join(d, "logs")))
                U = {"name": "grc-v2", "new_reference": os.path.join(d, "new.fa")}
                old = {"r1": "r1", "r2": "r2", "bam": "old.bam", "vcf": os.path.join(d, "old.vcf"), "fa": "old.fa"}
                with contextlib.redirect_stdout(io.StringIO()):
                    res = CA.run_update(X, "S", U, old, ["crossmap_vcf"], ["stationary", "tie-free"])
            finally:
                A_mod.arm_crossmap_vcf = saved
            ex = res["arms"]["crossmap_vcf"]["exactness"]
            self.assertNotIn("error", ex)
            self.assertEqual((ex["calls"]["records_a"], ex["calls"]["records_b"]), (len(CALLS), len(CALLS)))
            self.assertTrue(ex["calls"]["bodies_equal"])
            self.assertTrue(ex["order"]["reordered"])
            self.assertEqual(ex["order"]["out_of_order"], 4)
            self.assertNotIn("path", ex["order"])
            self.assertFalse(os.path.exists(os.path.join(W, "crossmap_vcf.cmp.vcf")), "the comparison's copy is removed")
            self.assertEqual(data_lines(os.path.join(W, "crossmap_vcf.vcf")),
                             data_lines(write_vcf(os.path.join(d, "a.vcf"), NAME_ORDER, in_order(NAME_ORDER, CALLS))),
                             "the arm's file is as the tool and its sort wrote it")
            # nothing in the verdict about this comparison any more
            v = FR.verdict(dict(C, main_sample="S"), final=False)
            self.assertFalse([p for p in v["problems"] if "exactness did not finish" in p], v["problems"])


@unittest.skipUnless(os.path.exists(ENGINE), "the engine is not built (cargo build --release in engine/)")
class OrderCheck(unittest.TestCase):
    def test_a_campaigns_own_files_are_checked_and_left_as_they_are(self):
        import order_check
        with tempfile.TemporaryDirectory() as d:
            W = os.path.join(d, "S.f0.01", "grc-v2.pilot")
            os.makedirs(W)
            full = write_vcf(os.path.join(W, "full.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS))
            write_vcf(os.path.join(W, "crossmap_vcf.vcf"), NAME_ORDER, in_order(NAME_ORDER, CALLS))
            write_vcf(os.path.join(W, "bcftools_liftover.vcf"), REF_ORDER, in_order(REF_ORDER, CALLS))
            before = sorted(os.listdir(W))
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                failed = order_check.check(d, ENGINE)
            self.assertEqual(failed, 0)
            lines = out.getvalue().splitlines()
            self.assertEqual(len(lines), 2)
            self.assertTrue(all(l.endswith("; compared") for l in lines), lines)
            self.assertIn("4 out of order (ordered copy)", [l for l in lines if "crossmap_vcf" in l][0])
            self.assertEqual(sorted(os.listdir(W)), before, "nothing written beside the campaign's files")
            self.assertTrue(os.path.exists(full))


class PilotTakesTheVerdict(unittest.TestCase):
    def run_pilot(self, d, arms, saved_arms=None):
        CA = v4_campaign()
        names = ("updates", "subsample", "original_of", "run_update", "headline_variants", "drop_original")
        saved = {k: getattr(CA, k) for k in names}

        def run_update(X, smp, U, old, arms_, rules, **kw):
            # what run_update saves for the verdict to read
            res = {"sample": smp, "update": U["name"], "label": ".pilot", "arms": saved_arms or arms}
            CA.save_result(X.C, "update_%s_%s.pilot" % (smp, U["name"]), res)
            return {"arms": arms}

        CA.updates = lambda C_: {"grc-v2": {"name": "grc-v2"}}
        CA.subsample = lambda X, s, f: ("r1", "r2")
        CA.original_of = lambda X, smp, r1, r2: {"bam": "x"}
        CA.run_update = run_update
        CA.headline_variants = lambda C_, nm: []
        CA.drop_original = lambda X, smp, old: None
        try:
            X = types.SimpleNamespace(C={"work": d, "main_sample": "S", "e1_updates": ["grc-v2"], "pilot_problems_stop": True})
            with contextlib.redirect_stdout(io.StringIO()):
                return CA.st_pilot(X)
        finally:
            for k, v in saved.items():
                setattr(CA, k, v)

    def test_a_comparison_that_did_not_finish_stops_the_pilot(self):
        arms = {"full": {"wall_s": 1.0}, "gl1seq": {"wall_s": 1.0, "exactness": {"exact": True}},
                "crossmap_vcf": {"wall_s": 1.0, "exactness": {"calls": {}, "error": "step S.f0.01 grc-v2.pilot crossmap_vcf compare-vcf "
                                                                                    "failed: gl1seq (exit 2): gl1seq: the VCF records are not "
                                                                                    "sorted by position (at (11, 13488))"}}}
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(SystemExit) as cm:
                self.run_pilot(d, arms)
            self.assertIn("pilot: 1 problem(s)", str(cm.exception))
            pv = load(os.path.join(d, "results", "pilot.json"))["verdict"]
            self.assertEqual(len(pv["problems"]), 1)
            self.assertTrue(pv["problems"][0].startswith("verdict: S.f0.01 grc-v2.pilot: arms/crossmap_vcf/exactness did not finish:"))
            # the final verdict names the comparison once, by its run, and not again as the pilot's
            v = FR.verdict({"work": d, "main_sample": "S"}, final=False)
            self.assertEqual(len([p for p in v["problems"] if "crossmap_vcf/exactness" in p]), 1, v["problems"])

    def test_an_arms_own_error_is_named_once(self):
        arms = {"full": {"wall_s": 1.0}, "leviosam2": {"error": "step S.f0.01 grc-v2.pilot leviosam2 lift failed: x"}}
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(SystemExit) as cm:
                self.run_pilot(d, arms)
            self.assertIn("pilot: 1 problem(s)", str(cm.exception))
            pv = load(os.path.join(d, "results", "pilot.json"))["verdict"]
            self.assertEqual(pv["problems"], ["grc-v2 leviosam2: step S.f0.01 grc-v2.pilot leviosam2 lift failed: x"])

    def test_a_perfect_pilot_goes_on(self):
        arms = {"full": {"wall_s": 1.0}, "gl1seq": {"wall_s": 1.0, "exactness": {"exact": True}},
                "crossmap_vcf": {"wall_s": 1.0, "exactness": {"calls": {"records_a": 9, "records_b": 9}, "order": {"reordered": True}}}}
        with tempfile.TemporaryDirectory() as d:
            out = self.run_pilot(d, arms)
            self.assertEqual(out["verdict"]["problems"], [])


class Scripts(unittest.TestCase):
    def read(self, name):
        with open(os.path.join(ROOT, "bench", "v4", name)) as f:
            return f.read()

    def test_v62_is_the_papers_campaign(self):
        self.assertEqual(v4_campaign().CAMPAIGN, "v62")
        self.assertIn("DEFAULT_NAME=v62 ", self.read("go.sh"))
        self.assertIn('CFG="${3:-$HOME_DIR/v62.json}"', self.read("setup.sh"))
        self.assertIn("tmux session gsq62", self.read("fresh_start.sh"))

    def test_only_the_lift_over_arms_calls_are_ordered(self):
        src = self.read("campaign.py")
        i = src.index('os.path.join(HERE, "order_calls.py")')
        self.assertGreater(i, src.index("if arm not in VCF_ONLY:"), "gl1-seq's and every BAM arm's comparison is untouched")
        self.assertEqual(src.count("\"order_calls.py\""), 1)          # one call, in the lift-over arms' branch
        ev = self.read("evaluate.py")
        j = ev.index("def exactness(")
        self.assertNotIn("order_as", ev[j:ev.index("\ndef ", j + 10)])


if __name__ == "__main__":
    unittest.main()
