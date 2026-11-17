"""The v4 campaign's report and figures (bench/v4/report.py, figures.py) on a synthetic set of result
files with every kind of row the campaign writes: exact and dense gl1-seq arms, competitors with
read and call comparisons, an arm that failed, one that was skipped, replicates, the planner, the
pilot, the original analysis with its control, scaling runs and adversarial cases. The report must
be written whatever the values (a report that stops after days of runs loses the summary), and
every figure must be well-formed SVG."""
import json
import os
import shutil
import sys
import tempfile
import unittest
import xml.dom.minidom

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import figures  # noqa: E402
import report  # noqa: E402


def steps(m, c, extra=None):
    s = {"map": {"wall_s": m, "cpu_s": m * 10, "proc_cpu_s": {"minimap2": m * 9, "sort": m}}, "calls": {"wall_s": c, "cpu_s": c * 10}}
    s.update(extra or {})
    return s


def gl1(wall, pairs, remap, reasons, exact=True, rule_steps=None, classify_extra=None):
    return {"wall_s": wall, "cpu_s": wall * 8, "peak_tree_mb": 3000,
            "steps": rule_steps or {"remap": {"wall_s": wall * 0.6, "cpu_s": wall * 5, "proc_cpu_s": {"minimap2": wall * 2.5, "classify": 30}},
                                    "callplan": {"wall_s": 0.1}, "calls": {"wall_s": wall * 0.4, "cpu_s": wall * 3}},
            "classify": dict({"pairs": pairs, "to_remap": remap, "by_reason": reasons, "candidates_per_pair": 41.9}, **(classify_extra or {})),
            "callplan": {"fraction_reused_bases": 0.8, "called_tiles": 100, "tiles": 12000},
            "merge": {"audit": {"pairs": 30000, "differing_pairs": 0, "vanish": {"pairs": 9000, "differing_pairs": 0}}, "regions": {"fraction_of_genome": 0.01},
                      "caller_changed_records_new": 5000, "tag_only_changed_records": 2000, "seconds": 300},
            "exactness": {"exact": exact, "by": "comparison"}}


def competitor(wall, kinds, conc, misplaced):
    reads = sum(kinds.values())
    return {"wall_s": wall, "cpu_s": wall * 6, "peak_tree_mb": 2000, "steps": steps(wall * 0.5, wall * 0.5),
            "exactness": {"exact": False, "alignments_identical_in_order": False, "calls_equal_every_field": False,
                          "call_concordance": conc},
            "pairs": {"reads": reads, "kinds": kinds, "fraction_differing": 1 - kinds["equal"] / reads,
                      "fraction_placement_or_mapping": misplaced, "fraction_proper_pair_differs": 0.002}}


CONC = {"all": {"equal": 9000, "same_genotype_other_fields_differ": 500, "genotype_differs": 20, "only_a": 480, "only_b": 30},
        "snv": {"equal": 8000, "same_genotype_other_fields_differ": 400, "genotype_differs": 10, "only_a": 90, "only_b": 10},
        "other": {"equal": 1000, "same_genotype_other_fields_differ": 100, "genotype_differs": 10, "only_a": 390, "only_b": 20}}
KINDS = {"equal": 900000, "mapq_only": 1000, "placement": 5000, "mapped_unmapped": 100, "flags": 2000, "mate_fields": 90000,
         "other": 10, "missing": 0}


class V4Report(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-v4-report-")
        d = os.path.join(cls.tmp, "results")
        os.makedirs(d)

        def put(name, obj):
            with open(os.path.join(d, name + ".json"), "w") as f:
                json.dump(obj, f)

        reasons = {"block": 9000, "moved": 0, "tie": 0, "many_minimizers": 3, "selected": 0}
        put("update_NA12878_fixitfelix", {
            "sample": "NA12878", "update": "fixitfelix", "label": "", "plan": {},
            "arms": {"full": {"wall_s": 20000, "cpu_s": 300000, "steps": steps(12000, 8000)},
                     "gl1seq": gl1(4000, 300000, 9003, dict(reasons, vanish_absent=10, vanish_status=20, vanish_selection=0,
                                                            vanish_tie=30, vanish_footprint=40, vanish_moved=0),
                                   classify_extra={"zone_rule": "vanish", "vanish_reused": {"footprint": 50000, "isolated": 300}}),
                     "leviosam2": {"error": "Traceback (most recent call last):\n  ...\nValueError: boom"},
                     "crossmap_bam": competitor(9000, KINDS, CONC, 0.0051),
                     "crossmap_vcf": {"wall_s": 60, "steps": {"lift": {"wall_s": 50}}, "exactness": {"calls": {"bodies_equal": False, "concordance": CONC}}},
                     "region_remap": competitor(3000, dict(KINDS, mate_fields=0, flags=0), CONC, 0.0002)},
            "calls_accuracy": {"full": {"vs_truth": {"f1": 0.99512, "precision": 0.995, "recall": 0.995}},
                               "gl1seq": {"vs_full": {"f1": 1.0}, "vs_truth": {"f1": 0.99512}},
                               "crossmap_bam": {"vs_full": {"f1": 0.9871}, "vs_truth": {"f1": 0.9850}}}})
        put("update_NA12878_rearrange", {
            "sample": "NA12878", "update": "rearrange", "label": "", "plan": {},
            "arms": {"full": {"wall_s": 21000, "steps": steps(12500, 8500)},
                     "gl1seq.stationary": gl1(22000, 300000, 290000, {"block": 30000, "moved": 260000, "tie": 0, "many_minimizers": 0}),
                     "gl1seq.tie-free": gl1(9000, 300000, 60000, {"block": 30000, "moved": 0, "tie": 30000, "many_minimizers": 0}),
                     "leviosam2": {"skipped": "leviosam2 is not installed"}}})
        put("update_NA12878_major-snv", {
            "sample": "NA12878", "update": "major-snv", "label": "", "plan": {}, "engine": {"version": "gl1seq 4.0.0-alpha.1", "sha256": "ab" * 32},
            "arms": {"full": {"wall_s": 20000, "steps": steps(12000, 8000)},
                     "gl1seq": {"error": "step x failed: merge (exit 3): audit: 1 of 30000 pairs differ", "check_failed": True,
                                "exactness": {"exact": False, "by": "check"}}}})
        put("update_NA12878_major", {
            "sample": "NA12878", "update": "major", "label": "", "plan": {},
            "arms": {"full": {"wall_s": 20500, "steps": steps(12000, 8500)},
                     "gl1seq.stationary": {"planner": "full recomputation", "wall_s": 20500, "exact": True, "dense": True}}})
        for rep, w in ((".rep2", 4100), (".rep3", 3900)):
            put("update_NA12878_fixitfelix" + rep, {
                "sample": "NA12878", "update": "fixitfelix", "label": rep, "plan": {},
                "arms": {"full": {"wall_s": 20000 + (100 if rep == ".rep2" else -50)}, "gl1seq": dict(gl1(w, 300000, 9003, reasons),
                                                                                                       exactness={"exact": True, "by": "digest"})}})
        put("update_NA12878.f0.01_fixitfelix.pilot", {
            "sample": "NA12878.f0.01", "update": "fixitfelix", "label": ".pilot", "plan": {},
            "arms": {"full": {"wall_s": 200}, "gl1seq": gl1(50, 3000, 90, reasons), "leviosam2": {"error": "boom"}}})
        put("pilot", {"fixitfelix": {}, "verdict": {"inexact": [], "problems": ["fixitfelix leviosam2: boom"], "fraction": 0.01}})
        put("smoke", {"cases": 2, "exact": 2})
        put("e9_planner", {"fixitfelix None": {"seconds": 40, "estimate": {"fraction_remap": 0.031, "low": 0.0305, "high": 0.0315}},
                           "rearrange stationary": {"seconds": 41, "estimate": {"fraction_remap": 0.96, "low": 0.95, "high": 0.97}},
                           "rearrange tie-free": {"seconds": 41, "estimate": {"fraction_remap": 0.2, "low": 0.19, "high": 0.21}},
                           "major stationary": {"plan": "full recomputation", "zones_fraction": 0.9}})
        put("e4_threads", {str(t): {"sample": "NA12878.f0.067", "update": "fixitfelix", "label": ".t%d" % t,
                                    "arms": {"full": {"wall_s": 8000 / t ** 0.8}, "gl1seq": gl1(2000 / t ** 0.7, 20000, 600, reasons)}}
                           for t in (4, 8, 12, 16, 20)})
        put("e5_coverage", {str(f): {"sample": "NA12878.f%g" % f, "update": "fixitfelix", "label": "",
                                     "arms": {"full": {"wall_s": 20000 * f}, "gl1seq": gl1(4000 * f, int(300000 * f), 9000, reasons)}}
                            for f in (0.17, 0.5)})
        put("e3_cohort", {"NA12891 fixitfelix": {"sample": "NA12891", "update": "fixitfelix", "label": "",
                                                 "arms": {"full": {"wall_s": 19000}, "gl1seq": gl1(3800, 280000, 8000, reasons)}},
                          "NA12892": {"error": "download failed"}})
        put("e6_successive", {"fixitfelix-a": {"sample": "NA12878", "update": "fixitfelix-a", "label": ".e6",
                                               "arms": {"full": {"wall_s": 20000}, "gl1seq": gl1(3000, 300000, 5000, reasons)}}})
        put("e7_adversarial", {"cases": 3, "exact": 3, "not_exact": 0, "errors": 0,
                               "cases_detail": [{"kind": "repeats", "exact": True, "runs": {"stationary": {"audit": {"pairs": 10, "differing_pairs": 0}}}},
                                                {"kind": "mask", "exact": True, "runs": {
                                                    "none/vanish": {"zone_rule": "vanish", "fraction_remapped": 0.066, "audit": {"pairs": 10, "differing_pairs": 0}},
                                                    "none/block": {"zone_rule": "block", "fraction_remapped": 0.108, "audit": {"pairs": 10, "differing_pairs": 0}}}}]})
        put("original_NA12878", {"map": {"wall_s": 13000, "cpu_s": 250000}, "sidecar": {"wall_s": 300, "cpu_s": 900},
                                 "calls": {"wall_s": 2400, "cpu_s": 40000, "jobs": 125000, "meta": {"tiles": 125000, "called": 125000}},
                                 "control": {"map": {"wall_s": 12000, "cpu_s": 240000},
                                             "compare": {"identical_in_order": True, "sq_equal": True, "rg_equal": True, "records_a": 620000000},
                                             "tiles": {"mean": 250000, "tiles": 12500, "calls": {"wall_s": 2200, "cpu_s": 37000, "jobs": 12500}}}})
        # a subsample's original without the control: no tiling cost, no adjusted speedups
        put("original_NA12878.f0.5", {"map": {"wall_s": 6500}, "calls": {"wall_s": 1300}})
        put("check", {"cpu": "12th Gen Intel(R) Core(TM) i9-12900HK", "cores": 20, "memory_gb": 31.1, "tools": {"samtools": "samtools 1.21"}})
        put("plans", {"fixitfelix": {"export_s": 30, "prep_s": 60, "zones_fraction": 0.004, "coordinate_preserving": True, "order_preserving": True}})
        cls.C = {"work": cls.tmp, "main_sample": "NA12878", "threads": 20, "copy_to_repo": False, "planner_threshold": 0.85,
                 "scaling_update": "fixitfelix", "audit_key": "secret"}
        cls.out = report.build(cls.C)
        with open(os.path.join(d, "V4_RESULTS.md")) as f:
            cls.md = f.read()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_sections(self):
        for h in ("## E1", "Inexact arms against full recomputation", "Why gl1-seq re-maps", "## E9", "## E2", "## E3", "## E4",
                  "## E5", "## E6", "## E7", "## E8", "## Pilot", "what gl1-seq adds", "## Figures"):
            self.assertIn(h, self.md)

    def test_checks_and_audits(self):
        self.assertIn("**NOT EXACT** (a gl1-seq check failed", self.md)
        a = self.out["audits"]
        # E1 fixitfelix and rearrange (2 rules) count once each, with the adversarial cases' runs;
        # replicates and the pilot repeat trials and are left out (E4-E6 here are not update_*.json files)
        self.assertEqual(a["runs"], 1 + 2 + 1 + 2)
        self.assertIn("| mask | 1 | 1 | – | 6.60% | 10.80% |", self.md)
        self.assertGreater(a["vanish"]["audited_pairs"], 0)
        # 5.11.5: no single bound over both classes of audited pairs (they are sampled at different rates)
        self.assertIn("no single bound is drawn from the total", self.md)
        self.assertEqual(a["repeated_runs_left_out"], 2 + 1)
        self.assertIn("engine", self.md.lower())

    def test_values(self):
        self.assertIn("planner: full", self.md)                  # the dense update
        self.assertIn("| fixitfelix | leviosam2 | error |", self.md.replace("NA12878 | ", ""))
        self.assertIn("skipped", self.md)
        self.assertIn("yes (620000000 records)", self.md)        # the control equals the original
        self.assertNotIn("secret", json.dumps(self.out, default=str))  # the audit key stays out
        self.assertNotIn("NA12891 | fixitfelix | full", self.md.split("## E9")[0])  # E1 is the main sample only

    def test_rows(self):
        rows = {(r["update"], r["arm"], r["label"]): r for r in self.out["rows"]}
        g = rows[("fixitfelix", "gl1seq", "")]
        self.assertAlmostEqual(g["speedup"], 5.0)
        self.assertEqual(g["zone_rule"], "vanish")
        self.assertEqual(g["vanish_reused"]["footprint"], 50000)
        self.assertIn("| fixitfelix | gl1seq | vanish |", self.md)
        self.assertEqual(rows[("rearrange", "gl1seq.stationary", "")]["zone_rule"], "block")
        self.assertAlmostEqual(g["aligner_cpu_fraction"], 4000 * 2.5 / (12000 * 9))
        c = rows[("fixitfelix", "crossmap_bam", "")]
        self.assertAlmostEqual(c["calls_identical_of_full"], 9000 / 10000)
        self.assertEqual(c["calls_missed"], 480)
        self.assertEqual(rows[("fixitfelix", "crossmap_vcf", "")]["calls_extra"], 30)
        st = [s for s in self.out["replicate_stats"] if s["arm"] == "gl1seq" and s["update"] == "fixitfelix"][0]
        self.assertEqual(st["n"], 3)
        self.assertTrue(st["all_exact"])
        self.assertIsNotNone(st["speedup"]["low"])
        p = {(x["update"], x["rule"]): x for x in self.out["planner"]}
        self.assertEqual(p[("fixitfelix", "None")]["plan"], "reuse")
        self.assertEqual(p[("rearrange", "stationary")]["plan"], "full")
        ov = self.out["original_overhead"]["NA12878"]
        self.assertAlmostEqual(ov["overhead_fraction"], 13300 / 12000 - 1)
        self.assertEqual(self.out["audits"]["differing_pairs"], 0)

    def test_planner_all_remapped(self):
        # every sampled pair re-mapped: the estimate's upper bound is a rounding step below 1, and a
        # measured share of exactly 1 is still covered
        rows = [{"kind": "gl1seq", "label": "", "sample": "S", "main_sample": "S", "update": "u", "arm": "gl1seq.stationary",
                 "fraction_remapped": 1.0, "wall_s": 100.0},
                {"kind": "full", "label": "", "sample": "S", "update": "u", "arm": "full", "wall_s": 90.0}]
        e9 = {"u stationary": {"seconds": 1.0, "estimate": {"fraction_remap": 1.0, "low": 0.99996, "high": 0.9999999999999999}}}
        p = report.planner_view(rows, e9, 0.85)[0]
        self.assertTrue(p["covered"])
        self.assertEqual(p["plan"], "full")

    def test_tiling_control(self):
        tc = self.out["tiling_control"]
        self.assertEqual(set(tc), {"NA12878"})
        self.assertEqual(tc["NA12878"]["cost_s"], 200)
        self.assertEqual(tc["NA12878"]["tiles"], 125000)
        rows = {(r["sample"], r["update"], r["arm"], r["label"]): r for r in self.out["rows"]}
        g = rows[("NA12878", "fixitfelix", "gl1seq", "")]
        self.assertAlmostEqual(g["speedup_coarse_full"], (20000 - 200) / 4000)
        self.assertIn("5.00× (4.95×)", self.md)
        self.assertNotIn("speedup_coarse_full", rows[("NA12878", "major", "gl1seq.stationary", "")])   # dense: no adjustment
        self.assertNotIn("speedup_coarse_full", rows[("NA12878.f0.01", "fixitfelix", "gl1seq", ".pilot")])   # no control for it
        self.assertNotIn("speedup_coarse_full", rows[("NA12878", "fixitfelix", "full", "")])
        st = [s for s in self.out["replicate_stats"] if s["arm"] == "gl1seq" and s["update"] == "fixitfelix"][0]
        self.assertAlmostEqual(st["speedup_coarse_full"], (20000 - 200) / 4000)
        self.assertIn("## Calling tiles: the tiling control", self.md)
        self.assertIn("| NA12878 | 125000 × 25 kb | 40.0 min | 12500 × 250 kb | 36.7 min | 3.3 min (9.1%) | 50.0 min |", self.md)
        self.assertEqual(report.fmt_s(-90), "−1.5 min")

    def test_figures(self):
        made = {x["file"] for x in self.out["figures"]}
        for f in ("e1_wall", "e1_steps", "e1_remapped", "e1_misplaced", "e1_calls", "e1_f1_truth", "e2_speedup", "e4_threads",
                  "e5_coverage", "e9_planner", "e6_successive", "e3_cohort"):
            self.assertIn("figures/%s.svg" % f, made)
        for f in made:
            with open(os.path.join(self.tmp, "results", f)) as fh:
                doc = xml.dom.minidom.parseString(fh.read())       # well-formed
            self.assertEqual(doc.documentElement.tagName, "svg")

    def test_empty(self):
        # a campaign with nothing done yet still gets a report
        tmp = tempfile.mkdtemp(prefix="gsq-v4-empty-")
        try:
            o = report.build({"work": tmp, "main_sample": "X", "copy_to_repo": False})
            self.assertEqual(o["figures"], [])
            self.assertTrue(os.path.exists(os.path.join(tmp, "results", "V4_RESULTS.md")))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_number_formats(self):
        self.assertEqual(figures.fmt_pct(0.00001234), "0.001%")
        self.assertEqual(figures.fmt_pct(0.5), "50%")
        self.assertEqual(figures.time_unit(100), (1.0, "seconds"))
        self.assertEqual(figures.time_unit(3600 * 5)[1], "hours")
        top, step = figures.nice_max(7.3)
        self.assertGreaterEqual(top, 7.3)
        self.assertAlmostEqual(top / step, round(top / step))


if __name__ == "__main__":
    unittest.main()
