"""5.9's report additions (bench/v4/report.py): a gl1-seq arm that is not exact shown in detail (the
checks that failed, the record counts, the first difference, diff-reads' counts and first reads),
full recomputation run again where an arm was not exact (its BAM and VCF against the first run's,
the arms against the second run), and full recomputation's replicates checked against each other
by their digests (the aligner's own reproducibility)."""
import json
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import report  # noqa: E402


def gl1(wall, exactness):
    return {"wall_s": wall, "cpu_s": wall * 8, "peak_tree_mb": 3000,
            "steps": {"remap": {"wall_s": wall * 0.8}, "calls": {"wall_s": wall * 0.2}},
            "classify": {"pairs": 1000, "to_remap": 500, "by_reason": {"moved": 500}},
            "merge": {"audit": {"pairs": 10, "differing_pairs": 0}},
            "exactness": exactness}


DIG_A = {"bam": {"ordered": "aa", "multiset": "am", "records": 100}, "vcf": {"body": "va", "header": "ha"}}
DIG_B = {"bam": {"ordered": "bb", "multiset": "bm", "records": 101}, "vcf": {"body": "va", "header": "ha"}}


class V59Report(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-v59-report-")
        d = os.path.join(cls.tmp, "results")
        os.makedirs(d)

        def put(name, obj):
            with open(os.path.join(d, name + ".json"), "w") as f:
                json.dump(obj, f)

        inexact = {"exact": False, "by": "comparison", "alignments_identical_in_order": False, "alignment_multisets_equal": False,
                   "alignment_records": 761718431, "alignment_records_arm": 761718891, "sq_equal": True, "rg_equal": True,
                   "alignment_first_difference": {"record": 1, "a": {"name": "A00217:77:X", "flag": 65, "tid": 0, "pos": 9994},
                                                  "b": {"name": "A00296:43:Y", "flag": 65, "tid": 0, "pos": 9992}},
                   "calls_equal_every_field": True, "call_headers_equal": True, "index_equals_samtools": True,
                   "reads": {"reads": 379067602, "reads_differing": 412, "reads_only_a": 0, "reads_only_b": 0,
                             "records_only_a": 1210, "records_only_b": 1670, "examples": ["A00296:43:Y", "A00217:77:X", "R3"]}}
        put("update_NA12878_rearrange", {
            "sample": "NA12878", "update": "rearrange", "label": "", "plan": {},
            "arms": {"full": {"wall_s": 16000, "digests": DIG_A},
                     "gl1seq.tie-free": dict(gl1(14000, inexact), exactness_vs_confirm={"exact": True, "by": "comparison"})},
            "full_confirm": {"done": True, "full": {"wall_s": 16100}, "bam_same_as_first": False, "vcf_same_as_first": True,
                             "records": [761718431, 761718891],
                             "reads_vs_first": {"reads_differing": 412},
                             "arms": {"gl1seq.tie-free": {"exact": True, "by": "comparison"}},
                             "arms_again": {"gl1seq.tie-free": {"exact": True, "same_as_first_arm_run": True}},
                             "reproduced": []}})
        # the full arm of fixitfelix twice (E2's replicate_full_update): different digests
        put("update_NA12878_fixitfelix", {
            "sample": "NA12878", "update": "fixitfelix", "label": "", "plan": {},
            "arms": {"full": {"wall_s": 16000, "digests": DIG_A}, "gl1seq": gl1(2000, {"exact": True, "by": "comparison"})}})
        put("update_NA12878_fixitfelix.rep2", {
            "sample": "NA12878", "update": "fixitfelix", "label": ".rep2", "plan": {},
            "arms": {"full": {"wall_s": 16050, "digests": DIG_B}, "gl1seq": gl1(2010, {"exact": True, "by": "digest"})}})
        # and the full arm of a third update twice with the same digests
        for lab in ("", ".rep2"):
            put("update_NA12878_snvs" + lab, {
                "sample": "NA12878", "update": "snvs", "label": lab, "plan": {},
                "arms": {"full": {"wall_s": 16000, "digests": DIG_A}, "gl1seq": gl1(1500, {"exact": True, "by": "comparison"})}})
        cls.C = {"work": cls.tmp, "main_sample": "NA12878", "threads": 20, "copy_to_repo": False}
        cls.out = report.build(cls.C)
        with open(os.path.join(d, "V4_RESULTS.md")) as f:
            cls.md = f.read()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_inexact_arm_in_detail(self):
        self.assertIn("### gl1-seq arms that are not exact, in detail (E1)", self.md)
        line = [l for l in self.md.splitlines() if l.startswith("| rearrange | gl1seq.tie-free | records in order")]
        self.assertEqual(len(line), 1, self.md)
        l = line[0]
        self.assertIn("record multiset", l)
        self.assertNotIn("calls", l.split("|")[3])                  # the calls were equal
        self.assertIn("761718431 / 761718891", l)
        self.assertIn("record 1: A00217:77:X 0:9994; A00296:43:Y 0:9992", l)
        self.assertIn("| 412 | 0 / 0 | 1210 / 1670 | A00296:43:Y, A00217:77:X, R3 |", l)

    def test_confirmation_run(self):
        self.assertIn("### Full recomputation run again where a gl1-seq arm was not exact", self.md)
        line = [l for l in self.md.splitlines() if l.startswith("| rearrange |") and "761718431 / 761718891" in l and "yes" in l]
        self.assertEqual(len(line), 1, self.md)
        self.assertIn("| no | yes |", line[0])
        self.assertIn("gl1seq.tie-free exact", line[0])
        self.assertIn("| gl1seq.tie-free exact; the same | none |", line[0])
        self.assertIn("| 412 |", line[0])
        rows = {(r["update"], r["arm"], r["label"]): r for r in self.out["rows"]}
        self.assertIs(rows[("rearrange", "gl1seq.tie-free", "")]["exact_vs_confirm"], True)

    def test_e1_verdict_names_the_run_that_did_not_reproduce(self):
        self.assertIn("NOT EXACT vs full run 1; exact vs run 2 (run 1 did not reproduce)", self.md)

    def test_full_replicates_by_digest(self):
        st = {(s["update"], s["arm"]): s for s in self.out["replicate_stats"]}
        self.assertIs(st[("fixitfelix", "full")]["all_exact"], False)  # two runs, two digests
        self.assertIs(st[("snvs", "full")]["all_exact"], True)
        self.assertNotIn("all_exact", st[("rearrange", "full")])      # one run: nothing to compare
        self.assertIn("the aligner's own reproducibility", self.md)


if __name__ == "__main__":
    unittest.main()
