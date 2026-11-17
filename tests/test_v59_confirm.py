"""5.9: full recomputation run once more when a gl1-seq arm is not exact against it
(bench/v4/campaign.py confirm_full), with the arm, the digests and the comparisons stood in for:
the second run's digests against the first run's, diff-reads between the two runs only when their
BAMs differ, each inexact arm compared with the second run, a finished confirmation reused on
resume, and a failure recorded rather than raised."""
import json
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import campaign  # noqa: E402
from runner import StepError  # noqa: E402


class FakeX:
    def __init__(self):
        self.C = {}
        self.settled = []

    def settle(self, inputs):
        self.settled.append(list(inputs))
        return {"dropped_caches": False}


class Confirm(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="gsq-v59-confirm-")
        self.W = os.path.join(self.tmp, "NA12878", "rearrange")
        os.makedirs(self.W)
        self.full_dig = os.path.join(self.W, "full.digest.json")
        with open(self.full_dig, "w") as f:
            json.dump({"bam": {"ordered": "aa", "records": 10}, "vcf": {"body": "v", "header": "h"}}, f)
        self.calls = []
        self.saved = {}
        A, EV = campaign.A, campaign.EV
        self.orig = (A.arm_full, A.arm_gl1seq, EV.digests, EV.diff_reads, EV.exactness)
        second = {"bam": {"ordered": "bb", "records": 11}, "vcf": {"body": "v", "header": "h"}}
        self.exact = {}          # tag -> the comparison's verdict (default exact)

        def arm_full(X, sample, r1, r2, U, W, label):
            self.calls.append(("arm_full", W, label))
            return {"map": {"wall_s": 100.0, "cpu_s": 1000.0}, "calls": {"wall_s": 10.0, "cpu_s": 50.0}}

        def arm_gl1seq(X, sample, U, W, old, rule, label="", zone=None, variant=""):
            self.calls.append(("arm_gl1seq", W, rule, label))
            return {"remap": {"wall_s": 30.0, "cpu_s": 300.0}}

        def digests(X, step, bam, vcf, out):
            self.calls.append(("digests", bam, vcf))
            if bam.endswith("full.bam"):
                return self.second if hasattr(self, "second") else second
            second_run = os.sep + "confirm" + os.sep in bam
            return {"bam": {"ordered": "arm-" + ("2" if second_run and getattr(self, "arm_changes", False) else "1")},
                    "vcf": {"body": "v"}}

        def diff_reads(X, step, a, b, W, tag):
            self.calls.append(("diff_reads", a, b, tag))
            return {"reads_differing": 7}

        def exactness(X, step, full_bam, bam, full_vcf, vcf, W, tag, full_digests=None):
            self.calls.append(("exactness", full_bam, bam, tag))
            return {"exact": self.exact.get(tag, True), "by": "comparison"}

        A.arm_full, A.arm_gl1seq, EV.digests, EV.diff_reads, EV.exactness = arm_full, arm_gl1seq, digests, diff_reads, exactness

    def tearDown(self):
        A, EV = campaign.A, campaign.EV
        A.arm_full, A.arm_gl1seq, EV.digests, EV.diff_reads, EV.exactness = self.orig
        shutil.rmtree(self.tmp, ignore_errors=True)

    def run_confirm(self, prev=None):
        res = {"arms": {"gl1seq.tie-free": {"exactness": {"exact": False}}}}
        old = {"r1": "r1.fq", "r2": "r2.fq", "bam": "old.bam"}
        out = campaign.confirm_full(FakeX(), "NA12878", old, {"name": "rearrange"}, self.W, "", res, ["gl1seq.tie-free"],
                                    os.path.join(self.W, "full.bam"), self.full_dig, prev)
        return out, res

    def test_runs_again_and_compares(self):
        out, res = self.run_confirm()
        self.assertTrue(out["done"])
        self.assertEqual(self.calls[0], ("arm_full", os.path.join(self.W, "confirm"), ".confirm"))
        self.assertFalse(out["bam_same_as_first"])
        self.assertTrue(out["vcf_same_as_first"])
        self.assertEqual(out["records"], (10, 11))
        self.assertEqual(out["reads_vs_first"], {"reads_differing": 7})
        ex = [c for c in self.calls if c[0] == "exactness"]
        self.assertEqual(ex, [("exactness", os.path.join(self.W, "confirm", "full.bam"), os.path.join(self.W, "gl1seq.tie-free.bam"),
                               "gl1seq.tie-free")])
        self.assertEqual(res["arms"]["gl1seq.tie-free"]["exactness_vs_confirm"], {"exact": True, "by": "comparison"})
        self.assertEqual(res["arms"]["gl1seq.tie-free"]["exactness"], {"exact": False})   # the first run's verdict stays

    def test_no_rerun_when_the_second_full_run_agrees_with_the_arm(self):
        out, _ = self.run_confirm()
        self.assertNotIn("arms_again", out)
        self.assertFalse([c for c in self.calls if c[0] == "arm_gl1seq"])

    def test_arm_runs_again_when_it_differs_from_both(self):
        self.second = {"bam": {"ordered": "aa", "records": 10}, "vcf": {"body": "v", "header": "h"}}
        self.exact = {"gl1seq.tie-free": False}           # against the second full run
        out, res = self.run_confirm()
        self.assertTrue(out["bam_same_as_first"])
        self.assertIn(("arm_gl1seq", os.path.join(self.W, "confirm"), "tie-free", ".confirm"), self.calls)
        ag = out["arms_again"]["gl1seq.tie-free"]
        self.assertTrue(ag["exact"])                      # the arm's second run equals the first full run
        self.assertTrue(ag["same_as_first_arm_run"])
        ex = [c for c in self.calls if c[0] == "exactness" and c[3] == "gl1seq.tie-free.again"]
        self.assertEqual(ex, [("exactness", os.path.join(self.W, "full.bam"), os.path.join(self.W, "confirm", "gl1seq.tie-free.bam"),
                               "gl1seq.tie-free.again")])
        self.assertIs(res["arms"]["gl1seq.tie-free"]["exactness_again"], ag)

    def test_arm_not_reproducible(self):
        self.exact = {"gl1seq.tie-free": False}
        self.arm_changes = True
        out, _ = self.run_confirm()
        self.assertFalse(out["arms_again"]["gl1seq.tie-free"]["same_as_first_arm_run"])

    def touch(self, *paths):
        for p in paths:
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w") as f:
                f.write("x")

    def test_cleanup_when_the_difference_does_not_come_back(self):
        arm1, full2 = os.path.join(self.W, "gl1seq.tie-free.bam"), os.path.join(self.W, "confirm", "full.bam")
        self.touch(arm1, full2)
        out, _ = self.run_confirm()                       # the arm equals the second full run
        self.assertEqual(out["reproduced"], [])
        self.assertFalse(os.path.exists(arm1) or os.path.exists(full2))

    def test_cleanup_keeps_a_difference_that_comes_back(self):
        self.second = {"bam": {"ordered": "aa", "records": 10}, "vcf": {"body": "v", "header": "h"}}
        self.exact = {"gl1seq.tie-free": False, "gl1seq.tie-free.again": False}
        arm1, full2 = os.path.join(self.W, "gl1seq.tie-free.bam"), os.path.join(self.W, "confirm", "full.bam")
        arm2 = os.path.join(self.W, "confirm", "gl1seq.tie-free.bam")
        self.touch(arm1, full2, arm2)
        out, res = self.run_confirm()
        self.assertEqual(out["reproduced"], ["gl1seq.tie-free"])
        self.assertTrue(os.path.exists(arm1))             # kept for a look, with the first full run's
        self.assertFalse(os.path.exists(full2) or os.path.exists(arm2))
        self.assertTrue(campaign.difference_reproduced(out, "gl1seq.tie-free"))
        self.assertTrue(campaign.difference_reproduced(None, "gl1seq.tie-free"))

    def test_same_bam_no_diff_reads(self):
        self.second = {"bam": {"ordered": "aa", "records": 10}, "vcf": {"body": "v", "header": "h"}}
        out, _ = self.run_confirm()
        self.assertTrue(out["bam_same_as_first"])
        self.assertNotIn("reads_vs_first", out)
        self.assertFalse([c for c in self.calls if c[0] == "diff_reads"])

    def test_resume_reuses_a_finished_confirmation(self):
        prev = {"done": True, "arms": {"gl1seq.tie-free": {"exact": False, "by": "comparison"}}, "bam_same_as_first": True}
        out, res = self.run_confirm(prev)
        self.assertIs(out, prev)
        self.assertEqual(self.calls, [])
        self.assertEqual(res["arms"]["gl1seq.tie-free"]["exactness_vs_confirm"], {"exact": False, "by": "comparison"})

    def test_failure_is_recorded(self):
        def boom(*a, **k):
            raise StepError("step x failed: minimap2 (exit 1)")
        campaign.A.arm_full = boom
        out, res = self.run_confirm()
        self.assertIn("minimap2 (exit 1)", out["error"])
        self.assertNotIn("done", out)
        self.assertNotIn("exactness_vs_confirm", res["arms"]["gl1seq.tie-free"])


class Inexact(unittest.TestCase):
    def test_which_arms(self):
        res = {"arms": {"full": {"wall_s": 1}, "gl1seq": {"exactness": {"exact": True}},
                        "gl1seq.stationary": {"exactness": {"exact": False}},
                        "gl1seq.tie-free": {"error": "boom"},
                        "gl1seq.x": {"dense": True, "exact": True},
                        "gl1seq.y": {"check_failed": True, "error": "audit", "exactness": {"exact": False, "by": "check"}}}}
        self.assertEqual(campaign.gl1seq_inexact(res), ["gl1seq.stationary", "gl1seq.y"])


if __name__ == "__main__":
    unittest.main()
