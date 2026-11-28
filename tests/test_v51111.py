"""5.11.11: what made two gl1-seq runs of campaign v60 inexact cannot happen again unnoticed.

In E12 (the rearrangement on the 5x subsample) samtools sort met temporary files of the same name,
left by an earlier attempt of the same step whose sort the runner had stopped when its merge failed;
it could not create its own, said "failed to create" on standard error, went on to merge files of
those names and exited 0. Two arms lost 128 and 64 of their re-mapped records. Now every sort gets a new folder
(Ctx.tmp), a sort that reports that failure fails its step whatever its exit status
(runner.silent_failure), and the gl1-seq arm checks that merge took every record tag passed to the
sort (_remap_pipeline's records check). The confirmation that followed removed the outputs E12's
second step needed; an exact second run of a chain's first step is now kept and the chain goes on
from it. No external program is needed: a stand-in samtools says what the real one said."""
import json
import os
import shutil
import stat
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import arms as A  # noqa: E402
import runner  # noqa: E402


def v4_campaign():
    """bench/v4/campaign.py by its path (bench/home has a campaign.py too)."""
    import importlib.util
    if "gsq_v4_campaign" not in sys.modules:
        spec = importlib.util.spec_from_file_location("gsq_v4_campaign", os.path.join(ROOT, "bench", "v4", "campaign.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["gsq_v4_campaign"] = m
        spec.loader.exec_module(m)
    return sys.modules["gsq_v4_campaign"]

# what samtools 1.21 wrote in v60 (logs/NA12878.f0.17_rearrange.e12_gl1seq.tie-free_...3.sort.err)
V60_SORT_ERR = (
    '[E::hts_open_format] Failed to open file "/s/v60/NA12878.f0.17.rearrange.e12.gl1seq.tie-free.0000.bam" : File exists\n'
    'samtools sort: failed to create "/s/v60/NA12878.f0.17.rearrange.e12.gl1seq.tie-free.0000.bam": File exists\n'
    '[bam_sort_core] merging from 2 files and 32 in-memory blocks...\n')


def fake_samtools(d: str) -> str:
    """A program named samtools: `sort` copies its input to -o (or standard output) and, when the
    environment says so, writes v60's message and exits 0, as samtools did."""
    p = os.path.join(d, "samtools")
    with open(p, "w") as f:
        f.write("#!/bin/sh\n"
                "if [ \"$1\" = sort ] && [ -n \"$GSQ_FAKE_SORT_ERR\" ]; then cat \"$GSQ_FAKE_SORT_ERR\" >&2; fi\n"
                "out=-\n"
                "while [ $# -gt 0 ]; do if [ \"$1\" = -o ]; then out=$2; fi; shift; done\n"
                "if [ \"$out\" = - ]; then cat; else cat > \"$out\"; fi\n"
                "exit 0\n")
    os.chmod(p, os.stat(p).st_mode | stat.S_IXUSR)
    return p


class FreshScratch(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="gsq-51111-")
        self.root = os.path.join(self.d, "sorttmp", "v60")
        self.X = types.SimpleNamespace(C={"sort_tmp": self.root})

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def tmp(self, label):
        return A.Ctx.tmp(self.X, label)

    def test_every_attempt_sorts_in_a_new_empty_folder(self):
        label = "NA12878.f0.17.rearrange.e12.gl1seq.stationary"
        first = self.tmp(label)
        folder = os.path.dirname(first)
        self.assertEqual(os.path.dirname(folder), self.root)
        self.assertTrue(os.path.basename(folder).startswith(label + ".attempt-"))
        self.assertEqual(os.listdir(folder), [])
        # the attempt is cut off with its temporary files in place
        for i in range(4):
            with open("%s.%04d.bam" % (first, i), "wb") as f:
                f.write(b"old block")
        second = self.tmp(label)
        self.assertNotEqual(second, first)
        self.assertFalse(os.path.exists(folder), "the interrupted attempt's files are removed")
        self.assertEqual(os.listdir(os.path.dirname(second)), [])

    def test_files_left_by_earlier_versions_go_and_other_labels_stay(self):
        os.makedirs(self.root)
        label = "S.rearrange.e12.gl1seq.tie-free"
        legacy = [os.path.join(self.root, "%s.%04d.bam" % (label, i)) for i in range(2)]
        other_file = os.path.join(self.root, "S.rearrange.e12.gl1seq.tie-free.audit.0000.bam")
        other_dir = os.path.join(self.root, "S.rearrange.e12.gl1seq.tie-free.audit.attempt-abc123")
        longer = os.path.join(self.root, label + ".attempt-abc.more")      # not an attempt folder of this label
        for p in legacy + [other_file]:
            with open(p, "wb") as f:
                f.write(b"x")
        os.makedirs(other_dir)
        os.makedirs(longer)
        self.tmp(label)
        for p in legacy:
            self.assertFalse(os.path.exists(p))
        for p in (other_file, other_dir, longer):
            self.assertTrue(os.path.exists(p), p)

    def test_chunks_of_one_step_do_not_disturb_each_other(self):
        # CrossMap's and AirLift's chunks are sorted at the same time, each with its own label
        a = self.tmp("S.cm.0000")
        b = self.tmp("S.cm.0001")
        self.assertTrue(os.path.isdir(os.path.dirname(a)))
        self.assertTrue(os.path.isdir(os.path.dirname(b)))


class SilentSortFailure(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="gsq-51111-")
        self.st = fake_samtools(self.d)
        self.err = os.path.join(self.d, "v60.err")
        with open(self.err, "w") as f:
            f.write(V60_SORT_ERR)
        self.inp = os.path.join(self.d, "in.sam")
        with open(self.inp, "w") as f:
            f.write("r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tFFFF\n")

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def runner_(self, failing: bool) -> runner.Runner:
        env = dict(os.environ)
        if failing:
            env["GSQ_FAKE_SORT_ERR"] = self.err
        else:
            env.pop("GSQ_FAKE_SORT_ERR", None)
        return runner.Runner(os.path.join(self.d, "state"), os.path.join(self.d, "logs"), env=env, stall_s=0)

    def procs(self, out):
        return [runner.Proc("cat", ["cat", self.inp], stdout="next"),
                runner.Proc("sort", [self.st, "sort", "-@", "2", "-m", "100M", "-T", os.path.join(self.d, "p"), "-o", out, "-"],
                            stdin="prev")]

    def test_the_message_is_recognized(self):
        p = runner.Proc("sort", [self.st, "sort", "-T", "x", "-u", "-o", "-", "-"])
        self.assertIn("could not create a temporary file", runner.silent_failure(p, V60_SORT_ERR.encode()))
        self.assertIsNone(runner.silent_failure(p, b"[bam_sort_core] merging from 0 files and 32 in-memory blocks...\n"))
        # another program, or another samtools command, is not judged by it
        self.assertIsNone(runner.silent_failure(runner.Proc("view", [self.st, "view", "-b"]), V60_SORT_ERR.encode()))
        self.assertIsNone(runner.silent_failure(runner.Proc("gl1seq", ["gl1seq", "merge"]), V60_SORT_ERR.encode()))

    def test_a_pipeline_whose_sort_reported_it_fails_and_leaves_no_marker(self):
        R = self.runner_(failing=True)
        out = os.path.join(self.d, "o.sam")
        with self.assertRaises(runner.StepError) as cm:
            R.pipeline("e12 gl1seq.tie-free classify+map+merge+calls", self.procs(out), [out])
        self.assertIn("exited 0 after it could not create a temporary file", str(cm.exception))
        self.assertIsNone(R.done("e12 gl1seq.tie-free classify+map+merge+calls"))

    def test_a_clean_sort_passes(self):
        R = self.runner_(failing=False)
        out = os.path.join(self.d, "o.sam")
        rec = R.pipeline("clean", self.procs(out), [out])
        self.assertEqual(rec["step"], "clean")
        self.assertIsNotNone(R.done("clean", [out]))

    def test_a_pool_job_whose_sort_reported_it_fails(self):
        R = self.runner_(failing=True)
        outs = [os.path.join(self.d, "c%04d.sam" % i) for i in range(2)]
        with self.assertRaises(runner.StepError):
            R.parallel("crossmap lift", [self.procs(o) for o in outs], 2, outputs=outs)
        self.assertIsNone(R.done("crossmap lift"))


class StepCheck(unittest.TestCase):
    def test_a_failed_check_leaves_the_step_undone(self):
        with tempfile.TemporaryDirectory() as d:
            R = runner.Runner(os.path.join(d, "state"), os.path.join(d, "logs"), stall_s=0)

            def bad():
                raise runner.StepError("counts disagree")
            with self.assertRaises(runner.StepError):
                R.pipeline("checked", [runner.Proc("true", ["true"])], check=bad)
            self.assertIsNone(R.done("checked"))
            rec = R.pipeline("checked", [runner.Proc("true", ["true"])], check=lambda: {"tag_records": 4, "merge_records": 4})
            self.assertEqual(rec["check"], {"tag_records": 4, "merge_records": 4})
            self.assertEqual(R.done("checked")["check"]["merge_records"], 4)


class RecordsCheck(unittest.TestCase):
    """_remap_pipeline hands Runner.pipeline a check of tag's count against merge's; the reports of
    v60's E12 stationary arm (records lost) and of its confirmation (exact) decide it."""

    def run_remap(self, d, tag_records, remapped, audited):
        W = os.path.join(d, "w")
        os.makedirs(W)
        seen = {}

        class R:
            def done(self_, step, outputs=()):
                return None

            def pipeline(self_, step, procs, outputs=(), meta=None, force=False, side=None, check=None):
                with open(os.path.join(W, "gl1seq.stationary.classify", "tag.json"), "w") as f:
                    json.dump({"format": "gl1seq-tag/1", "records": tag_records}, f)
                with open(os.path.join(W, "gl1seq.stationary.merge.json"), "w") as f:
                    json.dump({"format": "gl1seq-merge/1", "remapped_records": remapped, "audit_records": audited}, f)
                seen["sort"] = [p.argv for p in procs if p.name == "sort"][0]
                return {"step": step, "check": check()}

        X = types.SimpleNamespace(C={"work": d, "sort_tmp": os.path.join(d, "sorttmp")}, R=R(), merge_threads=2, engine_threads=2)
        X.eng = lambda *a: ["gl1seq"] + [str(x) for x in a]
        X.mm2 = "minimap2"
        X.mmi = lambda fa: fa + ".mmi"
        X.mm2_cmd = lambda exe, index, r1, r2, sample: [exe, index, r1, r2]
        X.tmp = lambda label: A.Ctx.tmp(X, label)
        X.sort_threads, X.sort_mem = 2, "100M"
        X.st = lambda *a: ["samtools"] + [str(x) for x in a]
        X.sort_cmd = lambda out, tmp, index=True, uncompressed=False: A.Ctx.sort_cmd(X, out, tmp, index, uncompressed)
        old = {"bam": "old.bam", "names": "old.names", "r1": "r1.fq", "r2": "r2.fq"}
        rec = A._remap_pipeline(X, "NA12878.f0.17 rearrange.e12 gl1seq.stationary classify+map+merge+calls", "NA12878.f0.17",
                                {"name": "rearrange", "new_reference": "new.fa"}, W, "gl1seq.stationary", [], old, ".e12")
        return rec, seen

    def test_v60_e12_lost_records_fail_the_step(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(runner.StepError) as cm:
                self.run_remap(d, 69278294, 69242319, 35847)
            self.assertIn("128 records lost between them", str(cm.exception))

    def test_the_confirmation_passes(self):
        with tempfile.TemporaryDirectory() as d:
            rec, seen = self.run_remap(d, 69278294, 69242447, 35847)
            self.assertEqual(rec["check"], {"tag_records": 69278294, "merge_records": 69278294})
            # the sort's prefix lies in a new folder of its own
            prefix = seen["sort"][seen["sort"].index("-T") + 1]
            self.assertTrue(os.path.basename(os.path.dirname(prefix)).startswith(
                "NA12878.f0.17.rearrange.e12.gl1seq.stationary.attempt-"))


class ChainGoesOn(unittest.TestCase):
    """In v60 E12's second step (a move after a move) never ran: its first step's arms were not exact
    at first, the confirmation removed their outputs, and their exact second runs' outputs went too.
    5.11.11 keeps an exact second run of a chain's first step and starts the next step from it."""

    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="gsq-51111-")
        self.W0 = os.path.join(self.d, "rearrange.e12")
        self.CW = os.path.join(self.W0, "confirm")
        os.makedirs(self.CW)
        self.CA = v4_campaign()

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def touch(self, *paths):
        for p in paths:
            with open(p, "wb") as f:
                f.write(b"x")

    def outputs(self, d, k):
        return [os.path.join(d, k + x) for x in (".bam", ".bam.bai", ".bam.gord")]

    def test_cleanup_keeps_an_exact_second_run_for_a_chain(self):
        X = types.SimpleNamespace(C={})
        k, j = "gl1seq.stationary", "gl1seq.tie-free"
        self.touch(*self.outputs(self.W0, k), *self.outputs(self.CW, k), *self.outputs(self.W0, j), *self.outputs(self.CW, j))
        self.touch(os.path.join(self.CW, "full.bam"), os.path.join(self.CW, "full.bam.bai"))
        out = {"arms_again": {k: {"exact": True}, j: {"exact": False}}, "reproduced": [j]}
        self.CA.confirm_cleanup(X, self.W0, self.CW, out, [k, j], keep_again=True)
        self.assertFalse(os.path.exists(os.path.join(self.CW, "full.bam")))
        for p in self.outputs(self.CW, k):
            self.assertTrue(os.path.exists(p), "the exact second run stays for the next step")
        for p in self.outputs(self.W0, k):
            self.assertFalse(os.path.exists(p), "the inexact first run goes")
        for p in self.outputs(self.CW, j):
            self.assertFalse(os.path.exists(p), "a second run that differs too is not a chain's source")
        for p in self.outputs(self.W0, j):
            self.assertTrue(os.path.exists(p), "a difference that came back keeps the first run")

    def test_cleanup_without_a_chain_removes_both_runs(self):
        X = types.SimpleNamespace(C={})
        k = "gl1seq.stationary"
        self.touch(*self.outputs(self.W0, k), *self.outputs(self.CW, k))
        self.CA.confirm_cleanup(X, self.W0, self.CW, {"arms_again": {k: {"exact": True}}, "reproduced": []}, [k])
        for p in self.outputs(self.W0, k) + self.outputs(self.CW, k):
            self.assertFalse(os.path.exists(p))

    def test_chain_source(self):
        k = "gl1seq.tie-free"
        cs = self.CA.chain_source
        self.assertIsNone(cs(self.W0, k, {"exactness": {"exact": True}}))          # nothing left
        self.touch(os.path.join(self.CW, k + ".bam"))
        self.assertEqual(cs(self.W0, k, {"exactness": {"exact": False}, "exactness_again": {"exact": True}}), self.CW)
        self.assertIsNone(cs(self.W0, k, {"exactness": {"exact": False}, "exactness_again": {"exact": False}}))
        self.assertIsNone(cs(self.W0, k, {"error": "step failed"}))
        self.touch(os.path.join(self.W0, k + ".bam"))
        self.assertEqual(cs(self.W0, k, {"exactness": {"exact": True}}), self.W0)


if __name__ == "__main__":
    unittest.main()
