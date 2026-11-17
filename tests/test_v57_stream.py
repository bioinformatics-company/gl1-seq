"""5.7: the streamed calls' loop (bench/v4/arms.py StreamCalls) on announcements written by hand: the
call plan of each newly announced run of sequences, the calls submitted at the final announcement
(also when it only repeats the last sequence, as when every sequence closes at the unmapped tail), and
a merge that ends without its final announcement fails the step instead of waiting. engine/tests/
stream_calls.py runs the real merge, call plan and calls against full recomputation."""
import json
import os
import shutil
import sys
import tempfile
import threading
import time
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import arms  # noqa: E402
from runner import StepError  # noqa: E402

TILES = [("a", 0, 10), ("a", 10, 20), ("a", 20, 30), ("b", 0, 10), ("c", 0, 10), ("c", 10, 20)]


class FakeX:
    def __init__(self):
        self.C = {"stream_calls_poll_s": 0.001, "stream_calls_nice": 0}
        self.call_jobs = 4

    def tile_list(self, path):
        return list(TILES)


class Recorder(arms.StreamCalls):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.calls = []

    def _plan(self, a, b):
        self.calls.append(("plan", a, b))
        lo = self.first[self.order[a]]
        hi = self.first[self.order[b + 1]] if b + 1 < len(self.order) else len(self.tiles)
        return list(range(lo, hi))

    def _submit(self, tiles, bam, per):
        self.calls.append(("submit", tuple(tiles), os.path.basename(bam)))


class TestLoop(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.ready = os.path.join(self.d, "ready")
        os.makedirs(self.ready)
        self.plan = os.path.join(self.d, "plan.json")
        with open(self.plan, "w") as f:
            json.dump({"sequences": [{"name": "a"}, {"name": "b"}, {"name": "c"}]}, f)

    def tearDown(self):
        shutil.rmtree(self.d)

    def sc(self):
        s = Recorder(FakeX(), "step", self.ready, self.plan, "old.tiles", "new.tiles", "ref.fa",
                     os.path.join(self.d, "parts"), os.path.join(self.d, "callplan.tsv"))
        s.start(dict(os.environ), 60)
        return s

    def announce(self, through, bam, final=False):
        st = {"through": through, "bam": bam, "bytes": 1}
        if final:
            st["final"] = True
        p = os.path.join(self.ready, "ready.json")
        with open(p + ".tmp", "w") as f:
            json.dump(st, f)
        os.replace(p + ".tmp", p)

    def wait_for(self, s, call, timeout=10.0):
        t0 = time.time()
        while call not in s.calls:
            self.assertLess(time.time() - t0, timeout, "the loop never made %s (made %s)" % (call, s.calls))
            time.sleep(0.002)

    def finish(self, s, ok=True, timeout=10.0):
        out = {}

        def run():
            try:
                out["res"] = s.finish(ok)
            except StepError as e:
                out["err"] = str(e)
        t = threading.Thread(target=run, daemon=True)
        t.start()
        t.join(timeout)
        self.assertFalse(t.is_alive(), "finish() is still waiting")
        return out

    def test_final_repeats_the_last_sequence(self):
        s = self.sc()
        self.announce(0, "s0.bam")
        self.wait_for(s, ("plan", 0, 0))
        self.announce(2, "s1.bam")                 # every sequence closed: the unmapped tail began
        self.wait_for(s, ("plan", 1, 2))
        self.assertEqual([c for c in s.calls if c[0] == "submit"], [])  # 6 tiles < call_jobs*4
        self.announce(2, "s2.bam", final=True)     # the end of the file: nothing new but "final"
        out = self.finish(s)
        self.assertNotIn("err", out)
        self.assertEqual(s.calls[-1], ("submit", (0, 1, 2, 3, 4, 5), "s2.bam"))
        self.assertEqual(s.announced, 2)

    def test_one_final_announcement(self):
        s = self.sc()
        self.announce(2, "s0.bam", final=True)
        out = self.finish(s)
        self.assertNotIn("err", out)
        self.assertEqual(s.calls, [("plan", 0, 2), ("submit", (0, 1, 2, 3, 4, 5), "s0.bam")])

    def test_merge_ends_without_final(self):
        s = self.sc()
        self.announce(1, "s0.bam")
        self.wait_for(s, ("plan", 0, 1))
        out = self.finish(s)
        self.assertIn("not announced", out.get("err", ""))

    def test_failed_step_stops_the_loop(self):
        s = self.sc()
        self.announce(0, "s0.bam")
        self.wait_for(s, ("plan", 0, 0))
        out = self.finish(s, ok=False)
        self.assertNotIn("err", out)

    def test_tiles_must_follow_the_plan(self):
        with open(self.plan, "w") as f:
            json.dump({"sequences": [{"name": "b"}, {"name": "a"}, {"name": "c"}]}, f)
        with self.assertRaises(StepError):
            Recorder(FakeX(), "step", self.ready, self.plan, "old.tiles", "new.tiles", "ref.fa",
                     os.path.join(self.d, "parts"), os.path.join(self.d, "callplan.tsv"))


class FakeSide:
    """Side work as Runner.pipeline drives it: records what it was told."""

    def __init__(self, fail_finish=False):
        self.calls = []
        self.fail_finish = fail_finish

    def start(self, env, stall_s):
        self.calls.append("start")

    def finish(self, ok):
        self.calls.append(("finish", ok))
        if self.fail_finish and ok:
            raise StepError("its calls failed")
        return [{"name": "side", "exit": 0, "utime": 1.5, "stime": 0.5, "read_bytes": 10, "write_bytes": 20, "maxrss_mb": 7.0}]

    def summary(self, res):
        return {"kind": "fake", "processes": len(res)}


class TestRunnerSide(unittest.TestCase):
    """Runner.pipeline with side work: started before the wait, finished after it with the
    pipeline's outcome, its processes counted in the step, and the step failing when it fails."""

    def setUp(self):
        from runner import Runner
        self.d = tempfile.mkdtemp()
        self.R = Runner(os.path.join(self.d, "state"), os.path.join(self.d, "logs"), dict(os.environ))

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_ok(self):
        from runner import Proc
        side = FakeSide()
        rec = self.R.pipeline("ok step", [Proc("true", ["true"])], side=side)
        self.assertEqual(side.calls, ["start", ("finish", True)])
        self.assertEqual(rec["side"], {"kind": "fake", "processes": 1})
        self.assertGreaterEqual(rec["cpu_s"], 2.0)

    def test_failed_pipeline_stops_the_side(self):
        from runner import Proc
        side = FakeSide()
        with self.assertRaises(StepError):
            self.R.pipeline("bad step", [Proc("false", ["false"])], side=side)
        self.assertEqual(side.calls, ["start", ("finish", False)])

    def test_failed_side_fails_the_step(self):
        from runner import Proc
        side = FakeSide(fail_finish=True)
        with self.assertRaises(StepError):
            self.R.pipeline("side fails", [Proc("true", ["true"])], side=side)
        self.assertIsNone(self.R.done("side fails"))
        alive = [t for t in threading.enumerate() if t.__class__.__name__ == "Sampler"]
        self.assertEqual(alive, [], "the sampler still runs")


if __name__ == "__main__":
    unittest.main()
