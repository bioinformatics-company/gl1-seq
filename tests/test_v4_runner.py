"""The v4 campaign's step runner (bench/v4/runner.py) and resume rules (campaign.py): an engine
check failure (exit status 3 of gl1seq) is told apart from other failures, a stuck pipeline is
stopped, steps resume from their markers, and finished arms are recognized."""
import json
import os
import shutil
import stat
import sys
import tempfile
import time
import types
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import runner  # noqa: E402


def v4_campaign():
    """bench/v4/campaign.py by its path: bench/home also has a campaign.py, and another test module
    may put bench/home first on the path."""
    import importlib.util
    if "gsq_v4_campaign" not in sys.modules:
        spec = importlib.util.spec_from_file_location("gsq_v4_campaign", os.path.join(ROOT, "bench", "v4", "campaign.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["gsq_v4_campaign"] = m
        spec.loader.exec_module(m)
    return sys.modules["gsq_v4_campaign"]


class Runner(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="gsq-v4-runner-")
        self.R = runner.Runner(os.path.join(self.tmp, "state"), os.path.join(self.tmp, "logs"), stall_s=0)
        # a stand-in for the engine: a program named gl1seq that exits with the status it is given
        self.eng = os.path.join(self.tmp, "gl1seq")
        with open(self.eng, "w") as f:
            f.write("#!/bin/sh\nexit $1\n")
        os.chmod(self.eng, os.stat(self.eng).st_mode | stat.S_IXUSR)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_check_failed(self):
        with self.assertRaises(runner.CheckFailed):
            self.R.run("audit", [self.eng, "3"])
        try:
            self.R.run("other", [self.eng, "2"])
        except runner.CheckFailed:
            self.fail("exit status 2 is not a failed check")
        except runner.StepError:
            pass
        # exit 3 allowed by the step (compare-bam reporting a difference) is no failure at all
        self.R.run("compare", [self.eng, "3"], ok=(0, 3))
        # a pipeline: the engine's exit 3 in any position makes the step a failed check
        with self.assertRaises(runner.CheckFailed):
            self.R.pipeline("pipe", [runner.Proc("cat", ["cat", "/dev/null"], stdout="next"),
                                     runner.Proc("merge", [self.eng, "3"], stdin="prev")])

    def test_markers(self):
        out = os.path.join(self.tmp, "x.txt")
        r1 = self.R.run("write", ["sh", "-c", "echo hi > %s" % out], [out])
        r2 = self.R.run("write", ["sh", "-c", "exit 9"], [out])          # done: not run again
        self.assertEqual(r1["start"], r2["start"])
        self.R.consumed("write", out)
        self.assertFalse(os.path.exists(out))
        self.assertIsNotNone(self.R.done("write", [out]))                # removed on purpose: still done

    def test_stall(self):
        R = runner.Runner(os.path.join(self.tmp, "s2"), os.path.join(self.tmp, "l2"), stall_s=1)
        t = time.time()
        with self.assertRaises(runner.StepError) as cm:
            R.run("stuck", ["sleep", "200"])
        self.assertIn("stalled", str(cm.exception))
        self.assertLess(time.time() - t, 150)

    def test_many_short_programs_are_not_a_stall(self):
        # a step that runs short CPU-bound programs one after the other (as adversarial.py does for
        # the smoke and E7): the programs' CPU stays in the sum after they end (5.0)
        R = runner.Runner(os.path.join(self.tmp, "s3"), os.path.join(self.tmp, "l3"), stall_s=4)
        burn = "import time; t = time.time()\nwhile time.time() - t < 1.5: pass"
        script = ("import subprocess, sys, time\nt = time.time()\nwhile time.time() - t < 12:\n"
                  "    subprocess.run([sys.executable, '-c', %r])\n" % burn)
        R.run("many", [sys.executable, "-c", script])


class RtgSdf(unittest.TestCase):
    def test_sdf_in_the_work_folder(self):
        """rtg format refuses to write into an existing folder: the SDF of a reference is made in the
        campaign's own work folder, whatever an earlier campaign left beside the FASTA, and an
        interrupted one of this campaign (a folder without its step's marker) is made again."""
        import types
        import evaluate as EV
        tmp = tempfile.mkdtemp(prefix="gsq-v4-sdf-")
        try:
            rtg = os.path.join(tmp, "rtg")      # a stand-in with rtg format's refusal
            with open(rtg, "w") as f:
                f.write('#!/bin/sh\n[ "$1" = format ] || exit 2\n[ -e "$3" ] && { echo "Error: The directory \\"$3\\" already exists." >&2; '
                        'echo "Try \'--help\' for more information" >&2; exit 1; }\nmkdir "$3" && echo done > "$3/done"\n')
            os.chmod(rtg, os.stat(rtg).st_mode | stat.S_IXUSR)
            fa = os.path.join(tmp, "ref", "fixitfelix", "new.fa")
            os.makedirs(fa + ".sdf")            # what 4.0 left beside the FASTA
            with open(fa, "w") as f:
                f.write(">chr1\nACGT\n")
            work = os.path.join(tmp, "work")
            X = types.SimpleNamespace(C={"work": work, "competitors": {"rtg": rtg}},
                                      R=runner.Runner(os.path.join(work, "state"), os.path.join(work, "logs"), stall_s=0))
            sdf = EV.sdf_of(X, fa)
            self.assertTrue(sdf.startswith(work) and os.path.exists(os.path.join(sdf, "done")))
            self.assertEqual(EV.sdf_of(X, fa), sdf)          # done: the marker is kept, nothing runs again
            X.R.forget("ref fixitfelix sdf")                 # an interrupted format: the folder, no marker
            os.remove(os.path.join(sdf, "done"))
            self.assertEqual(EV.sdf_of(X, fa), sdf)
            self.assertTrue(os.path.exists(os.path.join(sdf, "done")))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class Resume(unittest.TestCase):
    def test_inexact_arms_of_another_build_run_again(self):
        # 5.0.1: a campaign resumed after an engine fix runs again the gl1-seq arms that were not
        # exact with the earlier build; exact ones, and inexact ones of this very build, are kept
        CP = v4_campaign()
        orig = CP.A.engine_id
        CP.A.engine_id = lambda X: {"version": "gl1seq 5.0.1", "sha256": "new"}
        try:
            old = {"version": "gl1seq 5.0.0", "sha256": "old"}
            bad = {"wall_s": 48, "exactness": {"exact": False, "index_equals_samtools": False}}
            self.assertTrue(CP.superseded_by_build(None, bad, old))
            self.assertTrue(CP.superseded_by_build(None, dict(bad, engine=old), None))
            self.assertFalse(CP.superseded_by_build(None, bad, {"version": "gl1seq 5.0.1", "sha256": "new"}))
            self.assertFalse(CP.superseded_by_build(None, dict(bad, engine={"sha256": "new"}), old))
            self.assertFalse(CP.superseded_by_build(None, {"wall_s": 48, "exactness": {"exact": True}}, old))
            self.assertFalse(CP.superseded_by_build(None, bad, None))   # no build recorded: kept
            # 5.1: rerun_gl1seq_before_engine runs exact arms of older engines again too
            X = types.SimpleNamespace(C={"rerun_gl1seq_before_engine": "5.1.0"})
            CP.A.engine_id = lambda X: {"version": "gl1seq 5.1.0", "sha256": "newer"}
            good = {"wall_s": 48, "exactness": {"exact": True}}
            self.assertIn("older than 5.1.0", CP.superseded_by_build(X, good, {"version": "gl1seq 5.0.1", "sha256": "new"}))
            self.assertIsNone(CP.superseded_by_build(X, good, {"version": "gl1seq 5.1.0", "sha256": "other"}))
            self.assertIn("not exact", CP.superseded_by_build(X, bad, {"version": "gl1seq 5.1.0", "sha256": "other"}))
            self.assertIsNone(CP.superseded_by_build(X, bad, {"version": "gl1seq 5.0.1", "sha256": "newer"}))  # this build
            self.assertIsNone(CP.superseded_by_build(types.SimpleNamespace(C={}), good, {"version": "gl1seq 5.0.1", "sha256": "new"}))
            # 5.5: an arm made under another rule than the configured zone rule runs again
            r7 = dict(good, classify={"semantics": "align/minimap2-sr/7"})
            r8 = dict(good, classify={"semantics": "align/minimap2-sr/8"})
            same = {"version": "gl1seq 5.1.0", "sha256": "newer"}
            self.assertIn("asks for align/minimap2-sr/8", CP.superseded_by_build(types.SimpleNamespace(C={"zone_rule": "local8"}), r7, same))
            self.assertIsNone(CP.superseded_by_build(types.SimpleNamespace(C={"zone_rule": "local8"}), r8, same))
            self.assertIn("asks for align/minimap2-sr/7", CP.superseded_by_build(types.SimpleNamespace(C={}), r8, same))
            self.assertIsNone(CP.superseded_by_build(types.SimpleNamespace(C={"zone_rule": "local"}), r7, same))
            self.assertEqual(CP.version_tuple("gl1seq 5.1"), CP.version_tuple("5.1.0"))
            self.assertEqual(CP.version_tuple("none"), ())
        finally:
            CP.A.engine_id = orig

    def test_forget_prefix(self):
        tmp = tempfile.mkdtemp(prefix="gsq-v4-forget-")
        try:
            R = runner.Runner(os.path.join(tmp, "state"), os.path.join(tmp, "logs"), stall_s=0)
            for st in ("S f.pilot gl1seq classify+map+merge", "S f.pilot gl1seq calls", "S f.pilot gl1seq.stationary calls",
                       "S f.pilot full map+sort", "S f.pilot gl1seq_x"):
                R.save(st, {"step": st})
            self.assertEqual(R.forget_prefix("S f.pilot gl1seq "), 2)
            self.assertIsNone(R.done("S f.pilot gl1seq calls"))
            for st in ("S f.pilot gl1seq.stationary calls", "S f.pilot full map+sort", "S f.pilot gl1seq_x"):
                self.assertIsNotNone(R.done(st), st)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_finished_arms(self):
        CP = v4_campaign()
        self.assertTrue(CP.finished_arm({"wall_s": 10, "exactness": {"exact": True}}))
        self.assertFalse(CP.finished_arm({"error": "x"}))
        self.assertFalse(CP.finished_arm({"skipped": "not installed"}))
        self.assertFalse(CP.finished_arm({"dense": True, "wall_s": 5}))
        self.assertFalse(CP.finished_arm({"check_failed": True, "error": "audit"}))
        self.assertTrue(CP.result_ok({"arms": {"full": {"wall_s": 1}, "gl1seq": {"wall_s": 1}}}))
        self.assertFalse(CP.result_ok({"arms": {"full": {"wall_s": 1}, "leviosam2": {"error": "boom"}}}))

    def test_chain_reports(self):
        # E6 (DESIGN §2.6): the pairs a step re-mapped join the unreported ones; the footprints pass
        # on only past a step that keeps coordinates (they are positions on the original reference)
        import struct
        CP = v4_campaign()
        tmp = tempfile.mkdtemp(prefix="gsq-v4-chain-")
        try:
            def bits(path, n, on):
                w = [0] * ((n + 63) // 64)
                for i in on:
                    w[i // 64] |= 1 << (i % 64)
                with open(path, "wb") as f:
                    f.write(b"GL1BITS1" + struct.pack("<Q", n) + struct.pack("<%dQ" % len(w), *w))

            def read(path):
                with open(path, "rb") as f:
                    b = f.read()
                n = struct.unpack("<Q", b[8:16])[0]
                w = struct.unpack("<%dQ" % ((n + 63) // 64), b[16:])
                return {i for i in range(n) if w[i // 64] >> (i % 64) & 1}

            foot, rb1, rb2 = (os.path.join(tmp, x) for x in ("S.foot", "a.bits", "b.bits"))
            open(foot, "wb").close()
            bits(rb1, 130, [3, 64, 129])
            bits(rb2, 130, [3, 70])
            f1, u1 = CP.next_reports({"foot": foot}, rb1, True, os.path.join(tmp, "u1.bits"))
            self.assertEqual((f1, read(u1)), (foot, {3, 64, 129}))
            f2, u2 = CP.next_reports({"foot": f1, "unreported": u1}, rb2, True, os.path.join(tmp, "u2.bits"))
            self.assertEqual((f2, read(u2)), (foot, {3, 64, 70, 129}))
            # 5.11: after a step that moved coordinates the footprints do not pass on, but the pairs it
            # re-mapped stay unreported for every later step (the tie-free rule must not read their
            # original tie bits), joined with those of the steps before it
            f3, u3 = CP.next_reports({"foot": foot, "unreported": u1}, rb2, False, os.path.join(tmp, "u3.bits"))
            self.assertEqual((f3, read(u3)), (None, {3, 64, 70, 129}))
            # the same without footprints at all (the block rule)
            f5, u5 = CP.next_reports({}, rb1, True, os.path.join(tmp, "u5.bits"))
            self.assertEqual((f5, read(u5)), (None, {3, 64, 129}))
            # a step that re-mapped everything (planned dense) wrote no bits: nothing passes on
            self.assertEqual(CP.next_reports({"foot": foot}, os.path.join(tmp, "missing.bits"), True, os.path.join(tmp, "u4.bits")), (None, None))
            self.assertFalse(os.path.exists(os.path.join(tmp, "u4.bits")))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class Stop(unittest.TestCase):
    """bench/v4/stop_campaign.py and progress.py on a stand-in campaign: a campaign.py that holds the
    work folder's lock, logs stages and runs a pipeline of children, under a run.sh that writes the
    report line and the archive line after it stops. Waiting for E1 then stopping must end
    campaign.py and every child, leave run.sh to finish, and report the stage as done."""

    def test_stop_after_stage(self):
        import subprocess
        import sys as _sys
        tmp = tempfile.mkdtemp(prefix="gsq-v4-stop-")
        try:
            work = os.path.join(tmp, "work")
            os.makedirs(os.path.join(work, "results"))
            cfg = os.path.join(tmp, "v4.json")
            with open(cfg, "w") as f:
                json.dump({"work": work, "main_sample": "S", "e1_updates": ["u1"], "root": tmp,
                           "sort_tmp": os.path.join(tmp, "sorttmp")}, f)
            with open(os.path.join(work, "results", "update_S_u1.json"), "w") as f:
                json.dump({"arms": {"full": {"wall_s": 7200}, "gl1seq": {"wall_s": 800, "exactness": {"exact": True}}}}, f)
            camp = os.path.join(tmp, "campaign.py")
            with open(camp, "w") as f:
                f.write("import fcntl, os, subprocess, sys, time\n"
                        "w = sys.argv[1]\n"
                        "lk = open(os.path.join(w, 'campaign.lock'), 'a+'); fcntl.flock(lk, fcntl.LOCK_EX)\n"
                        "lk.seek(0); lk.truncate(); lk.write('%d %s\\n' % (os.getpid(), time.strftime('%Y-%m-%d %H:%M:%S'))); lk.flush()\n"
                        "print('=== stage e1 (%s)' % time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)\n"
                        "a = subprocess.Popen(['sleep', '300'], stdout=subprocess.PIPE)\n"
                        "b = subprocess.Popen(['cat'], stdin=a.stdout, stdout=subprocess.DEVNULL)\n"
                        "time.sleep(3)\n"
                        "print('=== stage e1 done in 3 s', flush=True)\n"
                        "print('=== stage e6 (%s)' % time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)\n"
                        "c = subprocess.Popen(['sh', '-c', 'sleep 300; true'])\n"
                        "time.sleep(300)\n")
            run = os.path.join(tmp, "run.sh")
            log = os.path.join(work, "campaign.log")
            with open(run, "w") as f:
                f.write("#!/bin/bash\n%s -I %s %s 2>&1 | tee -a %s\necho 'wrote report' | tee -a %s\n"
                        "echo 'results: archive.tar.gz' | tee -a %s\necho '=== run.sh finished' | tee -a %s\n"
                        % (_sys.executable, camp, work, log, log, log, log))
            rs = subprocess.Popen(["bash", run], stdout=subprocess.DEVNULL, start_new_session=True)
            for _ in range(50):
                if os.path.exists(log) and "=== stage e1 (" in Path(log).read_text():
                    break
                time.sleep(0.1)
            here = os.path.join(ROOT, "bench", "v4")
            p = subprocess.run([_sys.executable, "-I", os.path.join(here, "progress.py"), cfg, "--stage", "e1", "--quiet"])
            self.assertEqual(p.returncode, 1)                                     # E1 is not done yet
            q = subprocess.run([_sys.executable, "-I", os.path.join(here, "stop_campaign.py"), cfg, "--after", "e1", "--poll", "1"],
                               capture_output=True, text=True, timeout=200)
            self.assertEqual(q.returncode, 0, q.stdout + q.stderr)
            self.assertIn("stage e1 is done", q.stdout)
            self.assertIn("results: archive.tar.gz", q.stdout)                  # run.sh went on after the stop
            self.assertIn("--resume", q.stdout)
            rs.wait(timeout=30)
            self.assertIn("=== run.sh finished", Path(log).read_text())
            # nothing the stand-in campaign started survives it
            def state(pid):
                try:
                    with open("/proc/%s/stat" % pid) as f:
                        return f.read().rsplit(")", 1)[1].split()[0]
                except OSError:
                    return "gone"
            left = subprocess.run(["pgrep", "-s", str(rs.pid)], capture_output=True, text=True).stdout.split()
            self.assertEqual([x for x in left if state(x) not in ("Z", "gone")], [])   # zombies wait for init only
            p = subprocess.run([_sys.executable, "-I", os.path.join(here, "progress.py"), cfg], capture_output=True, text=True)
            self.assertIn("not running", p.stdout)
            self.assertIn("E1 is DONE", p.stdout)
            self.assertIn("gl1seq 13 min exact", p.stdout)
            # a campaign that is not running and has not done the stage: nothing to wait for
            q = subprocess.run([_sys.executable, "-I", os.path.join(here, "stop_campaign.py"), cfg, "--after", "e9"],
                               capture_output=True, text=True, timeout=60)
            self.assertEqual(q.returncode, 2)
            # --after-update: waits for the update's call evaluations, then stops
            rs = subprocess.Popen(["bash", run], stdout=subprocess.DEVNULL, start_new_session=True)
            for _ in range(50):
                if lock_running(work):
                    break
                time.sleep(0.1)

            def finish_update():
                time.sleep(2)
                with open(os.path.join(work, "results", "update_S_u1.json"), "w") as f:
                    json.dump({"arms": {"full": {"wall_s": 7200}}, "calls_accuracy": {}}, f)
            import threading
            th = threading.Thread(target=finish_update)
            th.start()
            q = subprocess.run([_sys.executable, "-I", os.path.join(here, "stop_campaign.py"), cfg, "--after-update", "u1",
                                "--poll", "1"], capture_output=True, text=True, timeout=200)
            th.join()
            self.assertEqual(q.returncode, 0, q.stdout + q.stderr)
            self.assertIn("update u1 is done", q.stdout)
            self.assertIn("stopped campaign.py", q.stdout)
            rs.wait(timeout=30)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def lock_running(work):
    """Whether a process holds the work folder's campaign lock."""
    import fcntl
    p = os.path.join(work, "campaign.lock")
    if not os.path.exists(p):
        return False
    with open(p, "a+") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(f, fcntl.LOCK_UN)
            return False
        except OSError:
            return True


class Guard(unittest.TestCase):
    def test_other_campaigns(self):
        # check refuses to start while another campaign holds its lock under the same data folder
        import subprocess
        import sys as _sys
        CP = v4_campaign()
        tmp = tempfile.mkdtemp(prefix="gsq-v4-guard-")
        try:
            data = os.path.join(tmp, "data")
            for d in ("v4", "v41", "work"):
                os.makedirs(os.path.join(data, d))
            C = {"data": data, "work": os.path.join(data, "v41")}
            open(os.path.join(data, "work", "campaign.lock"), "w").close()       # the 3.3 data stages' lock, free
            lk = os.path.join(data, "v4", "campaign.lock")
            hold = subprocess.Popen([_sys.executable, "-c", "import fcntl, sys, time; f = open(sys.argv[1], 'a+'); "
                                     "fcntl.flock(f, fcntl.LOCK_EX); f.write('4242 2026-10-31 07:00:00'); f.flush(); "
                                     "print('held', flush=True); time.sleep(60)", lk], stdout=subprocess.PIPE, text=True)
            self.assertEqual(hold.stdout.readline().strip(), "held")
            # this campaign's own lock never counts
            mine = open(os.path.join(data, "v41", "campaign.lock"), "a+")
            import fcntl
            fcntl.flock(mine, fcntl.LOCK_EX)
            found = CP.other_campaigns(C)
            self.assertEqual([os.path.basename(os.path.dirname(x)) for x, _ in found], ["v4"])
            self.assertIn("4242", found[0][1])
            hold.kill()
            hold.wait()
            hold.stdout.close()
            self.assertEqual(CP.other_campaigns(C), [])
            mine.close()
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class Disk(unittest.TestCase):
    def test_disk_problems(self):
        # check stops when the work folder or the sort scratch has less free space than the peak
        CP = v4_campaign()
        tmp = tempfile.mkdtemp(prefix="gsq-v4-disk-")
        try:
            C = {"work": os.path.join(tmp, "work"), "sort_tmp": os.path.join(tmp, "st"), "min_free_gb_work": 0, "min_free_gb_sort_tmp": 0}
            self.assertEqual(CP.disk_problems(C), ([], []))
            probs, _ = CP.disk_problems(dict(C, min_free_gb_work=1e9))
            self.assertEqual(len(probs), 1)
            self.assertIn("needs about", probs[0])          # one disk: the two needs add up
            free = shutil.disk_usage(tmp).free / 1e9
            probs, _ = CP.disk_problems(dict(C, min_free_gb_work=free * 0.6, min_free_gb_sort_tmp=free * 0.6))
            self.assertEqual(len(probs), 1)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class Indexes(unittest.TestCase):
    """arms.mmi_reusable: an existing minimap2 index stands for a new build only when it is complete,
    -x sr's, of this reference's sequences, and not older than it (a 4.0 campaign's index on the same
    machine is then reused, not rewritten)."""

    @staticmethod
    def write_mmi(path, seqs, k=21, w=11, flag=0, b=2, buckets=((3, 2), (0, 0), (1, 0), (5, 4)), cut=0):
        import struct
        out = bytearray(b"MMI\x02" + struct.pack("<5I", w, k, b, len(seqs), flag))
        for name, length in seqs:
            out += bytes([len(name)]) + name.encode() + struct.pack("<I", length)
        for n, size in buckets[:1 << b]:
            out += struct.pack("<i", n) + b"\x11" * (8 * n) + struct.pack("<I", size) + b"\x22" * (16 * size)
        out += b"\x33" * (4 * ((sum(l for _, l in seqs) + 7) // 8))
        with open(path, "wb") as f:
            f.write(out[:len(out) - cut])

    def test_reusable(self):
        import arms
        tmp = tempfile.mkdtemp(prefix="gsq-v4-mmi-")
        try:
            fa, mmi = os.path.join(tmp, "ref.fa"), os.path.join(tmp, "ref.fa.v4.mmi")
            seqs = [("chr1", 1000), ("chrM", 37)]
            with open(fa, "w") as f:
                f.write(">chr1\n" + "A" * 1000 + "\n>chrM\n" + "C" * 37 + "\n")
            with open(fa + ".fai", "w") as f:
                f.write("chr1\t1000\t6\t1000\t1001\nchrM\t37\t1013\t37\t38\n")
            os.utime(fa, (1_000_000, 1_000_000))
            self.write_mmi(mmi, seqs)
            self.assertIsNone(arms.mmi_reusable(mmi, fa))
            self.write_mmi(mmi, seqs, cut=5)
            self.assertIn("bytes", arms.mmi_reusable(mmi, fa))                  # cut off at the end
            self.write_mmi(mmi, seqs, cut=150)
            self.assertIsNotNone(arms.mmi_reusable(mmi, fa))                    # cut off inside the buckets
            self.write_mmi(mmi, [("chr1", 1000), ("chrM", 36)])
            self.assertIn("names or lengths", arms.mmi_reusable(mmi, fa))
            self.write_mmi(mmi, seqs, k=15, w=10)
            self.assertIn("-x sr", arms.mmi_reusable(mmi, fa))
            self.write_mmi(mmi, seqs, flag=1)                                   # homopolymer-compressed
            self.assertIsNotNone(arms.mmi_reusable(mmi, fa))
            self.write_mmi(mmi, seqs)
            os.utime(fa, None)                                                  # the reference changed later
            os.utime(mmi, (1_000_000, 1_000_000))
            self.assertIn("older", arms.mmi_reusable(mmi, fa))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
