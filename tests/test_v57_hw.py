"""5.7: the campaign follows the machine it runs on (bench/v4/hw.py). Settings written "auto" get
this machine's threads, sort budgets and E4 thread counts each time the campaign starts; numbers stay
numbers; the work folder keeps the machine of its first run, and a run on another machine stops
unless asked for (the report then names both machines)."""
import json
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import hw  # noqa: E402

KODLIX = {"cpu": "12th Gen Intel(R) Core(TM) i9-12900HK", "threads": 20, "memory_gb": 31.1, "host": "kodlix"}
RYZEN = {"cpu": "AMD Ryzen 9 9950X 16-Core Processor", "threads": 32, "memory_gb": 46.9, "host": "ryzen"}


class TestValues(unittest.TestCase):
    def test_sort_budget_follows_memory(self):
        self.assertEqual(hw.sort_budget_mb(31.1), 8192)      # 32 GB installed
        self.assertEqual(hw.sort_budget_mb(46.9), 12288)     # 48 GB
        self.assertEqual(hw.sort_budget_mb(62.5), 16384)     # 64 GB
        self.assertEqual(hw.sort_budget_mb(125.0), 16384)
        self.assertEqual(hw.sort_budget_mb(15.5), 4096)
        # 5.10: 32 GB with more than 24 threads (the Ryzen mini PC: 32 threads, 32 GB)
        self.assertEqual(hw.sort_budget_mb(31.1, 32), 6144)
        self.assertEqual(hw.sort_budget_mb(31.1, 20), 8192)
        self.assertEqual(hw.sort_budget_mb(46.9, 32), 12288)
        self.assertEqual(hw.auto_values({"cpu": "AMD Ryzen", "threads": 32, "memory_gb": 30.9, "host": "r"})["standalone_sort_mem_total_mb"], 12288)

    def test_thread_counts(self):
        self.assertEqual(hw.thread_counts(20), [4, 8, 12, 16, 20])
        self.assertEqual(hw.thread_counts(32), [6, 12, 19, 25, 32])
        self.assertEqual(hw.thread_counts(2), [1, 2])

    def test_auto_values(self):
        v = hw.auto_values(RYZEN)
        self.assertEqual(v, {"threads": 32, "sort_mem_total_mb": 12288, "standalone_sort_mem_total_mb": 24576,
                             "thread_counts": [6, 12, 19, 25, 32]})
        k = hw.auto_values(KODLIX)
        self.assertEqual((k["threads"], k["sort_mem_total_mb"], k["standalone_sort_mem_total_mb"]), (20, 8192, 16384))

    def test_this_machine(self):
        m = hw.machine()
        self.assertGreaterEqual(m["threads"], 1)
        self.assertGreater(m["memory_gb"], 0)
        self.assertTrue(m["cpu"])


class TestResolve(unittest.TestCase):
    def test_auto_resolves_and_numbers_stay(self):
        C = {"threads": "auto", "sort_mem_total_mb": 9000, "standalone_sort_mem_total_mb": "auto", "thread_counts": "auto"}
        hw.resolve(C)
        v = hw.auto_values(C["_machine"])
        self.assertEqual(C["threads"], v["threads"])
        self.assertEqual(C["sort_mem_total_mb"], 9000)
        self.assertEqual(C["standalone_sort_mem_total_mb"], v["standalone_sort_mem_total_mb"])
        self.assertEqual(C["thread_counts"], v["thread_counts"])
        self.assertEqual(sorted(C["_auto"]), ["standalone_sort_mem_total_mb", "thread_counts", "threads"])
        # idempotent: a configuration resolved once (E4 sets its own thread counts) is left alone
        C2 = dict(C, threads=3)
        hw.resolve(C2)
        self.assertEqual(C2["threads"], 3)

    def test_mismatches(self):
        C = {"threads": 7, "sort_mem_total_mb": 8192, "_machine": RYZEN, "_auto": []}
        notes = hw.mismatches(C)
        self.assertTrue(any(n.startswith("threads 7") for n in notes))
        self.assertTrue(any(n.startswith("sort_mem_total_mb 8192") for n in notes))
        self.assertEqual(hw.mismatches({"threads": 32, "sort_mem_total_mb": 12288, "_machine": RYZEN, "_auto": []}), [])

    def test_ctx_takes_auto(self):
        import arms as A
        from runner import Runner
        d = tempfile.mkdtemp()
        try:
            C = {"threads": "auto", "sort_mem_total_mb": "auto", "standalone_sort_mem_total_mb": "auto", "root": ROOT,
                 "tools": {"samtools": "samtools", "bcftools": "bcftools", "minimap2": "minimap2", "gl1seq": "gl1seq", "python": sys.executable}}
            X = A.Ctx(C, Runner(os.path.join(d, "state"), os.path.join(d, "logs"), dict(os.environ)))
            self.assertEqual(X.threads, hw.threads())
            self.assertEqual(X.call_jobs, X.threads)
            self.assertEqual(X.sort_mem, "%dM" % (hw.sort_budget_mb(hw.memory_gb(), hw.threads()) // X.threads))
        finally:
            shutil.rmtree(d)


class TestGuard(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_one_campaign_one_machine(self):
        rec = hw.guard(self.d, m=KODLIX)
        self.assertEqual(rec["first"]["threads"], 20)
        self.assertTrue(os.path.exists(os.path.join(self.d, "hardware.json")))
        hw.guard(self.d, m=dict(KODLIX, memory_gb=31.3))  # the same machine
        with self.assertRaises(SystemExit) as cm:
            hw.guard(self.d, m=RYZEN)
        self.assertIn("one campaign runs on one machine", str(cm.exception))
        rec = hw.guard(self.d, allow_other=True, m=RYZEN)
        self.assertEqual(len(rec["also"]), 1)
        rec = hw.guard(self.d, m=RYZEN)  # now part of the record
        self.assertEqual(len(rec["also"]), 1)
        with open(os.path.join(self.d, "hardware.json")) as f:
            self.assertEqual(json.load(f)["first"]["cpu"], KODLIX["cpu"])

    def test_report_names_both_machines(self):
        import report
        hw.guard(self.d, m=KODLIX)
        hw.guard(self.d, allow_other=True, m=RYZEN)
        with open(os.path.join(self.d, "hardware.json")) as f:
            rec = json.load(f)
        o = {"generated": "now", "config": {"work": self.d}, "hardware": rec, "updates": [], "original": {}, "rows": []}
        md = report.markdown(o)
        self.assertIn("these results come from 2 machines", md)
        self.assertIn("AMD Ryzen 9 9950X 16-Core Processor, 32 threads", md)
        # one machine: no note
        o["hardware"] = {"first": KODLIX, "also": []}
        self.assertNotIn("machines**", report.markdown(o))


class TestTemperature(unittest.TestCase):
    """The arms' cool-down on a desktop Ryzen: k10temp through hwmon (no thermal zone names the CPU)."""

    def test_hwmon_inputs(self):
        import runner
        d = tempfile.mkdtemp()
        try:
            def sensor(n, name, temps):
                h = os.path.join(d, "hwmon%d" % n)
                os.makedirs(h)
                with open(os.path.join(h, "name"), "w") as f:
                    f.write(name + "\n")
                for i, (label, mc) in enumerate(temps, 1):
                    with open(os.path.join(h, "temp%d_input" % i), "w") as f:
                        f.write("%d\n" % mc)
                    if label:
                        with open(os.path.join(h, "temp%d_label" % i), "w") as f:
                            f.write(label + "\n")
                return h
            nv = sensor(0, "nvme", [("Composite", 41850)])
            k10 = sensor(1, "k10temp", [("Tctl", 48500), ("Tccd1", 45250), ("Tccd2", 44000)])
            got = runner._hwmon_cpu(d)
            self.assertEqual(got, [os.path.join(k10, "temp1_input")])
            self.assertFalse(any(p.startswith(nv) for p in got))
            ct = sensor(2, "coretemp", [("Package id 0", 52000), ("Core 0", 50000)])
            got = runner._hwmon_cpu(d)
            self.assertEqual(got, [os.path.join(k10, "temp1_input"), os.path.join(ct, "temp1_input")])
        finally:
            shutil.rmtree(d)


def v4_campaign():
    """bench/v4/campaign.py by its path (bench/home has a campaign.py too, which another test module
    may have put first on the path)."""
    import importlib.util
    if "gsq_v4_campaign" not in sys.modules:
        spec = importlib.util.spec_from_file_location("gsq_v4_campaign", os.path.join(ROOT, "bench", "v4", "campaign.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["gsq_v4_campaign"] = m
        spec.loader.exec_module(m)
    return sys.modules["gsq_v4_campaign"]


class TestInit(unittest.TestCase):
    def test_init_writes_auto(self):
        campaign = v4_campaign()
        d = tempfile.mkdtemp()
        try:
            p = os.path.join(d, "v50.json")
            campaign.init(os.path.join(d, "home"), os.path.join(d, "data"), p)
            with open(p) as f:
                C = json.load(f)
            for k in hw.AUTO_KEYS:
                self.assertEqual(C[k], "auto", k)
            L = campaign.load(p)
            self.assertEqual(L["threads"], hw.threads())
            self.assertEqual(L["sort_mem_total_mb"], hw.sort_budget_mb(hw.memory_gb(), hw.threads()))
            self.assertEqual(L["standalone_sort_mem_total_mb"], 2 * L["sort_mem_total_mb"])
        finally:
            shutil.rmtree(d)


if __name__ == "__main__":
    unittest.main()
