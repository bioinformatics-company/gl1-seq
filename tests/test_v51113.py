"""5.11.13: the whole machine in the record of campaign v61.

* The check stage records the board and its BIOS, the system and kernel, the CPU's frequency policy,
  swap, and the memory modules from the list `sudo dmidecode -t memory` saved (without serial numbers);
  with `complete_machine_record` (every configuration init writes) it does not start the campaign
  until that list fits the machine and the CPU's temperature sensor and energy counter can be read.
* Every step records the busiest CPU's clock, the least free memory and what was swapped; an arm adds
  them up over its steps.
* FINAL_REPORT.md: "What ran, and where" (the machine, disk, passes and release) and "The machine over
  the run" (clock and heat under full load, disk heat, memory, swap, energy), from v60's markers too.
No external program is needed."""
import contextlib
import importlib.util
import io
import json
import os
import sys
import tempfile
import time
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import hw  # noqa: E402
import runner  # noqa: E402

DMIDECODE = """# dmidecode 3.5
Getting SMBIOS data from sysfs.

Handle 0x000F, DMI type 16, 23 bytes
Physical Memory Array
\tLocation: System Board Or Motherboard
\tNumber Of Devices: 2

Handle 0x0010, DMI type 17, 92 bytes
Memory Device
\tSize: 32 GB
\tForm Factor: SODIMM
\tLocator: DIMM 0
\tBank Locator: P0 CHANNEL A
\tType: DDR5
\tSpeed: 4800 MT/s
\tManufacturer: Samsung
\tSerial Number: 12345678
\tPart Number: M425R4GA3BB0-CQKOL
\tRank: 2
\tConfigured Memory Speed: 4800 MT/s

Handle 0x0011, DMI type 17, 92 bytes
Memory Device
\tSize: No Module Installed
\tLocator: DIMM 1

Handle 0x0012, DMI type 17, 92 bytes
Memory Device
\tSize: 32768 MB
\tForm Factor: SODIMM
\tLocator: DIMM 0
\tBank Locator: P0 CHANNEL B
\tType: DDR5
\tSpeed: 4800 MT/s
\tManufacturer: Samsung
\tSerial Number: 87654321
\tPart Number: M425R4GA3BB0-CQKOL
\tRank: 2
\tConfigured Memory Speed: 4800 MT/s
"""


def v4_campaign():
    if "gsq_v4_campaign" not in sys.modules:
        spec = importlib.util.spec_from_file_location("gsq_v4_campaign", os.path.join(ROOT, "bench", "v4", "campaign.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["gsq_v4_campaign"] = m
        spec.loader.exec_module(m)
    return sys.modules["gsq_v4_campaign"]


class Modules(unittest.TestCase):
    def test_the_list_is_read_without_serial_numbers_and_checked_against_the_machine(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, hw.MODULES_FILE)
            with open(p, "w") as f:
                f.write(DMIDECODE)
            mm = hw.memory_modules(p, mem_gb=61.2)
            self.assertEqual((mm["count"], mm["total_gb"], mm["configured_speeds"], mm["types"]), (2, 64.0, ["4800 MT/s"], ["DDR5"]))
            self.assertTrue(mm["fits_this_machine"])
            self.assertFalse(any("Serial Number" in m for m in mm["modules"]))
            # one module given in GB and one in MB are one kind
            self.assertEqual(hw.modules_summary(mm), "2 x 32 GB DDR5 SODIMM at 4800 MT/s (Samsung M425R4GA3BB0-CQKOL)")
            # a list saved before the memory was changed: 64 GB listed on a machine of 29, or the
            # machine's 61 GB against a list of one 32-GB module
            self.assertFalse(hw.memory_modules(p, mem_gb=29.1)["fits_this_machine"])
            with open(p, "w") as f:
                f.write(DMIDECODE.split("Handle 0x0011")[0])
            self.assertFalse(hw.memory_modules(p, mem_gb=61.2)["fits_this_machine"])
            self.assertTrue(hw.memory_modules(p, mem_gb=29.1)["fits_this_machine"])
            # the integrated graphics given a large share still fits; no list at all is None
            with open(p, "w") as f:
                f.write(DMIDECODE)
            self.assertTrue(hw.memory_modules(p, mem_gb=40.0)["fits_this_machine"])
            self.assertFalse(hw.memory_modules(p, mem_gb=37.0)["fits_this_machine"])
            self.assertIsNone(hw.memory_modules(os.path.join(d, "none.txt")))
        self.assertIn("sudo dmidecode -t memory", hw.modules_summary(None))

    def test_the_platform_record(self):
        pi = hw.platform_info(None)
        for k in ("dmi", "os", "kernel", "cores", "cpu_driver", "cpu_governor", "cpu_boost", "smt", "swap_gb", "swappiness",
                  "transparent_hugepages", "memory_modules"):
            self.assertIn(k, pi)
        self.assertIsNone(pi["memory_modules"])
        self.assertFalse(any("serial" in k for k in pi["dmi"]), "serial numbers are not read")


class Sampler(unittest.TestCase):
    def test_every_step_records_clock_memory_and_swap(self):
        with tempfile.TemporaryDirectory() as d:
            R = runner.Runner(os.path.join(d, "state"), os.path.join(d, "logs"))
            rec = R.run("a step", [sys.executable, "-c", "import time; time.sleep(0.5)"], [])
            for k in ("cpu_mhz_mean", "cpu_mhz_top", "mem_available_min_mb", "temp_max_c", "disk_temp_max_c", "energy_j"):
                self.assertIn(k, rec)
            if os.path.exists("/proc/meminfo"):
                self.assertGreater(rec["mem_available_min_mb"], 0)
            if runner.swap_pages() is not None:
                self.assertGreaterEqual(rec["swap_in_mb"], 0)
                self.assertGreaterEqual(rec["swap_out_mb"], 0)
            with open(R.marker_path("a step")) as f:
                self.assertIn("mem_available_min_mb", json.load(f))

    def test_an_arm_adds_its_steps_up(self):
        CA = v4_campaign()
        a = CA.arm_time({"x": {"wall_s": 30.0, "cpu_mhz_mean": 4000.0, "cpu_mhz_top": 5000.0, "mem_available_min_mb": 9000.0,
                               "swap_in_mb": 1.0, "swap_out_mb": 0.0},
                         "y": {"wall_s": 10.0, "cpu_mhz_mean": 2000.0, "cpu_mhz_top": 5200.0, "mem_available_min_mb": 4000.0,
                               "swap_in_mb": 0.5, "swap_out_mb": 2.0},
                         "z": {"wall_s": 5.0}})
        self.assertAlmostEqual(a["cpu_mhz_mean"], 3500.0)
        self.assertAlmostEqual(a["cpu_mhz_top"], 5050.0)
        self.assertEqual(a["mem_available_min_mb"], 4000.0)
        self.assertEqual((a["swap_in_mb"], a["swap_out_mb"]), (1.5, 2.0))
        old = CA.arm_time({"x": {"wall_s": 30.0, "cpu_mhz_mean": 4000.0}})     # a marker of an earlier release
        self.assertEqual((old["cpu_mhz_top"], old["mem_available_min_mb"], old["swap_in_mb"]), (None, None, None))


class Check(unittest.TestCase):
    def run_check(self, d, complete, modules):
        CA = v4_campaign()
        os.makedirs(os.path.join(d, "gsq"), exist_ok=True)
        os.makedirs(os.path.join(d, "data"), exist_ok=True)
        cfg = os.path.join(d, "gsq", "t.json")
        if not os.path.exists(cfg):
            with contextlib.redirect_stdout(io.StringIO()):
                CA.init(os.path.join(d, "gsq"), os.path.join(d, "data"), cfg)
        with open(cfg) as f:
            c = json.load(f)
        c["disk_settle"] = False
        if complete is None:
            c.pop("complete_machine_record", None)
        with open(cfg, "w") as f:
            json.dump(c, f)
        mp = os.path.join(d, "gsq", hw.MODULES_FILE)
        if modules:
            with open(mp, "w") as f:
                f.write(modules)
        elif os.path.exists(mp):
            os.remove(mp)
        C = CA.load(cfg)
        X = CA.ctx(C)
        out = io.StringIO()
        msg = ""
        with contextlib.redirect_stdout(out):
            try:
                CA.st_check(X)
            except SystemExit as e:
                msg = str(e)
        with open(os.path.join(C["work"], "results", "check.json")) as f:
            return msg, json.load(f), out.getvalue()

    def test_the_machine_is_recorded_and_its_gaps_stop_a_complete_record(self):
        mem = hw.memory_gb()
        fitting = "Memory Device\n\tSize: %d MB\n\tType: DDR5\n\tConfigured Memory Speed: 4800 MT/s\n" % int(mem * 1024 * 1.05)
        with tempfile.TemporaryDirectory() as d:
            msg, chk, out = self.run_check(d, True, None)
            self.assertIn("the memory modules are not recorded", msg)
            self.assertTrue(chk["platform"]["dmi"] is not None and chk["gl1seq_release"] == CA_release())
            self.assertIn("machine: ", out)
            msg, chk, _ = self.run_check(d, True, fitting)
            self.assertNotIn("memory modules", msg)
            self.assertEqual(chk["platform"]["memory_modules"]["count"], 1)
            stale = "Memory Device\n\tSize: %d MB\n\tType: DDR5\n" % int(mem * 1024 * 3)
            msg, _, _ = self.run_check(d, True, stale)
            self.assertIn("do not fit this machine", msg)
            # a configuration written before 5.11.13: the same gap is a note, not a stop
            msg, chk, _ = self.run_check(d, None, None)
            self.assertNotIn("memory modules", msg)
            self.assertTrue(any("memory modules are not recorded" in n for n in chk["notes"]))


def CA_release():
    with open(os.path.join(ROOT, "gl1seq", "__init__.py")) as f:
        for line in f:
            if line.startswith("__version__"):
                return line.split("=", 1)[1].strip().strip("\"'")


class FinalReport(unittest.TestCase):
    def setUp(self):
        import final_report as FR
        self.FR = FR
        self.tmp = tempfile.TemporaryDirectory()
        self.W = self.tmp.name
        os.makedirs(os.path.join(self.W, "results"))
        os.makedirs(os.path.join(self.W, "state"))
        self.C = {"work": self.W, "main_sample": "S", "e1_updates": [], "threads": 32, "campaign": "t"}
        self.chk = {"cpu": "AMD Ryzen 9 8945HX with Radeon Graphics", "cores": 32, "memory_gb": 61.2,
                    "settings": {"threads": 32},
                    "platform": {"dmi": {"board_vendor": "Minisforum", "board_name": "BD795i SE", "bios_version": "1.05",
                                         "bios_date": "08/01/2025", "product_name": "Default string"},
                                 "os": "Ubuntu 24.04.3 LTS", "kernel": "6.8.0-87-generic", "cores": 16,
                                 "cpu_driver": "amd-pstate-epp", "amd_pstate": "active", "cpu_governor": "performance",
                                 "cpu_epp": "performance", "cpu_boost": "1", "smt": "1", "cpu_max_mhz": 5462.0, "swap_gb": 16.0,
                                 "swappiness": "10", "transparent_hugepages": "always [madvise] never",
                                 "memory_modules": {"count": 2, "total_gb": 64.0, "fits_this_machine": True, "modules": [
                                     {"Size": "32 GB", "Type": "DDR5", "Form Factor": "SODIMM", "Configured Memory Speed": "4800 MT/s",
                                      "Manufacturer": "Samsung", "Part Number": "M425R4GA3BB0-CQKOL"}] * 2}},
                    "disk": {"work": {"model": "Samsung SSD 990 2TB", "firmware": "0B2QLXL7", "size_gb": 2000.4, "fstype": "ext4",
                                      "mount": "/", "device": "nvme0n1"},
                             "sort_tmp": {"device": "nvme0n1"}},
                    "disk_settle": {"trim": {"allowed": True}, "write_mb_s": 540.0}}

    def tearDown(self):
        self.tmp.cleanup()

    def marker(self, name, **m):
        with open(os.path.join(self.W, "state", name + ".json"), "w") as f:
            json.dump(m, f)

    def test_what_ran_and_where(self):
        text = "\n".join(self.FR.machine_lines(self.C, self.chk, {}))
        self.assertIn("* Machine: AMD Ryzen 9 8945HX with Radeon Graphics; 32 hardware threads on 16 cores; 61 GB of memory "
                      "(2 x 32 GB DDR5 SODIMM at 4800 MT/s (Samsung M425R4GA3BB0-CQKOL)); threads per arm: 32.", text)
        self.assertIn("* Board: Minisforum BD795i SE, BIOS 1.05 (08/01/2025); system Ubuntu 24.04.3 LTS, kernel 6.8.0-87-generic.", text)
        self.assertIn("driver amd-pstate-epp (active), governor performance, energy preference performance, boost on, SMT on, "
                      "highest clock 5462 MHz; swap 16 GB, swappiness 10, transparent huge pages madvise.", text)
        self.assertIn("* Disk (work folder and sort scratch): Samsung SSD 990 2TB, firmware 0B2QLXL7, 2000 GB, ext4 on /; "
                      "trimmed before each arm: yes; write rate at the start 540 MB/s.", text)
        with open(os.path.join(self.W, "campaign.log"), "w") as f:
            f.write("=== run.sh %s stages: all; gl1-seq 5.11.13\n=== stage check (x)\n" % time.strftime("%Y-%m-%d %H:%M:%S",
                                                                                                   time.localtime(time.time() - 86400 * 2)))
        line = self.FR.pass_lines(self.C)[0]
        self.assertTrue(line.startswith("* Passes: 1 (run.sh started for: all); the first started "), line)
        self.assertIn("2.0 days before this report; the scripts of gl1-seq 5.11.13.", line)

    def test_the_machine_over_the_run(self):
        # two long full-load steps (one at 96 °C), a long light step, a short one; swap and energy recorded
        self.marker("a", step="a", wall_s=1200.0, cpu_s=1200.0 * 32 * 0.9, cpu_mhz_mean=4400.0, cpu_mhz_top=5100.0, temp_max_c=88.0,
                    disk_temp_max_c=55.0, peak_tree_mb=30000.0, mem_available_min_mb=20000.0, swap_in_mb=0.0, swap_out_mb=0.0,
                    energy_j=1.8e6)
        self.marker("b", step="b", wall_s=600.0, cpu_s=600.0 * 32 * 0.8, cpu_mhz_mean=4100.0, cpu_mhz_top=4900.0, temp_max_c=96.0,
                    disk_temp_max_c=61.0, peak_tree_mb=25000.0, mem_available_min_mb=15000.0, swap_in_mb=0.0, swap_out_mb=12.0,
                    energy_j=0.9e6)
        self.marker("c", step="c", wall_s=1800.0, cpu_s=1800.0, cpu_mhz_mean=900.0, cpu_mhz_top=5300.0, temp_max_c=60.0,
                    peak_tree_mb=2000.0, mem_available_min_mb=50000.0, swap_in_mb=0.0, swap_out_mb=0.0, energy_j=0.9e6)
        self.marker("d", step="d", wall_s=5.0)      # no measurements (a step done in this process)
        text = "\n".join(self.FR.over_run_lines(self.C, self.chk))
        self.assertIn("3 steps, 1.0 hours of step time. Under full load (2 steps of 10 minutes or more that kept at least 75% "
                      "of the 32 threads busy, 0.5 hours):", text)
        self.assertIn("* CPU clock, all cores: 4300 MHz (each step's mean, weighted by its time; steps from 4100 to 4400 MHz).", text)
        self.assertIn("median 96.0 °C, highest 96.0 °C; 1 of 2 such steps reached 95 °C.", text)
        self.assertIn("* CPU temperature: highest 96.0 °C; steps that reached 95 °C: 1, 0.2 hours of step time (17%).", text)
        self.assertIn("* The busiest CPU's clock: 5167 MHz (weighted by the steps' times).", text)
        self.assertIn("* Disk temperature: highest 61.0 °C.", text)
        self.assertIn("held 29.3 GB of 61 GB; the least memory the kernel had free during a step: 14.6 GB; swapped during the steps: "
                      "0 MB in, 12 MB out (1 steps swapped).", text)
        self.assertIn("* Energy (the CPU package, RAPL): 1.0 kWh over the steps.", text)

    def test_the_final_report_opens_with_the_machine(self):
        with open(os.path.join(self.W, "results", "check.json"), "w") as f:
            json.dump(self.chk, f)
        text = self.FR.build(self.C)
        i, j, k = text.index("## What ran, and where"), text.index("## Verdict"), text.index("## The machine over the run")
        self.assertLess(i, j)
        self.assertLess(j, k)
        self.assertIn("Board: Minisforum BD795i SE", text)


class VerdictKeys(unittest.TestCase):
    def test_every_error_key_a_differing_index_and_a_second_engine(self):
        import final_report as FR
        with tempfile.TemporaryDirectory() as W:
            d = os.path.join(W, "results")
            os.makedirs(d)
            eng = {"version": "gl1seq 5.8.0", "sha256": "ab" * 32}
            u = {"sample": "S", "update": "grc-v2", "label": "", "engine": eng, "truth_error": "step S truth failed: x",
                 "arms": {"full": {"wall_s": 1.0},
                          "gl1seq": {"wall_s": 1.0, "engine": dict(eng, sha256="cd" * 32),
                                     "exactness": {"exact": True, "index_equals_samtools": False}},
                          "leviosam2": {"wall_s": 1.0, "exactness": {"bam_error": "step S leviosam2 compare-bam failed: y"}}}}
            with open(os.path.join(d, "update_S_grc-v2.json"), "w") as f:
                json.dump(u, f)
            v = FR.verdict({"work": W, "main_sample": "S", "e1_updates": []}, final=False)
            got = "\n".join(v["problems"])
            self.assertIn("S grc-v2: truth_error did not finish: step S truth failed: x", got)
            self.assertIn("S grc-v2: arms/leviosam2/exactness/bam_error did not finish: step S leviosam2 compare-bam failed: y", got)
            self.assertIn("S grc-v2 gl1seq: its BAM index differs from samtools' index of the same file", got)
            self.assertIn("more than one engine build", got)


class Scripts(unittest.TestCase):
    def test_the_configuration_and_the_instructions(self):
        import inspect
        CA = v4_campaign()
        self.assertIn('"complete_machine_record": True,', inspect.getsource(CA.init))
        with open(os.path.join(ROOT, "bench", "v4", "GO.md")) as f:
            go = f.read()
        self.assertIn("sudo dmidecode -t memory > ~/gsq/%s" % hw.MODULES_FILE, go)
        self.assertIn("sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj", go)
        with open(os.path.join(ROOT, "bench", "v4", "run.sh")) as f:
            self.assertIn("; gl1-seq $(", f.read(), "each pass names its release in campaign.log")


if __name__ == "__main__":
    unittest.main()
