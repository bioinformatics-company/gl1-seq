"""The final report of a campaign for the paper (5.11.7): FINAL_REPORT.md in the work folder's results/.

    python3 -I bench/v4/final_report.py ~/gsq/v60.json

Written by run.sh after the final pass (go.sh --final), from the records the report stage gathered
(results/v4_campaign.json) and the result files themselves: what ran and on what, what is complete
and what is not (every arm that failed or was left out, with the reason), every arm of E1 and E3
against full recomputation and the truth sets, AirLift, and what the completing pass corrected.
V4_RESULTS.md, beside it, holds every table; this file is the summary the manuscript is checked
against, and it says plainly what the paper cannot cite."""
import glob
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

import report60 as R  # noqa: E402

STAGE_FILES = {"pilot": "pilot.json", "E2 replicates": "e2_replicates.json", "E3 cohort": "e3_cohort.json",
               "E4 threads": "e4_threads.json", "E5 coverage": "e5_coverage.json", "E6 successive updates": "e6_successive.json",
               "E9 planner": "e9_planner.json", "E10 CRAM": "e10_cram.json", "E11 another assembly": "e11_assembly.json",
               "E12 successive moving updates": "e12_moves.json"}


def load(p):
    try:
        with open(p) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def version() -> str:
    try:
        with open(os.path.join(ROOT, "gl1seq", "__init__.py")) as f:
            for line in f:
                if line.startswith("__version__"):
                    return line.split("=", 1)[1].strip().strip("\"'")
    except OSError:
        pass
    return "?"


def last_line(text) -> str:
    t = str(text or "").strip().splitlines()
    return (t[-1] if t else "error")[:240].replace("|", "/")


def first_line(text) -> str:
    """The line of an error that says what failed (5.11.12): a step's error begins with "step NAME
    failed: TOOL (exit N): ..." where its last line may be the tool's usage hint."""
    t = [x for x in str(text or "").strip().splitlines() if x.strip()]
    return (t[0] if t else "error")[:300].replace("|", "/")


def f5(x) -> str:
    return "–" if x is None else "%.5f" % x


# ---------------------------------------------------------------------------- 5.11.12: the verdict
# Campaigns v61 and v62 are to run once, from the start, with nothing failed, confirmed or run again. v60's
# final report did not say so of v60: its tables held the runs of E1 and E3 only, and its count of
# failures the arms only, so the two inexact arms of E12, two lift-over call sets that were never
# scored and two evaluations of E2 that failed were not among what it listed. The verdict reads every
# record of every stage.
# Arms the configuration leaves out on purpose (the reasons run_update writes); any other reason
# (a tool that is not installed or not built) is a gap.
BY_DESIGN = ("the update moves coordinates", "no list of partner loci for this update",
             "AirLift runs on the updates of airlift_updates")
# each stage's result file; e1 is its update runs, original and reports are named by the main sample
STAGE_RESULT = {"check": "check.json", "smoke": "smoke.json", "plans": "plans.json", "pilot": "pilot.json",
                "e9": "e9_planner.json", "e2": "e2_replicates.json", "e6": "e6_successive.json", "e5": "e5_coverage.json",
                "e4": "e4_threads.json", "e10": "e10_cram.json", "e12": "e12_moves.json", "e11": "e11_assembly.json",
                "e3": "e3_cohort.json", "e7": "e7_adversarial.json"}
# records a confirmation leaves on a run or an arm (campaign.confirm_full): a first result that differed
CONFIRM_KEYS = ("exactness_again", "exactness_vs_confirm", "kept_for_diagnosis")


def gl1seq_exact_required(arm: str, a: dict) -> bool:
    """Whether a gl1-seq arm must be exact, as campaign.gl1seq_inexact decides it: not a planned
    dense arm (full recomputation by plan) and not the arm without the reach check (an ablation)."""
    return arm.startswith("gl1seq") and not a.get("dense") and (a.get("variant") or {}).get("name") != "noreach"


def _nested_errors(x, path: str, out: list) -> None:
    """Every failure recorded inside a run's record, at any depth: an "error" with a value, or a key
    that ends in "_error" (evaluate.exactness's bam_error, vcf_error, index_check_error; run_update's
    truth_error)."""
    if isinstance(x, dict):
        for k, v in x.items():
            p = path + "/" + str(k)
            if (k == "error" or str(k).endswith("_error")) and v:
                out.append((path if k == "error" else p, first_line(v)))
            else:
                _nested_errors(v, p, out)
    elif isinstance(x, list):
        for i, v in enumerate(x):
            _nested_errors(v, "%s[%d]" % (path, i), out)


def verdict(C: dict, stages=None, final: bool = True) -> dict:
    """Whether the campaign ran perfectly (5.11.12), from its records: every stage asked for has its
    result (with `final`; `stages`: the stages the run was to do, by default all of the
    configuration's), no stage stopped on an error, every arm finished or was left out by the
    configuration's design, every gl1-seq arm of every run exact at its first run (none confirmed,
    none run again), every comparison and evaluation finished, the smoke cases, the pilot and E7
    exact, one machine and one engine build. Returns {"perfect", "problems", ...}."""
    d = os.path.join(C["work"], "results")
    main = C.get("main_sample")
    problems, design = [], {}
    runs = finished = gl1 = gl1_exact = 0
    for s, e in sorted((load(os.path.join(d, "stage_errors.json")) or {}).items()):
        problems.append("stage %s stopped on an error: %s" % (s, first_line((e or {}).get("error"))))
    engines = set()
    for p in sorted(glob.glob(os.path.join(d, "update_*.json"))):
        u = load(p)
        if not isinstance(u, dict):
            continue
        runs += 1
        run = "%s %s%s" % (u.get("sample"), u.get("update"), u.get("label") or "")
        eng = u.get("engine") if isinstance(u.get("engine"), dict) else {}
        if eng:
            engines.add((eng.get("version"), eng.get("sha256") or eng.get("build")))
        for s in u.get("superseded") or []:
            problems.append("%s %s: run again (%s)" % (run, s.get("arm"), last_line(s.get("why"))))
        if u.get("full_confirm"):
            problems.append("%s: full recomputation run once more to confirm a difference" % run)
        if u.get("full_restored"):
            problems.append("%s: full recomputation's BAM made again for an arm that ran after it was removed" % run)
        nested = []
        for arm, a in (u.get("arms") or {}).items():
            if not isinstance(a, dict):
                continue
            if a.get("error"):
                problems.append("%s %s failed: %s" % (run, arm, first_line(a["error"])))
                continue
            if a.get("skipped"):
                why = str(a["skipped"])
                if why.startswith(BY_DESIGN):
                    design.setdefault((arm, why), []).append(run)
                else:
                    problems.append("%s %s left out: %s" % (run, arm, why))
                continue
            finished += 1
            if isinstance(a.get("engine"), dict) and a["engine"].get("version"):
                engines.add((a["engine"].get("version"), a["engine"].get("sha256") or a["engine"].get("build")))
            if gl1seq_exact_required(arm, a):
                gl1 += 1
                if a.get("check_failed") or (a.get("exactness") or {}).get("exact") is not True:
                    problems.append("%s %s: not exact" % (run, arm))
                else:
                    gl1_exact += 1
            if (a.get("exactness") or {}).get("index_equals_samtools") is False:
                problems.append("%s %s: its BAM index differs from samtools' index of the same file" % (run, arm))
            if any(k in a for k in CONFIRM_KEYS) or a.get("rerun"):
                problems.append("%s %s: its first result was confirmed or run again" % (run, arm))
            pairs = a.get("pairs")
            if isinstance(pairs, dict) and pairs.get("skipped"):
                problems.append("%s %s: read pairs not compared (%s)" % (run, arm, pairs["skipped"]))
            _nested_errors(a, "arms/" + arm, nested)
        _nested_errors({k: v for k, v in u.items() if k not in ("arms", "superseded")}, "", nested)
        problems += ["%s: %s did not finish: %s" % (run, where.lstrip("/") or "the run", msg) for where, msg in nested]
    # the stages' own records
    sm = load(os.path.join(d, "smoke.json"))
    if isinstance(sm, dict) and (sm.get("exact") != sm.get("cases") or sm.get("errors")):
        problems.append("smoke: %s of %s cases exact, %s errors" % (sm.get("exact"), sm.get("cases"), sm.get("errors") or 0))
    pv = (load(os.path.join(d, "pilot.json")) or {}).get("verdict")
    if isinstance(pv, dict):
        problems += ["pilot: %s not exact" % x for x in pv.get("inexact") or []]
        # (5.11.18: what the pilot took from this verdict is named above, by its run)
        problems += ["pilot: %s" % x for x in pv.get("problems") or [] if not str(x).startswith("verdict: ")]
    e7 = load(os.path.join(d, "e7_adversarial.json"))
    if isinstance(e7, dict) and (e7.get("exact") != e7.get("cases") or e7.get("not_exact") or e7.get("errors")):
        problems.append("E7: %s of %s adversarial updates exact, %s errors" % (e7.get("exact"), e7.get("cases"), e7.get("errors") or 0))
    t7 = load(os.path.join(d, "e7_targeted.json"))
    if isinstance(t7, dict) and (t7.get("exact_of_those") != t7.get("must_be_exact") or t7.get("failed") or t7.get("errors")):
        problems.append("E7 targeted cases: %s of %s that must be exact are, %s errors" % (
            t7.get("exact_of_those"), t7.get("must_be_exact"), t7.get("errors") or 0))
    for name, f in (("E6", "e6_successive.json"), ("E11", "e11_assembly.json"), ("E12", "e12_moves.json"), ("E10", "e10_cram.json")):
        r = load(os.path.join(d, f))
        if not isinstance(r, dict):
            continue
        for k in ("skipped", "not_run", "error"):
            if r.get(k):
                problems.append("%s: %s" % (name, last_line(r[k])))
        for step, v in (r.get("steps") or {}).items():
            if isinstance(v, dict) and v.get("skipped"):
                problems.append("%s %s: not run (%s)" % (name, step, v["skipped"]))
    missing = []
    if final:
        want = list(stages) if stages is not None else ["check", "smoke", "plans", "pilot", "original", "reports", "e9", "e1", "e2",
                                                         "e6", "e5", "e4", "e10", "e12", "e11", "e3", "e7"]
        for s in want:
            if s == "e1":
                for nm in C.get("e1_updates") or []:
                    if not os.path.exists(os.path.join(d, "update_%s_%s.json" % (main, nm))):
                        missing.append("E1 %s" % nm)
            elif s in ("original", "reports"):
                if not os.path.exists(os.path.join(d, "%s_%s.json" % (s, main))):
                    missing.append(s)
            elif s in STAGE_RESULT and not os.path.exists(os.path.join(d, STAGE_RESULT[s])):
                missing.append(s)
        problems += ["%s: no result" % m for m in missing]
    hwr = load(os.path.join(C["work"], "hardware.json")) or {}
    if hwr.get("also"):
        problems.append("the campaign ran on more than one machine (hardware.json)")
    if len(engines) > 1:
        problems.append("more than one engine build: %s" % "; ".join("%s %s" % (v, (b or "?")[:16]) for v, b in sorted(engines, key=str)))
    return {"perfect": not problems, "problems": problems, "runs": runs, "arms_finished": finished,
            "gl1seq_arms": gl1, "gl1seq_exact": gl1_exact, "left_out_by_design": {"%s: %s" % k: v for k, v in sorted(design.items())},
            "missing": missing, "engines": sorted("%s %s" % (v, (b or "?")[:16]) for v, b in engines)}


def verdict_lines(v: dict, limit: int = 40) -> list:
    if v["perfect"] and not v["runs"]:
        return ["PERFECT: no update has run yet; nothing failed"]
    if v["perfect"]:
        head = ("PERFECT: %d update runs, %d arms finished; all %d gl1-seq arms exact at their first run; nothing failed, "
                "confirmed or run again" % (v["runs"], v["arms_finished"], v["gl1seq_arms"]))
        return [head]
    out = ["NOT PERFECT: %d problem(s) in %d update runs (%d of %d gl1-seq arms exact)" % (
        len(v["problems"]), v["runs"], v["gl1seq_exact"], v["gl1seq_arms"])]
    out += ["  * " + p for p in v["problems"][:limit]]
    if len(v["problems"]) > limit:
        out.append("  * ... and %d more" % (len(v["problems"]) - limit))
    return out


# ---------------------------------------------------------------------------- 5.11.13: the machine
HOT_C = 95.0      # the 8945HX's limit is 100 °C (Tctl): a step whose hottest moment reached 95 °C ran at or near it
FULL_LOAD = 0.75  # a step that kept at least this share of the threads busy (CPU time over wall time and threads)
LONG_S = 600      # ... for ten minutes or more


def _g(x, fmt="%.0f", none="–"):
    return none if x is None else fmt % x


def machine_lines(C: dict, chk: dict, hwd: dict) -> list:
    """The machine as the check stage recorded it: CPU, memory and its modules, board and firmware,
    system, CPU policy, swap, disk (5.11.13: hw.platform_info; earlier campaigns have less)."""
    import hw
    pl = chk.get("platform") or {}
    dmi = pl.get("dmi") or {}
    T = (chk.get("settings") or {}).get("threads") or C.get("threads")
    out = ["* Machine: %s; %s hardware threads%s; %s GB of memory (%s); threads per arm: %s." % (
        chk.get("cpu") or hwd.get("cpu") or "?", chk.get("cores") or "?",
        " on %s cores" % pl["cores"] if pl.get("cores") else "",
        "%.0f" % chk["memory_gb"] if chk.get("memory_gb") else "?",
        hw.modules_summary(pl.get("memory_modules")) if pl else "modules not recorded before 5.11.13", T)]
    if pl:
        out.append("* Board: %s %s%s, BIOS %s (%s); system %s, kernel %s." % (
            dmi.get("board_vendor") or "?", dmi.get("board_name") or "?",
            " (%s %s)" % (dmi.get("sys_vendor"), dmi.get("product_name")) if dmi.get("product_name") and dmi.get("product_name") not in (
                "Default string", "To be filled by O.E.M.") else "",
            dmi.get("bios_version") or "?", dmi.get("bios_date") or "?", pl.get("os") or "?", pl.get("kernel") or "?"))
        out.append("* CPU policy: driver %s%s, governor %s%s, boost %s, SMT %s, highest clock %s MHz; swap %s GB, swappiness %s, "
                   "transparent huge pages %s." % (
                       pl.get("cpu_driver") or "?", " (%s)" % pl["amd_pstate"] if pl.get("amd_pstate") else "",
                       pl.get("cpu_governor") or "?", ", energy preference %s" % pl["cpu_epp"] if pl.get("cpu_epp") else "",
                       {"1": "on", "0": "off"}.get(str(pl.get("cpu_boost")), pl.get("cpu_boost") or "?"),
                       {"1": "on", "0": "off"}.get(str(pl.get("smt")), pl.get("smt") or "?"), _g(pl.get("cpu_max_mhz")),
                       _g(pl.get("swap_gb"), "%.0f", "?"), pl.get("swappiness") or "?",
                       ((pl.get("transparent_hugepages") or "?").split("[")[-1].split("]")[0])))
    dk = (chk.get("disk") or {}).get("work") or {}
    if dk:
        st = chk.get("disk_settle") or {}
        out.append("* Disk (work folder and sort scratch%s): %s, firmware %s, %s, %s on %s; trimmed before each arm: %s; "
                   "write rate at the start %s MB/s." % (
                       "" if ((chk.get("disk") or {}).get("sort_tmp") or {}).get("device") == dk.get("device") else ": the work folder's",
                       dk.get("model") or "?", dk.get("firmware") or "?",
                       "%.0f GB" % dk["size_gb"] if dk.get("size_gb") else "?", dk.get("fstype") or "?", dk.get("mount") or "?",
                       "yes" if (st.get("trim") or {}).get("allowed") else "no", _g(st.get("write_mb_s"))))
    return out


def pass_lines(C: dict) -> list:
    """The passes of run.sh over this campaign (campaign.log): when, which stages, which release."""
    log = os.path.join(C["work"], "campaign.log")
    starts = []
    try:
        with open(log, errors="replace") as f:
            for line in f:
                if line.startswith("=== run.sh ") and " stages: " in line:
                    starts.append(line.strip())
    except OSError:
        return []
    if not starts:
        return []
    rel = sorted({x.split("; gl1-seq ", 1)[1].strip() for x in starts if "; gl1-seq " in x})
    first = " ".join(starts[0].split()[2:4])
    try:
        days = (time.time() - time.mktime(time.strptime(first, "%Y-%m-%d %H:%M:%S"))) / 86400
    except ValueError:
        days = None
    return ["* Passes: %d (run.sh started for: %s%s); the first started %s, %s before this report; the scripts of gl1-seq %s." % (
        len(starts), "; ".join(x.split(" stages: ", 1)[1].split("; gl1-seq ")[0] for x in starts[:6]),
        "; ..." if len(starts) > 6 else "", first, "%.1f days" % days if days is not None else "?",
        ", ".join(rel) if rel else "(not named before 5.11.12)")]


def over_run_lines(C: dict, chk: dict) -> list:
    """What every step recorded about the machine while it ran (its marker in WORK/state): the CPU's
    clock and temperature, the disk's temperature, memory and swap, energy (5.11.13)."""
    ms = []
    for p in glob.glob(os.path.join(C["work"], "state", "*.json")):
        m = load(p)
        if isinstance(m, dict) and m.get("wall_s") and m.get("cpu_s") is not None:
            ms.append(m)
    if not ms:
        return ["No step recorded the machine (no step markers)."]
    T = int((chk.get("settings") or {}).get("threads") or C.get("threads") or 0) or None
    total = sum(m["wall_s"] for m in ms)
    full = [m for m in ms if T and m["wall_s"] >= LONG_S and m["cpu_s"] / (m["wall_s"] * T) >= FULL_LOAD]
    fw = sum(m["wall_s"] for m in full)

    def wmean(rows, key):
        have = [(m[key], m["wall_s"]) for m in rows if m.get(key) is not None]
        w = sum(t for _, t in have)
        return sum(x * t for x, t in have) / w if w else None

    temps = [m["temp_max_c"] for m in ms if m.get("temp_max_c") is not None]
    hot = [m for m in ms if (m.get("temp_max_c") or 0) >= HOT_C]
    full_t = sorted(m["temp_max_c"] for m in full if m.get("temp_max_c") is not None)
    clocks = [m["cpu_mhz_mean"] for m in full if m.get("cpu_mhz_mean") is not None]
    out = ["Every step's marker holds what the machine did while it ran; %d steps, %.1f hours of step time. Under full load "
           "(%d steps of %d minutes or more that kept at least %d%% of the %s threads busy, %.1f hours):" % (
               len(ms), total / 3600, len(full), LONG_S // 60, int(FULL_LOAD * 100), T or "?", fw / 3600), ""]
    out.append("* CPU clock, all cores: %s MHz (each step's mean, weighted by its time; steps from %s to %s MHz)." % (
        _g(wmean(full, "cpu_mhz_mean")), _g(min(clocks) if clocks else None), _g(max(clocks) if clocks else None)))
    out.append("* CPU temperature, the hottest moment of each step: median %s °C, highest %s °C; %d of %d such steps reached %.0f °C."
               % (_g(full_t[len(full_t) // 2] if full_t else None, "%.1f"), _g(full_t[-1] if full_t else None, "%.1f"),
                  sum(1 for x in full_t if x >= HOT_C), len(full), HOT_C))
    out += ["", "Over every step:", ""]
    top = wmean(ms, "cpu_mhz_top")
    out.append("* CPU temperature: highest %s °C; steps that reached %.0f °C: %d, %.1f hours of step time (%.0f%%)." % (
        _g(max(temps) if temps else None, "%.1f"), HOT_C, len(hot), sum(m["wall_s"] for m in hot) / 3600,
        100.0 * sum(m["wall_s"] for m in hot) / total if total else 0))
    out.append("* The busiest CPU's clock: %s." % ("%s MHz (weighted by the steps' times)" % _g(top) if top is not None
                                                     else "not recorded (5.11.13 records it)"))
    dt = [m["disk_temp_max_c"] for m in ms if m.get("disk_temp_max_c") is not None]
    out.append("* Disk temperature: highest %s °C." % _g(max(dt) if dt else None, "%.1f"))
    peak = max((m.get("peak_tree_mb") or 0 for m in ms), default=0)
    avail = [m["mem_available_min_mb"] for m in ms if m.get("mem_available_min_mb") is not None]
    sw = [m for m in ms if "swap_in_mb" in m or "swap_out_mb" in m]
    out.append("* Memory: the largest step's processes held %.1f GB of %s GB; the least memory the kernel had free during a step: %s; "
               "swapped during the steps: %s." % (
                   peak / 1024, "%.0f" % chk["memory_gb"] if chk.get("memory_gb") else "?",
                   "%.1f GB" % (min(avail) / 1024) if avail else "not recorded (5.11.13 records it)",
                   ("%.0f MB in, %.0f MB out (%d steps swapped)" % (
                       sum(m.get("swap_in_mb") or 0 for m in sw), sum(m.get("swap_out_mb") or 0 for m in sw),
                       sum(1 for m in sw if (m.get("swap_in_mb") or 0) + (m.get("swap_out_mb") or 0) > 0)))
                   if sw else "not recorded (5.11.13 records it)"))
    en = [m["energy_j"] for m in ms if m.get("energy_j") is not None]
    out.append("* Energy (the CPU package, RAPL): %s." % ("%.1f kWh over the steps" % (sum(en) / 3.6e6) if en else
                                                         "not recorded (the counter was not readable: GO.md M0)"))
    return out


def build(C: dict) -> str:
    d = os.path.join(C["work"], "results")
    o = load(os.path.join(d, "v4_campaign.json")) or {}
    ups = [load(p) for p in sorted(glob.glob(os.path.join(d, "update_*.json")))]
    ups = [u for u in ups if isinstance(u, dict)]
    chk = load(os.path.join(d, "check.json")) or {}
    main, head = C.get("main_sample"), C.get("headline_update")
    L = ["# Campaign %s: final results for the paper" % C.get("campaign", os.path.basename(C["work"])), "",
         "Written %s by gl1-seq %s (bench/v4/final_report.py) from %s. Every number is read from the records there; "
         "V4_RESULTS.md, beside this file, holds every table and figure." % (time.strftime("%Y-%m-%d %H:%M"), version(), d), ""]
    # ------------------------------------------------------------------ provenance
    eng = {}
    for u in ups:
        if isinstance(u.get("engine"), dict):
            eng = u["engine"]
            break
    hwd = chk.get("hardware") or {}
    v = verdict(C)
    L += ["## What ran, and where", ""] + machine_lines(C, chk, hwd)
    L += ["* Engine: %s (build %s); %s." % (eng.get("version") or "?", (eng.get("sha256") or eng.get("build") or "?")[:16],
                                           "the same build for the whole campaign" if len(v["engines"]) <= 1
                                           else "MORE THAN ONE BUILD: " + "; ".join(v["engines"])),
          "* Programs: " + "; ".join("%s %s" % (k, x) for k, x in sorted((chk.get("tools") or {}).items())) + "."]
    L += pass_lines(C) + [""]
    # ------------------------------------------------------------------ 5.11.12: the verdict over every record
    L += ["## Verdict", ""] + verdict_lines(v, limit=200) + [""]
    if v["left_out_by_design"]:
        L.append("Left out by the configuration's design (not gaps): " + "; ".join(
            "%s (%d runs)" % (k, len(runs_)) for k, runs_ in v["left_out_by_design"].items()) + ".")
        L.append("")
    # ------------------------------------------------------------------ 5.11.13: the machine while the campaign ran
    L += ["## The machine over the run", ""] + over_run_lines(C, chk) + [""]
    # ------------------------------------------------------------------ completeness
    failed, skipped, finished = [], {}, 0
    for u in ups:
        run = "%s %s%s" % (u.get("sample"), u.get("update"), u.get("label") or "")
        for arm, a in (u.get("arms") or {}).items():
            if not isinstance(a, dict):
                continue
            if a.get("error"):
                failed.append((run, arm, last_line(a["error"])))
            elif a.get("skipped"):
                skipped.setdefault((arm, str(a["skipped"])), []).append(run)
            else:
                finished += 1
    missing = [k for k, f in STAGE_FILES.items() if not os.path.exists(os.path.join(d, f))]
    L += ["## Completeness", "",
          "%d update runs; %d arms finished, %d failed, %d left out." % (len(ups), finished, len(failed), sum(len(v) for v in skipped.values())),
          "Stages without a result file: %s." % (", ".join(missing) if missing else "none"), ""]
    if failed:
        L += ["Arms that failed (the paper cannot cite them):", ""]
        L += R.tbl(["run", "arm", "error (last line)"], [list(x) for x in failed])
        L.append("")
    if skipped:
        L += ["Arms left out, and why:", ""]
        L += R.tbl(["arm", "reason", "runs"], [[a, why, len(runs)] for (a, why), runs in sorted(skipped.items())])
        L.append("")
    pv = (load(os.path.join(d, "pilot.json")) or {}).get("verdict") or {}
    if pv:
        L += ["Pilot (%s of %s): %s inexact gl1-seq arms; %d problems%s." % (
            R.pct(pv.get("fraction"), 0), main, len(pv.get("inexact") or []), len(pv.get("problems") or []),
            "".join("\n  * " + p for p in (pv.get("problems") or [])[:20])), ""]
    # ------------------------------------------------------------------ E1 and E3 by update
    rows = [r for r in (o.get("rows") or []) if not r.get("label")]
    order = {"full": 0}
    runs = []
    for r in rows:
        k = (r["sample"], r["update"])
        if k not in runs:
            runs.append(k)
    runs.sort(key=lambda k: (k[0] != main, k[0], k[1] != head, k[1]))
    L += ["## Every arm against full recomputation and the truth", "",
          "Time is the arm's wall time; x full is full recomputation's time over it. Exact: the BAM's records in order, and the "
          "calls in every field, equal to full recomputation's. Reads differing: primary records not as full recomputation "
          "placed them (any field); misplaced: placed elsewhere or mapped in one file only. Calls identical: full "
          "recomputation's records the arm has in every field. F1 against full recomputation's calls and against the "
          "truth set, both normalised the same way (5.11.2) and with the records outside the VCF alphabet set aside (5.11.6).", ""]
    for smp, upd in runs:
        sel = sorted([r for r in rows if (r["sample"], r["update"]) == (smp, upd)],
                     key=lambda r: (order.get(r["arm"], 1 if r["arm"].startswith("gl1seq") else 2), r["arm"]))
        L += ["### %s, %s" % (smp, upd), ""]
        L += R.tbl(["arm", "time", "x full", "exact", "reads differing", "misplaced", "calls identical", "F1 vs full", "F1 vs truth"],
                   [[r["arm"] + (" (failed)" if r.get("error") else " (left out)" if r.get("skipped") else ""),
                     R.fmt_s(r.get("wall_s")), "%.2f" % r["speedup"] if r.get("speedup") else "–",
                     R.yes(r.get("exact")) if r["arm"].startswith("gl1seq") else ("–" if r["arm"] == "full" else
                                                                                R.yes(bool(r.get("alignments_identical")) and bool(r.get("calls_equal")))
                                                                                if r.get("alignments_identical") is not None or r.get("calls_equal") is not None else "–"),
                     R.pct(r.get("reads_differing"), 3), R.pct(r.get("reads_misplaced"), 3),
                     R.pct(r.get("calls_identical_of_full"), 3), f5(r.get("f1_vs_full")), f5(r.get("f1_vs_truth"))]
                    for r in sel if not (r.get("skipped") and r["arm"] != "airlift")])
        L.append("")
    # ------------------------------------------------------------------ AirLift and the corrections
    L += R.airlift_lines(o.get("airlift") or [], o.get("full_restored") or [])
    L += ["", "## What the completing pass corrected", ""]
    sup = o.get("superseded") or []
    L.append("* Arms run again, their earlier results kept beside the new ones: %d%s." % (
        len(sup), "".join("\n  * %s %s: %s" % (s.get("run"), s.get("arm"), last_line(s.get("why"))) for s in sup[:30])))
    al = [x for x in (o.get("alphabet") or []) if (x.get("records") or 0) > 0]
    by_run: dict = {}
    for x in al:
        g = by_run.setdefault(x.get("run"), {"sets": 0, "inputs": 0, "records": 0, "examples": []})
        g["inputs" if "input" in str(x.get("where")) else "sets"] += 1
        g["records"] = max(g["records"], x.get("records") or 0)
        g["examples"] += [e for e in (x.get("examples") or []) if e not in g["examples"]]
    L.append("* Records outside the VCF alphabet set aside (5.11.6): %s." % (
        "; ".join("%s: %d (%s) in %d call sets scored and %d lift-over inputs" % (
            run, g["records"], ", ".join(g["examples"][:3]), g["sets"], g["inputs"]) for run, g in by_run.items())
        if al else "none in any call set or lift-over input"))
    norms = o.get("norm_rows") or []
    L.append("* Call sets normalised before scoring (5.11.2): %d." % len(norms))
    L += ["", "## Not available to the paper", ""]
    gaps = ["%s %s: failed (%s)" % (r, a, e) for r, a, e in failed]
    gaps += ["%s: no result file" % m for m in missing]
    gaps += ["AirLift %s: %s" % (", ".join(runs_), why) for (a, why), runs_ in skipped.items() if a == "airlift"
             and "airlift_updates" not in why]
    # 5.11.12: and every evaluation or step inside a run that did not finish (v60's lift-over call
    # sets that were never scored, E2's failed evaluations), every arm left out for want of a tool,
    # every E12 step that did not run
    arm_failed = {"%s %s" % (r, a) for r, a, _ in failed}
    gaps += [p for p in v["problems"] if (" did not finish: " in p or " left out: " in p or "not compared" in p or ": not run (" in p
                                         or p.startswith("stage ")) and not any(p.startswith(x + " failed: ") for x in arm_failed)]
    L += ["* " + g for g in gaps] if gaps else ["Nothing: every stage and arm of the configuration finished."]
    return "\n".join(L) + "\n"


def main() -> None:
    """final_report.py CONFIG                      FINAL_REPORT.md, then the verdict
       final_report.py CONFIG --verdict [--stages "S ..."] [--so-far]
                                                  the verdict alone (5.11.12): over the stages named
                                                  (all by default); --so-far: stages not yet run are
                                                  not counted against it. Exit status 0 when perfect."""
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("config")
    ap.add_argument("--verdict", action="store_true")
    ap.add_argument("--stages", default="")
    ap.add_argument("--so-far", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, HERE)
    import campaign
    C = campaign.load(a.config)
    # the stages of a run (run.sh passes its own): "all" or none named is the whole campaign; stages
    # that write no result file of their own (references, report) ask for nothing
    named = a.stages.split()
    stages = None if not named or "all" in named else [s for s in named if s not in ("report", "references")]
    if a.verdict:
        v = verdict(C, stages=stages, final=not a.so_far)
        print("\n".join(verdict_lines(v)))
        sys.exit(0 if v["perfect"] else 1)
    text = build(C)
    out = os.path.join(C["work"], "results", "FINAL_REPORT.md")
    with open(out + ".tmp", "w") as f:
        f.write(text)
    os.replace(out + ".tmp", out)
    print("wrote", out)
    print("\n".join(verdict_lines(verdict(C))))


if __name__ == "__main__":
    main()
