"""The parts of the campaign's report that 5.11 (campaign v60) adds: where each update comes from,
the disk under each arm, the calls' reach check, the alignment rules side by side, the reads bound
to their analysis, accuracy against the truth sets by stratum, lifted calls as variants, another
assembly (E11), successive moving updates (E12), the targeted cases (E7) and the planner's estimate
from pairs drawn across the input. report.py calls collect() from build() and sections() from
markdown(). Standard library only."""
from __future__ import annotations

import glob
import json
import os
import statistics
from typing import Dict, List, Optional


def _load(path: str):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def fmt_s(s: Optional[float]) -> str:
    if s is None:
        return "–"
    if s < 120:
        return "%.1f s" % s
    if s < 7200:
        return "%.1f min" % (s / 60)
    return "%.2f h" % (s / 3600)


def pct(x: Optional[float], d: int = 2) -> str:
    return "–" if x is None else "%.*f%%" % (d, 100 * x)


def share(a, b, d: int = 2) -> str:
    """a as a share of b ("–" when either is missing or b is 0)."""
    return pct(a / b, d) if a is not None and b else "–"


def num(x) -> str:
    return "–" if x is None else ("{:,}".format(x) if isinstance(x, int) else "%.4g" % x)


def gb(x: Optional[float]) -> str:
    return "–" if x is None else ("%.2f GB" % (x / 1e9) if x >= 1e8 else "%.1f MB" % (x / 1e6))


def tbl(head: List[str], rows: List[list]) -> List[str]:
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return out


def yes(x) -> str:
    return {True: "yes", False: "NO", None: "–"}.get(x, str(x))


# ----------------------------------------------------------------------------- collecting
def collect(C: dict, out: dict) -> None:
    """Add the 5.11 result files and what is derived from the update records to the report's data."""
    d = os.path.join(C["work"], "results")
    out["e11"] = _load(os.path.join(d, "e11_assembly.json"))
    out["e12"] = _load(os.path.join(d, "e12_moves.json"))
    out["e7_targeted"] = _load(os.path.join(d, "e7_targeted.json"))
    ups = out.get("updates") or []
    main, head = C.get("main_sample"), C.get("headline_update")
    # every arm's start: the disk's write rate, whether it was trimmed, temperatures
    disk = []
    for r in ups:
        for arm, a in (r.get("arms") or {}).items():
            st = (a or {}).get("settle") if isinstance(a, dict) else None
            ds = (st or {}).get("disk") or {}
            if not st:
                continue
            disk.append({"run": "%s %s%s" % (r.get("sample"), r.get("update"), r.get("label") or ""), "arm": arm,
                         "write_mb_s": ds.get("write_mb_s"), "probes": ds.get("probes_mb_s"), "below_floor": ds.get("below_floor"),
                         "trimmed": (ds.get("trim") or {}).get("allowed"), "waited_s": ds.get("waited_s"),
                         "trim_s": sum((m or {}).get("seconds") or 0 for m in ((ds.get("trim") or {}).get("mounts") or {}).values()) or None,
                         "disk_temp_start_c": max((ds.get("temps_c") or {}).values(), default=None),
                         "disk_temp_max_c": a.get("disk_temp_max_c"), "cpu_temp_max_c": a.get("temp_max_c"),
                         "wall_s": a.get("wall_s"), "write_bytes": a.get("write_bytes"),
                         "after_aligner_s": max([x.get("after_aligner_s") for x in (a.get("steps") or {}).values()
                                                 if isinstance(x, dict) and x.get("after_aligner_s") is not None] or [None],
                                                key=lambda x: x or 0)})
    out["disk_rows"] = disk
    # 5.11.2: what the stage after the aligner waited for, per arm that recorded it (and the original
    # analyses' own steps and their controls')
    stage = []
    for smp, og in (out.get("original") or {}).items():
        for arm, m in (("original", (og or {}).get("map")), ("original control", ((og or {}).get("control") or {}).get("map"))):
            if isinstance(m, dict) and isinstance(m.get("after_aligner"), dict) and (m["after_aligner"].get("seconds") or 0) >= 1:
                stage.append(dict({"run": smp, "arm": arm}, **m["after_aligner"]))
    for r in ups:
        for arm, a in (r.get("arms") or {}).items():
            for x in ((a or {}).get("steps") or {}).values() if isinstance(a, dict) else ():
                if isinstance(x, dict) and isinstance(x.get("after_aligner"), dict) and (x["after_aligner"].get("seconds") or 0) >= 1:
                    stage.append(dict({"run": "%s %s%s" % (r.get("sample"), r.get("update"), r.get("label") or ""), "arm": arm},
                                      **x["after_aligner"]))
    # a campaign started before 5.11.2 and watched from outside (stagewatch.py): its stages, for the
    # steps that did not record their own
    try:
        import stagewatch as SW
        have = {(r["run"], r["arm"]) for r in stage}
        for w in SW.read_stages(os.path.join(C["work"], "results", "stage_watch.jsonl")):
            run, arm = SW.run_and_arm(w.get("step"))
            if (run, arm) not in have and (w.get("seconds") or 0) >= 1:
                stage.append(dict({k: v for k, v in w.items() if k not in ("format", "step")}, run=run, arm=arm))
    except ImportError:
        pass
    out["stage_rows"] = stage
    # the headline update's gl1-seq arms under each rule, and without the reach check
    lad = []
    for r in ups:
        if r.get("update") != head or r.get("sample") != main or r.get("label"):
            continue
        fw = ((r.get("arms") or {}).get("full") or {}).get("wall_s")
        for arm, a in sorted((r.get("arms") or {}).items()):
            if not arm.startswith("gl1seq") or not isinstance(a, dict) or a.get("dense"):
                continue
            c, cp, ex = a.get("classify") or {}, a.get("callplan") or {}, a.get("exactness") or {}
            lad.append({"arm": arm, "variant": (a.get("variant") or {}).get("name") or "the campaign's rule",
                        "semantics": c.get("semantics"), "calls": cp.get("semantics"), "zone_rule": c.get("zone_rule"),
                        "pairs": c.get("pairs"), "to_remap": c.get("to_remap"),
                        "fraction_remapped": (c.get("to_remap", 0) / c["pairs"]) if c.get("pairs") else None,
                        "wall_s": a.get("wall_s"), "speedup": (fw / a["wall_s"]) if fw and a.get("wall_s") else None,
                        "cpu_s": a.get("cpu_s"), "exact": ex.get("exact"), "error": a.get("error"),
                        "tiles": cp.get("tiles"), "called_tiles": cp.get("called_tiles"),
                        "called_for_reach": cp.get("called_for_reach"), "steps": a.get("steps")})
    def rule_no(r):                                  # /3, /4, /7, /8; the arm without the reach check last
        sem = str(r.get("semantics") or "")
        tail = sem.rsplit("/", 1)[-1]
        return (r.get("variant") == "noreach", int(tail) if tail.isdigit() else 99, r["arm"])
    lad.sort(key=rule_no)
    out["rule_ladder"] = lad
    # the calls' reach check, per gl1-seq arm that ran with it
    reach = []
    for r in ups:
        for arm, a in sorted((r.get("arms") or {}).items()):
            if not arm.startswith("gl1seq") or not isinstance(a, dict) or a.get("dense") or a.get("error"):
                continue
            cp, rr = a.get("callplan") or {}, a.get("reach") or {}
            if cp.get("reach_checked") is None and not rr:
                continue
            reach.append({"run": "%s %s%s" % (r.get("sample"), r.get("update"), r.get("label") or ""), "arm": arm,
                          "tiles": cp.get("tiles"), "called_tiles": cp.get("called_tiles"), "reach_checked": cp.get("reach_checked"),
                          "called_for_reach": cp.get("called_for_reach"),
                          "reused_beyond_margin": cp.get("reused_with_reach_beyond_pad_margin"),
                          "listed": rr.get("tiles_listed"), "beyond_pad": rr.get("tiles_reaching_beyond_pad"),
                          "widest": rr.get("widest_reach_beyond_a_tile"), "cut_at_cap": rr.get("sides_cut_at_cap"),
                          "mode": rr.get("mode"), "reach_s": ((a.get("steps") or {}).get("reach") or {}).get("wall_s"),
                          "exact": (a.get("exactness") or {}).get("exact")})
    out["reach_rows"] = reach
    # the reads check of every gl1-seq arm
    rc = {"arms": 0, "checked": 0, "not_checked": []}
    for r in ups:
        for arm, a in (r.get("arms") or {}).items():
            if arm.startswith("gl1seq") and isinstance(a, dict) and not a.get("dense") and not a.get("error"):
                rc["arms"] += 1
                if ((a.get("classify") or {}).get("reads") or {}).get("digest_checked"):
                    rc["checked"] += 1
                else:
                    rc["not_checked"].append("%s %s%s %s" % (r.get("sample"), r.get("update"), r.get("label") or "", arm))
    out["reads_check"] = rc
    # accuracy by truth set and stratum; lifted calls as variants
    acc, lifted, acc_written, norms = [], [], [], []
    for r in ups:
        if r.get("label"):
            continue
        # 5.11.2: the scores of the normalised call sets, and (kept from an earlier pass) of the
        # same files as the tools wrote them
        for ca, rows in ((r.get("calls_accuracy") or {}, acc), (r.get("calls_accuracy_as_written") or {}, acc_written)):
            for arm, e in ca.items():
                if not isinstance(e, dict):
                    continue
                ri = e.get("rtg_input") or {}
                if rows is acc and isinstance(ri.get("norm"), dict) and not e.get("identical_to_full"):
                    norms.append(dict({"sample": r.get("sample"), "update": r.get("update"), "arm": arm}, **ri["norm"]))
                for tlabel, by in (e.get("truth") or {}).items():
                    for stratum, m in (by or {}).items():
                        if isinstance(m, dict) and m.get("f1") is not None:
                            rows.append({"sample": r.get("sample"), "update": r.get("update"), "arm": arm, "truth": tlabel, "stratum": stratum,
                                         "bases": ((r.get("strata") or {}).get(tlabel) or {}).get(stratum),
                                         "identical_to_full": bool(e.get("identical_to_full")), "reference": e.get("reference") or "new",
                                         "normalised": bool(ri.get("normalised")),
                                         **{k: m.get(k) for k in ("tp_baseline", "tp_call", "fp", "fn", "precision", "recall", "f1")}})
        for arm, a in (r.get("arms") or {}).items():
            if isinstance(a, dict) and isinstance(a.get("normalized"), dict):
                lifted.append(dict({"sample": r.get("sample"), "update": r.get("update"), "arm": arm,
                                    "ref_not_reference": (a.get("ref_check") or {}).get("ref_not_reference"),
                                    "wall_s": a.get("wall_s")}, **a["normalized"]))
    out["accuracy_rows"] = acc
    out["accuracy_rows_as_written"] = acc_written
    out["norm_rows"] = norms
    out["lifted_rows"] = lifted
    # 5.11.5: the audits by class, and what the accuracy scores rest on
    out["audit_classes"] = audit_classes(ups, C)
    out["accuracy_detail"] = [{"sample": r.get("sample"), "update": r.get("update"), **r["accuracy_detail"]}
                              for r in ups if not r.get("label") and isinstance(r.get("accuracy_detail"), dict)]
    out["alphabet"] = alphabet_rows(ups)
    out["airlift"] = airlift_rows(ups)
    out["full_restored"] = [dict({"run": "%s %s%s" % (r.get("sample"), r.get("update"), r.get("label") or "")},
                                 **{k: v for k, v in r["full_restored"].items() if k != "digests"})
                            for r in ups if isinstance(r.get("full_restored"), dict)]


def airlift_rows(ups: List[dict]) -> List[dict]:
    """5.11.7: every AirLift run, with what it chose and what it cost, beside full recomputation."""
    rows = []
    for r in ups:
        a = (r.get("arms") or {}).get("airlift")
        if not isinstance(a, dict) or a.get("skipped"):
            continue
        info = a.get("airlift") or {}
        prep = (info.get("preparation") or {}).get("steps") or {}
        full = (r.get("arms") or {}).get("full") or {}
        pr, ex = a.get("pairs") or {}, a.get("exactness") or {}
        ca = (r.get("calls_accuracy") or {}).get("airlift") or {}
        rows.append({"run": "%s %s%s" % (r.get("sample"), r.get("update"), r.get("label") or ""), "label": r.get("label") or "",
                     "error": a.get("error"), "wall_s": a.get("wall_s"), "full_wall_s": full.get("wall_s"),
                     "read_length": (info.get("read_length") or {}).get("read_length"), "max_errors": info.get("max_errors"),
                     "prep_s": (info.get("preparation") or {}).get("wall_s"), "bwa_index_s": (info.get("preparation") or {}).get("bwa_index_s"),
                     "updated": (prep.get("updated") or {}).get("result"), "regions": (prep.get("regions") or {}).get("result"),
                     "selection": info.get("selection"), "pairs": info.get("pairs"),
                     "reads_differing": pr.get("fraction_differing"), "reads_misplaced": pr.get("fraction_placement_or_mapping"),
                     "pairs_skipped": pr.get("skipped"), "exact": ex.get("exact"),
                     "f1_vs_full": (ca.get("vs_full") or {}).get("f1"), "f1_vs_truth": (ca.get("vs_truth") or {}).get("f1"),
                     "aln_failed": ((prep.get("aln_failed") or {}).get("error") if isinstance(prep.get("aln_failed"), dict) else None),
                     "steps": {k: (v or {}).get("wall_s") for k, v in (a.get("steps") or {}).items()}})
    return rows


def airlift_lines(rows: List[dict], restored: List[dict]) -> List[str]:
    """5.11.7: AirLift, what its pipeline chose in each run and what that cost."""
    if not rows and not restored:
        return []
    L = ["", "## AirLift (5.11.7)", "",
         "AirLift's published pipeline (github.com/CMU-SAFARI/AirLift, commit 038a558, run_pipeline.sh with FastRemap) on the "
         "update's exact chain: every base the certified plan copies unchanged in a block, every changed base in a gap (AirLift "
         "asks for an exact chain). Its region steps are those of its scripts (bench/v4/airlift.py); the campaign's changes: 4% "
         "of the read length as the errors allowed, FastRemap with the library's insert size, a pair chosen by either mate "
         "mapped again whole with the campaign's minimap2 command, its records in place of the lifted ones. The update's "
         "preparation (regions, bwa aln of their sequence, similar and retired regions) is shared by the samples and kept "
         "apart from each run's time, as LevioSAM2's chain index; bwa's index of the old reference is made once.", ""]
    if rows:
        L += tbl(["run", "read length, errors", "updated regions (bases)", "similar (bases)", "retired (bases)",
                  "pairs mapped again: by region, unlifted only, all", "preparation", "AirLift", "full",
                  "reads differing", "misplaced or unmapped", "F1 vs full", "F1 vs truth"],
                 [[r["run"] + (" (failed)" if r.get("error") else ""),
                   "%s, %s" % (num(r.get("read_length")), num(r.get("max_errors"))),
                   "%s (%s)" % (num((r.get("updated") or {}).get("regions")), num((r.get("updated") or {}).get("bases"))),
                   num((r.get("regions") or {}).get("bases")),
                   "%s (%s)" % (num((r.get("regions") or {}).get("retired_regions")), num((r.get("regions") or {}).get("retired_bases"))),
                   "%s, %s, %s" % (num((r.get("pairs") or {}).get("chosen_by_region")), num((r.get("pairs") or {}).get("unlifted_only")),
                                   num((r.get("pairs") or {}).get("pairs"))),
                   fmt_s(r.get("prep_s")) + (" (+ bwa index, made once: %s)" % fmt_s(r["bwa_index_s"]) if r.get("bwa_index_s") else ""),
                   fmt_s(r.get("wall_s")), fmt_s(r.get("full_wall_s")),
                   pct(r.get("reads_differing"), 3) if r.get("reads_differing") is not None else ("not compared" if r.get("pairs_skipped") else "–"),
                   pct(r.get("reads_misplaced"), 3), "%.5f" % r["f1_vs_full"] if r.get("f1_vs_full") is not None else "–",
                   "%.5f" % r["f1_vs_truth"] if r.get("f1_vs_truth") is not None else "–"] for r in rows])
    for r in rows:
        if r.get("aln_failed"):
            L += ["", "%s: bwa aln failed on the regions (%s); as run_pipeline.sh, which checks no exit status, the pipeline "
                  "went on without their placements." % (r["run"], str(r["aln_failed"]).strip().splitlines()[-1][:200])]
    if restored:
        L += ["", "Full recomputation's BAM made again for an arm added after it was removed (outside every arm's time; its "
              "records against the first run's by digest):", ""]
        L += tbl(["run", "time", "equal to the first run"],
                 [[x["run"], fmt_s(x.get("wall_s")), yes(x.get("bam_equal_to_first_run")) if not x.get("error") else "failed: " + str(x["error"])[-200:]]
                  for x in restored])
    return L


def alphabet_rows(ups: List[dict]) -> List[dict]:
    """5.11.6: every call set and lift-over input with records outside the VCF alphabet (REF or ALT
    with a character other than A, C, G, T or N), with the examples the records name; and how many
    call sets were checked. One row per update, label and call set."""
    rows: List[dict] = []
    checked = 0
    for r in ups:
        ca = r.get("calls_accuracy") or {}
        run = "%s %s%s" % (r.get("sample"), r.get("update"), r.get("label") or "")
        for arm, e in ca.items():
            oa = ((e or {}).get("rtg_input") or {}).get("outside_alphabet") if isinstance(e, dict) else None
            if isinstance(oa, dict):
                checked += 1
                if oa.get("records"):
                    rows.append({"run": run, "where": "%s, scored" % arm, "records": oa["records"], "examples": oa.get("examples") or [],
                                 "shared": arm in ("full", "original")})
        for arm, a in (r.get("arms") or {}).items():
            ip = (a or {}).get("input_policy") if isinstance(a, dict) else None
            if isinstance(ip, dict):
                checked += 1
                if ip.get("set_aside"):
                    rows.append({"run": run, "where": "%s, input to the tool" % arm, "records": ip["set_aside"],
                                 "examples": ip.get("examples") or []})
    return [{"checked": checked}] + rows


def binom_upper(n: int, k: int = 0, conf: float = 0.95) -> Optional[float]:
    """One-sided upper confidence bound on a binomial proportion (Clopper-Pearson; k = 0 in closed form)."""
    if not n or n <= 0:
        return None
    if k == 0:
        return 1.0 - (1.0 - conf) ** (1.0 / n)
    lo, hi = k / n, 1.0
    for _ in range(100):
        mid = (lo + hi) / 2
        cdf, term = 0.0, (1 - mid) ** n
        for i in range(k + 1):
            cdf += term
            term = term * (n - i) / (i + 1) * mid / (1 - mid) if mid < 1 else 0
        if cdf > 1 - conf:
            lo = mid
        else:
            hi = mid
    return hi


def audit_classes(ups: List[dict], C: dict, conf: float = 0.95) -> dict:
    """5.11.5: the audits of each gl1-seq run by class, for the paper's second review, which pointed
    out that pooling the two classes into one binomial bound assumes one failure rate for both.
    The classes are sampled at different rates: the pairs reused with no listed minimizer (class 1,
    audit_fraction) and the pairs reused although a listed minimizer occurs in them (class 2,
    audit_vanish_fraction: the local and vanish rules). For each run: each class's population (its
    reused pairs, from classify.json), the pairs audited and differing, and its one-sided bound; and
    a bound on the failure rate of all the run's reused pairs from the sampling design: each class's
    bound at 1 - (1 - conf)/2, weighted by the class's population (the two hold together with
    probability at least conf). Pooled over runs, each class's counts add up only under one failure
    rate per class across those runs (other genomes, updates and rules), which is stated with them."""
    rows = []
    a2 = 1 - (1 - conf) / 2
    for r in ups:
        for arm, a in (r.get("arms") or {}).items():
            if not arm.startswith("gl1seq") or not isinstance(a, dict):
                continue
            c = a.get("classify") or {}
            au = (a.get("merge") or {}).get("audit") or {}
            if not c.get("pairs") or au.get("pairs") is None or c.get("audited") is None:
                continue
            reused = int(c.get("reused") or 0)
            vr = c.get("vanish_reused") or {}
            n2_pop = int(c.get("local_reused") or 0) + int(c.get("local_footprint_reused") or 0) + \
                sum(int(v or 0) for v in (vr.values() if isinstance(vr, dict) else []))
            n1_pop = reused - n2_pop
            n2 = int(c.get("audited_vanish") or 0)
            n1 = int(c.get("audited") or 0) - n2
            k = int(au.get("differing_pairs") or 0)
            kv = (au.get("vanish") or {}).get("differing_pairs")
            k2 = int(kv) if kv is not None else (0 if k == 0 else None)
            k1 = (k - k2) if k2 is not None else (0 if k == 0 else None)
            u1 = binom_upper(n1, k1, conf) if k1 is not None else None
            u2 = binom_upper(n2, k2, conf) if k2 is not None else None
            v1 = binom_upper(n1, k1, a2) if k1 is not None else None
            v2 = binom_upper(n2, k2, a2) if k2 is not None else None
            comb = None
            if v1 is not None and (v2 is not None or n2_pop == 0) and reused:
                comb = (n1_pop * v1 + n2_pop * (v2 or 0.0)) / reused
            rows.append({"sample": r.get("sample"), "update": r.get("update"), "label": r.get("label") or "", "arm": arm,
                         "rate1": c.get("audit_fraction"), "rate2": c.get("audit_vanish_fraction"),
                         "pop1": n1_pop, "aud1": n1, "diff1": k1, "upper1": u1,
                         "pop2": n2_pop, "aud2": n2, "diff2": k2, "upper2": u2, "combined_upper": comb, "conf": conf})
    # pooled per class over the runs the E8 pooling counts (each trial once)
    main, cohort = C.get("main_sample"), set(C.get("cohort") or [])
    seen, p1, p2 = set(), [0, 0, 0], [0, 0, 0]
    for x in rows:
        counted = (x["label"] == "" and (x["sample"] == main or x["sample"] in cohort or not main)) or x["label"] == ".e6"
        key = (x["sample"], x["update"], x["arm"])
        if not counted or key in seen or x["diff1"] is None or x["diff2"] is None:
            continue
        seen.add(key)
        p1[0] += 1; p1[1] += x["aud1"]; p1[2] += x["diff1"]
        p2[1] += x["aud2"]; p2[2] += x["diff2"]
    pooled = {"runs": p1[0], "class1": {"audited": p1[1], "differing": p1[2], "upper": binom_upper(p1[1], p1[2], conf)},
              "class2": {"audited": p2[1], "differing": p2[2], "upper": binom_upper(p2[1], p2[2], conf)}}
    return {"rows": rows, "pooled": pooled, "conf": conf}


def audit_class_lines(ac: dict) -> List[str]:
    rows = ac.get("rows") or []
    if not rows:
        return []
    conf = ac.get("conf", 0.95)
    L = ["", "## Audits by class (5.11.5)", "",
         ("Each gl1-seq run audits two classes of reused pairs at different rates: class 1, the pairs reused with no listed "
          "minimizer, and class 2, the pairs reused although a listed minimizer occurs in them. Bounds are one-sided at "
          "%d%% (Clopper-Pearson; with no difference, 1 - 0.05^(1/n)) and hold for the run's own reused pairs, under its "
          "update, rule and reads. \"All reused\" is a bound on the failure rate of all of the run's reused pairs from the "
          "sampling design: each class's bound at %.1f%%, weighted by the class's size, so that both hold together with "
          "probability at least %d%%. A single pooled binomial over both classes would assume one failure rate for "
          "both and is not given.") % (round(conf * 100), (1 - (1 - conf) / 2) * 100, round(conf * 100)), ""]

    def b(x):
        return "%.2g" % x if x is not None else "–"
    L += tbl(["run", "arm", "class 1: reused, audited (rate), differing", "bound", "class 2: reused, audited (rate), differing",
              "bound", "all reused: bound"],
             [["%s %s%s" % (x["sample"], x["update"], x["label"]), x["arm"],
               "%s, %s (%s), %s" % (num(x["pop1"]), num(x["aud1"]), x.get("rate1") or "–", num(x["diff1"])), b(x["upper1"]),
               "%s, %s (%s), %s" % (num(x["pop2"]), num(x["aud2"]), x.get("rate2") or "–", num(x["diff2"])), b(x["upper2"]),
               b(x["combined_upper"])] for x in rows])
    p = ac.get("pooled") or {}
    if p.get("runs"):
        L += ["", ("Pooled over %s auditing distinct trials (as E8 counts them): class 1, %s audited pairs, %s differing; "
                   "class 2, %s audited, %s differing. These counts add up to a bound only under one failure rate per class "
                   "across runs of different genomes, updates and rules (class 1: %s; class 2: %s, one-sided %d%%); the "
                   "per-run bounds above need no such assumption.") % (
            "1 run" if p["runs"] == 1 else "%d runs" % p["runs"], num(p["class1"]["audited"]), num(p["class1"]["differing"]), num(p["class2"]["audited"]),
            num(p["class2"]["differing"]), b(p["class1"]["upper"]), b(p["class2"]["upper"]), round(conf * 100))]
    return L


def accuracy_detail_lines(details: List[dict]) -> List[str]:
    """5.11.5: the records rtg cannot assess, the scores without them, the partner loci by interval."""
    if not details:
        return []
    L = ["", "## What the accuracy scores rest on (5.11.5)", "",
         "rtg vcfeval does not match every record of a call set with the same record in an identical call set: compared with "
         "themselves, full recomputation's calls score below F1 1. Those records are what the evaluator cannot assess here. "
         "They are counted by kind and by whether they overlap another record of the same call set (the caller's SNV and "
         "indel records at one locus), and the intervals they cover (each record's REF span widened by the pad) are left out "
         "of every method's counts alike: the evaluable subset. Counts are read from the evaluations' own files "
         "(tp-baseline, fn, tp, fp); no evaluation is run again.", ""]
    for d in details:
        if d.get("error"):
            L += ["", "### %s, update %s" % (d["sample"], d["update"]), "", "not computed: " + str(d["error"])[:300]]
            continue
        u = d.get("unassessable") or {}
        L += ["", "### %s, update %s" % (d["sample"], d["update"]), ""]
        if not u.get("records") and not u.get("outside_alphabet"):
            L += ["rtg vcfeval matched every record of full recomputation's calls with itself, and no call set of the "
                  "update had a record outside the VCF alphabet: nothing is left out, and the scores below are the "
                  "evaluations' own.", ""]
        elif not u.get("records"):
            L += [("rtg vcfeval matched every record of full recomputation's calls with itself; %s records outside the VCF "
                   "alphabet in the original analysis' and full recomputation's calls are left out of every method's counts with %s bases around them "
                   "(pad %s): `%s`.") % (num(u.get("outside_alphabet")), num(u.get("bases")), u.get("pad"), u.get("bed")), ""]
        else:
            kinds = ", ".join("%s %s" % (num(v), k) for k, v in (u.get("by_kind") or {}).items() if v)
            L += [("Not matched in full recomputation against itself: %s records (%s in the baseline, %s among the calls)%s. "
                   "%s of them overlap another record of the call set.%s Left out of every method's counts: %s intervals, %s bases "
                   "(pad %s): `%s`.") % (
                      num(u.get("records")), num(u.get("fn")), num(u.get("fp")), (": " + kinds) if kinds else "",
                      num(u.get("overlapping_another_record")),
                      (" With them, %s records outside the VCF alphabet in the original analysis' and full recomputation's calls." % num(u["outside_alphabet"]))
                      if u.get("outside_alphabet") else "",
                      num(u.get("intervals")), num(u.get("bases")), u.get("pad"), u.get("bed")), ""]
        ev = d.get("evaluable") or {}
        rows = []
        for arm, by in ev.items():
            if by.get("identical_to_full"):
                continue
            for tlabel, strata in by.items():
                for sname, c in (strata or {}).items():
                    if isinstance(c, dict) and c.get("f1") is not None:
                        rows.append([tlabel, sname, arm, num(c["tp_baseline"]), num(c["fp"]), num(c["fn"]),
                                     "%.4f" % c["precision"], "%.4f" % c["recall"], "%.4f" % c["f1"]])
        if rows:
            same = [a for a, by in ev.items() if by.get("identical_to_full")]
            L += tbl(["truth set", "stratum", "arm", "TP", "FP", "FN", "precision", "recall", "F1"],
                     sorted(rows, key=lambda x: (x[0] != "truth", x[0], x[1] != "all", x[1], x[2] != "original", x[2] != "full", x[2])))
            if same:
                L += ["", "Exact arms, whose calls are full recomputation's and so are its scores: %s." % ", ".join(sorted(same))]
        exs = d.get("exclusion") or {}
        erows = []
        for tlabel, strata in exs.items():
            for sname, x in (strata or {}).items():
                if not isinstance(x, dict):
                    continue
                erows.append([tlabel, sname, num(x.get("bases")), "%s (%s)" % (num(x.get("bases_excluded")), share(
                    x.get("bases_excluded"), x.get("bases"))), num(x.get("benchmark_variants")), "%s (%s)" % (
                    num(x.get("benchmark_excluded")), share(x.get("benchmark_excluded"), x.get("benchmark_variants"))),
                    num(x.get("calls_excluded"))])
        if erows:
            L += ["", "What the exclusion takes out of each stratum (5.11.6): its bases, and the benchmark's variants there "
                      "(full recomputation's TP and FN, every variant evaluated) and full recomputation's calls.", ""]
            L += tbl(["truth set", "stratum", "bases", "bases left out", "benchmark variants", "of them left out",
                      "calls left out (full)"], erows)
        pl = d.get("partner_loci") or {}
        ivs = pl.get("intervals") or []
        for tlabel, t in (pl.get("truths") or {}).items():
            arms = t.get("arms") or {}
            if not arms or not ivs:
                continue
            L += ["", "#### Partner loci, interval by interval (%s)" % tlabel, "",
                  ("The listed partner intervals, less the bases the update changes; %s. Evaluated: the truth set's "
                   "confident regions within them, %s bases in %d intervals (`%s`). For each method: TP/FN (benchmark variants "
                   "found and missed) and FP (calls not in the benchmark).") % (
                      ("protein-coding genes from GENCODE (%s)" % os.path.basename(pl["annotation"])) if pl.get("annotation")
                      else "no gene annotation was fetched, so genes are not named",
                      num(t.get("evaluated_bases")), len(t.get("evaluated_intervals") or []), t.get("evaluated_bed")), ""]
            order = sorted(arms, key=lambda a: (a != "original", a != "full", not a.startswith("gl1seq"), a))
            bx = t.get("bases_excluded") or []
            head = ["interval", "genes", "benchmark variants", "left out: variants, bases"] + order
            body = []
            tot = {a: [0, 0, 0] for a in order}
            for i, iv in enumerate(ivs):
                cells = []
                nvar = None
                for a in order:
                    rr = arms[a]["rows"][i]
                    nvar = rr["tp_baseline"] + rr["fn"]
                    cells.append("%d/%d, %d" % (rr["tp_baseline"], rr["fn"], rr["fp"]))
                    tot[a][0] += rr["tp_baseline"]; tot[a][1] += rr["fn"]; tot[a][2] += rr["fp"]
                if not nvar and all(arms[a]["rows"][i]["fp"] == 0 for a in order):
                    continue
                rf = (arms.get("full") or arms[order[0]])["rows"][i]
                xv = (rf.get("excluded") or {})
                left = ("%d, %s" % (xv.get("tp_baseline", 0) + xv.get("fn", 0), num(bx[i]) if i < len(bx) else "–")) if xv else "–"
                body.append(["%s:%s-%s" % (iv["sequence"], num(iv["start"] + 1), num(iv["end"])),
                             ", ".join(iv.get("genes") or []) or "–", num(nvar), left] + cells)
            body.append(["all", "", num(tot[order[0]][0] + tot[order[0]][1]), ""] +
                        ["%d/%d, %d (recall %s, precision %s)" % (v[0], v[1], v[2], pct(v[0] / (v[0] + v[1]), 1) if v[0] + v[1] else "–",
                                                                  pct(v[0] / (v[0] + v[2]), 1) if v[0] + v[2] else "–")
                         for v in (tot[a] for a in order)])
            L += tbl(head, body)
            L += ["", "Precision here counts the benchmark's true positives against the method's false positives (baseline TP / "
                  "(baseline TP + FP)); rtg's own precision uses the calls' side. The counts are of every record evaluated; "
                  "\"left out\" gives, per interval, the benchmark variants and evaluated bases that the evaluable subset's "
                  "exclusion takes out (5.11.6)."]
    return L


def alphabet_lines(rows: List[dict]) -> List[str]:
    """5.11.6: the records outside the VCF alphabet, where they were and what was done with them."""
    if not rows:
        return []
    checked = rows[0].get("checked", 0)
    rest = rows[1:]
    if not checked:
        return []
    L = ["", "## Records outside the VCF alphabet (5.11.6)", "",
         ("The VCF specification (4.2 and 4.3, section 1.6.1) allows only A, C, G, T and N in REF, and bcftools call copies "
          "the reference's letters into REF, IUPAC ambiguity codes included (GRCh38 holds a few). One rule holds for every "
          "method: a record whose REF or a literal ALT allele holds another character (symbolic, breakend, '*' and '.' "
          "alleles are not sequence and are not checked) is set aside before any lift-over tool reads the calls and before "
          "any call set is scored, counted and listed here. The intervals of such records in the original analysis' calls "
          "and in full recomputation's are left out of every method's evaluable subset (\"What the accuracy scores rest "
          "on\"); a method's own such records are set aside from its call set and count against it alone (5.11.10). "
          "Equality of complete records with full "
          "recomputation compares the files as written, these records included. %s call sets and tool inputs checked.") % num(checked), ""]
    if not rest:
        L += ["None of them held such a record."]
        return L
    L += tbl(["run", "call set", "records", "in the shared exclusion", "examples"],
             [[r["run"], r["where"], num(r["records"]), "yes" if r.get("shared") else "no, against the method" if "shared" in r else "–",
               "; ".join(r.get("examples") or [])[:300]] for r in rest])
    return L


# ----------------------------------------------------------------------------- writing
def stage_lines(rows: List[dict], show: int = 40, level: str = "###") -> List[str]:
    """What the stage after the aligner waited for (5.11.2), per arm, from the kernel's counters
    (`level`: the heading's, for a report that has this as a section of its own)."""
    if not rows:
        return []

    def dev(r):
        d = r.get("devices") or {}
        return max(d.items(), key=lambda kv: (kv[1].get("write_mb_s") or 0) + (kv[1].get("read_mb_s") or 0)) if d else (None, {})

    def ms(x, kb=None):
        return ("%.2f ms" % x + (" (%.0f KB)" % kb if kb else "")) if x is not None else "–"

    def share(x):
        return "%.0f%%" % (100 * x) if x is not None else "–"

    def busiest(r):
        b = (r.get("busiest") or [None])[0]
        k = (r.get("kernel_threads") or [None])[0]
        return ("%s%s %s" % (b["name"], " (first thread)" if b.get("first_thread") else "", share(b["share"])) if b else "–",
                "%s %s" % (k["name"], share(k["share"])) if k else "–")

    L = ["", "%s What the stage after the aligner waited for (5.11.2)" % level, "",
         "From the aligner's end to the end of the step's pipeline (the calls an arm still makes after its merge are "
         "not part of it), read from the kernel's counters: the megabytes per second the stage "
         "read and wrote on its busiest disk and the mean time a request to that disk took, its wait in the queue "
         "included, with the request's mean size (a file in many small pieces is read and written in small requests); "
         "the mean number of requests in flight; the threads the machine kept busy; the share of the stage "
         "in which some task, and in which every task with work to do, was stalled on I/O (pressure stall information); "
         "the thread of the step that used the most CPU, as a share of one core (a program's first thread is the one "
         "that reads, merges and writes in order), and the busiest kernel thread above 5% "
         "(the one that writes dirty pages to a disk is `kworker ... flush`). A stage that a disk holds back shows "
         "requests of tens of milliseconds, many of them in flight and tasks stalled most of the time; one that a "
         "single thread holds back shows requests answered at once and that thread near a whole core.", ""]
    big = sorted(rows, key=lambda r: -(r.get("seconds") or 0))[:show]
    L += tbl(["run", "arm", "stage", "wrote", "per request (size)", "read", "per request (size)", "in flight", "threads busy",
              "stalled on I/O: some", "every", "busiest thread", "kernel thread"],
             [[r["run"], r["arm"] + (" *" if r.get("watched_from_outside") else ""), fmt_s(r.get("seconds")),
               "%.0f MB/s" % dev(r)[1]["write_mb_s"] if dev(r)[1].get("write_mb_s") is not None else "–",
               ms(dev(r)[1].get("write_ms"), dev(r)[1].get("write_kb")),
               "%.0f MB/s" % dev(r)[1]["read_mb_s"] if dev(r)[1].get("read_mb_s") is not None else "–",
               ms(dev(r)[1].get("read_ms"), dev(r)[1].get("read_kb")),
               "%.1f" % dev(r)[1]["in_flight"] if dev(r)[1].get("in_flight") is not None else "–",
               "%.1f" % r["threads_busy"] if r.get("threads_busy") is not None else "–",
               share((r.get("io_stalled") or {}).get("some")), share((r.get("io_stalled") or {}).get("full")),
               busiest(r)[0], busiest(r)[1]] for r in big])
    if len(rows) > len(big):
        L += ["", "(The %d longest of %d stages; every step's record holds its own in `after_aligner`.)" % (len(big), len(rows))]
    if any(r.get("watched_from_outside") for r in big):
        L += ["", "\\* read by a watch that ran beside the campaign (`bench/v4/stagewatch.py`, a look every two seconds): the "
              "campaign was started with a release that did not record the stage itself."]
    full = [(r.get("io_stalled") or {}).get("full") for r in rows if (r.get("seconds") or 0) >= 30 and (r.get("io_stalled") or {}).get("full") is not None]
    top = [(r.get("busiest") or [{}])[0].get("share") for r in rows if (r.get("seconds") or 0) >= 30 and r.get("busiest")]
    wms = [dev(r)[1].get("write_ms") for r in rows if (r.get("seconds") or 0) >= 30 and dev(r)[1].get("write_ms") is not None]
    if full or top or wms:
        bits = []
        if wms:
            bits.append("a write request took %s (median over the stages)" % ms(statistics.median(wms)))
        if full:
            bits.append("every task with work to do was stalled on I/O %s of the stage (median; %s at most)" % (
                share(statistics.median(full)), share(max(full))))
        if top:
            bits.append("the busiest thread used %s of a core (median)" % share(statistics.median(top)))
        L += ["", "Over the %d stages of 30 s or more: %s." % (len([r for r in rows if (r.get("seconds") or 0) >= 30]), "; ".join(bits))]
    return L


def scoring_note(acc: List[dict]) -> List[str]:
    """How the call sets of the accuracy table were prepared for rtg (5.11.2)."""
    raw = sorted({"%s %s" % (r["sample"], r["update"]) for r in acc if not r.get("normalised")})
    if not raw:
        return ["Every call set was normalised against its own reference before it was scored (`bcftools norm -f REFERENCE "
                "-c x`: indels left-aligned, every allele trimmed to its shortest form, multi-allelic records left whole, a "
                "record whose REF is not the reference's left out and counted), so that equal variants get equal scores "
                "however a tool writes them.", ""]
    if len(raw) == len({"%s %s" % (r["sample"], r["update"]) for r in acc}):
        which = "These call sets were"
    else:
        which = "The call sets of %s were" % ", ".join(raw)
    return ["**%s scored as the tools wrote them** (before 5.11.2). bcftools call writes an indel with the whole repeat it "
            "lies in as REF, a tool that lifts calls may write the trimmed form, and rtg vcfeval scores the two forms "
            "differently: rows of tools that write different forms are not comparable. `bash bench/v4/go.sh --stages \"e1 e3 "
            "report\"` normalises every call set and scores it again (the arms are not run again)." % which, ""]


def written_lines(acc: List[dict], written: List[dict], norms: List[dict]) -> List[str]:
    """The call sets an earlier pass scored as written, beside their scores after normalisation."""
    if not written:
        return []
    key = lambda r: (r["sample"], r["update"], r["arm"], r["truth"], r["stratum"])
    now = {key(r): r for r in acc if r.get("normalised")}
    nm = {(n["sample"], n["update"], n["arm"]): n for n in norms}
    rows = []
    order = {"original": 0, "full": 1}
    for w in sorted(written, key=lambda r: (r["sample"], r["update"], r["truth"] != "truth", r["truth"],
                                            order.get(r["arm"], 2 if r["arm"].startswith("gl1seq") else 3), r["arm"])):
        n = now.get(key(w))
        if w["stratum"] != "all" or w.get("identical_to_full") or n is None:
            continue
        ln = (nm.get((w["sample"], w["update"], w["arm"])) or {})
        changed = ln.get("rewritten")
        rows.append([w["sample"], w["update"], w["arm"] + (" (old reference)" if w.get("reference") == "old" else ""), w["truth"],
                     num(w.get("tp_baseline")), num(w.get("fp")), num(w.get("fn")), "%.4f" % w["f1"],
                     num(n.get("tp_baseline")), num(n.get("fp")), num(n.get("fn")), "%.4f" % n["f1"],
                     num(changed), num(ln.get("left_out"))])
    if not rows:
        return []
    L = ["", "### The same call sets, scored as written and after normalisation (5.11.2)", "",
         "The files are the same; only their form differs. Up to 5.11.1 each call set was scored as its tool wrote it. "
         "bcftools call writes an indel with the whole repeat it lies in as REF (`CAAAAAAA` to `CAAAAAA`, where the "
         "normalised form is `CA` to `C`), and rtg vcfeval takes two records whose REF alleles overlap for variants "
         "that cannot both lie on one haplotype, so a call set in that form loses calls that the same set in the trimmed "
         "form keeps. BCFtools/liftover writes the trimmed form, and was scored above the calls it had lifted. \"alleles "
         "rewritten\" are the records whose position or alleles the normalisation changed; \"left out\" are records "
         "whose REF is not the reference's.", ""]
    L += tbl(["sample", "update", "arm", "truth set", "as written: TP", "FP", "FN", "F1", "normalised: TP", "FP", "FN", "F1",
              "alleles rewritten", "left out"], rows)
    return L


def sections(o: dict) -> List[str]:
    cfg = o.get("config") or {}
    L: List[str] = []
    plans = o.get("plans") or {}
    docd = {k: v for k, v in plans.items() if isinstance(v, dict) and v.get("documented")}
    if plans:
        L += ["", "## The updates and where they come from (5.11)", "",
              "A documented update is the difference between the old reference and a published new reference file, "
              "found base by base and checked against the publisher's own list of intervals; a constructed update is "
              "made by this benchmark from public data and is not a published reference release. Every update is a set "
              "of certificates, one per changed sequence, each verified holding nothing but the certificate.", ""]
        L += tbl(["update", "kind", "after", "keeps coordinates", "sequences changed", "certificates", "bytes", "built", "verified"],
                 [[k, "documented" if v.get("documented") else "constructed (%s)" % (v.get("kind") or "?"), v.get("after") or "–",
                   yes(v.get("coordinate_preserving")), len(v.get("changed") or []), (v.get("certificates") or {}).get("count", "–"),
                   num((v.get("certificates") or {}).get("bytes")), fmt_s((v.get("certificates") or {}).get("build_s")),
                   fmt_s((v.get("certificates") or {}).get("verify_s"))] for k, v in plans.items() if isinstance(v, dict)])
    if docd:
        L += ["", "### Documented updates: the published files and the difference found", ""]
        L += tbl(["update", "published new reference", "SHA-256 (first 16)", "publisher's list", "intervals, bases listed",
                  "difference found: runs, bases", "to N / from N / other", "outside the list", "listed, not N", "check"],
                 [[k, (v["documented"].get("new_file") or {}).get("url", "–"), ((v["documented"].get("new_file") or {}).get("sha256") or "–")[:16],
                   ((v["documented"].get("list") or {}).get("url") or "none fetched").rsplit("/", 1)[-1],
                   "%s, %s" % (num((v["documented"].get("list") or {}).get("intervals_applied")), num((v["documented"].get("list") or {}).get("bases_applied")))
                   if v["documented"].get("list") else "–",
                   "%s, %s" % (num(v["documented"]["difference"].get("runs")), num(v["documented"]["difference"].get("bases_changed"))),
                   "%s / %s / %s" % tuple(num(v["documented"]["difference"].get(x)) for x in ("to_N", "from_N", "other")),
                   num(v["documented"]["difference"].get("outside_list")) if v["documented"].get("list") else "–",
                   num(v["documented"]["difference"].get("listed_not_N")) if v["documented"].get("list") else "–",
                   "every changed base listed, every listed base N" if v["documented"].get("strict")
                   else ("a later step of a chain: reported, not required" if v["documented"].get("list") else "the two files only")]
                  for k, v in docd.items()])
        L += ["", "A listed base that was N already counts as listed and not as changed; \"from N\" is a base an earlier "
              "release masked and this one restores."]
    # ------------------------------------------------------------------ the disk
    ck = o.get("check") or {}
    dk = (ck.get("disk") or {}).get("work") or {}
    rows = [r for r in (o.get("disk_rows") or []) if r.get("write_mb_s") is not None]
    if dk or rows:
        L += ["", "## The disk under the arms (5.11)", ""]
        if dk:
            L += ["Work folder: %s (%s, firmware %s), %s on %s, options `%s`; weekly trim timer %s; mounted with discard: %s. "
                  % (dk.get("model") or "?", dk.get("device") or "?", dk.get("firmware") or "?", dk.get("fstype") or "?",
                     dk.get("mount") or "?", dk.get("options") or "?", dk.get("fstrim_timer") or "?", yes(dk.get("mounted_with_discard")))
                  + "Before every timed arm, outside its time, the campaign trims the file systems it writes to when sudo "
                  "allows it, writes a %s-MiB test file with O_DIRECT, and holds the arm back while the rate is below %s MB/s "
                  "(at most %s s)." % (cfg.get("disk_probe_mb", 2048), cfg.get("disk_min_write_mb_s", 300), cfg.get("disk_wait_max_s", 900)), ""]
        if rows:
            w = sorted(r["write_mb_s"] for r in rows)
            tr = [r for r in rows if r.get("trimmed")]
            low = [r for r in rows if r.get("below_floor")]
            hot = [r["disk_temp_max_c"] for r in o.get("disk_rows") or [] if r.get("disk_temp_max_c") is not None]
            L += ["%d arms measured: write rate at the start %.0f to %.0f MB/s, median %.0f; trimmed before %d of them; %d started "
                  "below the floor after the wait%s." % (len(rows), w[0], w[-1], statistics.median(w), len(tr), len(low),
                                                          "; hottest disk sensor during an arm %.0f °C" % max(hot) if hot else ""), ""]
            show = sorted(rows, key=lambda r: r["write_mb_s"])[:8]
            L += tbl(["run", "arm", "write rate at start", "probes (MB/s)", "trimmed", "waited", "disk at start", "disk max in the arm",
                      "after the aligner"],
                     [[r["run"], r["arm"], "%.0f MB/s" % r["write_mb_s"], ", ".join("%.0f" % x for x in (r.get("probes") or [])),
                       yes(r.get("trimmed")), fmt_s(r.get("waited_s")),
                       "%.0f °C" % r["disk_temp_start_c"] if r.get("disk_temp_start_c") is not None else "–",
                       "%.0f °C" % r["disk_temp_max_c"] if r.get("disk_temp_max_c") is not None else "–",
                       fmt_s(r.get("after_aligner_s"))] for r in show])
            L += ["", "(The eight arms that started on the slowest disk; every arm's record holds its own in `settle.disk`. "
                  "\"After the aligner\" is the time from minimap2's end to the end of its step: the sort's last merge and the "
                  "BAM's writing. A fast test write before an arm does not make this stage short: what the stage waited for "
                  "is in the table below, for the steps that recorded it.)"]
            # the same stage across the runs of one arm kind (the same CPU work each time)
            for kind in ("full", "gl1seq"):
                v = sorted(r["after_aligner_s"] for r in rows if r["arm"] == kind and r.get("after_aligner_s") and "." not in r["run"].split(" ", 1)[0])
                if len(v) > 1:
                    L += ["", "The stage after the aligner over %d whole-genome `%s` arms: %s to %s, median %s." % (
                        len(v), kind, fmt_s(v[0]), fmt_s(v[-1]), fmt_s(statistics.median(v)))]
    L += stage_lines(o.get("stage_rows") or [])
    # ------------------------------------------------------------------ the rules side by side
    lad = o.get("rule_ladder") or []
    if lad:
        L += ["", "## The headline update under each alignment rule, and without the reach check (5.11)", "",
              "The same update, sample, original analysis and full arm; only the rule that decides which pairs are re-mapped "
              "differs (`/3` block: every pair with a changed candidate minimizer; `/4` vanish; `/7` local, the campaign's; "
              "`/8` local with chaining replayed), or, in the row `gl1seq.noreach`, the calls are planned without the reach "
              "check, as 5.10 planned them.", ""]
        L += tbl(["arm", "alignment rule", "calls", "pairs re-mapped", "share", "tiles called", "of them for reach", "time", "speedup", "exact"],
                 [[r["arm"], r.get("semantics") or "–", r.get("calls") or "–", num(r.get("to_remap")), pct(r.get("fraction_remapped"), 3),
                   "%s of %s" % (num(r.get("called_tiles")), num(r.get("tiles"))), num(r.get("called_for_reach")),
                   fmt_s(r.get("wall_s")), "%.2f×" % r["speedup"] if r.get("speedup") else "–",
                   "error" if r.get("error") else yes(r.get("exact"))] for r in lad])
    # ------------------------------------------------------------------ the reach check
    rr = o.get("reach_rows") or []
    if rr:
        tot = {k: sum(r.get(k) or 0 for r in rr) for k in ("tiles", "called_for_reach", "reused_beyond_margin", "beyond_pad")}
        L += ["", "## Calls: the reach check (call/bcftools-mpileup/6, 5.11)", "",
              "bcftools' indel caller reads the reference beyond an indel for as long as its repeat goes on, with no bound "
              "but the end of the sequence, so a tile's calls can depend on reference bases outside the tile's pad. For "
              "every tile, `gl1seq reach` records the interval of the reference those scans can read, from the alignments "
              "and the reference; a tile's calls are reused only if that whole interval was copied in one piece with the "
              "tile's shift. Over %d gl1-seq arms: %s tiles, %s called again because of their reach alone, %s reused whose "
              "reach goes beyond the pad (inside an unchanged piece)." % (len(rr), num(tot["tiles"]), num(tot["called_for_reach"]),
                                                                          num(tot["reused_beyond_margin"])), ""]
        show = [r for r in rr if not r["run"].count(".rep")][:24]
        L += tbl(["run", "arm", "tiles", "called", "called for reach", "reused, reach beyond the pad", "tiles whose reach passes the pad (new analysis)",
                  "widest reach beyond a tile", "reach file (update)", "exact"],
                 [[r["run"], r["arm"], num(r.get("tiles")), num(r.get("called_tiles")), num(r.get("called_for_reach")),
                   num(r.get("reused_beyond_margin")), num(r.get("beyond_pad")), num(r.get("widest")), fmt_s(r.get("reach_s")),
                   yes(r.get("exact"))] for r in show])
    org = o.get("original") or {}
    orr = {s: (v or {}).get("reach_report") for s, v in org.items() if (v or {}).get("reach_report")}
    if orr:
        L += ["", "The original analyses' reach files (one pass over every record):", ""]
        L += tbl(["sample", "indel columns", "scans", "tiles listed", "tiles whose reach passes the pad", "widest reach beyond a tile",
                  "sides cut at the cap", "time"],
                 [[s, num(v.get("indel_columns")), num(v.get("scans")), num(v.get("tiles_listed")), num(v.get("tiles_reaching_beyond_pad")),
                   num(v.get("widest_reach_beyond_a_tile")), num(v.get("sides_cut_at_cap")),
                   fmt_s(((org[s] or {}).get("reach") or {}).get("wall_s"))] for s, v in orr.items()])
    # ------------------------------------------------------------------ the reads
    rc = o.get("reads_check") or {}
    rec = {s: (v or {}).get("reads_record") for s, v in org.items() if (v or {}).get("reads_record")}
    if rc.get("arms") or rec:
        L += ["", "## The reads an analysis was made from (5.11)", "",
              "The original analysis records its reads: a digest over every pair's names, bases and qualities, and each "
              "file's own digest and size. Every update checks the files it is given against that record before it "
              "decides anything (`classify --expect-reads`): %s of %s gl1-seq arms checked%s." % (
                  num(rc.get("checked")), num(rc.get("arms")),
                  "" if not rc.get("not_checked") else "; not checked: " + ", ".join(rc["not_checked"][:6])), ""]
        if rec:
            L += tbl(["sample", "pairs", "reads digest", "R1", "R2", "time"],
                     [[s, num(v.get("pairs")), "`%s…` (%s)" % (str(v.get("digest"))[:16], v.get("digest_method") or v.get("method") or "?"),
                       "%s, `%s…`" % (gb(((v.get("files") or {}).get("r1") or {}).get("bytes")), str(((v.get("files") or {}).get("r1") or {}).get("digest"))[:12]),
                       "%s, `%s…`" % (gb(((v.get("files") or {}).get("r2") or {}).get("bytes")), str(((v.get("files") or {}).get("r2") or {}).get("digest"))[:12]),
                       fmt_s(((org[s] or {}).get("reads") or {}).get("wall_s"))] for s, v in rec.items()])
    side = {s: (v or {}).get("side_files") for s, v in org.items() if (v or {}).get("side_files")}
    if side:
        L += ["", "### What gl1-seq keeps per genome to make an analysis updatable", ""]
        keys = sorted({k for v in side.values() for k in v})
        L += tbl(["sample"] + keys + ["all side files", "BAM", "share of the BAM"],
                 [[s] + [gb(v.get(k)) for k in keys] + [gb(sum(v.values())), gb(((org[s] or {}).get("outputs") or {}).get("bam")),
                                                        pct(sum(v.values()) / org[s]["outputs"]["bam"], 1) if ((org[s] or {}).get("outputs") or {}).get("bam") else "–"]
                  for s, v in side.items()])
        L += ["", "(The calling tiles are per reference, shared by every genome on it.)"]
    # ------------------------------------------------------------------ accuracy by stratum
    acc = o.get("accuracy_rows") or []
    if acc:
        L += ["", "## Accuracy against the truth sets, by stratum (5.11)", "",
              "rtg vcfeval against each genome's benchmark, over its confident regions (`all`) and within two strata: "
              "`changed_alignments`, where full recomputation's alignments differ from the original analysis' (the regions the "
              "gl1-seq arm's merge wrote, equal to full recomputation's when the arm is exact), and `partner_loci`, the loci "
              "listed as the partners of the changed intervals (for the masked false duplications, the true copies their "
              "reads move to). Every region file leaves out the bases the update changed. `original` is the analysis on the "
              "old reference, scored on that reference over the same regions: the difference between it and `full` is what "
              "the update does to accuracy. A gl1-seq arm that is exact has full recomputation's calls and so its scores.", ""]
        L += scoring_note(acc)
        order = {"original": 0, "full": 1}
        for (smp, upd) in sorted({(r["sample"], r["update"]) for r in acc}):
            mine = [r for r in acc if r["sample"] == smp and r["update"] == upd]
            L += ["", "### %s, update %s" % (smp, upd), ""]
            L += tbl(["truth set", "stratum", "bases", "arm", "TP", "FP", "FN", "precision", "recall", "F1"],
                     [[r["truth"], r["stratum"], num(r.get("bases")), r["arm"] + (" (= full)" if r.get("identical_to_full") else "")
                       + (" (old reference)" if r.get("reference") == "old" else ""),
                       num(r.get("tp_baseline")), num(r.get("fp")), num(r.get("fn")), "%.4f" % r["precision"], "%.4f" % r["recall"], "%.4f" % r["f1"]]
                      for r in sorted(mine, key=lambda r: (r["truth"] != "truth", r["truth"], r["stratum"] != "all", r["stratum"],
                                                           order.get(r["arm"], 2 if r["arm"].startswith("gl1seq") else 3), r["arm"]))])
    L += written_lines(acc, o.get("accuracy_rows_as_written") or [], o.get("norm_rows") or [])
    lifted = o.get("lifted_rows") or []
    if lifted:
        L += ["", "## Lifted calls as variants (5.11)", "",
              "The arms that lift the old calls instead of calling again, against full recomputation's calls after both went "
              "through the same normalisation (bcftools norm: multi-allelic records split, indels left-aligned on the new "
              "reference). An allele is counted once per record and ALT allele; \"rejected\" are records the tool said it "
              "could not lift; \"REF not the reference\" are lifted records whose REF allele is not what the new reference "
              "has at that position (dropped by the normalisation, and so among \"only in full\" when full has them). Only records "
              "whose genotype holds the ALT allele count as calls (5.11.3): a lift-over tool carries every old record over, and "
              "where the new reference has the sample's allele it swaps REF and ALT and writes the genotype 0/0, a record that "
              "states no variant; those are counted on their own (\"0/0 records\").", ""]
        L += tbl(["sample", "update", "arm", "alleles: full", "arm", "same allele and genotype", "same allele, other genotype",
                  "only in full", "only in the arm", "rejected by the tool", "REF not the reference", "0/0 records", "time"],
                 [[r["sample"], r["update"], r["arm"], num(r.get("full_alleles")), num(r.get("arm_alleles")),
                   "%s (%s of full)" % (num(r.get("same_allele_same_genotype")),
                                        pct(r["same_allele_same_genotype"] / r["full_alleles"], 3) if r.get("full_alleles") else "–")
                   if r.get("same_allele_same_genotype") is not None else r.get("error", "–")[:80],
                   num(r.get("same_allele_other_genotype")), num(r.get("only_full")), num(r.get("only_arm")),
                   num(r.get("rejected_by_tool")), num(r.get("ref_not_reference")),
                   num((r.get("no_variant_genotype") or {}).get("arm")) if isinstance(r.get("no_variant_genotype"), dict)
                   else "counted as calls (before 5.11.3)", fmt_s(r.get("wall_s"))] for r in lifted])
    L += accuracy_detail_lines(o.get("accuracy_detail") or [])
    L += alphabet_lines(o.get("alphabet") or [])
    L += airlift_lines(o.get("airlift") or [], o.get("full_restored") or [])
    L += audit_class_lines(o.get("audit_classes") or {})
    # ------------------------------------------------------------------ E11, E12, targeted
    e11 = o.get("e11") or {}
    if e11.get("run"):
        r = e11["run"]
        arms = r.get("arms") or {}
        fw = (arms.get("full") or {}).get("wall_s")
        L += ["", "## E11: another assembly (5.11)", "",
              "%s on %s (%s of its pairs), and update %s: the original analysis on that assembly, full recomputation on the "
              "published new reference, gl1-seq. The engine, the rules and the tools are those of the GRCh38 runs." % (
                  cfg.get("main_sample"), os.path.basename(e11.get("old_reference") or "?"), pct(e11.get("fraction"), 0), e11.get("update")), ""]
        L += tbl(["arm", "time", "speedup", "pairs re-mapped", "tiles called", "exact"],
                 [[k, fmt_s(a.get("wall_s")), "%.2f×" % (fw / a["wall_s"]) if fw and a.get("wall_s") and k != "full" else "–",
                   "%s of %s (%s)" % (num((a.get("classify") or {}).get("to_remap")), num((a.get("classify") or {}).get("pairs")),
                                      pct((a["classify"]["to_remap"] / a["classify"]["pairs"]) if (a.get("classify") or {}).get("pairs") else None, 3))
                   if a.get("classify") else "–",
                   "%s of %s" % (num((a.get("callplan") or {}).get("called_tiles")), num((a.get("callplan") or {}).get("tiles"))) if a.get("callplan") else "–",
                   "error: " + str(a.get("error"))[-80:] if a.get("error") else (yes((a.get("exactness") or {}).get("exact")) if k != "full" else "–")]
                  for k, a in arms.items() if isinstance(a, dict)])
    elif e11.get("skipped"):
        L += ["", "## E11: another assembly (5.11)", "", "Not run: %s." % e11["skipped"]]
    e12 = o.get("e12") or {}
    if e12.get("steps"):
        L += ["", "## E12: successive moving updates (5.11)", "",
              "A keyed %s subsample of the main sample: %s, each step from the gl1-seq outputs of the step before it under the "
              "same rule, each compared with full recomputation on its reference. The pairs a step re-mapped have no tie "
              "report for the next step." % (pct(e12.get("fraction"), 0), ", then ".join(e12.get("chain") or [])), ""]
        rows = []
        for step, r in e12["steps"].items():
            if not isinstance(r, dict) or r.get("skipped"):
                rows.append([step, "–", "–", "–", "–", r.get("skipped", "–") if isinstance(r, dict) else "–"])
                continue
            fw = ((r.get("arms") or {}).get("full") or {}).get("wall_s")
            for k, a in (r.get("arms") or {}).items():
                if k.startswith("gl1seq") and isinstance(a, dict):
                    c = a.get("classify") or {}
                    rows.append([step, k, fmt_s(a.get("wall_s")), "%.2f×" % (fw / a["wall_s"]) if fw and a.get("wall_s") else "–",
                                 "%s of %s" % (num(c.get("to_remap")), num(c.get("pairs"))) if c else "–",
                                 "error: " + str(a.get("error"))[-80:] if a.get("error") else yes((a.get("exactness") or {}).get("exact"))])
        L += tbl(["step", "arm", "time", "speedup", "pairs re-mapped", "exact"], rows)
    tg = o.get("e7_targeted") or {}
    if tg.get("cases_detail") or tg.get("error"):
        L += ["", "## E7: targeted cases (5.11)", ""]
        if tg.get("error"):
            L += ["The targeted cases did not run: %s" % str(tg["error"])[-300:]]
        else:
            wr = tg.get("without_the_reach_check") or {}
            L += ["Cases built to sit where a rule could fail (engine/tests/targeted.py), each compared with full "
                  "recomputation: an indel in a long imperfect repeat whose REF allele reaches past its calling tile's pad, "
                  "with the reference changed inside that reach; seeds at the aligner's occurrence filter; chains in which a "
                  "move follows a move. %s runs, of which %s must be exact (gl1-seq as released): %s exact%s. The others "
                  "switch the calls' reach check off to show what it is there for: the calls differ from full "
                  "recomputation's in %s of %s such runs (a difference there is the expected result)." % (
                      num(tg.get("cases")), num(tg.get("must_be_exact")), num(tg.get("exact_of_those")),
                      "" if not tg.get("failed") else "; FAILED: " + ", ".join(str(x) for x in tg["failed"][:6]),
                      num(wr.get("calls_differ")), num(wr.get("runs"))), ""]
            rows = []
            for c in tg["cases_detail"]:
                for st in c.get("steps") or []:
                    rows.append([c.get("case"), c.get("seed", "–"), str(st.get("update") or c.get("update") or c.get("chain") or "")[:60],
                                 st.get("chain_rule") or st.get("rule") or "–", "on" if c.get("call_reach") else "off",
                                 yes(c.get("must_be_exact")), num(st.get("pairs_remapped")),
                                 "%s of %s" % (num(st.get("tiles_called")), num(st.get("tiles"))), num(st.get("tiles_called_for_reach")),
                                 yes(st.get("exact"))])
            L += tbl(["case", "seed", "update", "rule", "reach check", "must be exact", "pairs re-mapped", "tiles called",
                      "for reach", "exact"], rows[:120])
    return L


def planner_spread(e9: dict, planner: List[dict]) -> None:
    """Put the estimate from the keyed subsample beside each prefix estimate of the planner's table."""
    for p in planner or []:
        e = (e9 or {}).get("%s %s spread" % (p["update"], p["rule"])) or {}
        est = e.get("estimate") or {}
        if est:
            p["spread_estimate"], p["spread_low"], p["spread_high"] = est.get("fraction_remap"), est.get("low"), est.get("high")
            p["spread_s"], p["spread_pairs"] = e.get("seconds"), e.get("pairs")
            if p.get("measured") is not None:
                p["spread_covered"] = est["low"] - 1e-9 <= p["measured"] <= est["high"] + 1e-9
