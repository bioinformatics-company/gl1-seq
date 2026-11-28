"""The campaign's report (bench/v4): every result file under WORK/results gathered into one JSON
(results/v4_campaign.json, also copied to the repository's bench/results/) and Markdown tables
(V4_RESULTS.md) for the manuscript:

  speed, exactness and accuracy per update and arm (E1), with time per step and CPU, memory, energy;
  the planner's prefix estimate against the measured share and the plan it implies (E9);
  replicate statistics with bootstrap intervals and determinism by digest (E2);
  the cohort (E3), thread scaling (E4), coverage scaling (E5), successive corrections (E6);
  adversarial updates (E7); every audit pooled into one bound on the per-pair failure rate (E8);
  the cost the method adds to the original analysis.

  python3 -I bench/v4/report.py CONFIG.json
"""
from __future__ import annotations

import glob
import json
import os
import random
import shutil
import statistics
import time
from typing import Dict, List, Optional

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def _load(path: str):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def fmt_s(s: Optional[float]) -> str:
    if s is None:
        return "–"
    if s < 0:
        return "−" + fmt_s(-s)
    if s >= 3600:
        return "%.2f h" % (s / 3600)
    if s >= 60:
        return "%.1f min" % (s / 60)
    return "%.1f s" % s


def pct(x: Optional[float], d: int = 2) -> str:
    return ("%." + str(d) + "f%%") % (100 * x) if x is not None else "–"


def grp(x) -> str:
    """A count with its thousands apart."""
    return "{:,}".format(int(x)) if x is not None else "–"


def ratio_ci(full: List[float], arm: List[float], reps: int = 4000, seed: int = 7) -> Optional[dict]:
    """Speedup (median full / median arm) with a 95% percentile bootstrap interval."""
    if not full or not arm:
        return None
    point = statistics.median(full) / statistics.median(arm)
    if len(full) < 2 and len(arm) < 2:
        return {"speedup": point, "low": None, "high": None, "n_full": len(full), "n_arm": len(arm)}
    rng = random.Random(seed)
    v = []
    for _ in range(reps):
        f = [rng.choice(full) for _ in full]
        a = [rng.choice(arm) for _ in arm]
        v.append(statistics.median(f) / statistics.median(a))
    v.sort()
    return {"speedup": point, "low": v[int(0.025 * reps)], "high": v[int(0.975 * reps) - 1], "n_full": len(full), "n_arm": len(arm)}


def binom_upper(n: int, k: int = 0, conf: float = 0.95) -> Optional[float]:
    """One-sided upper confidence bound on a binomial rate (Clopper-Pearson; k = 0: 1 - (1-conf)^(1/n))."""
    if n <= 0:
        return None
    if k == 0:
        return 1.0 - (1.0 - conf) ** (1.0 / n)
    lo, hi = k / n, 1.0
    for _ in range(100):                       # bisection on P[X <= k | p] = 1 - conf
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


def arm_kind(arm: str) -> str:
    if arm == "full":
        return "full"
    if arm.startswith("gl1seq"):
        return "gl1seq"
    return "competitor"


def update_rows(res: dict) -> List[dict]:
    rows = []
    full = res["arms"].get("full") or {}
    fw = full.get("wall_s")
    for arm, r in res["arms"].items():
        if not isinstance(r, dict):
            continue
        row = {"sample": res["sample"], "update": res["update"], "label": res.get("label") or "", "arm": arm,
               "check_failed": bool(r.get("check_failed")),
               "kind": arm_kind(arm), "wall_s": r.get("wall_s"), "cpu_s": r.get("cpu_s"), "peak_tree_mb": r.get("peak_tree_mb"),
               "energy_j": r.get("energy_j"), "read_bytes": r.get("read_bytes"), "write_bytes": r.get("write_bytes"),
               "error": r.get("error"), "skipped": r.get("skipped"), "steps": r.get("steps"), "full_wall_s": fw,
               "speedup": (fw / r["wall_s"]) if fw and r.get("wall_s") else None,
               "cpu_ratio": (full.get("cpu_s") / r["cpu_s"]) if full.get("cpu_s") and r.get("cpu_s") else None}
        ex = r.get("exactness") or {}
        if arm.startswith("gl1seq"):
            row["dense"] = bool(r.get("dense"))
            row["exact"] = True if r.get("dense") else ex.get("exact")
            row["exact_by"] = ex.get("by")
            c = r.get("classify") or {}
            row["pairs"] = c.get("pairs")
            row["fraction_remapped"] = (c.get("to_remap", 0) / c["pairs"]) if c.get("pairs") else None
            row["by_reason"] = c.get("by_reason")
            row["zone_rule"] = c.get("zone_rule", "block")
            row["vanish_reused"] = c.get("vanish_reused")
            row["local_reused"] = c.get("local_reused")
            row["local_footprint_reused"] = c.get("local_footprint_reused")
            row["candidates_per_pair"] = c.get("candidates_per_pair")
            cp = r.get("callplan") or {}
            row["fraction_calls_reused"] = cp.get("fraction_reused_bases")
            row["tiles_called"], row["tiles"] = cp.get("called_tiles"), cp.get("tiles")
            mg = r.get("merge") or {}
            au = mg.get("audit") or {}
            row["audit_pairs"], row["audit_differing"] = au.get("pairs"), au.get("differing_pairs")
            row["regions_fraction"] = (mg.get("regions") or {}).get("fraction_of_genome")
            row["records_changed_for_caller"] = mg.get("caller_changed_records_new")
            row["merge_by_reason"] = mg.get("by_reason")      # 4.2: re-mapped / changed pairs per reason
            row["records_tag_only"] = mg.get("tag_only_changed_records")
            row["merge_s"] = mg.get("seconds")
            # 5.0: the merge's own BAM output (blocks copied from the old BAM) and its index check
            bo = mg.get("bam_output") or {}
            if bo.get("format") == "bam":
                tot = (bo.get("blocks_copied") or 0) + (bo.get("blocks_written") or 0)
                row["blocks_copied_fraction"] = (bo.get("blocks_copied") or 0) / tot if tot else None
                row["records_in_copied_blocks"] = bo.get("records_in_copied_blocks")
                row["deflate_fallbacks"] = bo.get("deflate_fallbacks")
            row["index_equals_samtools"] = ex.get("index_equals_samtools")
            row["index_bytes_identical"] = ex.get("index_bytes_identical")
            if ex.get("exact") is False:
                # 5.9: which checks failed, the first difference and, read by read, what differs
                checks = (("alignments_identical_in_order", "records in order"), ("alignment_multisets_equal", "record multiset"),
                          ("sq_equal", "@SQ lines"), ("rg_equal", "@RG lines"), ("calls_equal_every_field", "calls"),
                          ("call_headers_equal", "VCF header"), ("index_equals_samtools", "index"))
                row["failed_checks"] = [lab for k, lab in checks if ex.get(k) is False]
                row["first_difference"] = ex.get("alignment_first_difference")
                row["records_full_arm"] = (ex.get("alignment_records"), ex.get("alignment_records_arm"))
                row["diff_reads"] = ex.get("reads")
                row["call_first_difference"] = ex.get("call_first_difference")
                ec = r.get("exactness_vs_confirm")
                if isinstance(ec, dict):
                    row["exact_vs_confirm"] = ec.get("exact")
                    row["confirm_reads"] = ec.get("reads")
                ea = r.get("exactness_again")
                if isinstance(ea, dict):
                    row["exact_again"] = ea.get("exact")
        elif arm != "full":
            row["alignments_identical"] = ex.get("alignments_identical_in_order")
            if "calls" in ex:
                row["calls_equal"] = (ex["calls"] or {}).get("bodies_equal")
            else:
                row["calls_equal"] = ex.get("calls_equal_every_field")
            pr = r.get("pairs") or {}
            row["reads_differing"] = pr.get("fraction_differing")
            row["reads_misplaced"] = pr.get("fraction_placement_or_mapping")
            row["reads_proper_pair_differs"] = pr.get("fraction_proper_pair_differs")
            row["reads"] = pr.get("reads")
            row["read_kinds"] = pr.get("kinds")
        if arm != "full":
            # calls against full recomputation's, record by record (compare-vcf concordance)
            conc = ((ex.get("call_concordance") or (ex.get("calls") or {}).get("concordance")) or {})
            al = conc.get("all")
            if al:
                n_full = al["equal"] + al["same_genotype_other_fields_differ"] + al["genotype_differs"] + al["only_a"]
                row["calls_concordance"] = conc
                row["calls_identical_of_full"] = al["equal"] / n_full if n_full else None
                row["calls_same_genotype_of_full"] = (al["equal"] + al["same_genotype_other_fields_differ"]) / n_full if n_full else None
                row["calls_missed"], row["calls_extra"], row["calls_genotype_differs"] = al["only_a"], al["only_b"], al["genotype_differs"]
        ca = (res.get("calls_accuracy") or {}).get(arm) or {}
        ri = ca.get("rtg_input") or {}
        if ca.get("vs_full") or ca.get("vs_truth"):
            row["rtg_normalised"] = bool(ri.get("normalised"))          # 5.11.2 (evaluate.rtg_input)
        if ri.get("records_left_out") is not None:
            row["rtg_records_left_out"] = ri["records_left_out"]
            row["rtg_left_out_examples"] = ri.get("examples")
        for which in ("vs_full", "vs_truth"):
            e = ca.get(which) or {}
            if e.get("f1") is not None:
                row["f1_" + which] = e["f1"]
                row["precision_" + which] = e.get("precision")
                row["recall_" + which] = e.get("recall")
        rows.append(row)
    return rows


def aligner_cpu(row: dict) -> Optional[float]:
    """minimap2's CPU seconds in an arm's mapping step (map, or remap for gl1-seq)."""
    for step in ("map", "remap"):
        pc = ((row.get("steps") or {}).get(step) or {}).get("proc_cpu_s") or {}
        if "minimap2" in pc:
            return pc["minimap2"]
    return None


def planner_view(rows: List[dict], e9: dict, threshold: float) -> List[dict]:
    """The planner's estimate (E9) next to the share each E1 gl1-seq arm re-mapped, and the time of
    the plan it implies: reuse when the estimate's upper bound is below the threshold, else full."""
    out = []
    if not e9:
        return out
    for r in rows:
        if r["kind"] != "gl1seq" or r["label"] or r["sample"] != r.get("main_sample", r["sample"]):
            continue
        rule = r["arm"].split(".", 1)[1] if "." in r["arm"] else "None"
        e = e9.get("%s %s" % (r["update"], rule)) or {}
        est = e.get("estimate") or {}
        full = next((x for x in rows if x["kind"] == "full" and x["update"] == r["update"] and x["sample"] == r["sample"]
                     and not x["label"]), None)
        o = {"update": r["update"], "rule": rule, "measured": r.get("fraction_remapped"), "estimate": est.get("fraction_remap"),
             "low": est.get("low"), "high": est.get("high"), "planner_s": e.get("seconds")}
        if est:
            # with every sampled pair re-mapped the exact upper bound is 1, which the estimate's
            # floating point can leave a rounding step below
            o["covered"] = (o["measured"] is not None) and est["low"] - 1e-9 <= o["measured"] <= est["high"] + 1e-9
            o["plan"] = "reuse" if est["high"] < threshold else "full"
        elif e.get("plan"):
            o["plan"] = "full"
        if o.get("plan") and full and full.get("wall_s"):
            t = (r.get("wall_s") if o["plan"] == "reuse" else full["wall_s"])
            if t is not None:
                o["planned_wall_s"] = t + (o.get("planner_s") or 0)
                o["planned_speedup"] = full["wall_s"] / o["planned_wall_s"]
        out.append(o)
    return out


def cram_view(e10: dict) -> dict:
    """E10 (5.11), a CRAM-only archive: the archive's sizes and times, and per update the two arms
    from CRAM to CRAM with their steps (decode or FASTQ rebuild, the arm, CRAM encode), exactness and
    speedup. Shares of the arm's time are given for the CRAM steps, so that what CRAM costs each path
    can be read off."""
    if not e10:
        return {}
    a = e10.get("archive") or {}
    b = a.get("bytes") or {}
    out = {"samtools": e10.get("samtools"), "bytes": b, "roundtrip_identical": (a.get("roundtrip") or {}).get("identical_in_order"),
           "reads_digest": (e10.get("reads_digest") or {}).get("digest"), "updates": [], "not_run": e10.get("not_run"),
           "restore": a.get("restore"), "restore_3.1": a.get("restore_3.1"), "check_3.1_error": a.get("check_3.1_error"),
           "roundtrip_digest_equal": a.get("roundtrip_digest_equal"), "original_digest": (a.get("original_digest") or {}).get("ordered")}
    for v in ("3.0", "3.1"):
        enc, dec = a.get("encode_" + v) or {}, a.get("decode_" + v) or {}
        if enc:
            out["cram_" + v] = {"encode_s": enc.get("wall_s"), "encode_cpu_s": enc.get("cpu_s"), "decode_s": dec.get("wall_s"),
                                "decode_cpu_s": dec.get("cpu_s"), "bytes": b.get("cram_" + v),
                                "of_bam": (b.get("cram_" + v) / b["bam"]) if b.get("cram_" + v) and b.get("bam") else None}
    if b.get("cram_3.0") and b.get("sidecars_total"):
        out["archive_bytes"] = {"cram_only": b["cram_3.0"], "cram_and_sidecars": b["cram_3.0"] + b["sidecars_total"],
                                "cram_and_fastq": b["cram_3.0"] + (b.get("fastq") or 0),
                                "bam_fastq_and_sidecars": (b.get("bam") or 0) + (b.get("fastq") or 0) + b["sidecars_total"]}
    for nm, r in sorted((e10.get("updates") or {}).items()):
        row = {"update": nm, "speedup": r.get("speedup"), "cpu_ratio": r.get("cpu_ratio")}
        for arm, x in r.items():
            if not isinstance(x, dict) or not (arm == "full" or arm.startswith("gl1seq")):
                continue
            st = x.get("steps") or {}
            ex = x.get("exactness") or {}
            k = "full" if arm == "full" else "gl1seq"
            row[k] = {"arm": arm, "wall_s": x.get("wall_s"), "cpu_s": x.get("cpu_s"), "peak_tree_mb": x.get("peak_tree_mb"),
                      "error": x.get("error"), "dense": x.get("dense"),
                      "cram_in_s": (st.get("decode") or st.get("rebuild") or {}).get("wall_s"),
                      "cram_out_s": (st.get("encode") or {}).get("wall_s"), "cram_bytes": x.get("cram_bytes"),
                      "exact": ex.get("exact"), "identical_in_order": ex.get("alignments_identical_in_order", ex.get("identical_in_order")),
                      "multisets_equal": ex.get("alignment_multisets_equal", ex.get("multisets_equal")),
                      "calls_equal": ex.get("calls_equal_every_field", ex.get("calls_equal")),
                      "reads_digest_checked": ((x.get("classify") or {}).get("reads") or {}).get("digest_checked"),
                      "restore_checked": (x.get("restore") or {}).get("digest_checked")}
        out["updates"].append(row)
    return out


def cram_lines(cv: dict) -> List[str]:
    """The report's E10 section: the archive (sizes, times, the round trip with what the restore
    step put back), what an archive keeps per genome, and the two arms from CRAM to CRAM."""
    if not cv:
        return []
    L: List[str] = []
    gb = lambda x: "%.1f GB" % (x / 1e9) if x else "–"  # noqa: E731
    b = cv.get("bytes") or {}
    rs = cv.get("restore") or {}
    back = "every record equal, in order" if cv.get("roundtrip_identical") else "NOT equal"
    if cv.get("roundtrip_digest_equal") is not None:
        back += ", and the ordered digest of the records %s" % ("equal (SHA-256 %s…)" % str(cv.get("original_digest") or "")[:16]
                                                                 if cv["roundtrip_digest_equal"] else "NOT equal")
    if rs.get("records"):
        back += (" (decoded by samtools, then `gl1seq bam-restore`: %s records, the RG tag put back first in %s of them, "
                 "the header's @SQ lines as the original's)" % (grp(rs["records"]), grp(rs.get("rg_moved_first") or 0)))
    L += ["", "## E10: a CRAM-only archive", "",
          "The original analysis' BAM written as CRAM (%s; NM and MD kept as they are) and read back: %s." % (
              cv.get("samtools") or "samtools", back), "",
          "| format | size | of the BAM | write | write CPU | read | read CPU |", "|---|---|---|---|---|---|---|",
          "| BAM | %s | 100%% | – | – | – | – |" % gb(b.get("bam"))]
    for v in ("3.0", "3.1"):
        c = cv.get("cram_" + v)
        if c:
            L.append("| CRAM %s | %s | %s | %s | %s | %s | %s |" % (v, gb(c.get("bytes")), pct(c.get("of_bam"), 1), fmt_s(c.get("encode_s")),
                                                                fmt_s(c.get("encode_cpu_s")), fmt_s(c.get("decode_s")), fmt_s(c.get("decode_cpu_s"))))
    r31 = cv.get("restore_3.1") or {}
    if r31.get("records"):
        L += ["", "CRAM 3.1 read back, restored and checked by the digest, no BAM written: %s." % (
            "the original's records (%s, in order)" % grp(r31["records"]) if r31.get("digest_checked")
            else "NOT the original's records (digest %s, expected %s)" % (r31.get("ordered"), r31.get("expected")))]
    elif cv.get("check_3.1_error"):
        L += ["", "CRAM 3.1 could not be checked: %s." % str(cv["check_3.1_error"])[-200:].replace("|", "/")]
    ab = cv.get("archive_bytes") or {}
    if ab:
        L += ["", "What an archive keeps per genome: the CRAM alone %s; with gl1-seq's sidecars (names, tie bits, footprints, "
              "ordinals: %s) %s; the CRAM and the FASTQ files %s; the BAM, the FASTQ files and the sidecars (E1's layout) %s." % (
                  gb(ab.get("cram_only")), gb(b.get("sidecars_total")), gb(ab.get("cram_and_sidecars")), gb(ab.get("cram_and_fastq")),
                  gb(ab.get("bam_fastq_and_sidecars")))]
    if cv.get("not_run"):
        return L + ["", "**The arms were not run:** %s. gl1-seq's sidecars name records of the original BAM, so they apply "
                    "to a CRAM only when it gives those records back; nothing is claimed for this archive." % str(cv["not_run"]).rstrip(".")]
    L += ["", "Updating it, from CRAM to CRAM: gl1-seq decodes and restores the CRAM (the result checked against the original "
          "BAM's ordered digest) and reads the pairs from the alignment (the reads digest of the FASTQ files checked, the "
          "names' endings put back); full recomputation rebuilds the FASTQ (samtools collate | fastq), maps, sorts and "
          "calls. Both write CRAM. Exactness against E1's full arm of the update.", "",
          "| update | arm | wall | CPU | CRAM in | CRAM out | exact (in order) | records as multisets | calls | speedup |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for row in cv.get("updates", []):
        for k in ("gl1seq", "full"):
            x = row.get(k)
            if not x:
                continue
            if x.get("error"):
                L.append("| %s | %s | error: %s | | | | | | | |" % (row["update"], x["arm"], str(x["error"])[-120:].replace("|", "/")))
                continue
            L.append("| %s | %s%s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                row["update"], x["arm"], " (%s)" % ", ".join(
                    ([("decode checked by digest" if x.get("restore_checked") else "decode NOT checked by digest")] if k == "gl1seq" else [])
                    + (["pairs from the alignment, reads digest checked"] if x.get("reads_digest_checked") else [])) if k == "gl1seq" else "",
                fmt_s(x.get("wall_s")), fmt_s(x.get("cpu_s")), fmt_s(x.get("cram_in_s")), fmt_s(x.get("cram_out_s")),
                x.get("identical_in_order", "–"), x.get("multisets_equal", "–"), x.get("calls_equal", "–"),
                ("%.2f×" % row["speedup"]) if k == "gl1seq" and row.get("speedup") else ""))
    return L


def audits(results: List[dict], e7: Optional[dict], C: Optional[dict] = None) -> dict:
    """Audited pairs pooled into one bound on the per-pair failure rate, counting each trial once.
    Audits are drawn by a keyed hash of read names with one campaign key and the runs are
    deterministic, so a replicate (E2), the same subsample at other thread counts (E4), a subsample
    of the main sample's reads (E5, pilot) audits pairs another run already audited under the same
    update: those repeat a trial and are left out. Counted: E1 (main sample) and E3 (each cohort
    sample) per update and rule, E6 per update, and every adversarial case (E7)."""
    C = C or {}
    main = C.get("main_sample")
    cohort = set(C.get("cohort") or [])
    n = k = runs = left_out = 0
    vn = vk = 0          # the audited pairs reused by align/minimap2-sr/4 (a subset, also counted above)
    seen = set()
    for res in results:
        label, smp = res.get("label") or "", res.get("sample")
        counted = (label == "" and (smp == main or smp in cohort or not main)) or label == ".e6"
        for arm, r in (res.get("arms") or {}).items():
            if arm.startswith("gl1seq") and isinstance(r, dict):
                au = (r.get("merge") or {}).get("audit") or {}
                if au.get("pairs") is None:
                    continue
                key = (smp, res.get("update"), arm)
                if not counted or key in seen:
                    left_out += 1
                    continue
                seen.add(key)
                n += au["pairs"]
                k += au.get("differing_pairs") or 0
                vn += (au.get("vanish") or {}).get("pairs") or 0
                vk += (au.get("vanish") or {}).get("differing_pairs") or 0
                runs += 1
    for c in (e7 or {}).get("cases_detail", []):
        for rr in (c.get("runs") or {}).values():
            au = rr.get("audit") or {}
            if au.get("pairs") is not None:
                n += au["pairs"]
                k += au.get("differing_pairs") or 0
                vn += (au.get("vanish") or {}).get("pairs") or 0
                vk += (au.get("vanish") or {}).get("differing_pairs") or 0
                runs += 1
    return {"runs": runs, "audited_pairs": n, "differing_pairs": k, "upper95_rate": binom_upper(n, k),
            "repeated_runs_left_out": left_out,
            "vanish": {"audited_pairs": vn, "differing_pairs": vk, "upper95_rate": binom_upper(vn, vk) if vn else None}}


def scaling_rows(res: Optional[dict]) -> List[dict]:
    out = []
    for key, r in (res or {}).items():
        if not isinstance(r, dict) or "arms" not in r:
            continue
        rows = update_rows(r)
        f = next((x for x in rows if x["kind"] == "full"), {})
        g = [x for x in rows if x["kind"] == "gl1seq"]
        for x in g:
            out.append({"key": key, "arm": x["arm"], "full_s": f.get("wall_s"), "gl1seq_s": x.get("wall_s"), "speedup": x.get("speedup"),
                        "exact": x.get("exact"), "fraction_remapped": x.get("fraction_remapped"), "full_cpu_s": f.get("cpu_s"),
                        "gl1seq_cpu_s": x.get("cpu_s")})
    return out


def build(C: dict) -> dict:
    d = os.path.join(C["work"], "results")
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "config": {k: v for k, v in C.items() if not k.startswith("_")},
           "check": _load(os.path.join(d, "check.json")), "plans": _load(os.path.join(d, "plans.json")),
           "e2": _load(os.path.join(d, "e2_replicates.json")), "e3": _load(os.path.join(d, "e3_cohort.json")),
           "e4": _load(os.path.join(d, "e4_threads.json")), "e5": _load(os.path.join(d, "e5_coverage.json")),
           "e6": _load(os.path.join(d, "e6_successive.json")), "e7": _load(os.path.join(d, "e7_adversarial.json")),
           "e9": _load(os.path.join(d, "e9_planner.json")), "e10": _load(os.path.join(d, "e10_cram.json")),
           "pilot": _load(os.path.join(d, "pilot.json")),
           "smoke": _load(os.path.join(d, "smoke.json")), "original": {}, "updates": [],
           "hardware": _load(os.path.join(C["work"], "hardware.json")),
           "stage_errors": _load(os.path.join(d, "stage_errors.json")) or {}}
    out["config"].pop("audit_key", None)
    for p in sorted(glob.glob(os.path.join(d, "update_*.json"))):
        r = _load(p)
        if r:
            out["updates"].append(r)
    for p in sorted(glob.glob(os.path.join(d, "original_*.json"))):
        out["original"][os.path.basename(p)[9:-5]] = _load(p)
    main = C.get("main_sample")
    rows = [row for r in out["updates"] for row in update_rows(r)]
    for row in rows:
        row["main_sample"] = main
    # the tiling control (arms.original_control): a sample's original BAM called at the campaign's
    # tiles and at coarse tiles (4.0's 250 kb). The difference is what the finer tiles cost an arm
    # that calls every tile; gl1-seq's speedups are also given against a full arm without that cost.
    tiling = {}
    for smp, o in (out["original"] or {}).items():
        o = o or {}
        t = (o.get("control") or {}).get("tiles") or {}
        fc, cc = o.get("calls") or {}, t.get("calls") or {}
        if fc.get("wall_s") and cc.get("wall_s"):
            tiling[smp] = {"tiles_mean": int(C.get("tiles_mean", 25000)), "tiles": (fc.get("meta") or {}).get("tiles") or fc.get("jobs"),
                           "calls_s": fc["wall_s"], "calls_cpu_s": fc.get("cpu_s"), "coarse_tiles_mean": t.get("mean"),
                           "coarse_tiles": t.get("tiles"), "coarse_calls_s": cc["wall_s"], "coarse_calls_cpu_s": cc.get("cpu_s"),
                           "cost_s": fc["wall_s"] - cc["wall_s"], "batches": (fc.get("meta") or {}).get("batches"),
                           "concordance": ((t.get("compare") or {}).get("concordance") or (t.get("compare") or {}).get("call_concordance"))}
    out["tiling_control"] = tiling
    # 4.2: batched calls against tiles called alone (arms.Ctx.tile_control), per original analysis
    out["tile_control"] = {smp: (o or {}).get("tile_control") for smp, o in (out["original"] or {}).items() if (o or {}).get("tile_control")}
    for row in rows:
        tc = tiling.get(row["sample"])
        if tc and row["kind"] == "gl1seq" and not row.get("dense") and row.get("full_wall_s") and row.get("wall_s"):
            row["speedup_coarse_full"] = max(row["full_wall_s"] - max(tc["cost_s"], 0.0), 0.0) / row["wall_s"]
    # the aligner work a gl1-seq arm re-spends: its minimap2 CPU over the full arm's (re-mapped
    # pairs are not average pairs: those near repeats cost more)
    for row in rows:
        if row["kind"] == "gl1seq" and not row.get("dense"):
            full = next((x for x in rows if x["kind"] == "full" and x["sample"] == row["sample"] and x["update"] == row["update"]
                         and x["label"] == row["label"]), None)
            a, f = aligner_cpu(row), aligner_cpu(full) if full else None
            if a is not None and f:
                row["aligner_cpu_fraction"] = a / f
    out["rows"] = rows
    # replicate statistics: every unlabelled or .repN run of a (sample, update, arm)
    groups: Dict[tuple, List[float]] = {}
    digests: Dict[tuple, set] = {}
    full_digests: Dict[tuple, set] = {}
    for row in rows:
        if row.get("wall_s") and not row.get("error") and (row["label"] == "" or row["label"].startswith(".rep")):
            groups.setdefault((row["sample"], row["update"], row["arm"]), []).append(row["wall_s"])
    for r in out["updates"]:
        if r.get("label", "") == "" or (r.get("label") or "").startswith(".rep"):
            for arm, a in r["arms"].items():
                ex = (a or {}).get("exactness") or {}
                if arm.startswith("gl1seq") and ex.get("exact") is not None:
                    digests.setdefault((r["sample"], r["update"], arm), set()).add(bool(ex.get("exact")))
            # 5.9: full recomputation run again (E2's replicate_full_update) reproduces its own BAM and
            # VCF? Its digests against every other run's of the same sample and update
            fd = ((r["arms"].get("full") or {}).get("digests") or {})
            fb, fv = (fd.get("bam") or {}).get("ordered"), (fd.get("vcf") or {}).get("body")
            if fb and fv:
                full_digests.setdefault((r["sample"], r["update"]), set()).add((fb, fv))
    stats = []
    for (s, u, arm), v in sorted(groups.items()):
        if main and s != main:
            continue                             # cohort and subsample runs have their own tables
        full = groups.get((s, u, "full"), [])
        st = {"sample": s, "update": u, "arm": arm, "n": len(v), "median_s": statistics.median(v), "min_s": min(v), "max_s": max(v),
              "cv": (statistics.pstdev(v) / statistics.mean(v)) if len(v) > 1 else None}
        if arm != "full":
            st["speedup"] = ratio_ci(full, v)
            tc = tiling.get(s)
            dense = any(x.get("dense") for x in rows if (x["sample"], x["update"], x["arm"]) == (s, u, arm))
            if tc and full and arm.startswith("gl1seq") and not dense:
                st["speedup_coarse_full"] = max(statistics.median(full) - max(tc["cost_s"], 0.0), 0.0) / statistics.median(v)
        if (s, u, arm) in digests:
            st["all_exact"] = all(digests[(s, u, arm)])
        if arm == "full" and len(v) > 1 and (s, u) in full_digests:
            # every run's BAM and VCF the same, byte for byte in their records (one digest pair)
            st["all_exact"] = len(full_digests[(s, u)]) == 1
        stats.append(st)
    out["replicate_stats"] = stats
    out["planner"] = planner_view(rows, out["e9"] or {}, float(C.get("planner_threshold", 0.85)))
    # 5.11 (v60): the estimate from a keyed subsample beside the prefix estimate, and the result files
    # and tables report60 adds (provenance, the disk, the reach check, strata, E11, E12, targeted cases)
    import report60
    report60.planner_spread(out["e9"] or {}, out["planner"])
    report60.collect(C, out)
    out["cram"] = cram_view(out["e10"] or {})
    out["audits"] = audits(out["updates"], out["e7"], C)
    # determinism across thread counts: every E4 full arm's BAM and VCF digests (and gl1-seq equals
    # its own full arm at every count, by comparison)
    dg = [((r.get("arms") or {}).get("full") or {}).get("digests") or {} for r in (out["e4"] or {}).values() if isinstance(r, dict)]
    bams = [(d.get("bam") or {}).get("ordered") for d in dg if (d.get("bam") or {}).get("ordered")]
    vcfs = [(d.get("vcf") or {}).get("body") for d in dg if (d.get("vcf") or {}).get("body")]
    if bams:
        out["determinism"] = {"thread_counts": len(dg), "full_bam_identical": len(set(bams)) == 1 and len(bams) == len(dg),
                              "full_vcf_identical": len(set(vcfs)) == 1 and len(vcfs) == len(dg)}
    out["e3_rows"] = scaling_rows(out["e3"])
    out["e4_rows"] = scaling_rows(out["e4"])
    out["e5_rows"] = scaling_rows(out["e5"])
    out["e6_rows"] = scaling_rows(out["e6"])
    # the original analysis: what the method adds (tee and sidecar) to mapping and sorting
    ov = {}
    for smp, o in (out["original"] or {}).items():
        if not o:
            continue
        m, sc = (o.get("map") or {}), (o.get("sidecar") or {})
        ctl = o.get("control") or {}
        cm, cc = (ctl.get("map") or {}), (ctl.get("compare") or {})
        fulls = [x for x in rows if x["kind"] == "full" and x["sample"] == smp and not x["label"] and x.get("steps")]
        fm = [((x["steps"] or {}).get("map") or {}).get("wall_s") for x in fulls]
        fm = [x for x in fm if x]
        ov[smp] = {"original_map_s": m.get("wall_s"), "original_map_cpu_s": m.get("cpu_s"), "sidecar_s": sc.get("wall_s"),
                   "control_map_s": cm.get("wall_s"), "control_map_cpu_s": cm.get("cpu_s"),
                   "full_map_s_median": statistics.median(fm) if fm else None}
        if cc:
            ov[smp]["control_identical"] = bool(cc.get("identical_in_order") and cc.get("sq_equal") and cc.get("rg_equal"))
            ov[smp]["control_records"] = cc.get("records_a")
        base = cm.get("wall_s") or (statistics.median(fm) if fm else None)
        ov[smp]["overhead_baseline"] = "control (stock minimap2, old reference)" if cm.get("wall_s") else "full arms' map+sort (median)"
        if base and m.get("wall_s"):
            ov[smp]["overhead_fraction"] = (m["wall_s"] + (sc.get("wall_s") or 0)) / base - 1
        if cm.get("cpu_s") and m.get("cpu_s"):
            ov[smp]["overhead_cpu_fraction"] = (m["cpu_s"] + (sc.get("cpu_s") or 0)) / cm["cpu_s"] - 1
    out["original_overhead"] = ov
    builds = {}
    for r in out["updates"]:
        # per gl1-seq arm, the build that produced it (5.0.1 records it; before, the run's build)
        arms = [a for k, a in (r.get("arms") or {}).items() if k.startswith("gl1seq") and isinstance(a, dict)
                and not a.get("dense") and not a.get("error")]
        for e in [a.get("engine") or r.get("engine") or {} for a in arms] or [r.get("engine") or {}]:
            if e.get("sha256"):
                builds.setdefault(e["sha256"], {"version": e.get("version"), "results": 0})["results"] += 1
    out["engine_builds"] = builds
    # 5.0.1: gl1-seq arms run again after an engine fix (campaign.superseded_by_build), with what
    # their earlier, inexact result was; 5.1: arms of an older engine run again with a newer rule,
    # with the earlier result's time and re-mapped pairs beside the new one's
    sup = []
    for r in out["updates"]:
        for x in r.get("superseded") or []:
            res = x.get("result") or {}
            ex = res.get("exactness") or {}
            now = (r.get("arms") or {}).get(x.get("arm")) or {}
            full = ((r.get("arms") or {}).get("full") or {}).get("wall_s")
            sup.append({"run": "%s %s%s" % (r.get("sample"), r.get("update"), r.get("label") or ""), "arm": x.get("arm"),
                        "engine": (x.get("engine") or {}).get("version"), "at": x.get("at"), "why": x.get("why") or "not exact",
                        "alignments_identical": ex.get("alignments_identical_in_order"),
                        "calls_equal": ex.get("calls_equal_every_field"),
                        "index_equals_samtools": ex.get("index_equals_samtools"),
                        "index_differences": ex.get("index_differences"),
                        "exact": ex.get("exact"),
                        "wall_s": res.get("wall_s"), "remapped": (res.get("classify") or {}).get("to_remap"),
                        "semantics": (res.get("classify") or {}).get("semantics"),
                        "speedup": (full / res["wall_s"]) if full and res.get("wall_s") else None,
                        "now_engine": (now.get("engine") or {}).get("version"), "now_wall_s": now.get("wall_s"),
                        "now_remapped": (now.get("classify") or {}).get("to_remap"),
                        "now_semantics": (now.get("classify") or {}).get("semantics"),
                        "now_speedup": (full / now["wall_s"]) if full and now.get("wall_s") else None,
                        "now_exact": (now.get("exactness") or {}).get("exact")})
    out["superseded"] = sup
    # figures (SVG, standard library only), referenced from the Markdown report
    try:
        import figures
        out["figures"] = [{"file": "figures/" + f, "caption": c} for f, c in figures.build(out, os.path.join(d, "figures"))]
    except Exception as e:                          # a figure must never cost the report
        out["figures"] = []
        out["figures_error"] = "%s: %s" % (type(e).__name__, e)
        print("figures failed:", out["figures_error"])
    res_dir = os.path.join(ROOT, "bench", "results")
    os.makedirs(res_dir, exist_ok=True)
    jp = os.path.join(d, "v4_campaign.json")
    with open(jp, "w") as f:
        json.dump(out, f, indent=1, default=str)
    md = markdown(out)
    mp = os.path.join(d, "V4_RESULTS.md")
    with open(mp, "w") as f:
        f.write(md)
    if C.get("copy_to_repo", True):
        try:
            shutil.copy(jp, os.path.join(res_dir, "v4_campaign.json"))
            shutil.copy(mp, os.path.join(res_dir, "V4_RESULTS.md"))
            if out.get("figures"):
                os.makedirs(os.path.join(res_dir, "figures"), exist_ok=True)
                for x in out["figures"]:
                    shutil.copy(os.path.join(d, x["file"]), os.path.join(res_dir, x["file"]))
        except OSError:
            pass
    print("wrote", jp, "and", mp)
    return out


def _machine_line(m: dict) -> str:
    return "%s, %s threads, %.0f GB" % (m.get("cpu", "?"), m.get("threads", "?"), float(m.get("memory_gb") or 0))


def markdown(o: dict) -> str:
    L = ["# gl1-seq campaign results (%s)" % (o["config"].get("campaign") or "bench/v4"), "",
         "Generated %s by bench/v4/report.py from %s." % (o["generated"], o["config"].get("work")), ""]
    ck = o.get("check") or {}
    if ck:
        L += ["Machine: %s, %s hardware threads, %.0f GB; governor %s; RAPL %s." % (
            ck.get("cpu", "?"), ck.get("cores"), ck.get("memory_gb") or 0, ck.get("cpu_governor", "?"),
            "readable" if ck.get("rapl_readable") else "not readable"),
              "Tools, as the check stage recorded them: " + "; ".join("%s %s" % (k, v) for k, v in (ck.get("tools") or {}).items()), ""]
    hwr = o.get("hardware") or {}
    if hwr.get("also"):
        L += ["**Note: these results come from %d machines** (first %s; then %s): a campaign's arms are compared by their "
              "times, so compare only the runs of one machine (bench/v4/hw.py)." % (
                  1 + len(hwr["also"]), _machine_line(hwr.get("first") or {}),
                  "; ".join("%s from %s" % (_machine_line(m), m.get("since", "?")) for m in hwr["also"])), ""]
    se = o.get("stage_errors") or {}
    if se:
        L += ["**Stages that stopped on an error** (the campaign went on with the others; each is run again by name once its cause "
              "is fixed: `bash bench/v4/go.sh --stages \"STAGE report\"`):", ""]
        L += ["* `%s`, %s: %s (%s)" % (k, v.get("at", "?"), str(v.get("error", ""))[-300:].replace("|", "/"),
                                      "; ".join(v.get("where", [])[-2:])) for k, v in sorted(se.items())]
        L += [""]
    cfg = o["config"]
    eb = o.get("engine_builds") or {}
    if len(eb) > 1:
        L += ["**Note: these results come from %d engine builds** (%s gl1-seq arms): a campaign resumed after an engine change "
              "mixes them; rerun the runs of the older builds before comparing." % (len(eb), "; ".join("%s %s…: %d" % (
                  v.get("version"), k[:12], v["results"]) for k, v in eb.items())), ""]
    elif eb:
        k, v = next(iter(eb.items()))
        L += ["Engine: %s (binary SHA-256 %s…), every result." % (v.get("version"), k[:16]), ""]
    for x in o.get("superseded") or []:
        why = x.get("why") or ""
        if why.startswith("not exact"):
            # 5.11.12: the cause when the record gives one ("not exact: CAUSE", rerun_inexact), and
            # what the run again gave
            cause = why.split(": ", 1)[1] if why.startswith("not exact: ") else "after an engine fix"
            L += ["Run again (%s): %s, arm %s (earlier result from %s: alignments identical %s, calls equal %s, "
                  "index equals samtools %s%s); the run again: exact %s." % (
                      cause, x["run"], x["arm"], x.get("engine") or "?", x.get("alignments_identical"),
                      x.get("calls_equal"), x.get("index_equals_samtools"),
                      "; %s" % "; ".join(x["index_differences"]) if x.get("index_differences") else "", x.get("now_exact")), ""]
        else:
            fmt = lambda v, f: (f % v) if v is not None else "?"
            L += ["Run again with a newer rule: %s, arm %s: %s (%s), %s s, %s pairs re-mapped, %s, exact %s; now %s (%s), "
                  "%s s, %s pairs re-mapped, %s, exact %s." % (
                      x["run"], x["arm"], x.get("engine") or "?", x.get("semantics") or "?", fmt(x.get("wall_s"), "%.0f"),
                      x.get("remapped"), fmt(x.get("speedup"), "%.2fx"), x.get("exact"), x.get("now_engine") or "?",
                      x.get("now_semantics") or "?", fmt(x.get("now_wall_s"), "%.0f"), x.get("now_remapped"),
                      fmt(x.get("now_speedup"), "%.2fx"), x.get("now_exact")), ""]
    L += ["Every arm: %s threads; samtools sort beside an aligner %s MB in all, alone %s MB; tiles called %s at a time." % (
        cfg.get("threads"), cfg.get("sort_mem_total_mb", "?"), cfg.get("standalone_sort_mem_total_mb", "?"), cfg.get("call_jobs") or cfg.get("threads")), ""]
    msmp = cfg.get("main_sample")
    main = [r for r in o["rows"] if not r["label"] and (not msmp or r["sample"] == msmp)]
    L += ["## E1: speed, exactness and accuracy (one run each; replicates below)", "",
          "| sample | update | arm | wall | CPU | peak tree | speedup | exact / reads misplaced | calls identical | F1 vs full | F1 vs truth | re-mapped | calls reused | audit |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in main:
        if r.get("check_failed"):
            L.append("| %s | %s | %s | – | | | | **NOT EXACT** (a gl1-seq check failed: %s) | | | | | | |" % (
                r["sample"], r["update"], r["arm"], (r["error"] or "").strip().splitlines()[-1][:100].replace("|", "/")))
            continue
        if r.get("error"):
            L.append("| %s | %s | %s | error | | | | %s | | | | | | |" % (r["sample"], r["update"], r["arm"], (r["error"] or "")[:80].replace("|", "/").replace("\n", " ")))
            continue
        if r.get("skipped"):
            L.append("| %s | %s | %s | skipped | | | | %s | | | | | | |" % (r["sample"], r["update"], r["arm"], r["skipped"]))
            continue
        if r["kind"] == "gl1seq":
            ex = "planner: full" if r.get("dense") else ("exact" if r.get("exact") else ("NOT EXACT" if r.get("exact") is False else "–"))
            if r.get("exact") is False and r.get("exact_vs_confirm") is True:
                ex = "NOT EXACT vs full run 1; exact vs run 2 (run 1 did not reproduce)"
            elif r.get("exact") is False and r.get("exact_again") is True:
                ex = "NOT EXACT; exact when run again (the first run did not reproduce)"
            calls = ""
        elif r["kind"] == "full":
            ex, calls = "baseline", ""
        else:
            ex = pct(r.get("reads_misplaced"), 3) if r.get("reads_misplaced") is not None else "–"
            if r.get("calls_identical_of_full") is not None:
                calls = "yes" if r.get("calls_equal") else pct(r["calls_identical_of_full"], 2)
            else:
                calls = "yes" if r.get("calls_equal") else ("no" if r.get("calls_equal") is False else "–")
        au = ("%s/%s" % (r.get("audit_differing"), r.get("audit_pairs"))) if r.get("audit_pairs") is not None else ""
        sp = "%.2f×" % r["speedup"] if r.get("speedup") else "–"
        if r.get("speedup") and r.get("speedup_coarse_full") is not None:
            sp += " (%.2f×)" % r["speedup_coarse_full"]
        L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            r["sample"], r["update"], r["arm"], fmt_s(r.get("wall_s")), fmt_s(r.get("cpu_s")),
            "%.1f GB" % (r["peak_tree_mb"] / 1024) if r.get("peak_tree_mb") else "–",
            sp, ex, calls,
            "%.5f" % r["f1_vs_full"] if r.get("f1_vs_full") is not None else "–",
            "%.5f" % r["f1_vs_truth"] if r.get("f1_vs_truth") is not None else "–",
            pct(r.get("fraction_remapped")), pct(r.get("fraction_calls_reused"), 1), au))
    tcm = (o.get("tiling_control") or {}).get(msmp) if msmp else None
    if tcm and any(r.get("speedup_coarse_full") is not None for r in main):
        L += ["", "Speedup in parentheses: against a full arm calling at %s-kb tiles instead of %s-kb ones, i.e. %s less "
              "(the tiling control below)." % (int((tcm.get("coarse_tiles_mean") or 0) / 1000), int(tcm["tiles_mean"] / 1000),
                                             fmt_s(max(tcm["cost_s"], 0.0)))]
    if any(r.get("f1_vs_full") is not None for r in main):
        L += ["", "F1 (rtg vcfeval, all records, no score threshold): on full recomputation's row, F1 vs full is its "
              "calls against themselves, the most rtg reports on these calls; an arm whose calls equal full "
              "recomputation's record for record has the same value. Before rtg, every VCF passes one check: records "
              "whose genotype names an allele the record does not have are left out and counted (%s)." % (
                  "; ".join("%s %s: %s" % (r["update"], r["arm"], r["rtg_records_left_out"]) for r in main
                            if r.get("rtg_records_left_out")) or "none in any arm")]
        scored = [r for r in main if r.get("rtg_normalised") is not None]
        raw = sorted({r["update"] for r in scored if not r["rtg_normalised"]})
        if scored and not raw:
            L[-1] += (" Every VCF is then normalised against its own reference (bcftools norm: indels left-aligned, alleles "
                      "trimmed), so that equal variants get equal scores however a tool writes them (5.11.2).")
        elif raw:
            L[-1] += (" The call sets of %s were scored as the tools wrote them (before 5.11.2), which rtg scores differently "
                      "from the trimmed form a lift-over tool may write: see the accuracy section." % ", ".join(raw))
    bad = [r for r in main if r["kind"] == "gl1seq" and r.get("failed_checks") is not None]
    if bad:
        L += ["", "### gl1-seq arms that are not exact, in detail (E1)", "",
              "Which of the exactness checks failed; the record counts of full recomputation's BAM and the arm's; "
              "the first position where the two BAMs differ (records are compared in order, so one extra record shifts "
              "every later comparison); and, read by read in any order (diff-reads, 5.9), the reads whose records "
              "differ, those in one file only, and the records only one file has. The reads' records are in "
              "WORK/SAMPLE/UPDATE/ARM.diff_reads.tsv; both BAMs are kept.", "",
              "| update | arm | failed checks | records (full / arm) | first difference (full; arm) | reads differing | only in full / only in arm | records only in full / only in arm | first reads |",
              "|---|---|---|---|---|---|---|---|---|"]

        def where(d):
            return "%s %s:%s" % (d.get("name"), d.get("tid"), d.get("pos")) if isinstance(d, dict) else "–"
        for r in bad:
            fd = r.get("first_difference") or {}
            dr = r.get("diff_reads") or {}
            nf, na = r.get("records_full_arm") or (None, None)
            L.append("| %s | %s | %s | %s / %s | record %s: %s; %s | %s | %s / %s | %s / %s | %s |" % (
                r["update"], r["arm"], ", ".join(r["failed_checks"]) or "–", nf if nf is not None else "–",
                na if na is not None else "–", fd.get("record", "–"), where(fd.get("a")), where(fd.get("b")),
                dr.get("reads_differing", dr.get("error", "not run") if dr else "not run"),
                dr.get("reads_only_a", "–"), dr.get("reads_only_b", "–"), dr.get("records_only_a", "–"),
                dr.get("records_only_b", "–"), ", ".join((dr.get("examples") or [])[:3]) or "–"))
    conf = [u for u in o.get("updates", []) if u.get("sample") == (cfg.get("main_sample") or u.get("sample"))
            and isinstance(u.get("full_confirm"), dict)]
    if conf:
        L += ["", "### Full recomputation run again where a gl1-seq arm was not exact (5.9, E1)", "",
              "When a gl1-seq arm differs from full recomputation, full recomputation runs once more on the same "
              "machine with the same command: if its two runs differ, the baseline is not reproducible here (the "
              "aligner, or the machine: memory, heat), and each arm is compared with the second run as well. An arm "
              "that differs from both runs runs once more itself: compared with the first full run, and with its own "
              "first run. A difference counts as gl1-seq's when every run repeats it. An arm's result in the tables "
              "above stays its first run against the first full run.", "",
              "| update | second run | BAM as the first run's | VCF as the first run's | records (first / second) | reads differing between the runs | arms against the second run | arms run again: against the first full run; as their first run | differences that came back |",
              "|---|---|---|---|---|---|---|---|---|"]
        for u in conf:
            fc = u["full_confirm"]
            rd = fc.get("reads_vs_first") or {}
            arms = "; ".join("%s %s" % (k, "exact" if (v or {}).get("exact") else "not exact") for k, v in (fc.get("arms") or {}).items())
            again = "; ".join("%s %s; %s" % (k, "exact" if (v or {}).get("exact") else "not exact",
                                             "the same" if (v or {}).get("same_as_first_arm_run") else "different")
                              for k, v in (fc.get("arms_again") or {}).items()) or "–"
            recs = fc.get("records") or (None, None)
            back = ", ".join(fc.get("reproduced") or []) or ("none" if fc.get("done") else "–")
            L.append("| %s%s | %s | %s | %s | %s / %s | %s | %s | %s | %s |" % (
                u["update"], u.get("label") or "", fmt_s((fc.get("full") or {}).get("wall_s")) if fc.get("full") else "–",
                "error: " + fc["error"][-200:] if fc.get("error") else ("yes" if fc.get("bam_same_as_first") else "no"),
                "–" if fc.get("error") else ("yes" if fc.get("vcf_same_as_first") else "no"),
                recs[0] if recs[0] is not None else "–", recs[1] if recs[1] is not None else "–",
                rd.get("reads_differing", "–") if rd else ("0" if fc.get("bam_same_as_first") else "–"), arms or "–", again, back))
    L += ["", "### Time per step (E1)", "", "| update | arm | steps |", "|---|---|---|"]
    for r in main:
        if r.get("steps") and r["kind"] != "competitor":
            L.append("| %s | %s | %s |" % (r["update"], r["arm"], "; ".join(
                "%s %s" % (k + (" (with the calls, 5.7)" if v.get("with_calls") else ""), fmt_s(v.get("wall_s")))
                for k, v in r["steps"].items())))
    comp = [r for r in main if r["kind"] == "competitor" and not r.get("error") and not r.get("skipped")]
    if comp:
        L += ["", "### Inexact arms against full recomputation, in detail (E1)", "",
              "Reads: the first kind that applies to a read's primary records (mapped in one file only; placed elsewhere; "
              "FLAG, such as the proper-pair bit bcftools reads; mate fields or TLEN only; MAPQ only). Calls: full "
              "recomputation's VCF records reproduced identically, with the same genotype but other fields differing, "
              "with another genotype, missed; and records only the arm has.", "",
              "| update | arm | reads | mapped/unmapped | placed elsewhere | FLAG | mate fields/TLEN | MAPQ only | proper-pair bit differs "
              "| calls identical | same genotype, other fields | other genotype | missed | extra |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in comp:
            k = r.get("read_kinds") or {}
            n = r.get("reads") or 0
            f = (lambda x: pct(x / n, 3) if n and x is not None else "–")
            al = (r.get("calls_concordance") or {}).get("all") or {}
            nf = sum(al.get(x, 0) for x in ("equal", "same_genotype_other_fields_differ", "genotype_differs", "only_a"))
            g = (lambda x: pct(x / nf, 3) if nf and x is not None else "–")
            L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                r["update"], r["arm"], n or "–", f(k.get("mapped_unmapped")), f(k.get("placement")), f(k.get("flags")),
                f(k.get("mate_fields")), f(k.get("mapq_only")), pct(r.get("reads_proper_pair_differs"), 3),
                g(al.get("equal")), g(al.get("same_genotype_other_fields_differ")), g(al.get("genotype_differs")),
                g(al.get("only_a")), al.get("only_b", "–")))
    g1 = [r for r in main if r["kind"] == "gl1seq" and r.get("by_reason") and r.get("pairs") and not r.get("dense")]
    if g1:
        L += ["", "### Why gl1-seq re-maps the pairs it re-maps (E1)", "",
              "Rule: align/minimap2-sr/5 (local, 4.3) reuses a pair with a minimizer stored in a zone when no chain of "
              "either run can hold an anchor near a change (inner occurrences isolated beyond minimap2's chaining distance), "
              "or, from the original mapping's footprints, when the update only removes anchors from it and no chain that "
              "went on to alignment lay in a zone; /4 (vanish) reuses pairs whose minimizers the new index only lost in a "
              "zone; /3 (block) re-maps every pair with a minimizer stored in a zone. Local reasons: occurrences near a "
              "change within chaining distance of another (cluster), a changed count crossing a seed filter's threshold "
              "(standing), two anchors at one position while a list changes (duplicate), and under /6 (5.1) a change between two "
              "of the pair's anchors within the distances minimap2 compares, where the tie-free rule would move them (seam). Vanish reasons: a minimizer stored "
              "in a new zone (block), lost from the index entirely (absent), crossing a frequency threshold (status), ranked "
              "by count in a seed selection (selection), no report or two anchors at one position (tie), a chain that went "
              "on to alignment in a zone, or an order-dependent sort or parent read (footprint).", "",
              "| update | arm | rule | pairs | re-mapped | block | moved | tie | too many minimizers | local: cluster / standing / duplicate / seam "
              "| vanish: absent / status / selection / tie / footprint "
              "| reused by local isolation / footprint (vanish: footprint / isolation) | aligner CPU (of full's) | candidates per pair "
              "| regions (of genome) | records changed for the caller | in tags only | tiles called | audited pairs (differing) |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in g1:
            b, n = r["by_reason"], r["pairs"]
            vr = r.get("vanish_reused") or {}
            vz = " / ".join(pct(b.get(k, 0) / n) for k in ("vanish_absent", "vanish_status", "vanish_selection", "vanish_tie", "vanish_footprint"))
            lz = " / ".join(pct(b.get(k, 0) / n) for k in ("local_cluster", "local_standing", "local_duplicate", "local_seam"))
            zr = r.get("zone_rule", "block")
            reused = ("%s / %s" % (pct((r.get("local_reused") or 0) / n), pct((r.get("local_footprint_reused") or 0) / n)) if zr in ("local", "local5", "local6", "local7", "local8")
                      else ("%s / %s" % (pct(vr.get("footprint", 0) / n), pct(vr.get("isolated", 0) / n))) if zr == "vanish" else "–")
            L.append("| %s | %s | %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                r["update"], r["arm"], zr, n, pct(r.get("fraction_remapped")), pct(b.get("block", 0) / n), pct(b.get("moved", 0) / n),
                pct(b.get("tie", 0) / n), pct(b.get("many_minimizers", 0) / n),
                lz if zr in ("local", "local5", "local6", "local7", "local8") else "–",
                vz if zr == "vanish" else "–",
                reused,
                pct(r.get("aligner_cpu_fraction"), 1),
                "%.1f" % r["candidates_per_pair"] if r.get("candidates_per_pair") is not None else "–",
                pct(r.get("regions_fraction"), 3), r.get("records_changed_for_caller", "–"), r.get("records_tag_only", "–"),
                "%s of %s" % (r.get("tiles_called"), r.get("tiles")) if r.get("tiles") else "–",
                "%s (%s)" % (r.get("audit_pairs"), r.get("audit_differing")) if r.get("audit_pairs") is not None else "–"))
    gb = [r for r in main if r["kind"] == "gl1seq" and r.get("blocks_copied_fraction") is not None and not r.get("dense")]
    if gb:
        L += ["", "### The merged BAM, written by the engine (5.0, E1)", "",
              "Old BGZF blocks whose records came out unchanged were copied as they are; the others were compressed "
              "again by the engine (members checked by inflating them; a failed check is written stored and counted). "
              "The index is compared with `samtools index` of the same BAM in every arm's exactness check: as readers use it "
              "(the criterion), and byte for byte (5.0.1 writes the bins in htslib's hash-table order).", "",
              "| update | arm | blocks copied | records in copied blocks | deflate fallbacks | index equals samtools | same bytes | merge step |",
              "|---|---|---|---|---|---|---|---|"]
        yn = {True: "yes", False: "**no**"}
        for r in gb:
            L.append("| %s | %s | %s | %s | %s | %s | %s | %s |" % (
                r["update"], r["arm"], pct(r["blocks_copied_fraction"], 1), r.get("records_in_copied_blocks", "–"),
                r.get("deflate_fallbacks", "–"), yn.get(r.get("index_equals_samtools"), "–"),
                {True: "yes", False: "no"}.get(r.get("index_bytes_identical"), "–"), fmt_s(r.get("merge_s"))))
    g2 = [r for r in main if r["kind"] == "gl1seq" and r.get("merge_by_reason") and not r.get("dense")]
    if g2:
        L += ["", "### Which re-mapped pairs changed, by the reason they were re-mapped (E1)", "",
              "Per reason the classifier re-mapped a pair for: the pairs re-mapped, those with a record that changed in some "
              "byte, and those with a record that changed as the caller sees it. A reason whose pairs rarely change is where a "
              "sharper rule would save the most re-mapping.", "",
              "| update | arm | reason | re-mapped pairs | changed (any byte) | changed for the caller |", "|---|---|---|---|---|---|"]
        for r in g2:
            for reason, v in sorted(r["merge_by_reason"].items(), key=lambda kv: -kv[1].get("remapped_pairs", 0)):
                n = v.get("remapped_pairs", 0)
                L.append("| %s | %s | %s | %d | %d (%s) | %d (%s) |" % (
                    r["update"], r["arm"], reason, n, v.get("changed_pairs", 0), pct(v.get("changed_pairs", 0) / n) if n else "–",
                    v.get("caller_changed_pairs", 0), pct(v.get("caller_changed_pairs", 0) / n) if n else "–"))
    if o.get("planner"):
        L += ["", "## E9: the planner (estimate of the re-mapped share; plan = reuse when the 95%% upper bound < %s)" % cfg.get("planner_threshold", 0.85), "",
              "Two estimates of the share of pairs an update re-maps, each from classifying a sample of the pairs and writing "
              "nothing: the first %s pairs of the input (seconds, but the first pairs of a FASTQ file come from one corner of one "
              "flow cell), and (5.11) a keyed subsample drawn across the whole input, with the reports of its own original "
              "analysis. `covered` says whether the interval holds the share the E1 arm then re-mapped." % cfg.get("planner_pairs", "?"), "",
              "| update | rule | measured | from the first pairs (95% interval) | covered | time | from a subsample across the input | covered | time | plan | planned speedup |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
        iv = lambda e, lo, hi: ("%s (%s–%s)" % (pct(e, 3), pct(lo, 3), pct(hi, 3))) if e is not None else "–"  # noqa: E731
        yn = lambda x: "–" if x is None or x == "–" else ("yes" if x else "NO")  # noqa: E731
        for p in o["planner"]:
            L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                p["update"], p.get("rule") or "the campaign's", pct(p.get("measured"), 3), iv(p.get("estimate"), p.get("low"), p.get("high")),
                yn(p.get("covered")), fmt_s(p.get("planner_s")),
                iv(p.get("spread_estimate"), p.get("spread_low"), p.get("spread_high")), yn(p.get("spread_covered")),
                fmt_s(p.get("spread_s")), p.get("plan", "–"),
                "%.2f×" % p["planned_speedup"] if p.get("planned_speedup") else "–"))
    L += ["", "## E2: replicates (median of runs, 95% bootstrap interval of the speedup)", "",
          "Every run exact: a gl1-seq arm's runs each equal to full recomputation's files; full recomputation's "
          "runs (one update is run again whole) each with the same BAM records in the same order and the same "
          "VCF records as the others (their digests), the aligner's own reproducibility.", "",
          "| sample | update | arm | runs | median | min | max | CV | speedup (95% CI) | every run exact |", "|---|---|---|---|---|---|---|---|---|---|"]
    for s in o.get("replicate_stats", []):
        sp = s.get("speedup") or {}
        ci = ("%.2f× (%.2f–%.2f)" % (sp["speedup"], sp["low"], sp["high"]) if sp.get("low") is not None
              else ("%.2f×" % sp["speedup"] if sp.get("speedup") else "–"))
        if sp.get("speedup") and s.get("speedup_coarse_full") is not None:
            ci += "; %.2f× vs full at coarse tiles" % s["speedup_coarse_full"]
        L.append("| %s | %s | %s | %d | %s | %s | %s | %s | %s | %s |" % (s["sample"], s["update"], s["arm"], s["n"], fmt_s(s["median_s"]),
                                                                       fmt_s(s["min_s"]), fmt_s(s["max_s"]),
                                                                       "%.3f" % s["cv"] if s.get("cv") is not None else "–", ci,
                                                                       s.get("all_exact", "–")))
    for title, key in (("E3: cohort", "e3_rows"), ("E4: threads", "e4_rows"), ("E5: coverage", "e5_rows"), ("E6: successive corrections", "e6_rows")):
        if o.get(key):
            L += ["", "## " + title, ""]
            dt = o.get("determinism") or {}
            if key == "e4_rows" and dt:
                L += ["Full recomputation's BAM at every thread count: %s; its VCF: %s (content digests of %d runs)." % (
                    "identical" if dt.get("full_bam_identical") else "NOT identical",
                    "identical" if dt.get("full_vcf_identical") else "NOT identical", dt.get("thread_counts", 0)), ""]
            L += ["| run | arm | full | gl1-seq | speedup | exact | re-mapped |", "|---|---|---|---|---|---|---|"]
            for x in o[key]:
                L.append("| %s | %s | %s | %s | %s | %s | %s |" % (x["key"], x["arm"], fmt_s(x.get("full_s")), fmt_s(x.get("gl1seq_s")),
                                                                "%.2f×" % x["speedup"] if x.get("speedup") else "–", x.get("exact"),
                                                                pct(x.get("fraction_remapped"))))
    if o.get("e7"):
        e = o["e7"]
        by = {}
        for c in e.get("cases_detail", []):
            b = by.setdefault(c.get("kind"), [0, 0, {"local": [], "vanish": [], "block": []}])
            b[0] += 1
            b[1] += 1 if c.get("exact") else 0
            for key, rr in (c.get("runs") or {}).items():   # "rule/zone" (4.1 on) or "rule" (4.0)
                if rr.get("fraction_remapped") is None:
                    continue
                z = rr.get("zone_rule") or (key.split("/")[1] if "/" in key else "block")
                b[2].setdefault(z, []).append(rr["fraction_remapped"])
        mean = lambda v: pct(sum(v) / len(v)) if v else "–"  # noqa: E731
        L += ["", "## E7: adversarial updates", "", "%s cases, %s exact, %s not exact, %s errors. Re-mapped: the mean share of pairs "
              "the gl1-seq arm re-mapped under each zone rule (/5 local; /4 vanish and /3 block, run for comparison where "
              "coordinates stay)." % (e.get("cases"), e.get("exact"), e.get("not_exact"), e.get("errors")),
              "", "| kind | cases | exact | re-mapped (/5) | re-mapped (/4) | re-mapped (/3) |", "|---|---|---|---|---|---|"] + [
            "| %s | %d | %d | %s | %s | %s |" % (k, v[0], v[1], mean(v[2]["local"]), mean(v[2]["vanish"]), mean(v[2]["block"]))
            for k, v in sorted(by.items(), key=lambda x: str(x[0]))]
    L += cram_lines(o.get("cram") or {})
    a = o.get("audits") or {}
    if a.get("audited_pairs"):
        # 5.11.5: no single bound over the two classes of audited pairs (the paper's second review):
        # they are sampled at different rates, and one binomial over both assumes one failure rate
        # for both. The bounds are given by class and run (report60.audit_class_lines)
        L += ["", "## E8: audits pooled", "", ("%d runs, %d audited pairs, %d differing. Each trial counted once: %d runs that "
                                              "repeat audited pairs under the same update (replicates, thread counts, subsamples, "
                                              "the pilot) are left out. The audited pairs belong to two classes sampled at different "
                                              "rates, so no single bound is drawn from the total: see \"Audits by class\".") % (
            a["runs"], a["audited_pairs"], a["differing_pairs"], a.get("repeated_runs_left_out", 0))]
    if o.get("plans"):
        L += ["", "## Per-update preparation (shared by every sample)", "", "| update | plan export | prep | zones (fraction of genome) | keeps coordinates | keeps order |",
              "|---|---|---|---|---|---|"]
        for k, v in o["plans"].items():
            L.append("| %s | %s | %s | %.4f | %s | %s |" % (k, fmt_s(v.get("export_s")), fmt_s(v.get("prep_s")), v.get("zones_fraction", 0),
                                                         v.get("coordinate_preserving"), v.get("order_preserving")))
    if o.get("original_overhead"):
        L += ["", "## The original analysis: what gl1-seq adds", "",
              "The original analysis as gl1-seq runs it (the reporting minimap2 build, the tee with tie bits and footprints, the sidecar) against the control: stock "
              "minimap2 and samtools sort with the same command and resources, on the same reads and reference. The two BAM files "
              "must be equal record for record.", "",
              "| sample | map+sort (reporting build, tee) | sidecar | control map+sort | added (wall) | added (CPU) | BAM equal to the control's |",
              "|---|---|---|---|---|---|---|"]
        for smp, v in o["original_overhead"].items():
            L.append("| %s | %s | %s | %s | %s | %s | %s |" % (
                smp, fmt_s(v.get("original_map_s")), fmt_s(v.get("sidecar_s")),
                fmt_s(v.get("control_map_s")) if v.get("control_map_s") else "– (vs full arms: %s)" % fmt_s(v.get("full_map_s_median")),
                pct(v.get("overhead_fraction"), 1), pct(v.get("overhead_cpu_fraction"), 1),
                {True: "yes (%s records)" % v.get("control_records"), False: "NO"}.get(v.get("control_identical"), "–")))
    if o.get("tiling_control"):
        L += ["", "## Calling tiles: the tiling control", "",
              "Every arm calls by tiles of the same mean, so that the calls of reused and called tiles fit together record for "
              "record; finer tiles let an update re-call less, but with one process per tile (4.1) they cost an arm that calls "
              "every tile one more pair of process starts per tile; with many tiles per run (4.2, call/bcftools-mpileup/5) that "
              "cost should all but vanish. The control calls each original BAM a second time at coarse tiles, on the same machine "
              "right after the original's own calls. gl1-seq's speedups are given against the full arm as run and, in "
              "parentheses, against a full arm without that cost.", "",
              "| sample | tiles | calls | coarse tiles | calls | cost of the finer tiles (wall) | CPU |", "|---|---|---|---|---|---|---|"]
        for smp, v in o["tiling_control"].items():
            cpu = (v["calls_cpu_s"] - v["coarse_calls_cpu_s"]) if v.get("calls_cpu_s") and v.get("coarse_calls_cpu_s") else None
            L.append("| %s | %s × %d kb | %s | %s × %d kb | %s | %s (%s) | %s |" % (
                smp, v.get("tiles"), int(v["tiles_mean"] / 1000), fmt_s(v["calls_s"]), v.get("coarse_tiles"),
                int((v.get("coarse_tiles_mean") or 0) / 1000), fmt_s(v["coarse_calls_s"]), fmt_s(v["cost_s"]),
                pct(v["cost_s"] / v["coarse_calls_s"], 1) if v.get("coarse_calls_s") else "–", fmt_s(cpu)))
    if o.get("tile_control"):
        L += ["", "## Batched calls against tiles called alone (call/bcftools-mpileup/5)", "",
              "Each original analysis calls a keyed sample of tiles, and tiles with a record deeper than 255 bases, again one "
              "per process with stock bcftools, and compares each with the batched calls' records of the tile, line for line "
              "(a difference stops the campaign).", "",
              "| sample | tiles compared | of them deep | records | differing tiles |", "|---|---|---|---|---|"]
        for smp, v in o["tile_control"].items():
            L.append("| %s | %s | %s | %s | %s |" % (smp, v.get("tiles"), v.get("deep_tiles", "–"), v.get("records"), v.get("differing_tiles")))
    pil = [r for r in o["rows"] if r["label"] == ".pilot"]
    if pil:
        v = ((o.get("pilot") or {}).get("verdict") or {})
        L += ["", "## Pilot (keyed %s subsample of the main sample, every arm, before the campaign)" % pct(v.get("fraction"), 0), "",
              "Problems: %s." % ("; ".join(v.get("problems") or []) or "none"), "",
              "| update | arm | wall | exact / reads misplaced |", "|---|---|---|---|"]
        for r in pil:
            if r.get("error") or r.get("skipped"):
                ex = "error" if r.get("error") else "skipped (%s)" % r["skipped"]
            elif r["kind"] == "gl1seq":
                ex = "planner: full" if r.get("dense") else ("exact" if r.get("exact") else "NOT EXACT")
            elif r["kind"] == "full":
                ex = "baseline"
            else:
                ex = pct(r.get("reads_misplaced"), 3) if r.get("reads_misplaced") is not None else "–"
            L.append("| %s | %s | %s | %s |" % (r["update"], r["arm"], fmt_s(r.get("wall_s")), ex))
    sm = o.get("smoke") or {}
    if sm:
        L += ["", "Smoke test (synthetic, every rule): %s of %s cases exact." % (sm.get("exact"), sm.get("cases"))]
    import report60
    L += report60.sections(o)
    if o.get("figures"):
        L += ["", "## Figures", ""] + ["![%s](%s)  \n%s" % (x["caption"], x["file"], x["caption"]) for x in o["figures"]]
    L.append("")
    return "\n".join(L)


if __name__ == "__main__":
    import sys
    sys.path.insert(0, HERE)
    import campaign
    build(campaign.load(sys.argv[1]))
