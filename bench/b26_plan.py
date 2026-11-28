"""B26: reuse or recompute — the shipped planner, `gsq reuse-reads --plan auto`, measured end to end.

Reuse and recomputation give the same results, so choosing between them is a matter of time. The
fifth review found that the previous B26 modelled a decision taken before classification (with a
sample drawn from the already known fraction) while the command classified every pair first. 3.3a3
now decides early (gl1seq.cli, gl1seq.plan): first from the certificates' zones and the number of
pairs, before the block set is built; then, only if reuse may pay, from a keyed sample of at least
about 2,000 pairs classified against the block set, which the full classification then reuses;
after a fallback every pair is copied out to re-map and the counters say so. This benchmark runs the
commands themselves and times them with the wall clock, in fresh processes.

Alignment, 22 cases: B20's update (five false duplications masked; 1,965,868 simulated pairs), B24's
three updates of chr21 and B25's four updates of chr21 + chr22, each with its read sets (simulated,
NA12878, NA19401). For each case, on this machine (2 cores; minimap2 -t 2 with a prebuilt index;
two classification threads):
  old     minimap2 maps the reads to the old reference: the original analysis, after which its
          manifest is made (gsq manifest make; not timed). The mapping's wall time gives the planner's
          rates (gl1seq.plan.rates_from_run), as a user would take them from their own run, so no case
          is predicted from timings of its own update;
  reuse   `gsq reuse-reads` without a plan (classification), minimap2 on the pairs it writes, and
          `gsq reuse-merge`;
  auto    `gsq reuse-reads --plan auto --rates R`, then the mapping its choice needs: the same pairs
          as reuse (checked by SHA-256 of the files it writes) and the merge, or every pair;
  full    minimap2 maps every pair to the new reference.
Policies: always reuse, always recompute, the planner, and the oracle (the cheaper of the first two);
regret = planner - oracle. The commands run as the checked workflow does, with the manifest: the
planner's time includes everything its command does (reading the old reference, whose ids the
manifest supplies once the file's SHA-256 matches; hashing the reads to check them; verifying the
certificates; the decision, i.e. estimating the pairs, the zones and, when it gets that far, the
block set and the sample; and copying the pairs after a fallback); reuse-merge checks the old
alignments' SHA-256 against the manifest.

Calling: `gsq reuse-regions --plan` decides after the regions are known, between calling the regions
(guard bands included) and calling everything (gl1seq.plan.plan_calls). Its rule is applied, with
rates from the original analysis' calling time, to the region and full calling times that B20, B24
and B25 measured. uniq/1 and the local semantics: gl1seq.plan.plan_uniq is a library helper no
command uses; it is evaluated on B19's measured costs with rates fitted on the other cases (leave
one out), as in 3.3a3 rc1.

Run after b20_reads.py, b24_heldout.py and b25_assembly.py (their work files and results), with
their environment: python3 -I b26_plan.py
"""
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, RESULTS, save  # noqa: E402

from gl1seq import binary as BIN  # noqa: E402
from gl1seq import plan as PN  # noqa: E402

import b19_reuse as B19  # noqa: E402
import b20_reads as B20  # noqa: E402
import b24_heldout as B24  # noqa: E402
import b25_assembly as B25  # noqa: E402

WORK = os.path.join(B20.WORK, "b26")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MM2 = os.path.join(B20.TOOLS, "bin", "minimap2")
OPTS = ["-ax", "sr", "-t", "2", "--secondary=no"]
# the dense update (27,013 major alleles of chr21) needs 54 million symbols compared to verify, above
# gsq verify's default budget of 50 million
BUDGET = ["--max-symbols", "100000000"]
GSQ_CLI = ("import sys; sys.path.insert(0, sys.argv[1]); from gl1seq.cli import run; "
           "sys.exit(run(sys.argv[2:]))")


def J(*p):
    return os.path.join(WORK, *p)


def load(name):
    p = os.path.join(RESULTS, name + ".json")
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def index(fa):
    mmi = fa + ".mmi"
    if not os.path.exists(mmi):
        B20.run([MM2, "-x", "sr", "-d", mmi, fa])
    return mmi


def mm2(fa, r1, r2, out):
    return B20.run([MM2] + OPTS + [index(fa), r1, r2], out)


def gsq(*args):
    """Run the command line in a fresh process: (wall seconds, JSON result)."""
    t0 = time.perf_counter()
    p = subprocess.run([sys.executable, "-I", "-c", GSQ_CLI, ROOT, "--json"] + list(args), capture_output=True, text=True)
    wall = time.perf_counter() - t0
    try:
        res = json.loads(p.stdout)
    except ValueError:
        raise SystemExit("gsq %s failed (%d): %s %s" % (args[0], p.returncode, p.stdout[-2000:], p.stderr[-2000:]))
    if p.returncode:
        raise SystemExit("gsq %s failed (%d): %s" % (args[0], p.returncode, json.dumps(res)[:2000]))
    return wall, res


def remove(*paths):
    for p in paths:
        if p and os.path.exists(p):
            os.remove(p)


def write_cert(cert, path):
    with open(path, "wb") as f:
        f.write(BIN.encode_certificate_compact(cert))
    return path


# ----------------------------------------------------------------------------- alignment cases
def manifest(old_fa, reads, old_sam, path):
    """The original analysis' manifest (gsq manifest make; not timed): it names the old reference by
    its sequence ids and file SHA-256, the reads, the alignments and the parameters."""
    gsq("manifest", "make", "--reference", old_fa, "--reads", reads[0], reads[1], "--alignments", old_sam,
        "--program", "minimap2", "--program-version", "2.28-r1209", "--args", " ".join(OPTS),
        "--semantics", "align/minimap2-sr/2", "--param", "k=21", "--param", "window=2000", "-o", path)
    return path


def one_case(case, certs, old_fa, new_fa, reads, old_sam, old_map_s, moving, man):
    r1, r2 = reads
    with open(r1) as f:
        pairs = sum(1 for _ in f) // 4
    rates = PN.rates_from_run(pairs, old_map_s)
    rpath = J("rates.json")
    with open(rpath, "w") as f:
        json.dump(rates, f)
    extra = ["--old-sam", old_sam] if moving else []
    base = list(certs) + ["--old", old_fa, "--reads", r1, r2, "--threads", "2", "--manifest", man] + extra + BUDGET
    out = {"case": case, "pairs": pairs, "old_map_s": old_map_s, "rates": {k: rates[k] for k in (
        "map_per_pair", "classify_per_pair", "zone_per_symbol", "merge_per_pair")}}
    # always reuse: classify, re-map what it writes, merge
    P = J("reuse")
    t_cls, res = gsq("reuse-reads", *base, "--remap", P)
    t_remap = mm2(new_fa, P + "_1.fq", P + "_2.fq", P + ".sam")
    t_merge, mres = gsq("reuse-merge", "--reuse", P + ".reuse.json", "--old-sam", old_sam, "--new-sam", P + ".sam",
                        "-o", J("merged.sam"), *BUDGET)
    with open(P + ".reuse.json") as f:
        remap_sha = [x["sha256"] for x in json.load(f)["remap"]]
    out["reuse"] = {"classify_s": t_cls, "remap_s": t_remap, "merge_s": t_merge, "pairs_reused": res["reused"],
                    "pairs_remapped": res["to_remap"], "forced": res.get("forced", 0)}
    remove(P + "_1.fq", P + "_2.fq", P + ".sam", P + ".reuse.json", J("merged.sam"))
    # the planner
    Q = J("auto")
    t_auto, ares = gsq("reuse-reads", *base, "--remap", Q, "--plan", "auto", "--rates", rpath)
    plan = ares["plan"]
    with open(Q + ".reuse.json") as f:
        rec = json.load(f)
    auto_sha = [x["sha256"] for x in rec["remap"]]
    if plan["applied"]:
        assert ares["to_remap"] == ares["pairs"] == pairs and ares["reused"] == 0, ares      # counters after fallback
        assert auto_sha == [x["sha256"] for x in rec["reads"]]                               # every pair, as read
    else:
        assert auto_sha == remap_sha, "the planner's classification wrote other pairs than reuse-reads"
    remove(Q + "_1.fq", Q + "_2.fq", Q + ".reuse.json")
    # full re-mapping
    t_full = mm2(new_fa, r1, r2, J("full.sam"))
    remove(J("full.sam"))
    reuse_s = t_cls + t_remap + t_merge
    planned = t_auto + (t_full if plan["applied"] else t_remap + t_merge)
    out["auto"] = {"command_s": t_auto, "choice": plan["choice"], "stage": plan["stage"], "applied": plan["applied"],
                   "decision_s": plan["decision_s"], "block_set_s": plan.get("block_set_s"),
                   "sample_s": plan.get("sample_s"), "pairs_estimated": plan["pairs_estimated"],
                   "zone_symbols": plan["zone_symbols"], "predicted_reuse_s": plan["reuse_s"],
                   "predicted_full_s": plan["full_s"], "sample": plan.get("sample"),
                   "counters": {"pairs": ares["pairs"], "reused": ares["reused"], "to_remap": ares["to_remap"]}}
    out.update({"full_s": t_full, "reuse_s": reuse_s, "planned_s": planned, "oracle_s": min(reuse_s, t_full),
                "regret_s": planned - min(reuse_s, t_full), "reuse_loses": reuse_s > t_full})
    print(case, json.dumps({k: out[k] for k in ("pairs", "reuse_s", "full_s", "planned_s", "regret_s")}),
          json.dumps({k: out["auto"][k] for k in ("stage", "choice", "decision_s", "block_set_s", "sample_s")}),
          flush=True)
    return out


def alignment_cases(res):
    os.makedirs(WORK, exist_ok=True)
    W20, W24, W25 = (lambda *p: os.path.join(B20.WORK, *p)), B24.J, B25.J
    rows = res.setdefault("alignment", {"cases": []})["cases"]
    done = {r["case"] for r in rows}

    def keep(row):
        rows.append(row)
        save("b26_plan", res)

    # chr21: B20 and B24 share the old reference and the simulated reads
    chr21 = B19.Ref.from_fasta("GRCh38 chr21", CHR21)
    old21 = W20("R.fa")
    sets24 = [("simulated", (W20("reads_1.fq"), W20("reads_2.fq"))),
              ("NA12878", (W24("NA12878_1.fq"), W24("NA12878_2.fq"))),
              ("NA19401", (W24("NA19401_1.fq"), W24("NA19401_2.fq")))]
    certs24 = []
    _, _, cert5, _ = B19.certify_change(chr21, B24.pieces_masks(chr21, B19.MASKS21))
    certs24.append(("B20 five masks", write_cert(cert5, J("b20.gsq")), W20("R2.fa"), ["simulated"]))
    for label, pieces, _ in B24.update_specs(chr21):
        _, _, cert, _ = B19.certify_change(chr21, pieces)
        certs24.append(("B24 " + label, write_cert(cert, J(label.replace(" ", "_") + ".gsq")),
                        W24(label.replace(" ", "_") + ".fa"), [s for s, _ in sets24]))
    del chr21
    for sname, reads in sets24:
        todo = [c for c in certs24 if sname in c[3] and "%s, %s" % (c[0], sname) not in done]
        if not todo:
            continue
        old_sam = J("old21_%s.sam" % sname)
        t_old = mm2(old21, reads[0], reads[1], old_sam)
        man = manifest(old21, reads, old_sam, J("run21_%s.json" % sname))
        for label, cert, new_fa, _ in todo:
            keep(one_case("%s, %s" % (label, sname), [cert], old21, new_fa, reads, old_sam, t_old, False, man))
        remove(old_sam, man)
    # chr21 + chr22: B25
    refs = {"chr21": B19.Ref.from_fasta("chr21", CHR21), "chr22": B19.Ref.from_fasta("chr22", CHR22)}
    old25 = W25("old.fa")
    certs25 = []
    for label, pieces_by_name, _ in B25.update_specs(refs):
        asm, _, certs = B25.certify_assembly(refs, pieces_by_name)
        files = [write_cert(c, J("%s_%s.gsq" % (label.replace(" ", "_").replace("+", "and"), nm)))
                 for nm, c in sorted(certs.items())]
        certs25.append(("B25 " + label, files, W25(label.replace(" ", "_").replace("+", "and") + ".fa"),
                        not asm.coordinate_preserving()))
    del refs
    sets25 = [("NA12878", (W25("NA12878_1.fq"), W25("NA12878_2.fq"))),
              ("NA19401", (W25("NA19401_1.fq"), W25("NA19401_2.fq"))),
              ("simulated", (W25("sim_1.fq"), W25("sim_2.fq")))]
    for sname, reads in sets25:
        todo = [c for c in certs25 if "%s, %s" % (c[0], sname) not in done]
        if not todo:
            continue
        old_sam = J("old25_%s.sam" % sname)
        t_old = mm2(old25, reads[0], reads[1], old_sam)
        man = manifest(old25, reads, old_sam, J("run25_%s.json" % sname))
        for label, files, new_fa, moving in todo:
            keep(one_case("%s, %s" % (label, sname), files, old25, new_fa, reads, old_sam, t_old, moving, man))
        remove(old_sam, man)


# ----------------------------------------------------------------------------- calling and uniq/1
def calling_cases():
    """plan_calls with rates from the original analysis' calling time, on measured region and full
    calling times."""
    rows = []
    b20 = load("b20_reads")
    if b20:
        tc, rc = b20["timing_clean"], b20["reuse_calls"]
        total = round(rc["region_bases"] / rc["fraction_of_sequence_recalled"])
        rows.append({"case": "B20 five masks, simulated", "total": total, "computed": rc["computed_bases_with_guard"],
                     "regions": rc["regions"], "reuse_s": tc["call_regions_s"], "full_s": tc["call_full_s"],
                     "old_call_s": b20["call_s"]["original"]})
    for bench in ("b24_heldout", "b25_assembly"):
        d = load(bench)
        if not d:
            continue
        for label, v in d["updates"].items():
            for s, r in v.items():
                if s == "info" or "calls" not in r:
                    continue
                c = r["calls"]
                total = round(c["computed_bases_with_guard"] / c["fraction_computed"]) if c["fraction_computed"] else 0
                old_call = d["read_sets"].get(s, {}).get("old_call_s")
                if not total or old_call is None:
                    continue
                rows.append({"case": "%s %s, %s" % ("B24" if bench == "b24_heldout" else "B25", label, s),
                             "total": total, "computed": c["computed_bases_with_guard"], "regions": c["regions"],
                             "reuse_s": r["region_call_s"], "full_s": r["full_call_s"], "old_call_s": old_call})
    out = []
    for r in rows:
        rates = PN.rates_from_run(1, PN.DEFAULT_RATES["map_per_pair"], r["total"], r["old_call_s"])
        p = PN.plan_calls(r["total"], r["computed"], r["regions"], rates)
        planned = r["reuse_s"] if p["choice"] == "reuse" else r["full_s"]
        out.append(dict(r, choice=p["choice"], predicted_reuse_s=p["reuse_s"], predicted_full_s=p["full_s"],
                        planned_s=planned, oracle_s=min(r["reuse_s"], r["full_s"]),
                        regret_s=planned - min(r["reuse_s"], r["full_s"])))
    return out


def uniq_cases():
    rows = []
    b19 = load("b19_reuse")
    if not b19:
        return rows

    def scen(name, d):
        for sem, x in d.get("semantics", {}).items():
            if "full_recompute_s" not in x or not sem.startswith("uniq"):
                continue
            rows.append({"case": "B19 %s, %s" % (name, sem), "reuse_s": x["check_s"] + x.get("recompute_refused_s", 0.0),
                         "full_s": x["full_recompute_s"], "touched_symbols": x.get("symbols_read_for_touched", 0)})
    for name, d in b19.get("masks21", {}).items():
        if isinstance(d, dict) and "semantics" in d:
            scen("chr21 " + name, d)
    for name, d in b19.get("chr22", {}).get("conditions", {}).items():
        if isinstance(d, dict) and "semantics" in d:
            scen("chr22 " + name, d)
    if "sv21" in b19:
        scen("chr21 40 SVs", b19["sv21"])
    out = []
    for i, r in enumerate(rows):
        train = [x for j, x in enumerate(rows) if j != i]
        s_t = sum(x["touched_symbols"] for x in train)
        b_t = sum(x["reuse_s"] for x in train) / s_t if s_t else 0.0
        pr, pf = b_t * r["touched_symbols"], sum(x["full_s"] for x in train) / max(1, len(train))
        planned = r["reuse_s"] if pr < pf else r["full_s"]
        out.append(dict(r, choice="reuse" if pr < pf else "recompute", predicted_reuse_s=pr, predicted_full_s=pf,
                        planned_s=planned, oracle_s=min(r["reuse_s"], r["full_s"]),
                        regret_s=planned - min(r["reuse_s"], r["full_s"])))
    return out


def summarize(rows):
    return {"cases": len(rows), "always_reuse_s": sum(r["reuse_s"] for r in rows),
            "always_recompute_s": sum(r["full_s"] for r in rows), "planned_s": sum(r["planned_s"] for r in rows),
            "oracle_s": sum(r["oracle_s"] for r in rows), "max_regret_s": max((r["regret_s"] for r in rows), default=0),
            "cases_reuse_loses": sum(1 for r in rows if r["reuse_s"] > r["full_s"]),
            "cases_planner_off_oracle": sum(1 for r in rows if r["regret_s"] > 1e-9)}


def main():
    res = load("b26_plan") if os.environ.get("B26_RESUME") else None
    if not res or "alignment" not in res or "summary" in res.get("alignment", {}):
        res = {"rates_default": PN.DEFAULT_RATES}
    res["rates_default"] = PN.DEFAULT_RATES
    t0 = time.perf_counter()
    alignment_cases(res)
    rows = res["alignment"]["cases"]
    big = [r for r in rows if r["pairs"] >= 100_000]
    small = [r for r in rows if r["pairs"] < 100_000]
    res["alignment"]["summary"] = summarize(rows)
    res["alignment"]["summary_simulated"] = summarize(big)
    res["alignment"]["summary_real"] = summarize(small)
    res["alignment"]["fallbacks_with_counters_updated"] = sum(1 for r in rows if r["auto"]["applied"])
    res["alignment_s"] = time.perf_counter() - t0
    for name, rows2 in (("calling", calling_cases()), ("uniq", uniq_cases())):
        res[name] = {"summary": summarize(rows2), "cases": rows2}
        print(name, json.dumps(res[name]["summary"]), flush=True)
    print("alignment", json.dumps(res["alignment"]["summary"]), flush=True)
    save("b26_plan", res)


if __name__ == "__main__":
    main()
