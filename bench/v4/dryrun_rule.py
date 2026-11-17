"""Measure a reuse rule on a campaign's own data before running it: per update, gl1seq prep with this
engine (5.1 and later: the zone map of align/minimap2-sr/6 and /7, which /5 reads too) and gl1seq
classify without output (no aligner, no merge), under each zone rule and, where the update moves
coordinates, each moving rule; prints the share of pairs each would re-map, by reason, next to the
campaign's own run, and what the campaign's re-mapped pairs became (changed pairs: needed by any
exact rule; unchanged: all that a sharper rule can save; from its merge report).

    python3 -I bench/v4/dryrun_rule.py --config ~/gsq/v50.json --updates fixitfelix \
        --zones local6,local --out /data/gsq/dryrun52 [--first 40000000] [--threads 20]

Under `local` (align/minimap2-sr/7, engine 5.2) classify replays minimap2's seed merge, after the
read pass, for the pairs whose ties /6 cannot order; it reads the old index the prep read (its
SHA-256 checked) and prints how many of those pairs the replay reused. Under `local8`
(align/minimap2-sr/8, engine 5.3) it replays every pair /6 would re-map for local_cluster,
local_duplicate or local_standing through minimap2's chaining and chain_post in both runs.

`--time-minimap2 F` (with local or local8) weighs the replay against re-mapping on these data:
classify writes a share F of the deferred pairs (by name hash, whatever the replay decides), and
minimap2 maps them with the new index (and once more with no reads, for the index load, which is
left out); it prints both CPU times per pair and the CPU the rule saves over re-mapping every
deferred pair (reused pairs × minimap2's time − deferred pairs × the replay's time).

`--perf DIR` (5.10) records where classify spends its time (Linux `perf record`, sampling at 999 Hz,
no call graphs) and writes each run's top functions to DIR/NAME.txt; with --time-minimap2, the replay
alone on each bucket of the deferred sample too (`gl1seq replay-bench`, its verdicts checked against
classify's count). perf must be installed (`sudo apt install linux-tools-common linux-tools-$(uname -r)`)
and allowed (`sudo sysctl -w kernel.perf_event_paranoid=1`, until the next boot).

`--diagnose` (engine 5.1.1) has classify count, for every pair the local rule (/6) re-maps, the
condition that decided it (classify.json "diagnostics"; it changes no decision), and prints the
largest counts per group: which inner anchor was not alone, which conditions of the footprint case
failed, where a tie lay from the divergence predecessor, which seed filter a count crossed.

`--ht5-first N` estimates what gsq-ht5's report (`campaign.py reports`, hours) would add, in minutes:
it maps the first N pairs again with minimap2-ht5 on the old reference, keeping only the reports
(`original-tee --reports-only`), and classifies those N pairs under /6 with the original's ht4
footprints and with the ht5 ones (ties ordered by the divergence-predecessor rule).

Zone rules: local (align/minimap2-sr/7, engine 5.2), local8 (/8, engine 5.3), local6 (/6, engine 5.1), local5 (/5, the 5.0
campaign's), vanish (/4), block (/3). It reads the campaign's plans, minimap2 indexes, reads and original analysis (names,
footprints, tie report) and writes only under --out. With gsq-ht4 footprints (the 5.0 campaign's
original analysis) /6 reads no tie positions, so its local_duplicate count is what its tie rule
could still save: `campaign.py reports` adds gsq-ht5's (GO.md D4). `--first N` classifies the first
N pairs (a quick sample; the reads are in sequencing order, not position order). Refuses to run
while a campaign runs (every arm there is timed) unless --force. Prints and writes OUT/dryrun.json.
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import hw  # noqa: E402
from progress import lock_holder  # noqa: E402
from remap_floor import TOP, campaign_merge, floor_lines, minimap2_projection  # noqa: E402



PERF = {"dir": None}


def perf_check(d):
    """perf is there and may sample this user's processes."""
    try:
        v = subprocess.run(["perf", "--version"], capture_output=True, text=True)
    except OSError:
        v = None
    if v is None or v.returncode != 0:
        raise SystemExit("--perf needs Linux perf: sudo apt install linux-tools-common linux-tools-$(uname -r)")
    try:
        with open("/proc/sys/kernel/perf_event_paranoid") as f:
            par = int(f.read().strip())
    except (OSError, ValueError):
        par = None
    if par is not None and par > 1:
        raise SystemExit("--perf: perf may not sample (kernel.perf_event_paranoid = %d): sudo sysctl -w kernel.perf_event_paranoid=1" % par)
    os.makedirs(d, exist_ok=True)
    PERF["dir"] = d
    print("perf: %s; reports in %s" % (v.stdout.strip(), d), flush=True)


def perf_name(log):
    """A report's name from its log path: OUT/UPDATE/ZONE.RULE/classify.log -> UPDATE.ZONE.RULE.classify."""
    parts = os.path.normpath(log).split(os.sep)
    return ".".join(parts[-3:]).replace(".log", "")


def run(cmd, log):
    cmd = [str(x) for x in cmd]
    data = None
    if PERF["dir"]:
        data = os.path.join(PERF["dir"], perf_name(log) + ".data")
        cmd = ["perf", "record", "-F", "999", "-o", data, "--"] + cmd
    with open(log, "w") as lf:
        r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=lf)
    if r.returncode != 0:
        with open(log) as f:
            tail = f.read()[-2000:]
        raise SystemExit("failed (exit %d): %s\n%s" % (r.returncode, " ".join(str(x) for x in cmd[:3]), tail))
    if data:
        txt = data[:-5] + ".txt"
        with open(txt, "w") as f:
            subprocess.run(["perf", "report", "-i", data, "--stdio", "--no-children", "--sort", "comm,symbol", "--percent-limit", "0.2"],
                           stdout=f, stderr=subprocess.DEVNULL)
        os.remove(data)                                 # the samples are large; the report is what is sent


def replay_bench(engine, prep, cl, threads, cd):
    """5.10: the replay alone on each bucket of classify's deferred sample (gl1seq replay-bench, under
    perf with --perf): its CPU per pair, and its verdicts' count against classify's own."""
    smp = (cl.get("replay") or {}).get("sample") or {}
    out = []
    for i, b in enumerate(smp.get("buckets") or []):
        if not b.get("pairs") or not os.path.exists(b.get("r1") or ""):
            continue
        rep = os.path.join(cd, "replay_bench.b%d.json" % i)
        run([engine, "replay-bench", "--prep", prep, "--r1", b["r1"], "--r2", b["r2"], "--threads", threads, "--report", rep],
            os.path.join(cd, "replay_bench.b%d.log" % i))
        with open(rep) as f:
            j = json.load(f)
        out.append("replay alone, anchors %s-%s: %d pairs, reused %d, %.2f ms CPU per pair (%.1f s on %d threads)" % (
            b.get("anchors_from"), b.get("anchors_to") or "", j["pairs"], j["reused"], 1000.0 * j["replay_cpu_seconds"] / max(j["pairs"], 1),
            j["replay_seconds"], threads))
    return out


def ht5_first_foot(C, a, r1, r2, old_mmi, out, threads, sample, orig_names):
    """gsq-ht5 reports of the first N pairs: the reads again through minimap2-ht5 on the old
    reference into original-tee --reports-only (footprints, names, tie bits; no BAM). The pairs'
    name fingerprints must be the original analysis' first N (the same reads in the same order)."""
    mm = (C.get("tools") or {}).get("minimap2_ht5")
    if not mm or not os.access(mm, os.X_OK):
        raise SystemExit("--ht5-first needs tools.minimap2_ht5 in the configuration (setup.sh builds it, repoint.py sets it)")
    d = os.path.join(out, "ht5_first%d" % a.ht5_first)
    os.makedirs(d, exist_ok=True)
    pre = os.path.join(d, sample)
    if os.path.exists(pre + ".foot"):
        return pre + ".foot"
    t0 = time.time()
    fq = []
    for src, name in ((r1, "r1.fq"), (r2, "r2.fq")):
        dst = os.path.join(d, name)
        with open(dst, "wb") as f:
            p1 = subprocess.Popen(["gzip", "-dc", src] if src.endswith(".gz") else ["cat", src], stdout=subprocess.PIPE)
            p2 = subprocess.Popen(["head", "-n", str(4 * a.ht5_first)], stdin=p1.stdout, stdout=f)
            p1.stdout.close()
            if p2.wait() != 0:
                raise SystemExit("could not read the first %d pairs of %s" % (a.ht5_first, src))
            p1.wait()
        fq.append(dst)
    with open(os.path.join(d, "minimap2.log"), "w") as lf, open(os.path.join(d, "tee.log"), "w") as tf:
        p = subprocess.Popen([mm, "-ax", "sr", "-t", str(threads), "--secondary=no", old_mmi] + fq, stdout=subprocess.PIPE, stderr=lf)
        t = subprocess.run([a.engine, "original-tee", "--prefix", pre + ".part", "--reports-only"], stdin=p.stdout, stdout=subprocess.DEVNULL, stderr=tf)
        p.stdout.close()
        if p.wait() != 0 or t.returncode != 0:
            raise SystemExit("minimap2-ht5 | original-tee failed (see %s)" % d)
    with open(pre + ".part.names", "rb") as f:
        mine = f.read()[16:]
    with open(orig_names, "rb") as f:
        f.seek(16)
        theirs = f.read(len(mine))
    if len(mine) != 4 * a.ht5_first or mine != theirs:
        raise SystemExit("--ht5-first: the first %d pairs' names are not the original analysis' (%s)" % (a.ht5_first, orig_names))
    for ext in ("names", "ties", "tee.json", "foot"):  # the footprints last: their presence marks the step done
        if os.path.exists(pre + ".part." + ext):
            os.replace(pre + ".part." + ext, pre + "." + ext)
    for x in fq:
        os.remove(x)
    print("--ht5-first: the first %d pairs mapped again with %s in %.0f s" % (a.ht5_first, os.path.basename(os.path.dirname(mm)) or mm, time.time() - t0), flush=True)
    return pre + ".foot"


def replay_line(cl, pairs):
    """align/minimap2-sr/7's or /8's replay (classify.json "replay"), as shares of all pairs."""
    r = cl.get("replay")
    if not r or not pairs:
        return ""
    n = r.get("deferred") or 0
    if not n:
        return "replay: no pair deferred"
    cpu = r.get("replay_cpu_seconds")
    cpu_s = (", replay CPU %.0f s (%.2f ms per pair)" % (cpu, 1000.0 * cpu / n)) if cpu else ""
    if r.get("compares") == "regions":
        by = r.get("by_reason") or {}
        dp = (r.get("dp_anchors_reused") or 0) + (r.get("dp_anchors_computed") or 0)
        return ("replay (/8): %d pairs deferred (%.3f%%): reused %d (%.3f%% of all pairs, %.1f%% of them; local_cluster %s/%s, local_duplicate %s/%s, "
                "local_standing %s/%s), re-mapped %d (inner anchor %s, %s of them seen in the original run alone; regions differ %s; rep_len %s; "
                "list unavailable %s); chaining DP copied for %.0f%% of the anchors in clusters of 16 or more; index %.0f s, replay %.1f s%s" % (
                    n, 100.0 * n / pairs, r.get("reused") or 0, 100.0 * (r.get("reused") or 0) / pairs, 100.0 * (r.get("reused") or 0) / n,
                    (by.get("local_cluster") or {}).get("reused"), (by.get("local_cluster") or {}).get("deferred"),
                    (by.get("local_duplicate") or {}).get("reused"), (by.get("local_duplicate") or {}).get("deferred"),
                    (by.get("local_standing") or {}).get("reused"), (by.get("local_standing") or {}).get("deferred"),
                    n - (r.get("reused") or 0), r.get("inner_anchor"), r.get("inner_in_original_run"), r.get("differ_regions"), r.get("differ_rep_len"),
                    r.get("list_unavailable"), 100.0 * (r.get("dp_anchors_reused") or 0) / dp if dp else 0,
                    r.get("index_seconds") or 0, r.get("replay_seconds") or 0, cpu_s))
    differ = sum(r.get(k) or 0 for k in ("differ_first_pass", "differ_second_pass", "differ_rep_len", "list_unavailable"))
    return ("replay: %d pairs whose ties /6 cannot order (%.3f%%): reused %d (%.3f%% of all pairs, %.1f%% of them), re-mapped %d "
            "(differ in the first pass %s, the second %s, rep_len %s; list unavailable %s); %s hashes, %s positions; index %.0f s, replay %.1f s" % (
                n, 100.0 * n / pairs, r.get("reused") or 0, 100.0 * (r.get("reused") or 0) / pairs, 100.0 * (r.get("reused") or 0) / n, differ,
                r.get("differ_first_pass"), r.get("differ_second_pass"), r.get("differ_rep_len"), r.get("list_unavailable"),
                r.get("hashes"), r.get("positions"), r.get("index_seconds") or 0, r.get("replay_seconds") or 0) + cpu_s)


def children_cpu():
    import resource
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    return ru.ru_utime + ru.ru_stime


def time_minimap2(C, cl, mmi, threads, D):
    """minimap2's CPU per pair on the deferred pairs classify sampled (--deferred-sample), per anchor
    bucket of the original run's first pass, the index load left out (a run with no reads). Returns
    a dict, or None without a sample."""
    smp = (cl.get("replay") or {}).get("sample") or {}
    buckets = [b for b in (smp.get("buckets") or []) if b.get("pairs") and os.path.exists(b.get("r1") or "")]
    if not buckets:
        return None
    mm = (C.get("tools") or {}).get("minimap2") or "minimap2"
    empty = [os.path.join(D, "empty_1.fq"), os.path.join(D, "empty_2.fq")]
    for p in empty:
        open(p, "w").close()

    def run_mm(label, fq):
        c0, t0 = children_cpu(), time.time()
        with open(os.path.join(D, "minimap2.%s.log" % label), "w") as lf:
            r = subprocess.run([mm, "-ax", "sr", "-t", str(threads), "--secondary=no", mmi] + fq, stdout=subprocess.DEVNULL, stderr=lf)
        if r.returncode != 0:
            raise SystemExit("minimap2 failed on the deferred sample (see %s)" % os.path.join(D, "minimap2.%s.log" % label))
        return children_cpu() - c0, time.time() - t0

    res = {"minimap2": mm, "index": mmi, "threads": threads, "buckets": []}
    res["load_cpu_s"], res["load_wall_s"] = run_mm("load", empty)
    n_all = cpu_all = 0
    for i, b in enumerate(buckets):
        cpu, wall = run_mm("b%d" % i, [b["r1"], b["r2"]])
        cpu = max(cpu - res["load_cpu_s"], 0.0)
        res["buckets"].append({"anchors_from": b.get("anchors_from"), "anchors_to": b.get("anchors_to"), "pairs": b["pairs"],
                               "cpu_s": cpu, "wall_s": wall, "ms_per_pair": 1000.0 * cpu / b["pairs"]})
        n_all += b["pairs"]
        cpu_all += cpu
    res["pairs"] = n_all
    res["ms_per_pair"] = 1000.0 * cpu_all / n_all if n_all else None
    for p in empty:
        os.remove(p)
    return res


def economics_lines(cl, tm, threads):
    """The CPU a replay rule saves over re-mapping every pair it deferred, per anchor bucket: the
    replay's CPU time apportioned by its wall time per bucket, minimap2's per pair on the sample."""
    r = cl.get("replay") or {}
    n, reused, cpu = r.get("deferred") or 0, r.get("reused") or 0, r.get("replay_cpu_seconds") or 0
    if not tm or not n:
        return []
    by = r.get("by_anchors") or []
    wall_all = sum(b.get("replay_wall_seconds") or 0 for b in by) or 1.0
    mm = {(b.get("anchors_from"), b.get("anchors_to")): b for b in tm.get("buckets") or []}
    out = ["minimap2 on %d sampled deferred pairs: %.2f ms CPU per pair (index load left out); the replay: %.2f ms per deferred pair" % (
        tm["pairs"], tm["ms_per_pair"] or 0, 1000.0 * cpu / n)]
    total, best, best_cap, cum = 0.0, 0.0, None, 0.0
    for b in by:
        d, u = b.get("deferred") or 0, b.get("reused") or 0
        rc = cpu * (b.get("replay_wall_seconds") or 0) / wall_all
        m = mm.get((b.get("anchors_from"), b.get("anchors_to")))
        if not d:
            continue
        if not m:
            out.append("  anchors %s-%s: %d deferred, %d reused; replay %.2f ms per pair; minimap2 not sampled" % (
                b.get("anchors_from"), b.get("anchors_to") or "", d, u, 1000.0 * rc / d))
            continue
        save = u * m["ms_per_pair"] / 1000.0 - rc
        total += save
        cum += save
        if cum > best:
            best, best_cap = cum, b.get("anchors_to")
        out.append("  anchors %s-%s: %d deferred, %d reused; replay %.2f ms, minimap2 %.2f ms per pair (%d sampled); saved %.0f CPU s" % (
            b.get("anchors_from"), b.get("anchors_to") or "", d, u, 1000.0 * rc / d, m["ms_per_pair"], m["pairs"], save + 0.0))
    out.append("saved over re-mapping them all: %.0f CPU s (%s%.0f s on %d threads)%s" % (
        total, "" if total >= 0 else "a loss: ", abs(total) / max(threads, 1), threads,
        "" if best <= 0 or best_cap is None or best >= total else "; with replay_max_anchors %d: %.0f CPU s" % (best_cap, best)))
    return out


def diagnostics_lines(d, pairs, top=6):
    """classify --diagnose's counts, the largest per group, as shares of all pairs."""
    if not d or not pairs:
        return []
    groups = [("cluster", "local_cluster: which inner anchor was not alone"), ("foot.mask", "local_cluster: the footprint case's failing conditions, together"),
              ("foot.only", "local_cluster: the only failing condition"), ("foot.order", "local_cluster: order bits set (8192 regs_sort, 16384 stale_parent, 32768 z_paths)"),
              ("foot.only_order", "local_cluster: order bits set where they are the only failing condition"), ("dup", "local_duplicate (as /6 decides; /7 replays dup.deferred)"),
              ("standing", "local_standing")]
    out = []
    for pre, title in groups:
        items = sorted(((k, v) for k, v in d.items() if k.startswith(pre + ".") and not k.endswith(".pairs")), key=lambda kv: -kv[1])[:top]
        if items:
            out.append("%s: %s" % (title, ", ".join("%s %.3f%%" % (k[len(pre) + 1:], 100.0 * v / pairs) for k, v in items)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--updates", help="comma-separated (default: the campaign's E1 updates)")
    ap.add_argument("--zones", default="local", help="comma-separated zone rules: local (/7), local8 (/8), local6, local5, vanish, block")
    ap.add_argument("--out", required=True)
    ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--engine", default=os.path.join(ROOT, "engine", "target", "release", "gl1seq"))
    ap.add_argument("--sample")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--ht5-first", type=int, default=0, help="map the first N pairs with minimap2-ht5 (reports only) and classify them under /6 with ht4 and ht5 footprints")
    ap.add_argument("--diagnose", action="store_true", help="count why /6 and /7 re-map each pair they re-map (engine 5.1.1 and later)")
    ap.add_argument("--time-minimap2", type=float, default=0.0, metavar="F",
                    help="with local or local8: time minimap2 on a share F of the deferred pairs (e.g. 0.01) and weigh the replay against re-mapping")
    ap.add_argument("--perf", metavar="DIR", help="record where classify (and the replay alone) spend their time with Linux perf; reports in DIR")
    a = ap.parse_args()
    if a.perf:
        perf_check(os.path.abspath(os.path.expanduser(a.perf)))
    with open(os.path.expanduser(a.config)) as f:
        C = hw.resolve(json.load(f))  # "auto" settings follow this machine (5.7)
    work = os.path.abspath(os.path.expanduser(C["work"]))
    sample = a.sample or C.get("main_sample", "NA12878")
    threads = a.threads or int(C.get("threads", 20))
    out = os.path.abspath(os.path.expanduser(a.out))
    if not os.access(a.engine, os.X_OK):
        raise SystemExit("no engine at %s: build it (cd engine && cargo build --release --offline)" % a.engine)
    h = lock_holder(work)
    if h and not a.force:
        raise SystemExit("a campaign runs in %s (campaign.py PID %s): stop it first, or pass --force" % (work, h[0]))
    with open(os.path.expanduser(C["updates_json"])) as f:
        U = json.load(f)["updates"]
    names = a.updates.split(",") if a.updates else C.get("e1_updates", list(U))
    zones = a.zones.split(",")
    r1, r2 = [os.path.expanduser(x) for x in C["samples"][sample]]
    OW = os.path.join(work, sample, "original")
    orig = {k: os.path.join(OW, sample + "." + k) for k in ("names", "foot", "ties")}
    for k, p in orig.items():
        if not os.path.exists(p):
            raise SystemExit("the original analysis' %s is not on disk (%s): the dry run needs it" % (k, p))
    with open(orig["foot"], "rb") as f:
        fmt = f.read(8).decode("ascii", "replace")
    print("footprints: %s (%s)" % (orig["foot"], {"GL1FOOT2": "gsq-ht5: /6 reads its tie positions",
                                                  "GL1FOOT1": "gsq-ht4: no tie positions; /6's local_duplicate is what campaign.py reports could still save"}.get(fmt, fmt)))
    suffix = C.get("mmi_suffix", ".v4.mmi")
    old_fa = os.path.expanduser(C["old_reference"])
    ht5_foot = None
    if a.ht5_first:
        if fmt == "GL1FOOT2":
            print("--ht5-first: the original analysis already carries ht5 reports; the runs above read them")
        else:
            ht5_foot = ht5_first_foot(C, a, r1, r2, old_fa + suffix, out, threads, sample, orig["names"])
    summary = {"config": os.path.abspath(os.path.expanduser(a.config)), "engine": a.engine, "first": a.first, "updates": {}}
    os.makedirs(out, exist_ok=True)
    for nm in names:
        u = U[nm]
        plan = os.path.join(work, "updates", nm, "plan.json")
        if not os.path.exists(plan):
            print("%s: no plan at %s (skipped)" % (nm, plan))
            continue
        with open(plan) as f:
            pj = json.load(f)
        if float(pj.get("zones_fraction", 0)) > float(C.get("dense_cutoff", 0.5)):
            print("%s: dense update (zones %.0f%% of the genome): full recomputation by plan (skipped)" % (nm, 100 * pj["zones_fraction"]))
            continue
        if u.get("after"):
            print("%s: a step after %s (its reads' original mapping is that step's output): skipped" % (nm, u["after"]))
            continue
        D = os.path.join(out, nm)
        os.makedirs(D, exist_ok=True)
        t0 = time.time()
        prep = os.path.join(D, "prep")
        run([a.engine, "prep", "--plan", plan, "--old-mmi", u.get("old_reference", old_fa) + suffix,
             "--new-mmi", u["new_reference"] + suffix, "--out", prep], os.path.join(D, "prep.log"))
        with open(os.path.join(prep, "prep.json")) as f:
            pr = json.load(f)
        zm = (pr.get("vanish") or {}).get("zone_map") or {}
        print("%s: prep %.0f s; zone map %s hashes (%s changed), %s positions" % (
            nm, time.time() - t0, zm.get("entries"), zm.get("changed"), zm.get("positions")), flush=True)
        rules = [None] if pj.get("coordinate_preserving") else ["stationary", "tie-free"]
        res = {"prep": pr, "runs": {}}
        for rule in rules:
            tag = "gl1seq" + ("." + rule if rule else "")
            try:
                with open(os.path.join(work, sample, nm, tag + ".classify", "classify.json")) as f:
                    camp = json.load(f)
            except (OSError, ValueError):
                camp = {}
            mg = campaign_merge(work, sample, nm, tag)
            fl = floor_lines(camp, mg)
            if fl:
                chg = sum(v.get("changed_pairs", 0) for k, v in (mg.get("by_reason") or {}).items()
                          if not k.startswith("reused") and isinstance(v, dict))
                proj = minimap2_projection(work, sample, nm, tag, camp.get("to_remap"), chg, 0, camp.get("pairs"), camp.get("pairs"))
                if proj:
                    fl.append("  re-mapping only the changed pairs: " + proj.split("; ", 1)[-1])
            for line in fl:
                print("  %-10s %s" % (rule or "", line), flush=True)
            res.setdefault("campaign", {})[rule or "none"] = {"semantics": camp.get("semantics"), "pairs": camp.get("pairs"),
                                                              "to_remap": camp.get("to_remap"), "merge_by_reason": mg.get("by_reason")}
            for z in zones:
                cd = os.path.join(D, "%s.%s" % (z, rule or "none"))
                cmd = [a.engine, "classify", "--plan", plan, "--prep", prep, "--r1", r1, "--r2", r2, "--out", cd,
                       "--no-output", "--names", orig["names"], "--threads", threads, "--reasons", os.path.join(cd, "reasons.bin")]
                if z != "block":
                    cmd += ["--zone-rule", z, "--foot", orig["foot"]]
                if rule:
                    cmd += ["--rule", rule] + (["--ties", orig["ties"]] if rule == "tie-free" else [])
                if a.first:
                    cmd += ["--first", a.first]
                if a.diagnose and z in ("local", "local6", "local7"):
                    cmd += ["--diagnose"]
                if a.time_minimap2 and z in ("local", "local7", "local8"):
                    cmd += ["--deferred-sample", a.time_minimap2]
                os.makedirs(cd, exist_ok=True)
                t1 = time.time()
                run(cmd, os.path.join(cd, "classify.log"))
                with open(os.path.join(cd, "classify.json")) as f:
                    cl = json.load(f)
                pairs, rem = cl.get("pairs") or 0, cl.get("to_remap") or 0
                br = {k: v for k, v in (cl.get("by_reason") or {}).items() if v}
                top = sorted(br.items(), key=lambda kv: -kv[1])[:TOP]
                cp = camp.get("pairs") or 0
                was = "%.3f%% (%s's run, all pairs)" % (100.0 * camp["to_remap"] / cp, os.path.basename(work)) if cp else "–"
                print("  %-10s %-6s re-maps %.3f%% of %s pairs (%.0f s) | campaign: %s" % (
                    rule or "", z, 100.0 * rem / pairs if pairs else 0, pairs, time.time() - t1, was), flush=True)
                print("      " + ", ".join("%s %.3f%%" % (k, 100.0 * v / pairs) for k, v in top) +
                      ("; reused locally %.2f%%" % (100.0 * cl.get("local_reused", 0) / pairs) if cl.get("local_reused") else "") +
                      ("; by the footprint case %.2f%%" % (100.0 * cl.get("local_footprint_reused", 0) / pairs) if cl.get("local_footprint_reused") else "") +
                      ("; with ties ordered (ht5) %.2f%%" % (100.0 * cl.get("local_reused_with_ordered_ties", 0) / pairs) if cl.get("local_reused_with_ordered_ties") else ""), flush=True)
                rl = replay_line(cl, pairs)
                if rl:
                    print("      " + rl, flush=True)
                tm = time_minimap2(C, cl, u["new_reference"] + suffix, threads, cd) if a.time_minimap2 and z in ("local", "local7", "local8") else None
                for line in economics_lines(cl, tm, threads):
                    print("      " + line, flush=True)
                if a.time_minimap2 and z in ("local", "local7", "local8"):
                    for line in replay_bench(a.engine, prep, cl, threads, cd):
                        print("      " + line, flush=True)
                proj = minimap2_projection(work, sample, nm, tag, camp.get("to_remap"), rem, a.first, pairs, camp.get("pairs"))
                if proj:
                    print("      " + proj, flush=True)
                for line in diagnostics_lines(cl.get("diagnostics"), pairs):
                    print("      " + line, flush=True)
                res["runs"]["%s/%s" % (rule or "none", z)] = {"pairs": pairs, "to_remap": rem, "fraction_remapped": rem / pairs if pairs else None,
                                                              "semantics": cl.get("semantics"), "footprint_format": cl.get("footprint_format"),
                                                              "by_reason": cl.get("by_reason"), "local_reused": cl.get("local_reused"),
                                                              "local_footprint_reused": cl.get("local_footprint_reused"),
                                                              "local_reused_with_ordered_ties": cl.get("local_reused_with_ordered_ties"),
                                                              "vanish_reused": cl.get("vanish_reused"), "seconds": cl.get("seconds"),
                                                              "replay": cl.get("replay"), "local_reused_by_replay": cl.get("local_reused_by_replay"),
                                                              "diagnostics": cl.get("diagnostics"), "minimap2_on_deferred": tm,
                                                              "campaign_fraction_remapped": (camp["to_remap"] / cp) if cp else None}
            if ht5_foot:
                for label, foot in (("ht4", orig["foot"]), ("ht5", ht5_foot)):
                    cd = os.path.join(D, "local.%s.first%d.%s" % (rule or "none", a.ht5_first, label))
                    cmd = [a.engine, "classify", "--plan", plan, "--prep", prep, "--r1", r1, "--r2", r2, "--out", cd, "--no-output",
                           "--names", orig["names"], "--threads", threads, "--zone-rule", "local", "--foot", foot, "--first", a.ht5_first]
                    if rule:
                        cmd += ["--rule", rule] + (["--ties", orig["ties"]] if rule == "tie-free" else [])
                    if a.diagnose and label == "ht5":
                        cmd += ["--diagnose"]
                    os.makedirs(cd, exist_ok=True)
                    run(cmd, os.path.join(cd, "classify.log"))
                    with open(os.path.join(cd, "classify.json")) as f:
                        cl = json.load(f)
                    pairs, rem = cl.get("pairs") or 0, cl.get("to_remap") or 0
                    br = cl.get("by_reason") or {}
                    print("  %-10s local with %s footprints, first %d pairs: re-maps %.3f%% (local_duplicate %.3f%%); ties ordered %.3f%%" % (
                        rule or "", label, pairs, 100.0 * rem / pairs if pairs else 0, 100.0 * br.get("local_duplicate", 0) / max(pairs, 1),
                        100.0 * (cl.get("local_reused_with_ordered_ties") or 0) / max(pairs, 1)), flush=True)
                    rl = replay_line(cl, pairs)
                    if rl:
                        print("        " + rl, flush=True)
                    for line in diagnostics_lines(cl.get("diagnostics"), pairs):
                        print("        " + line, flush=True)
                    res["runs"]["%s/local.first.%s" % (rule or "none", label)] = {"pairs": pairs, "to_remap": rem, "by_reason": br, "diagnostics": cl.get("diagnostics"),
                                                                                  "local_reused_with_ordered_ties": cl.get("local_reused_with_ordered_ties"),
                                                                                  "replay": cl.get("replay")}
        summary["updates"][nm] = res
        with open(os.path.join(out, "dryrun.json"), "w") as f:
            json.dump(summary, f, indent=1)
    print("written: %s" % os.path.join(out, "dryrun.json"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
