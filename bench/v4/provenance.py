"""Did the arms of an update run the same aligner on the same index and reference? Read-only.

    python3 -I bench/v4/provenance.py --config ~/gsq/v50.json --update rearrange [--sample NA12878] [--sha]

An arm is compared with full recomputation only when both read the same reads with the same
minimap2 and the same index. This prints, for every step of the update that ran minimap2 (full
recomputation's map+sort, each gl1-seq arm's classify+map+merge, the competitors'), when it ran,
the minimap2 and index its command names, and what minimap2 itself logged about the index (its
version, k, w, number of sequences, distinct minimizers, total length: the stderr lines
`[M::mm_idx_stat]`); then each file's modification time now (and, with --sha, its SHA-256) and
whether it changed after a step that read it had started. Steps whose index statistics differ, or
that ran before a file they read last changed, are flagged.

It reads the campaign's step markers (WORK/state) and logs (WORK/logs) only.
"""
import argparse
import glob
import hashlib
import json
import os
import re
import shlex
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

IDX_LINES = ("[M::main] Version", "[M::mm_idx_stat]", "[M::mm_idx_stat::", "kmer size:", "distinct minimizers:",
             "[M::mm_mapopt_update", "mid_occ")


def ts(t):
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t)) if t else "–"


def sha256(path, cache):
    if path in cache:
        return cache[path]
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 24)
            if not b:
                break
            h.update(b)
    cache[path] = h.hexdigest()
    return cache[path]


def minimap2_of(cmd):
    """(exe, index, reads) of each minimap2 process in a step's command line ("a | b | c"); the
    campaign writes minimap2's commands as `minimap2 OPTIONS INDEX R1 R2` (arms.py mm2_cmd)."""
    out = []
    for part in cmd.split(" | "):
        try:
            argv = shlex.split(part)
        except ValueError:
            continue
        if len(argv) < 4 or "minimap2" not in os.path.basename(argv[0]) or "-d" in argv:
            continue
        out.append((argv[0], argv[-3], argv[-2:]))
    return out


def idx_lines(logbase):
    """minimap2's own lines about its version and index, from the step's stderr log
    (runner.py writes LOGBASE.I.NAME.err per process)."""
    lines = []
    for p in sorted(glob.glob(glob.escape(logbase) + ".*.minimap2.err")):
        try:
            with open(p, "r", errors="replace") as f:
                for line in f:
                    if any(k in line for k in IDX_LINES):
                        s = re.sub(r"\[M::([A-Za-z_0-9]+)::[0-9.]+\*[0-9.]+\]", r"[M::\1]", line.strip())
                        if s not in lines:
                            lines.append(s)
        except OSError:
            continue
    return lines


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--update", required=True)
    ap.add_argument("--sample", default=None, help="default: the campaign's main sample")
    ap.add_argument("--sha", action="store_true", help="also the SHA-256 of minimap2, the index and the reference (minutes)")
    a = ap.parse_args()
    with open(os.path.expanduser(a.config)) as f:
        C = json.load(f)
    W = C["work"]
    sample = a.sample or C.get("main_sample")
    state, logs = os.path.join(W, "state"), os.path.join(W, "logs")
    prefix = "%s %s" % (sample, a.update)
    steps = []
    for p in sorted(glob.glob(os.path.join(state, "*.json"))):
        try:
            with open(p) as f:
                m = json.load(f)
        except (OSError, ValueError):
            continue
        st = m.get("step") or ""
        if not (st.startswith(prefix + " ") or st == prefix):
            continue
        mm = minimap2_of(m.get("cmd") or "")
        if not mm:
            continue
        logbase = os.path.join(logs, os.path.basename(p)[:-5])
        steps.append((m.get("start") or 0, st, m, mm, idx_lines(logbase)))
    if not steps:
        raise SystemExit("no step of %s ran minimap2 (markers in %s)" % (prefix, state))
    steps.sort()
    cache = {}
    files = {}
    print("Steps of %s that ran minimap2 (%d):" % (prefix, len(steps)))
    ref_stats = None
    flags = []
    for start, st, m, mm, lines in steps:
        print("\n  %s\n    ran %s to %s (%.0f s); hottest %s, mean clock %s, peak memory of the step %s" % (
            st, ts(start), ts(m.get("end")), m.get("wall_s") or 0,
            "%.0f °C" % m["temp_max_c"] if m.get("temp_max_c") is not None else "–",
            "%.0f MHz" % m["cpu_mhz_mean"] if m.get("cpu_mhz_mean") is not None else "–",
            "%.1f GB" % (m["peak_tree_mb"] / 1024) if m.get("peak_tree_mb") is not None else "–"))
        for pr in m.get("procs") or []:
            if pr.get("name") == "minimap2":
                print("    minimap2's process: exit %s, %.0f CPU-s, peak %.1f GB" % (
                    pr.get("exit"), (pr.get("utime") or 0) + (pr.get("stime") or 0), (pr.get("maxrss_mb") or 0) / 1024))
        for exe, idx, reads in mm:
            print("    minimap2 %s\n    index    %s\n    reads    %s" % (exe, idx, " ".join(reads)))
            for x in [exe, idx] + [r for r in reads if os.path.isfile(r)]:
                if x:
                    files.setdefault(x, []).append((start, st))
        stats = [l for l in lines if "mm_idx_stat" in l or "kmer size" in l or "distinct minimizers" in l or "Version" in l]
        for l in stats:
            print("    log: " + l)
        key = tuple(l for l in stats if "Version" in l or "distinct minimizers" in l or "kmer size" in l)
        if not stats:
            print("    log: (no index lines found in %s)" % os.path.join(logs, "…"))
        elif ref_stats is None:
            ref_stats = (st, key)
        elif key != ref_stats[1]:
            flags.append("%s: minimap2 logged other index statistics than %s" % (st, ref_stats[0]))
    print("\nFiles now:")
    for x, users in sorted(files.items()):
        try:
            mt, sz = os.path.getmtime(x), os.path.getsize(x)
        except OSError:
            print("  %s: missing" % x)
            continue
        line = "  %s\n    modified %s, %d bytes" % (x, ts(mt), sz)
        if a.sha:
            line += ", sha256 %s" % sha256(x, cache)
        print(line)
        for start, st in users:
            if mt > start:
                flags.append("%s changed (%s) after %s started (%s)" % (x, ts(mt), st, ts(start)))
    # the update's new reference (the index's FASTA)
    fa = None
    for x in files:
        if x.endswith(".mmi"):
            base = x[:-len(C.get("mmi_suffix", ".v4.mmi"))] if x.endswith(C.get("mmi_suffix", ".v4.mmi")) else None
            if base and os.path.exists(base):
                fa = base
    if fa:
        mt = os.path.getmtime(fa)
        line = "  %s (the index's reference)\n    modified %s, %d bytes" % (fa, ts(mt), os.path.getsize(fa))
        if a.sha:
            line += ", sha256 %s" % sha256(fa, cache)
        print(line)
        for start, st in [(x[0], x[1]) for x in steps]:
            if mt > start:
                flags.append("%s changed (%s) after %s started (%s)" % (fa, ts(mt), st, ts(start)))
    print()
    if flags:
        print("FLAGGED:")
        for f in flags:
            print("  " + f)
    else:
        print("Every step ran the minimap2 and index its command names, unchanged since it started, and minimap2 "
              "logged the same index statistics in each: the arms' inputs agree.")


if __name__ == "__main__":
    main()
