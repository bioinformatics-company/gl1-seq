"""Where a campaign stands (4.0 or 4.1): whether it runs, the stages done with their times, the step
running now, and every E1 update with its arms. Reads the work folder only; changes nothing.

    python3 -I bench/v4/progress.py ~/gsq/v4.json      # the 4.0 campaign
    python3 -I bench/v4/progress.py ~/gsq/v41.json     # the 4.1 campaign
    python3 -I bench/v4/progress.py ~/gsq/v50.json     # the 5.0 campaign
    python3 -I bench/v4/progress.py ~/gsq/v4.json --stage e1 --quiet; echo $?
                                                       # 0 when stage e1 is done, 1 when not
"""
import argparse
import fcntl
import glob
import json
import os
import re
import sys
import time


def lock_holder(work):
    """(pid, since) of the campaign.py holding the work folder's lock, or None."""
    p = os.path.join(work, "campaign.lock")
    if not os.path.exists(p):
        return None
    with open(p, "a+") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(f, fcntl.LOCK_UN)
            return None                       # nobody holds it
        except OSError:
            pass
        f.seek(0)
        parts = f.read().split(None, 1)
    try:
        return int(parts[0]), (parts[1].strip() if len(parts) > 1 else "?")
    except (IndexError, ValueError):
        return -1, "?"


def stages(log):
    """Every stage start and end in the log, in order: [(name, started, seconds or None)]."""
    out = []
    try:
        with open(log, errors="replace") as f:
            for line in f:
                m = re.match(r"=== stage (\S+) \((\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)\)", line)
                if m:
                    out.append([m.group(1), m.group(2), None])
                    continue
                m = re.match(r"=== stage (\S+) done in (\d+) s", line)
                if m:
                    for e in reversed(out):
                        if e[0] == m.group(1) and e[2] is None:
                            e[2] = int(m.group(2))
                            break
    except OSError:
        pass
    return out


def stage_done(log, name):
    return any(n == name and s is not None for n, _, s in stages(log))


def last_lines(log, n=3):
    try:
        with open(log, "rb") as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - 20000))
            lines = f.read().decode(errors="replace").splitlines()
    except OSError:
        return []
    return [x for x in lines if x.strip()][-n:]


def hours(s):
    if s is None:
        return "?"
    if s < 90:
        return "%.0f s" % s
    if s < 5400:
        return "%.0f min" % (s / 60)
    return "%.1f h" % (s / 3600)


def arm_text(name, r):
    if not isinstance(r, dict):
        return "%s ?" % name
    if r.get("check_failed"):
        return "%s NOT EXACT (a check failed)" % name
    if r.get("error"):
        last = (r["error"].strip().splitlines() or ["error"])[-1]
        return "%s FAILED (%s)" % (name, last[:80])
    if r.get("skipped"):
        return "%s skipped (%s)" % (name, r["skipped"])
    if r.get("dense"):
        return "%s planner: full recomputation" % name
    t = "%s %s" % (name, hours(r.get("wall_s")))
    ex = (r.get("exactness") or {}).get("exact")
    if name.startswith("gl1seq"):
        t += " exact" if ex else (" NOT EXACT" if ex is False else "")
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("config")
    ap.add_argument("--stage", help="exit 0 when this stage is done, 1 when not")
    ap.add_argument("--quiet", action="store_true", help="print nothing (with --stage)")
    a = ap.parse_args()
    with open(os.path.expanduser(a.config)) as f:
        C = json.load(f)
    work = os.path.expanduser(C["work"])
    log = os.path.join(work, "campaign.log")
    if a.stage and a.quiet:
        sys.exit(0 if stage_done(log, a.stage) else 1)
    h = lock_holder(work)
    print("campaign %s (%s): %s" % (work, a.config, "RUNNING (campaign.py PID %d, since %s)" % h if h else "not running"))
    st = stages(log)
    if not st:
        print("no stage has started yet (%s)" % log)
    else:
        seen = {}
        for n, t0, s in st:                   # the last attempt of each stage
            seen[n] = (t0, s)
        print("stages: " + "  ".join("%s %s" % (n, ("done (%s)" % hours(s)) if s is not None else "started %s" % t0[5:16])
                                     for n, (t0, s) in seen.items()))
        cur = [x for x in st if x[2] is None]
        if h and cur:
            t0 = time.mktime(time.strptime(cur[-1][1], "%Y-%m-%d %H:%M:%S"))
            print("running stage: %s, for %s" % (cur[-1][0], hours(time.time() - t0)))
    for line in last_lines(log, 2):
        print("  log: " + line[:160])
    res = os.path.join(work, "results")
    main_sample = C.get("main_sample", "NA12878")
    ups = C.get("e1_updates", [])
    print("E1 (%s; updates %s):" % (main_sample, " ".join(ups)))
    for u in ups:
        p = os.path.join(res, "update_%s_%s.json" % (main_sample, u))
        try:
            with open(p) as f:
                r = json.load(f)
        except (OSError, ValueError):
            print("  %-12s not started" % u)
            continue
        arms = r.get("arms") or {}
        print("  %-12s %s" % (u, " | ".join(arm_text(k, v) for k, v in arms.items())))
    if stage_done(log, "e1"):
        print("E1 is DONE: every E1 update and arm has finished (failed arms are recorded as failed).")
    elif any(n == "e1" for n, _, _ in st):
        print("E1 is not done yet.")
    pk = sorted(glob.glob(os.path.join(work, "gl1seq-v*-results-*.tar.gz")))
    if pk:
        print("latest results archive: %s" % pk[-1])
    if a.stage:
        sys.exit(0 if stage_done(log, a.stage) else 1)


if __name__ == "__main__":
    main()
