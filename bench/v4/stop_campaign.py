"""Stop a running campaign (4.0, 4.1 or 4.2) cleanly, now or as soon as a stage is done, so that it can be
resumed later (`go.sh --resume`: finished steps are kept, the step cut off runs again from its start).

    python3 -I bench/v4/stop_campaign.py ~/gsq/v4.json --after e1    # wait for E1, then stop
    python3 -I bench/v4/stop_campaign.py ~/gsq/v4.json               # stop now
    python3 -I bench/v4/stop_campaign.py ~/gsq/v41.json --after-update fixitfelix
                                         # once E1's fixitfelix (every arm, every evaluation) is done

It stops campaign.py and every process it started, by PID (the PID the work folder's lock names,
checked to be that campaign's campaign.py; its descendants found from /proc), and leaves run.sh,
which then writes the report and the results archive as it does after any stop. It waits for
those, then prints where they are and how to resume. Exit status: 0 when the campaign is stopped
(or was not running and the stage is done), 2 when it is not running and the stage is not done
(nothing to wait for: resume it, or stop without --after), 1 on any other failure.
"""
import argparse
import json
import os
import signal
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from progress import last_lines, lock_holder, stage_done  # noqa: E402


def procs():
    """{pid: (ppid, state)} of every process, from /proc."""
    out = {}
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open("/proc/%s/stat" % d) as f:
                s = f.read()
        except OSError:
            continue
        rest = s[s.rfind(")") + 2:].split()
        out[int(d)] = (int(rest[1]), rest[0])
    return out


def descendants(pid):
    kids = {}
    for p, (pp, _) in procs().items():
        kids.setdefault(pp, []).append(p)
    out, todo = [], [pid]
    while todo:
        for c in kids.get(todo.pop(), []):
            out.append(c)
            todo.append(c)
    return out


def alive(pid):
    st = procs().get(pid)
    return st is not None and st[1] != "Z"


def cmdline(pid):
    try:
        with open("/proc/%d/cmdline" % pid, "rb") as f:
            return [x.decode(errors="replace") for x in f.read().split(b"\0") if x]
    except OSError:
        return []


def signal_all(pids, sig):
    for p in pids:
        try:
            os.kill(p, sig)
        except (ProcessLookupError, PermissionError):
            pass


def stop_tree(pid):
    """SIGSTOP the campaign (it starts nothing more), SIGTERM it and every descendant, SIGKILL what
    is left after two minutes."""
    os.kill(pid, signal.SIGSTOP)
    tree = descendants(pid)
    signal_all(list(reversed(tree)) + [pid], signal.SIGTERM)
    signal_all([pid] + tree, signal.SIGCONT)
    t_end = time.time() + 120
    while time.time() < t_end and any(alive(p) for p in [pid] + tree):
        time.sleep(1)
    left = [p for p in [pid] + tree if alive(p)]
    if left:
        print("still running after 2 minutes, killed: %s" % " ".join(map(str, left)), flush=True)
        signal_all(left, signal.SIGKILL)
        time.sleep(5)
    return len(tree)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("config")
    ap.add_argument("--after", metavar="STAGE", help="wait until this stage is done (e1: every E1 update and arm)")
    ap.add_argument("--after-update", metavar="UPDATE",
                    help="wait until this E1 update of the main sample is done: every arm and the call evaluations "
                         "(its results file has calls_accuracy)")
    ap.add_argument("--poll", type=int, default=20, help="seconds between checks while waiting")
    a = ap.parse_args()
    cfg = os.path.expanduser(a.config)
    with open(cfg) as f:
        C = json.load(f)
    work = os.path.expanduser(C["work"])
    log = os.path.join(work, "campaign.log")
    if a.after_update:
        rf = os.path.join(work, "results", "update_%s_%s.json" % (C.get("main_sample", "NA12878"), a.after_update))
        last_note = 0.0
        print("waiting for E1 update %s of %s to finish (%s; checked every %d s)" % (a.after_update, work, rf, a.poll), flush=True)
        while True:
            try:
                with open(rf) as f:
                    if "calls_accuracy" in json.load(f):
                        break
            except (OSError, ValueError):
                pass
            if not lock_holder(work):
                print("the campaign in %s is not running and update %s is not done: nothing to wait for" % (work, a.after_update))
                sys.exit(2)
            if time.time() - last_note > 1800:
                last_note = time.time()
                print("[%s] still in progress: %s" % (time.strftime("%H:%M"), (last_lines(log, 1) or ["?"])[0][:150]), flush=True)
            time.sleep(a.poll)
        print("[%s] update %s is done" % (time.strftime("%Y-%m-%d %H:%M"), a.after_update), flush=True)
    if a.after:
        last_note = 0.0
        print("waiting for stage %s of %s to finish (checked every %d s)" % (a.after, work, a.poll), flush=True)
        while not stage_done(log, a.after):
            if not lock_holder(work):
                print("the campaign in %s is not running and stage %s is not done: nothing to wait for "
                      "(resume it with its go.sh --resume, or stop without --after)" % (work, a.after))
                sys.exit(2)
            if time.time() - last_note > 1800:
                last_note = time.time()
                print("[%s] still in progress: %s" % (time.strftime("%H:%M"), (last_lines(log, 1) or ["?"])[0][:150]), flush=True)
            time.sleep(a.poll)
        print("[%s] stage %s is done" % (time.strftime("%Y-%m-%d %H:%M"), a.after), flush=True)
    h = lock_holder(work)
    if not h:
        print("the campaign in %s is not running: nothing to stop" % work)
        sys.exit(0)
    pid = h[0]
    cl = cmdline(pid)
    if pid <= 0 or not any(x.endswith("campaign.py") for x in cl):
        print("the lock of %s names PID %d (%s), not a campaign.py: stop it yourself (tmux kill-session)" % (work, pid, " ".join(cl)[:200]))
        sys.exit(1)
    parent = procs().get(pid, (0, ""))[0]
    runner = parent if any(x.endswith("run.sh") for x in cmdline(parent)) else None
    off = os.path.getsize(log) if os.path.exists(log) else 0
    n = stop_tree(pid)
    print("[%s] stopped campaign.py (PID %d) and %d processes it had started" % (time.strftime("%Y-%m-%d %H:%M"), pid, n), flush=True)
    if runner:
        print("run.sh (PID %d) now writes the report and the results archive ..." % runner, flush=True)
        t_end = time.time() + 1800
        while time.time() < t_end and alive(runner):
            time.sleep(5)
        try:
            with open(log, errors="replace") as f:
                f.seek(off)
                tail = f.read()
        except OSError:
            tail = ""
        for line in tail.splitlines():
            if line.startswith(("wrote ", "results: ", "=== run.sh finished")):
                print("  " + line[:200])
    root = C.get("root", "")
    print("stopped. Results so far: %s (report: results/V4_RESULTS.md). Resume it later, when no other campaign runs, with:\n"
          "  bash %s --resume" % (work, os.path.join(root, "bench", "v4", "go.sh") if root else "<its tree>/bench/v4/go.sh"))
    st = os.path.expanduser(C.get("sort_tmp", ""))
    if st and os.path.isdir(st):
        size = 0
        for d, _, fs in os.walk(st):
            for x in fs:
                try:
                    size += os.path.getsize(os.path.join(d, x))
                except OSError:
                    pass
        if size > 1 << 30:
            print("its sort scratch %s holds %.0f GB of temporary files from the step cut off (resumed, the step "
                  "sorts in a new folder and removes them; 5.11.11): rm -r %s frees them now" % (st, size / 1e9, st))


if __name__ == "__main__":
    main()
