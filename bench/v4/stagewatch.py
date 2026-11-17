#!/usr/bin/env python3
"""What the stage after the aligner waits for (5.11.2).

In a step that maps and then sorts, merges and writes a BAM, the aligner's end leaves a stage of
some minutes in which the machine is mostly idle. In campaign v59 that stage took from 3.3 to 8.9
minutes for the same CPU time, which was put down to a disk that had not been trimmed; v60 trims
the disk before every arm and measures its write rate (a median of 5.7 GB/s), and the stage is no
shorter. This module reads what the kernel says the stage waited for: per block device the rates
and the time a request took, the number of threads the machine kept busy and the number waiting
for a disk, the time tasks were stalled on I/O (pressure stall information), the threads of the
step that used the most CPU, and the kernel threads that did (the one that writes dirty pages to a
disk among them). A stage that a disk holds back shows requests of tens of milliseconds, many of
them in flight, and tasks stalled most of the time; one that a single thread holds back shows
requests answered at once and that thread at a whole core.

From 5.11.2 every pipeline step records this itself (runner.py: `StageWatch`, the step's
`after_aligner`). A campaign that was started with an earlier release can be watched from outside,
without touching it: this file runs on its own (Python's standard library, nothing else of the
release) beside the campaign and writes one line per stage to WORK/results/stage_watch.jsonl,
which the report reads:

    python3 -I stagewatch.py WORK              # e.g. /data/gsq/v60; until stopped (Ctrl-C), or the campaign's end with --until-done
    python3 -I stagewatch.py --show WORK       # the stages recorded so far, as a table

It only reads /proc and /sys (a few hundred small files every two seconds while a pipeline with an
aligner runs, every five otherwise: well under a thousandth of one core) and appends to its own
file.
"""
from __future__ import annotations

import json
import os
import sys
import time
from typing import Dict, List, Optional, Set, Tuple

CLK = os.sysconf("SC_CLK_TCK") if hasattr(os, "sysconf") else 100
FORMAT = "gl1seq-stage-watch/1"


def _children(pid: int) -> List[int]:
    out = []
    try:
        for t in os.listdir("/proc/%d/task" % pid):
            try:
                with open("/proc/%d/task/%s/children" % (pid, t)) as f:
                    out += [int(x) for x in f.read().split()]
            except (OSError, ValueError):
                pass
    except OSError:
        pass
    return out


def descendants(pid: int) -> List[int]:
    out, todo, seen = [], list(_children(pid)), set()
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        out.append(p)
        todo += _children(p)
    return out


def _comm(pid: int) -> str:
    try:
        with open("/proc/%d/comm" % pid) as f:
            return f.read().strip()
    except OSError:
        return ""


# ----------------------------------------------------------------------------- what a stage waits for (5.11.2)
_SKIP_DEV = ("loop", "ram", "zram", "sr", "fd", "nbd")


def sys_counters() -> dict:
    """The kernel's own counters of what the machine waited for, read in a few milliseconds: per
    block device the requests, sectors and milliseconds of its reads and writes
    (/sys/block/*/stat), CPU time by kind (/proc/stat), and the time tasks were stalled on I/O and
    on memory (pressure stall information, where the kernel has it). Two readings give a stage's
    rates (`stage_rates`)."""
    out: dict = {"t": time.time(), "dev": {}, "cpu": None, "psi": {}}
    try:
        for n in os.listdir("/sys/block"):
            if n.startswith(_SKIP_DEV):
                continue
            try:
                with open("/sys/block/%s/stat" % n) as f:
                    out["dev"][n] = [int(x) for x in f.read().split()]
            except (OSError, ValueError):
                pass
    except OSError:
        pass
    try:
        with open("/proc/stat") as f:
            out["cpu"] = [int(x) for x in f.readline().split()[1:9]]
    except (OSError, ValueError):
        pass
    for kind in ("io", "memory"):
        try:
            with open("/proc/pressure/" + kind) as f:
                out["psi"][kind] = {line.split()[0]: int(line.split("total=")[1]) for line in f if "total=" in line}
        except (OSError, ValueError, IndexError):
            pass
    return out


def _thread_ticks(pid: int) -> Dict[int, Tuple[str, int, bool]]:
    """{thread id: (name, user + system CPU in clock ticks, whether it is the process' first thread)}."""
    out: Dict[int, Tuple[str, int, bool]] = {}
    try:
        tids = os.listdir("/proc/%d/task" % pid)
    except OSError:
        return out
    for t in tids:
        try:
            with open("/proc/%d/task/%s/stat" % (pid, t)) as f:
                st = f.read()
            v = st[st.rindex(")") + 2:].split()
            out[int(t)] = (st[st.index("(") + 1:st.rindex(")")], int(v[11]) + int(v[12]), int(t) == pid)
        except (OSError, ValueError, IndexError):
            pass
    return out


def tree_threads(root: int) -> Dict[int, Tuple[str, int, bool]]:
    """The threads of every process under `root`, with their CPU so far."""
    out: Dict[int, Tuple[str, int, bool]] = {}
    for p in descendants(root):
        out.update(_thread_ticks(p))
    return out


def kernel_threads() -> Dict[int, Tuple[str, int, bool]]:
    """The kernel's own threads (children of kthreadd) with their CPU so far: the thread that writes
    dirty pages to a disk (kworker ... flush-MAJ:MIN) is one of them, and a file system that is slow
    to find free blocks shows as that thread using a whole core."""
    out: Dict[int, Tuple[str, int, bool]] = {}
    try:
        pids = [x for x in os.listdir("/proc") if x.isdigit()]
    except OSError:
        return out
    for x in pids:
        try:
            with open("/proc/%s/stat" % x) as f:
                st = f.read()
            v = st[st.rindex(")") + 2:].split()
            if v[1] == "2":                              # its parent is kthreadd
                out[int(x)] = (st[st.index("(") + 1:st.rindex(")")], int(v[11]) + int(v[12]), False)
        except (OSError, ValueError, IndexError):
            pass
    return out


def _busiest(a: dict, b: dict, seconds: float, top: int = 6) -> List[dict]:
    """The threads that used the most CPU between two readings, as shares of one core."""
    rows = []
    for tid, (name, ticks, first) in b.items():
        d = ticks - (a[tid][1] if tid in a else 0)
        if d > 0:
            rows.append({"name": name, "first_thread": first, "share": d / CLK / seconds})
    rows.sort(key=lambda r: -r["share"])
    return rows[:top]


def stage_rates(a: dict, b: dict) -> dict:
    """What happened between two `sys_counters` readings: per device the megabytes per second read
    and written, the mean time a request took (its wait in the queue included), its mean size, and
    the mean number of requests in flight; the number of threads the machine kept busy and the number waiting for a
    disk; the share of the time in which some task, and in which every task with work to do, was
    stalled on I/O or on memory. A stage that a disk holds back shows requests of tens of
    milliseconds, many in flight, and tasks stalled most of the time; one that a single thread holds
    back shows requests answered at once and one thread at a whole core (`busiest`)."""
    dt = max(b["t"] - a["t"], 1e-9)
    out: dict = {"seconds": b["t"] - a["t"], "devices": {}}
    for n, y in (b.get("dev") or {}).items():
        x = (a.get("dev") or {}).get(n)
        if not x or len(x) < 11 or len(y) < 11:
            continue
        d = [q - p for p, q in zip(x, y)]
        if d[0] + d[4] <= 0:
            continue
        out["devices"][n] = {"read_mb_s": d[2] * 512 / 1e6 / dt, "write_mb_s": d[6] * 512 / 1e6 / dt,
                             "read_ms": (d[3] / d[0]) if d[0] else None, "write_ms": (d[7] / d[4]) if d[4] else None,
                             # the mean size of a request: a file in many small pieces is read and written in small requests
                             "read_kb": (d[2] * 512 / 1024.0 / d[0]) if d[0] else None,
                             "write_kb": (d[6] * 512 / 1024.0 / d[4]) if d[4] else None,
                             "reads": d[0], "writes": d[4], "in_flight": d[10] / 1000.0 / dt, "busy": d[9] / 1000.0 / dt}
    if a.get("cpu") and b.get("cpu"):
        c = [q - p for p, q in zip(a["cpu"], b["cpu"])]
        out["threads_busy"] = (sum(c) - c[3] - c[4]) / CLK / dt
        out["threads_waiting_for_disk"] = c[4] / CLK / dt
    for kind in ("io", "memory"):
        x, y = (a.get("psi") or {}).get(kind), (b.get("psi") or {}).get(kind)
        if x and y:
            out[kind + "_stalled"] = {k: (y[k] - x[k]) / 1e6 / dt for k in y if k in x}
    return out


class StageWatch:
    """What a pipeline step waited for from its aligner's end to the pipeline's (5.11.2): the stage
    that sorts, merges and writes the BAM. v59 and v60 showed that stage taking from 3.3 to 8.9 minutes for the
    same CPU time, on a disk that wrote a test file forty times faster than the stage writes, and
    trimming the disk did not shorten it; this records, for every arm, what the kernel says the
    stage waited for. `mark()` when the aligner has exited, `tick()` while the rest runs (the
    threads' CPU, every few seconds: they are gone when the step ends), `result()` at the end.
    Every reading is a few small files of /proc and /sys; an error in any of them leaves the
    measurement out and never fails the step."""

    ALIGNER = "minimap2"

    def __init__(self, aligner: Optional[str] = None, every: float = 2.0):
        self.aligner, self.every = aligner or self.ALIGNER, every
        self.a: Optional[dict] = None
        self.ta: Dict[int, Tuple[str, int, bool]] = {}
        self.ka: Dict[int, Tuple[str, int, bool]] = {}
        self.tb: Dict[int, Tuple[str, int, bool]] = {}
        self.t_threads = 0.0
        self.next = 0.0

    def mark(self) -> None:
        try:
            self.a = sys_counters()
            self.ta = tree_threads(os.getpid())
            self.ka = kernel_threads()
            self.tb, self.t_threads = dict(self.ta), self.a["t"]
            self.next = time.monotonic() + self.every
        except Exception:
            self.a = None

    def tick(self) -> None:
        if self.a is None or time.monotonic() < self.next:
            return
        self.next = time.monotonic() + self.every
        try:
            now = tree_threads(os.getpid())
            # a thread that has ended keeps its last reading
            self.tb.update(now)
            self.t_threads = time.time()
        except Exception:
            pass

    def result(self) -> Optional[dict]:
        if self.a is None:
            return None
        try:
            b = sys_counters()
            out = stage_rates(self.a, b)
            span = self.t_threads - self.a["t"]
            if span >= 1.0:
                out["busiest"] = _busiest(self.ta, self.tb, span)
                out["busiest_over_s"] = span
            kern = [r for r in _busiest(self.ka, kernel_threads(), max(out["seconds"], 1e-9)) if r["share"] >= 0.05]
            if kern:
                out["kernel_threads"] = kern
            return out
        except Exception:
            return None


# ----------------------------------------------------------------------------- a campaign watched from outside
def lock_pid(work: str) -> Optional[int]:
    """The process id in WORK/campaign.lock when that process is alive and is a campaign (the lock
    file is only read here, never locked)."""
    try:
        with open(os.path.join(work, "campaign.lock")) as f:
            pid = int(f.read().split()[0])
        with open("/proc/%d/cmdline" % pid, "rb") as f:
            cmd = f.read()
    except (OSError, ValueError, IndexError):
        return None
    return pid if (b"campaign.py" in cmd or b"pilot.py" in cmd) else None


def running_step(work: str) -> Optional[str]:
    """The step the campaign's log says is running: its last line, when that is a step's first line
    ("[01:12:13] NA12878 rearrange gl1seq.tie-free classify+map+merge+calls"; a finished step's line
    ends in its times)."""
    try:
        with open(os.path.join(work, "campaign.log"), "rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 4096))
            lines = [x for x in f.read().decode(errors="replace").splitlines() if x.strip()]
    except OSError:
        return None
    for line in reversed(lines[-40:]):
        if len(line) > 11 and line[0] == "[" and line[9:11] == "] " and line[1:9].replace(":", "").isdigit():
            # the last step line: a finished one ("... 12.0 s  cpu ...") means nothing is running
            return None if "  cpu " in line else (line[11:].strip() or None)
    return None


class Outside:
    """The stages after the aligner of a campaign that runs in another process: every `every`
    seconds the campaign's process tree is listed; when its aligner has gone and processes that ran
    beside it go on, a stage begins (the readings of StageWatch, of the campaign's tree); it ends
    when those processes have all gone, and one line goes to `out`."""

    def __init__(self, work: str, out: str, aligner: str = "minimap2", every: float = 2.0, idle: float = 5.0, log=None):
        self.work, self.out, self.aligner, self.every, self.idle = work, out, aligner, every, idle
        self.log = log or (lambda m: print(time.strftime("[%H:%M:%S] ") + m, flush=True))
        self.root: Optional[int] = None
        self.aligners: Set[int] = set()
        self.beside: Set[int] = set()
        self.stage: Optional[dict] = None
        self.written = 0

    def _begin(self, root: int, pids: Set[int]) -> None:
        a = sys_counters()
        ta = tree_threads(root)
        self.stage = {"a": a, "ta": ta, "tb": dict(ta), "t_threads": a["t"], "ka": kernel_threads(), "pids": pids, "root": root,
                      "step": running_step(self.work)}
        self.aligners, self.beside = set(), set()
        self.log("the aligner of %s has ended; %d process(es) go on" % (self.stage["step"] or "a step", len(pids)))

    def _end(self) -> None:
        st, self.stage = self.stage, None
        b = sys_counters()
        rec = {"format": FORMAT, "step": st["step"], "watched_from_outside": True, "poll_s": self.every,
               "start": st["a"]["t"], "end": b["t"]}
        rec.update(stage_rates(st["a"], b))
        span = st["t_threads"] - st["a"]["t"]
        if span >= 1.0:
            rec["busiest"] = _busiest(st["ta"], st["tb"], span)
            rec["busiest_over_s"] = span
        kern = [r for r in _busiest(st["ka"], kernel_threads(), max(rec["seconds"], 1e-9)) if r["share"] >= 0.05]
        if kern:
            rec["kernel_threads"] = kern
        if rec["seconds"] < 1.0:
            return
        os.makedirs(os.path.dirname(self.out) or ".", exist_ok=True)
        with open(self.out, "a") as f:
            f.write(json.dumps(rec) + "\n")
        self.written += 1
        self.log("%s: %.0f s after the aligner; %s" % (rec["step"] or "a step", rec["seconds"], one_line(rec)))

    def poll(self) -> float:
        """One look at the campaign; returns the seconds to wait before the next."""
        root = lock_pid(self.work)
        if root != self.root:
            if self.stage is not None and root is None:
                self._end()                       # the campaign ended inside a stage: what was read stands
            self.root, self.aligners, self.beside, self.stage = root, set(), set(), None
            if root is not None:
                self.log("watching the campaign, process %d" % root)
        if root is None:
            return self.idle
        tree = descendants(root)
        aligners = {p for p in tree if _comm(p).startswith(self.aligner)}     # minimap2, and the reporting build minimap2-ht5
        if self.stage is not None:
            self.stage["tb"].update(tree_threads(root))
            self.stage["t_threads"] = time.time()
            if aligners or not (self.stage["pids"] & set(tree)):
                self._end()
        if self.stage is None:
            if self.aligners and not aligners:
                go_on = self.beside & set(tree)
                if go_on:
                    self._begin(root, go_on)
            self.aligners = aligners
            self.beside = set(tree) - aligners
        return self.every if (aligners or self.stage is not None) else self.idle

    def run(self, until_done: bool = False) -> int:
        seen = False
        self.log("stages go to %s (stop with Ctrl-C)" % self.out)
        try:
            while True:
                try:
                    wait = self.poll()
                except Exception as e:                # a process that vanished between two reads, a full disk
                    self.log("a reading failed (%s); going on" % e)
                    self.stage, wait = None, self.idle
                seen = seen or self.root is not None
                if until_done and seen and self.root is None:
                    self.log("the campaign has ended; %d stage(s) written" % self.written)
                    return 0
                time.sleep(wait)
        except KeyboardInterrupt:
            self.log("stopped; %d stage(s) written" % self.written)
            return 0


def _dev(rec: dict) -> Tuple[Optional[str], dict]:
    d = rec.get("devices") or {}
    return max(d.items(), key=lambda kv: (kv[1].get("write_mb_s") or 0) + (kv[1].get("read_mb_s") or 0)) if d else (None, {})


def one_line(rec: dict) -> str:
    """A stage in one line of text."""
    name, d = _dev(rec)
    bits = []
    if name:
        per = lambda ms, kb: ("%.2f ms" % ms if ms is not None else "-") + (" per %.0f-KB request" % kb if kb else " per request")  # noqa: E731
        bits.append("%s wrote %.0f MB/s at %s and read %.0f MB/s at %s, %.1f in flight" % (
            name, d.get("write_mb_s") or 0, per(d.get("write_ms"), d.get("write_kb")),
            d.get("read_mb_s") or 0, per(d.get("read_ms"), d.get("read_kb")), d.get("in_flight") or 0))
    if rec.get("threads_busy") is not None:
        bits.append("%.1f threads busy" % rec["threads_busy"])
    io = rec.get("io_stalled") or {}
    if io:
        bits.append("stalled on I/O %.0f%% (some task), %.0f%% (every task)" % (100 * io.get("some", 0), 100 * io.get("full", 0)))
    b = (rec.get("busiest") or [None])[0]
    if b:
        bits.append("busiest thread %s%s %.0f%%" % (b["name"], " (first thread)" if b.get("first_thread") else "", 100 * b["share"]))
    k = (rec.get("kernel_threads") or [None])[0]
    if k:
        bits.append("kernel thread %s %.0f%%" % (k["name"], 100 * k["share"]))
    return "; ".join(bits)


def read_stages(path: str) -> List[dict]:
    """The stages a watch wrote (a line cut short by a stop is left out)."""
    out = []
    try:
        with open(path) as f:
            for line in f:
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if isinstance(r, dict) and r.get("format") == FORMAT and r.get("seconds") is not None:
                    out.append(r)
    except OSError:
        pass
    return out


def run_and_arm(step: Optional[str]) -> Tuple[str, str]:
    """("NA12878 rearrange", "gl1seq.tie-free") of the step "NA12878 rearrange gl1seq.tie-free
    classify+map+merge+calls"; ("NA12878", "original") of "NA12878 original map+sort" and
    ("NA12878", "original control") of its control's."""
    t = (step or "").split()
    if len(t) >= 3 and t[1] == "original":
        return t[0], " ".join(t[1:-1])
    if len(t) >= 4:
        return " ".join(t[:2]), " ".join(t[2:-1])
    if len(t) == 3:
        return t[0], t[1]
    return (step or "?"), "?"


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description="what the stage after the aligner waits for, read beside a running campaign")
    ap.add_argument("work", help="the campaign's work folder (it holds campaign.lock and campaign.log), e.g. /data/gsq/v60")
    ap.add_argument("--show", action="store_true", help="print the stages recorded so far and exit")
    ap.add_argument("--out", help="the file the stages go to (default: WORK/results/stage_watch.jsonl)")
    ap.add_argument("--aligner", default="minimap2")
    ap.add_argument("--every", type=float, default=2.0, help="seconds between two looks while an aligner runs or a stage is on")
    ap.add_argument("--until-done", action="store_true", help="stop when the campaign has ended")
    a = ap.parse_args(argv)
    work = os.path.expanduser(a.work)
    out = a.out or os.path.join(work, "results", "stage_watch.jsonl")
    if a.show:
        rows = read_stages(out)
        print("%d stage(s) in %s" % (len(rows), out))
        for r in rows:
            print("%s  %-58s %6.0f s  %s" % (time.strftime("%m-%d %H:%M", time.localtime(r.get("end") or 0)), (r.get("step") or "?")[:58],
                                           r["seconds"], one_line(r)))
        return 0
    if not os.path.isdir(work):
        print("no such folder: %s" % work, file=sys.stderr)
        return 2
    return Outside(work, out, a.aligner, max(0.5, a.every)).run(a.until_done)


if __name__ == "__main__":
    sys.exit(main())
