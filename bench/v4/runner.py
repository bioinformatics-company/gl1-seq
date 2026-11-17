"""Running and measuring the benchmark's steps (bench/v4).

A step is one process or a pipeline of processes connected by pipes (and FIFOs the caller makes),
or many small pipelines run by a pool (tiled calling). Every process is started directly (no
shell) and waited for by its PID with wait4, so each one's CPU time, peak resident memory and block
I/O come from the kernel. While a step runs, a sampler records the memory of the whole process tree
under this orchestrator (sum of proportional set sizes: shared pages counted once), the mean CPU
frequency and the highest temperature (to see thermal throttling), and the package energy from
RAPL when it is readable; 5.11.13 also the busiest CPU's clock, the least memory the kernel had
available, and what was swapped in and out during the step. A finished step leaves a marker (JSON)
with its measurements and outputs; a resumed campaign skips it and reuses the record.
"""
from __future__ import annotations

import glob
import json
import os
import select
import shlex
import signal
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Tuple, Dict, List, Optional, Sequence

from disk_probe import nvme_temp_max
from stagewatch import StageWatch  # noqa: F401  (5.11.2: what the stage after the aligner waits for)

PAGE = os.sysconf("SC_PAGE_SIZE") if hasattr(os, "sysconf") else 4096
CLK = os.sysconf("SC_CLK_TCK") if hasattr(os, "sysconf") else 100


# ----------------------------------------------------------------------------- system probes
def _children(pid: int) -> List[int]:
    out = []
    try:
        for t in os.listdir("/proc/%d/task" % pid):
            try:
                with open("/proc/%d/task/%s/children" % (pid, t)) as f:
                    out += [int(x) for x in f.read().split()]
            except OSError:
                pass
    except OSError:
        pass
    return out


def _pss_kb(pid: int) -> int:
    try:
        with open("/proc/%d/smaps_rollup" % pid) as f:
            for line in f:
                if line.startswith("Pss:"):
                    return int(line.split()[1])
    except OSError:
        pass
    try:
        with open("/proc/%d/status" % pid) as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1])
    except OSError:
        pass
    return 0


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


def tree_pss_kb(root: int) -> int:
    return sum(_pss_kb(p) for p in descendants(root))


def _cpu_ticks(pid: int) -> int:
    """User + system CPU of one process so far, in clock ticks (0 when it is gone)."""
    try:
        with open("/proc/%d/stat" % pid) as f:
            s = f.read()
        v = s[s.rindex(")") + 2:].split()
        return int(v[11]) + int(v[12])
    except (OSError, ValueError, IndexError):
        return 0


def _cpu_ticks_reaped(pid: int) -> int:
    """User + system CPU of one process and of the children it has waited for (cutime, cstime),
    in clock ticks: summed over a live process tree, a child's CPU moves into its parent's sum when
    it is reaped instead of leaving the sum, so the total only grows while the tree works."""
    try:
        with open("/proc/%d/stat" % pid) as f:
            s = f.read()
        v = s[s.rindex(")") + 2:].split()
        return int(v[11]) + int(v[12]) + int(v[13]) + int(v[14])
    except (OSError, ValueError, IndexError):
        return 0


def cpu_freq_stats() -> Tuple[Optional[float], Optional[float]]:
    """The mean clock of all CPUs now and the highest one (MHz). 5.11.13: under a full load the mean
    shows the all-core clock; under a light one the idle CPUs pull it down, and the highest shows
    whether the busy ones run at full speed (a thermal limit lowers both)."""
    v = []
    for p in glob.glob("/sys/devices/system/cpu/cpu[0-9]*/cpufreq/scaling_cur_freq"):
        try:
            with open(p) as f:
                v.append(int(f.read()) / 1000.0)
        except (OSError, ValueError):
            pass
    return (sum(v) / len(v), max(v)) if v else (None, None)


def cpu_freq_mhz() -> Optional[float]:
    return cpu_freq_stats()[0]


def mem_available_mb() -> Optional[float]:
    """MemAvailable now (MiB): what the kernel can give without swapping (5.11.13)."""
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1024.0
    except (OSError, ValueError, IndexError):
        pass
    return None


def swap_pages() -> Optional[Tuple[int, int]]:
    """Pages swapped in and out since boot (/proc/vmstat pswpin, pswpout; 5.11.13)."""
    got = {}
    try:
        with open("/proc/vmstat") as f:
            for line in f:
                k, _, v = line.partition(" ")
                if k in ("pswpin", "pswpout"):
                    got[k] = int(v)
    except (OSError, ValueError):
        return None
    return (got["pswpin"], got["pswpout"]) if len(got) == 2 else None


_CPU_ZONES: Optional[List[str]] = None


def _cpu_zones() -> List[str]:
    """Thermal zones of the CPU package: x86_pkg_temp on Intel, else zones whose type names the CPU
    (cpu, pkg, core, k10temp, soc); other zones (Wi-Fi, NVMe, ACPI) say nothing about the CPU. 5.7:
    when no zone names the CPU (a desktop Ryzen shows only acpitz there), the CPU's hwmon sensor:
    k10temp's Tdie or Tctl (zenpower alike), coretemp's package."""
    global _CPU_ZONES
    if _CPU_ZONES is None:
        typed = []
        for d in glob.glob("/sys/class/thermal/thermal_zone*"):
            try:
                with open(os.path.join(d, "type")) as f:
                    typed.append((f.read().strip().lower(), os.path.join(d, "temp")))
            except OSError:
                pass
        pkg = [p for t, p in typed if t == "x86_pkg_temp"]
        _CPU_ZONES = pkg or [p for t, p in typed if any(x in t for x in ("cpu", "pkg", "core", "k10", "soc"))] or _hwmon_cpu()
    return _CPU_ZONES


def _hwmon_cpu(root: str = "/sys/class/hwmon") -> List[str]:
    """The CPU temperature inputs among the hwmon sensors (millidegrees, like the thermal zones)."""
    out: List[str] = []
    for d in sorted(glob.glob(os.path.join(root, "hwmon*"))):
        try:
            with open(os.path.join(d, "name")) as f:
                name = f.read().strip()
        except OSError:
            continue
        if name not in ("k10temp", "zenpower", "coretemp"):
            continue
        inputs = sorted(glob.glob(os.path.join(d, "temp*_input")))
        label = {}
        for p in inputs:
            try:
                with open(p[:-len("_input")] + "_label") as f:
                    label[p] = f.read().strip()
            except OSError:
                label[p] = ""
        if name == "coretemp":
            out += [p for p in inputs if label[p].startswith("Package")] or inputs
        else:
            out += [p for p in inputs if label[p] == "Tdie"] or [p for p in inputs if label[p] == "Tctl"] or inputs[:1]
    return out


def max_temp_c() -> Optional[float]:
    """The CPU package temperature (the hottest CPU zone), None when no zone names the CPU."""
    best = None
    for p in _cpu_zones():
        try:
            with open(p) as f:
                t = int(f.read()) / 1000.0
            best = t if best is None else max(best, t)
        except (OSError, ValueError):
            pass
    return best


class Rapl:
    """Package energy (intel-rapl:0) in joules, None when the counter is not readable (it is
    root-only on most kernels: `sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj`)."""
    PATH = "/sys/class/powercap/intel-rapl:0/energy_uj"
    MAX = "/sys/class/powercap/intel-rapl:0/max_energy_range_uj"

    def __init__(self):
        self.ok = os.access(self.PATH, os.R_OK)
        self.wrap = 0
        if self.ok:
            try:
                with open(self.MAX) as f:
                    self.wrap = int(f.read())
            except (OSError, ValueError):
                self.ok = False

    def read(self) -> Optional[int]:
        if not self.ok:
            return None
        try:
            with open(self.PATH) as f:
                return int(f.read())
        except (OSError, ValueError):
            return None


class Sampler(threading.Thread):
    """Samples the process tree under this process while a step runs."""

    def __init__(self, interval: float = 1.0):
        super().__init__(daemon=True)
        self.interval = interval
        self.peak_kb = 0
        self.freq: List[float] = []
        self.top: List[float] = []                  # 5.11.13: the highest CPU clock of each sample
        self.mem_avail_min: Optional[float] = None  # 5.11.13: the least memory the kernel had free
        self.swap0 = swap_pages()                   # 5.11.13: pages swapped in and out, at the start
        self.swap1: Optional[Tuple[int, int]] = None
        self.temp_max: Optional[float] = None
        self.disk_temp_max: Optional[float] = None      # 5.11: the hottest NVMe sensor (thermal throttling of the disk)
        self.halt = threading.Event()
        self.rapl = Rapl()
        self.e_last = self.rapl.read()
        self.energy_uj = 0 if self.e_last is not None else None

    def _energy(self):
        e = self.rapl.read()
        if e is None or self.e_last is None:
            return
        d = e - self.e_last
        if d < 0:
            d += self.rapl.wrap
        self.energy_uj += d
        self.e_last = e

    def run(self):
        t0 = time.monotonic()
        me = os.getpid()
        n = 0
        while not self.halt.is_set():
            self.peak_kb = max(self.peak_kb, tree_pss_kb(me))
            f, top = cpu_freq_stats()
            if f is not None:
                self.freq.append(f)
                self.top.append(top)
            ma = mem_available_mb()
            if ma is not None:
                self.mem_avail_min = ma if self.mem_avail_min is None else min(self.mem_avail_min, ma)
            t = max_temp_c()
            if t is not None:
                self.temp_max = t if self.temp_max is None else max(self.temp_max, t)
            self._energy()
            n += 1
            if n % 10 == 1:                          # every ten samples: the sensors change slowly
                d = nvme_temp_max()
                if d is not None:
                    self.disk_temp_max = d if self.disk_temp_max is None else max(self.disk_temp_max, d)
            self.halt.wait(0.2 if time.monotonic() - t0 < 3 else self.interval)
        self._energy()
        self.swap1 = swap_pages()

    def result(self) -> dict:
        swapped = {}
        if self.swap0 is not None and self.swap1 is not None:
            swapped = {"swap_in_mb": (self.swap1[0] - self.swap0[0]) * PAGE / 2 ** 20,
                       "swap_out_mb": (self.swap1[1] - self.swap0[1]) * PAGE / 2 ** 20}
        return dict({"peak_tree_mb": self.peak_kb / 1024.0,
                     "cpu_mhz_mean": (sum(self.freq) / len(self.freq)) if self.freq else None,
                     "cpu_mhz_top": (sum(self.top) / len(self.top)) if self.top else None,
                     "mem_available_min_mb": self.mem_avail_min,
                     "temp_max_c": self.temp_max, "disk_temp_max_c": self.disk_temp_max,
                     "energy_j": (self.energy_uj / 1e6) if self.energy_uj is not None else None}, **swapped)


# ----------------------------------------------------------------------------- processes
class StepError(Exception):
    pass


class CheckFailed(StepError):
    """A step failed because one of gl1-seq's own checks failed (the engine's exit status 3: an
    audit found a difference, the reads or sidecar do not match the original analysis, the merged
    output broke an invariant). For a gl1-seq arm this is an observed failure of exactness, not an
    error of the machine."""
    pass


CHECK_PROGRAMS = ("gl1seq",)                      # programs whose exit status 3 means a failed check


def _is_check(proc, r: dict) -> bool:
    return r.get("exit") == 3 and os.path.basename(str(proc.argv[0])) in CHECK_PROGRAMS and 3 not in proc.ok


def _quote(argv: Sequence[str]) -> str:
    return " ".join(shlex.quote(str(x)) for x in argv)


def silent_failure(proc: "Proc", err: bytes) -> Optional[str]:
    """5.11.11: a failure a process reports on standard error while it exits 0. samtools sort that
    cannot create one of its temporary files (one of that name exists: an interrupted sort with the
    same -T prefix left it) says "failed to create" and goes on, merging the old file in place of
    the block it could not write; in campaign v60 two gl1-seq arms of E12 lost 128 and 64 records
    that way. Returns what went wrong, or None."""
    a = proc.argv
    for k in range(len(a) - 1):
        if os.path.basename(a[k]).startswith("samtools"):
            if a[k + 1] == "sort" and b"failed to create" in err:
                line = next((x for x in err.splitlines() if b"failed to create" in x), b"")
                return "samtools sort exited 0 after it could not create a temporary file: %s" % line.decode(errors="replace")[:300]
            break
    return None


def _err_head(path: str, limit: int = 1 << 20) -> bytes:
    try:
        with open(path, "rb") as f:
            return f.read(limit)
    except OSError:
        return b""


class Proc:
    """One process of a pipeline. stdin: None (no input), "prev" (the previous process' stdout) or a
    path; stdout: None (discarded), "next" (piped to the next process) or a path."""

    def __init__(self, name: str, argv: Sequence, stdin=None, stdout=None, ok=(0,), env=None):
        self.name, self.argv = name, [str(x) for x in argv]
        self.stdin, self.stdout, self.ok, self.env = stdin, stdout, tuple(ok), env


def _wait_all(popens: List[subprocess.Popen], names: List[str], oks: List[tuple], stall_s: float = 3600.0,
              watch: Optional["StageWatch"] = None) -> List[dict]:
    """Wait for every process by PID (wait4: CPU, memory and block I/O per process); when one fails,
    stop the others by PID so a pipeline never hangs on a dead reader or writer. A pipeline whose
    processes (with their children) use less than 1% of one core over `stall_s` seconds is stuck
    (processes waiting on each other; a process that polls for a file uses far less): it is stopped
    by PID (SIGTERM, then SIGKILL) and every record says `stalled`, so an unattended campaign records
    the failure and goes on instead of waiting forever.

    A process's exit wakes the wait at once (a pidfd per process, Linux 5.3 and later), so that a
    pool of short jobs (one tile each: about 0.4 s at 30x and 25 kb) loses no time between them;
    where pidfds are missing, the wait polls every 50 ms.

    `watch` (5.11.2): told when the pipeline's aligner has exited while other processes go on, and
    then every time the wait wakes (StageWatch)."""
    live = {p.pid: i for i, p in enumerate(popens)}
    res: List[Optional[dict]] = [None] * len(popens)
    failed = False
    stalled = False
    samples: List[tuple] = []                     # (time, CPU ticks of the live tree), every 30 s
    every = min(30.0, max(1.0, stall_s / 4)) if stall_s else 30.0   # (sooner for a short stall_s)
    next_check, kill_at = time.monotonic() + every, None
    pidfds: Dict[int, int] = {}
    poller = None
    if hasattr(os, "pidfd_open"):
        try:
            for pid in live:
                pidfds[pid] = os.pidfd_open(pid)
            poller = select.poll()
            for fd in pidfds.values():
                poller.register(fd, select.POLLIN)
        except OSError:
            for fd in pidfds.values():
                os.close(fd)
            pidfds, poller = {}, None
    try:
        while live:
            progressed = False
            for pid, i in list(live.items()):
                try:
                    wpid, status, ru = os.wait4(pid, os.WNOHANG)
                except ChildProcessError:
                    wpid, status, ru = pid, 0, None
                if wpid == 0:
                    continue
                progressed = True
                del live[pid]
                fd = pidfds.pop(pid, None)
                if fd is not None:
                    poller.unregister(fd)
                    os.close(fd)
                code = os.waitstatus_to_exitcode(status) if ru is not None else 0
                res[i] = {"name": names[i], "exit": code, "end": time.time(),
                          "utime": ru.ru_utime if ru else 0.0, "stime": ru.ru_stime if ru else 0.0,
                          "maxrss_mb": (ru.ru_maxrss / 1024.0) if ru else 0.0,
                          "read_bytes": (ru.ru_inblock * 512) if ru else 0, "write_bytes": (ru.ru_oublock * 512) if ru else 0}
                popens[i].returncode = code
                if (watch is not None and watch.a is None and names[i] == watch.aligner and live
                        and not any(names[j] == watch.aligner for j in live.values())):
                    watch.mark()
                if code not in oks[i] and not failed:
                    failed = True
                    for other in live:
                        try:
                            os.kill(other, signal.SIGTERM)
                        except ProcessLookupError:
                            pass
            if live and not progressed:
                now = time.monotonic()
                if watch is not None:
                    watch.tick()
                if stall_s and now >= next_check:
                    next_check = now + every
                    # CPU of the live processes, their live descendants and the descendants they have
                    # reaped (cutime): a step that runs many short programs in turn (adversarial.py: the
                    # smoke, E7) keeps its finished programs' CPU in the sum (5.0; before, the sum fell
                    # when a long program ended and the step could be taken for stalled after an hour)
                    cpu = sum(_cpu_ticks_reaped(q) for pid in live for q in [pid] + descendants(pid))
                    samples.append((now, cpu, len(live)))
                    while len(samples) > 1 and samples[1][0] <= now - stall_s:
                        samples.pop(0)
                    t_old, cpu_old, n_old = samples[0]
                    if (now - t_old >= stall_s and n_old == len(live) and (cpu - cpu_old) / CLK < 0.01 * stall_s
                            and not stalled):
                        stalled = failed = True
                        kill_at = now + 60
                        for other in live:
                            try:
                                os.kill(other, signal.SIGTERM)
                            except ProcessLookupError:
                                pass
                if kill_at is not None and now >= kill_at:
                    for other in live:
                        try:
                            os.kill(other, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                    kill_at = None
                if poller is not None:
                    # until a process exits, or the next stall check or kill is due (at most 1 s)
                    due = min([t for t in ((next_check if stall_s else None), kill_at) if t is not None] or [now + 1.0])
                    poller.poll(int(max(1.0, min(1000.0, (due - time.monotonic()) * 1000.0))))
                else:
                    time.sleep(0.05)
    finally:
        for fd in pidfds.values():
            os.close(fd)
    if stalled:
        for r in res:
            if r is not None:
                r["stalled"] = True
    return res  # type: ignore


def run_job(job: List["Proc"], env: dict, stall_s: float) -> Tuple[List[dict], List[bytes]]:
    """One small pipeline (a tile batch): started, its stderr drained, each process waited for by
    PID; returns the processes' records and stderr."""
    popens, files, prev_out = [], [], None
    try:
        for p in job:
            sin = prev_out if p.stdin == "prev" else (subprocess.DEVNULL if p.stdin is None else open(p.stdin, "rb"))
            if p.stdin not in (None, "prev"):
                files.append(sin)
            sout = subprocess.PIPE if p.stdout == "next" else (subprocess.DEVNULL if p.stdout is None else open(p.stdout, "wb"))
            if p.stdout not in (None, "next"):
                files.append(sout)
            pp = subprocess.Popen(p.argv, stdin=sin, stdout=sout, stderr=subprocess.PIPE, env=p.env or env, close_fds=True)
            if p.stdin == "prev" and prev_out is not None:
                prev_out.close()
            prev_out = pp.stdout if p.stdout == "next" else None
            popens.append(pp)
        errs = [b""] * len(popens)

        def drain(k):
            errs[k] = popens[k].stderr.read()
        ts = [threading.Thread(target=drain, args=(k,), daemon=True) for k in range(len(popens))]
        for t in ts:
            t.start()
        res = _wait_all(popens, [p.name for p in job], [p.ok for p in job], stall_s)
        for t in ts:
            t.join()
    finally:
        for f in files:
            try:
                f.close()
            except OSError:
                pass
    return res, errs


class Runner:
    """Steps with markers under `state_dir`, logs under `log_dir`."""

    def __init__(self, state_dir: str, log_dir: str, env: Optional[dict] = None, dry: bool = False, stall_s: float = 3600.0):
        self.state_dir, self.log_dir = state_dir, log_dir
        os.makedirs(state_dir, exist_ok=True)
        os.makedirs(log_dir, exist_ok=True)
        self.env = env or dict(os.environ)
        self.dry = dry
        self.stall_s = stall_s

    # markers ---------------------------------------------------------------
    def marker_path(self, step: str) -> str:
        safe = "".join(c if c.isalnum() or c in "._+-" else "_" for c in step)
        return os.path.join(self.state_dir, safe + ".json")

    def done(self, step: str, outputs: Sequence[str] = ()) -> Optional[dict]:
        p = self.marker_path(step)
        try:
            with open(p) as f:
                m = json.load(f)
        except (OSError, ValueError):
            return None
        for o in outputs:
            if not os.path.exists(o) and not (m.get("consumed") and o in m.get("consumed")):
                return None
        return m

    def save(self, step: str, rec: dict) -> None:
        p = self.marker_path(step)
        with open(p + ".tmp", "w") as f:
            json.dump(rec, f, indent=1, default=str)
        os.replace(p + ".tmp", p)

    def forget(self, step: str) -> None:
        try:
            os.remove(self.marker_path(step))
        except OSError:
            pass

    def forget_prefix(self, prefix: str) -> int:
        """Forget every step whose name starts with `prefix` (an arm run again from nothing)."""
        safe = "".join(c if c.isalnum() or c in "._+-" else "_" for c in prefix)
        n = 0
        for f in os.listdir(self.state_dir):
            if f.startswith(safe) and f.endswith(".json"):
                try:
                    with open(os.path.join(self.state_dir, f)) as fh:
                        st = json.load(fh).get("step")
                except (OSError, ValueError):
                    st = None
                if st is None or st.startswith(prefix):
                    os.remove(os.path.join(self.state_dir, f))
                    n += 1
        return n

    def keep_logs(self, prefix: str, dest: str) -> int:
        """5.11.12: copy the logs (commands, standard error) of every step whose name starts with
        `prefix` to `dest`, before the step runs again and writes its own; returns how many."""
        import shutil
        safe = "".join(c if c.isalnum() or c in "._+-" else "_" for c in prefix)
        n = 0
        try:
            names = os.listdir(self.log_dir)
        except OSError:
            return 0
        for f in names:
            src = os.path.join(self.log_dir, f)
            if f.startswith(safe) and f.endswith((".cmd", ".err", ".errors")) and os.path.isfile(src):
                os.makedirs(dest, exist_ok=True)
                shutil.copy2(src, os.path.join(dest, f))
                n += 1
        return n

    def consumed(self, step: str, path: str) -> None:
        """Record that `path` (an output of `step`) was removed on purpose, then remove it. A step
        without a marker (not done) is left alone, and so is its file."""
        m = self.done(step)
        if m is None:
            return
        c = set(m.get("consumed", []))
        c.add(path)
        m["consumed"] = sorted(c)
        self.save(step, m)
        if os.path.exists(path):
            os.remove(path)

    # running ---------------------------------------------------------------
    def err_text(self, step: str, index: int = 0, limit: int = 65536) -> str:
        """The end of what process `index` of a step's pipeline wrote to standard error ("" when the
        step has not run here or wrote nothing): a tool's own summary of what it did."""
        import glob
        base = os.path.join(self.log_dir, os.path.basename(self.marker_path(step))[:-5])
        for path in sorted(glob.glob("%s.%d.*.err" % (glob.escape(base), index))):
            try:
                with open(path, "rb") as f:
                    f.seek(max(0, os.path.getsize(path) - limit))
                    return f.read().decode(errors="replace")
            except OSError:
                pass
        return ""

    def pipeline(self, step: str, procs: List[Proc], outputs: Sequence[str] = (), meta: Optional[dict] = None,
                 force: bool = False, side=None, check=None) -> dict:
        """Run a pipeline as one step (skipped when its marker and outputs exist). `side` (5.7): work
        that runs beside the pipeline and starts processes of its own while it runs (the calls of an
        arm's finished sequences while its merge goes on): `side.start(env, stall_s)` before the
        wait, `side.finish(ok)` after it, which returns those processes' records (part of the step's
        measurements) and raises when one failed. A process that exits 0 after a failure it
        reported (silent_failure, 5.11.11) fails the step. `check` (5.11.11): called once every
        process has succeeded, before the marker is written; it raises StepError when the outputs
        disagree with each other (the step is then not done) and may return a dict kept in the
        marker."""
        if not force:
            m = self.done(step, outputs)
            if m is not None:
                return m
        logbase = os.path.join(self.log_dir, os.path.basename(self.marker_path(step))[:-5])
        cmdline = " | ".join(_quote(p.argv) for p in procs)
        with open(logbase + ".cmd", "w") as f:
            f.write(cmdline + "\n")
        print("[%s] %s" % (time.strftime("%H:%M:%S"), step), flush=True)
        smp = Sampler()
        smp.start()
        t0 = time.perf_counter()
        start = time.time()
        popens, names, oks, files = [], [], [], []
        prev_out = None
        waited = False
        watch: Optional[StageWatch] = None
        stage: Optional[dict] = None
        try:
            for i, p in enumerate(procs):
                if p.stdin == "prev":
                    sin = prev_out
                elif p.stdin is None:
                    sin = subprocess.DEVNULL
                else:
                    sin = open(p.stdin, "rb")
                    files.append(sin)
                if p.stdout == "next":
                    sout = subprocess.PIPE
                elif p.stdout is None:
                    sout = subprocess.DEVNULL
                else:
                    sout = open(p.stdout, "wb")
                    files.append(sout)
                err = open("%s.%d.%s.err" % (logbase, i, p.name), "wb")
                files.append(err)
                pp = subprocess.Popen(p.argv, stdin=sin, stdout=sout, stderr=err, env=p.env or self.env,
                                      close_fds=True)
                if p.stdin == "prev" and prev_out is not None:
                    prev_out.close()           # the child holds it now
                prev_out = pp.stdout if p.stdout == "next" else None
                popens.append(pp)
                names.append(p.name)
                oks.append(p.ok)
            if side is not None:
                side.start(self.env, self.stall_s)
            # 5.11.2: what the stage after the aligner waits for (a pipeline with an aligner and
            # something after it)
            watch = StageWatch() if len(procs) > 1 and any(p.name == StageWatch.ALIGNER for p in procs[:-1]) else None
            res = _wait_all(popens, names, oks, self.stall_s, watch)
            waited = True
            # the stage ends with the pipeline: the calls an arm still makes beside it (`side`) are
            # another kind of work
            stage = watch.result() if watch is not None else None
        except BaseException:
            if side is not None:
                try:
                    side.finish(False)
                except Exception:
                    pass
            raise
        finally:
            for f in files:
                try:
                    f.close()
                except OSError:
                    pass
            if side is None or not waited:
                smp.halt.set()
                smp.join()
        bad = [r for r, p in zip(res, procs) if r["exit"] not in p.ok or r.get("stalled")]
        for i, (r, p) in enumerate(zip(res, procs)):
            if r["exit"] in p.ok and not r.get("stalled"):
                why = silent_failure(p, _err_head("%s.%d.%s.err" % (logbase, i, p.name)))
                if why:
                    r["silent_failure"] = why
                    bad.append(r)
        side_res: List[dict] = []
        if side is not None:
            # the side work's last processes are part of the step: memory, frequency, temperature
            # and energy are sampled until they end
            try:
                side_res = side.finish(not bad)        # raises StepError when its work failed
            finally:
                smp.halt.set()
                smp.join()
        wall = time.perf_counter() - t0
        if bad:
            tails = ["stalled: its processes used less than 1%% of one core for %.0f s; stopped by PID" % self.stall_s] if any(
                r.get("stalled") for r in res) else []
            tails += [r["silent_failure"] for r in res if r.get("silent_failure")]
            for i, r in enumerate(res):
                path = "%s.%d.%s.err" % (logbase, i, procs[i].name)
                try:
                    with open(path, "rb") as f:
                        f.seek(max(0, os.path.getsize(path) - 3000))
                        tails.append("%s (exit %d): %s" % (r["name"], r["exit"], f.read().decode(errors="replace")))
                except OSError:
                    pass
            cls = CheckFailed if any(_is_check(p, r) for r, p in zip(res, procs)) else StepError
            raise cls("step %s failed: %s" % (step, " || ".join(tails)[-6000:]))
        allr = res + side_res
        checked = check() if check is not None else None
        rec = {"step": step, "wall_s": wall, "start": start, "end": time.time(), "procs": res,
               "cpu_s": sum(r["utime"] + r["stime"] for r in allr),
               "read_bytes": sum(r["read_bytes"] for r in allr), "write_bytes": sum(r["write_bytes"] for r in allr),
               "max_proc_rss_mb": max([r["maxrss_mb"] for r in allr] or [0.0]),
               "outputs": {o: (os.path.getsize(o) if os.path.exists(o) else None) for o in outputs},
               "cmd": cmdline}
        rec.update(smp.result())
        if stage:
            rec["after_aligner"] = stage
        if side is not None:
            rec["side"] = side.summary(side_res)
        if checked:
            rec["check"] = checked
        if meta:
            rec["meta"] = meta
        self.save(step, rec)
        print("[%s] %-50s %9.1f s  cpu %9.1f s  tree %7.0f MB" % (time.strftime("%H:%M:%S"), step, wall, rec["cpu_s"],
                                                                 rec["peak_tree_mb"]), flush=True)
        return rec

    def run(self, step: str, argv: Sequence, outputs: Sequence[str] = (), stdout: Optional[str] = None,
            ok=(0,), meta: Optional[dict] = None, force: bool = False) -> dict:
        return self.pipeline(step, [Proc(os.path.basename(str(argv[0])), argv, stdout=stdout, ok=ok)], outputs, meta,
                             force)

    def parallel(self, step: str, jobs: List[List[Proc]], workers: int, outputs: Sequence[str] = (),
                 meta: Optional[dict] = None, force: bool = False) -> dict:
        """Many small pipelines (tiles) as one step, `workers` at a time; each job's processes are
        waited for by PID, and the step's measurements add them up."""
        if not force:
            m = self.done(step, outputs)
            if m is not None:
                return m
        print("[%s] %s (%d jobs, %d at a time)" % (time.strftime("%H:%M:%S"), step, len(jobs), workers), flush=True)
        logbase = os.path.join(self.log_dir, os.path.basename(self.marker_path(step))[:-5])
        smp = Sampler()
        smp.start()
        t0 = time.perf_counter()
        start = time.time()
        totals = {"cpu_s": 0.0, "read_bytes": 0, "write_bytes": 0, "max_proc_rss_mb": 0.0, "procs": 0}
        lock = threading.Lock()
        errors: List[str] = []
        check_failed: List[bool] = []

        def one(ji_job):
            ji, job = ji_job
            if errors:
                return
            res, errs = run_job(job, self.env, self.stall_s)
            with lock:
                for r in res:
                    totals["cpu_s"] += r["utime"] + r["stime"]
                    totals["read_bytes"] += r["read_bytes"]
                    totals["write_bytes"] += r["write_bytes"]
                    totals["max_proc_rss_mb"] = max(totals["max_proc_rss_mb"], r["maxrss_mb"])
                    totals["procs"] += 1
                bad = [(r, e) for r, e, p in zip(res, errs, job)
                       if r["exit"] not in p.ok or r.get("stalled") or silent_failure(p, e)]
                if any(_is_check(p, r) for r, p in zip(res, job)):
                    check_failed.append(True)
                if bad:
                    msg = "job %d (%s): %s" % (ji, _quote(job[0].argv)[:300],
                                              "; ".join("%s exit %d: %s" % (r["name"], r["exit"], e.decode(errors="replace")[-1500:])
                                                        for r, e in bad))
                    errors.append(msg)
                    with open(logbase + ".errors", "a") as f:
                        f.write(msg + "\n")

        try:
            with ThreadPoolExecutor(max(1, workers)) as ex:
                list(ex.map(one, enumerate(jobs)))
        finally:
            smp.halt.set()
            smp.join()
        wall = time.perf_counter() - t0
        if errors:
            raise (CheckFailed if check_failed else StepError)("step %s: %d jobs failed; first: %s" % (step, len(errors), errors[0][-4000:]))
        rec = {"step": step, "wall_s": wall, "start": start, "end": time.time(), "jobs": len(jobs), "workers": workers}
        rec.update(totals)
        sizes = [os.path.getsize(o) for o in outputs if os.path.exists(o)]
        if len(outputs) <= 64:
            rec["outputs"] = {o: (os.path.getsize(o) if os.path.exists(o) else None) for o in outputs}
        else:                                    # one part per tile: 125,000 at 25 kb, summed
            rec["outputs"] = {"files": len(outputs), "present": len(sizes), "bytes": sum(sizes)}
        rec.update(smp.result())
        if meta:
            rec["meta"] = meta
        self.save(step, rec)
        print("[%s] %-50s %9.1f s  cpu %9.1f s  tree %7.0f MB" % (time.strftime("%H:%M:%S"), step, wall, rec["cpu_s"],
                                                                 rec["peak_tree_mb"]), flush=True)
        return rec

    def python(self, step: str, fn, outputs: Sequence[str] = (), force: bool = False) -> dict:
        """A step done in this process (small bookkeeping); `fn()` returns a dict kept in the marker."""
        if not force:
            m = self.done(step, outputs)
            if m is not None:
                return m
        print("[%s] %s" % (time.strftime("%H:%M:%S"), step), flush=True)
        t0 = time.perf_counter()
        start = time.time()
        r = fn() or {}
        rec = {"step": step, "wall_s": time.perf_counter() - t0, "start": start, "end": time.time(), "result": r,
               "outputs": {o: (os.path.getsize(o) if os.path.exists(o) else None) for o in outputs}}
        self.save(step, rec)
        return rec


def total(recs: Sequence[Optional[dict]], key: str = "wall_s") -> float:
    return float(sum((r or {}).get(key) or 0.0 for r in recs))


def peak(recs: Sequence[Optional[dict]], key: str = "peak_tree_mb") -> float:
    return float(max([(r or {}).get(key) or 0.0 for r in recs] or [0.0]))
