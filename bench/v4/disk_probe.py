"""The disk under a campaign (5.11): what it is, how warm it is, how fast it writes right now.

Every arm of the campaign reads its inputs from, and writes its outputs to, the campaign's disk, and
a solid-state disk's write rate depends on its state: one that has not been told which blocks are
free (TRIM) keeps copying deleted data around and loses its fast write cache, and a hot one slows
itself down. v59 ran on such a disk for days: the weekly trim cannot keep up with a campaign that
writes and deletes about a terabyte a day. So before every timed arm the campaign (arms.Ctx.settle)
trims the file systems it writes to, when it may (`sudo -n fstrim`: one sudoers line, GO.md B4),
writes a short test file to measure the write rate, waits while the rate is below a floor, and
records what it saw with the arm.

On its own, this file measures a disk over a longer write, which shows the size of its write cache
and the rate after the cache is used up:

    python3 -I bench/v4/disk_probe.py /data/gsq --gb 200          # 200 GB in 1-GB steps, then removed
    python3 -I bench/v4/disk_probe.py /data/gsq --gb 200 --trim   # trim first (needs the sudoers line)

Nothing timed may run meanwhile. The file is written with O_DIRECT (no page cache) from a buffer of
random bytes, each step ends with fsync, and the file is removed at the end (and on Ctrl-c).
Standard library only."""
from __future__ import annotations

import glob
import json
import mmap
import os
import shutil
import subprocess
import sys
import time
from typing import Dict, List, Optional

CHUNK = 16 << 20                                     # bytes per write


def mount_of(path: str) -> Dict[str, str]:
    """The mount that holds `path`: {"mount", "source", "fstype", "options"} (the longest mount
    point that is a prefix of the path's real name); {} when /proc/self/mounts cannot be read."""
    real = os.path.realpath(path)
    best: Dict[str, str] = {}
    try:
        with open("/proc/self/mounts") as f:
            for line in f:
                p = line.split()
                if len(p) < 4:
                    continue
                mp = p[1].replace("\\040", " ")
                if (real == mp or real.startswith(mp.rstrip("/") + "/")) and len(mp) >= len(best.get("mount", "")):
                    best = {"mount": mp, "source": p[0], "fstype": p[2], "options": p[3]}
    except OSError:
        pass
    return best


def block_device(source: str) -> Optional[str]:
    """The whole disk under a partition (/dev/nvme0n1p2 -> nvme0n1, /dev/sda3 -> sda), by sysfs."""
    name = os.path.basename(os.path.realpath(source))
    if os.path.isdir("/sys/block/" + name):
        return name
    for d in glob.glob("/sys/block/*/" + name):
        return os.path.basename(os.path.dirname(d))
    return None


def _read(path: str) -> Optional[str]:
    try:
        with open(path) as f:
            return f.read().strip()
    except OSError:
        return None


def device_info(path: str) -> dict:
    """What the disk under `path` says about itself (no root needed): mount, file system and its
    options (whether `discard` is among them), the device's model and firmware, whether it rotates,
    whether it takes TRIM, and whether the weekly trim timer is on."""
    m = mount_of(path)
    out: dict = dict(m)
    dev = block_device(m.get("source", "")) if m else None
    out["device"] = dev
    if dev:
        base = "/sys/block/%s/" % dev
        out["model"] = _read(base + "device/model")
        out["firmware"] = _read(base + "device/firmware_rev")
        out["rotational"] = _read(base + "queue/rotational") == "1"
        dm = _read(base + "queue/discard_max_bytes")
        out["takes_trim"] = bool(dm and dm != "0")
        out["scheduler"] = _read(base + "queue/scheduler")
        sz = _read(base + "size")
        out["size_gb"] = int(sz) * 512 / 1e9 if sz and sz.isdigit() else None
    out["mounted_with_discard"] = "discard" in (m.get("options", "").split(",") if m else [])
    try:
        q = subprocess.run(["systemctl", "is-enabled", "fstrim.timer"], capture_output=True, text=True, timeout=20)
        out["fstrim_timer"] = q.stdout.strip() or None
    except (OSError, subprocess.TimeoutExpired):
        out["fstrim_timer"] = None
    try:
        u = shutil.disk_usage(path)
        out["free_gb"], out["total_gb"] = u.free / 1e9, u.total / 1e9
    except OSError:
        pass
    return out


def nvme_temps() -> Dict[str, float]:
    """Temperatures of the NVMe disks in degrees Celsius, as the kernel's hwmon driver shows them to
    any user: {"nvme0 Composite": 48.0, "nvme0 Sensor 1": 69.0, ...}; {} when there is none."""
    out: Dict[str, float] = {}
    for d in sorted(glob.glob("/sys/class/hwmon/hwmon*")):
        if _read(os.path.join(d, "name")) != "nvme":
            continue
        dev = os.path.basename(os.path.realpath(os.path.join(d, "device")))
        for inp in sorted(glob.glob(os.path.join(d, "temp*_input"))):
            v = _read(inp)
            if v is None or not v.lstrip("-").isdigit():
                continue
            label = _read(inp.replace("_input", "_label")) or os.path.basename(inp)[:-6]
            out["%s %s" % (dev, label)] = int(v) / 1000.0
    return out


def nvme_temp_max() -> Optional[float]:
    t = nvme_temps()
    return max(t.values()) if t else None


_TRIM_REFUSED: List[str] = []                        # said once per process


def trim(paths: List[str], timeout: float = 1800.0) -> dict:
    """`sudo -n fstrim -v` on the mounts that hold `paths` (each once). Without the sudoers line
    (GO.md B4) sudo refuses at once, which is recorded and not an error: the probe and the wait
    still run. Returns {"mounts": {mount: {"ok", "seconds", "said"}}, "allowed": bool}."""
    exe = shutil.which("fstrim") or next((p for p in ("/usr/sbin/fstrim", "/sbin/fstrim") if os.path.exists(p)), None)
    out: dict = {"mounts": {}, "allowed": False}
    if not exe or not shutil.which("sudo"):
        out["why"] = "no fstrim or no sudo on this machine"
        return out
    mounts = []
    for p in paths:
        m = mount_of(p).get("mount")
        if m and m not in mounts:
            mounts.append(m)
    for m in mounts:
        t0 = time.perf_counter()
        try:
            q = subprocess.run(["sudo", "-n", exe, "-v", m], capture_output=True, text=True, timeout=timeout)
            ok, said = q.returncode == 0, (q.stdout.strip() or q.stderr.strip())[-300:]
        except (OSError, subprocess.TimeoutExpired) as e:
            ok, said = False, str(e)[-300:]
        out["mounts"][m] = {"ok": ok, "seconds": time.perf_counter() - t0, "said": said}
        if ok:
            out["allowed"] = True
        elif m not in _TRIM_REFUSED:
            _TRIM_REFUSED.append(m)
    return out


def write_probe(folder: str, mb: int = 2048, step_mb: Optional[int] = None, progress=None) -> dict:
    """Write `mb` MiB of random bytes into a new file in `folder` with O_DIRECT, fsync, remove it.
    Returns {"mb", "seconds", "mb_s", "direct", "steps": [MB/s per step of step_mb]}; `progress`
    is called after each step with (MiB written so far, that step's MB/s). A file system that
    refuses O_DIRECT (tmpfs) gets an ordinary write followed by fsync, and "direct" says so."""
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, ".gl1seq-diskprobe-%d" % os.getpid())
    buf = mmap.mmap(-1, CHUNK)                       # page-aligned, as O_DIRECT needs
    buf.write(os.urandom(CHUNK))
    total = max(CHUNK, (int(mb) << 20) // CHUNK * CHUNK)
    step = max(CHUNK, ((int(step_mb) << 20) // CHUNK * CHUNK) if step_mb else total)
    direct = True
    try:
        try:
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC | getattr(os, "O_DIRECT", 0), 0o600)
        except OSError:
            direct = False
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        steps: List[float] = []
        t0 = time.perf_counter()
        try:
            done = 0
            while done < total:
                ts, begin, upto = time.perf_counter(), done, min(total, done + step)
                while done < upto:
                    try:
                        done += os.write(fd, buf)
                    except OSError:
                        if not direct or done:
                            raise
                        direct = False               # O_DIRECT refused at the first write: through the page cache
                        os.close(fd)
                        fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
                        t0 = ts = time.perf_counter()
                os.fsync(fd)
                rate = (done - begin) / 1e6 / max(1e-9, time.perf_counter() - ts)
                steps.append(rate)
                if progress:
                    progress(done >> 20, rate)
            secs = time.perf_counter() - t0
        finally:
            os.close(fd)
    finally:
        try:
            os.remove(path)
        except OSError:
            pass
        buf.close()
    return {"mb": done >> 20, "seconds": secs, "mb_s": done / 1e6 / max(1e-9, secs), "direct": direct,
            "steps": [round(x, 1) for x in steps] if step_mb else None}


def settle_disk(C: dict, folders: List[str]) -> dict:
    """What arms.Ctx.settle does about the disk before an arm (outside the arm's time): trim the
    mounts of `folders` (`fstrim`: "auto" tries and goes on when sudo refuses; false, and a
    configuration that does not say, never trims: sudo is called only where it was asked for),
    measure the write rate on the first folder (`disk_probe_mb`, default 2048; 0 skips it), and while
    it is below `disk_min_write_mb_s` (default 300) wait and measure again, up to `disk_wait_max_s`
    (default 900). Returns the record kept with the arm."""
    out: dict = {"temps_c": nvme_temps()}
    want = C.get("fstrim", False)
    if want and not (want == "auto" and all(mount_of(p).get("mount") in _TRIM_REFUSED for p in folders)):
        t = trim(folders)
        out["trim"] = t
    else:
        out["trim"] = {"allowed": False, "why": "fstrim is off" if not want else "sudo refused fstrim earlier in this run (GO.md B4)"}
    mb = int(C.get("disk_probe_mb", 2048) or 0)
    if mb <= 0 or not folders:
        return out
    floor, cap = float(C.get("disk_min_write_mb_s", 300)), float(C.get("disk_wait_max_s", 900))
    rates, t0 = [], time.perf_counter()
    while True:
        try:
            r = write_probe(folders[0], mb)
        except OSError as e:
            out["probe_error"] = str(e)[-300:]
            break
        rates.append(round(r["mb_s"], 1))
        out["direct"] = r["direct"]
        if r["mb_s"] >= floor or time.perf_counter() - t0 >= cap:
            break
        time.sleep(min(60.0, max(5.0, cap / 15)))
    out["write_mb_s"] = rates[-1] if rates else None
    out["probes_mb_s"] = rates
    out["below_floor"] = bool(rates and rates[-1] < floor)
    out["waited_s"] = time.perf_counter() - t0
    out["temps_after_c"] = nvme_temps()
    return out


def main(argv=None) -> None:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__.split("\n\n", 1)[1])
    ap.add_argument("folder", help="a folder on the disk to measure (the test file is written there and removed)")
    ap.add_argument("--gb", type=float, default=20.0, help="how much to write (default 20)")
    ap.add_argument("--step-gb", type=float, default=1.0, help="report the rate every this many GB (default 1)")
    ap.add_argument("--trim", action="store_true", help="sudo -n fstrim the folder's mount first")
    ap.add_argument("--json", help="also write the result here")
    a = ap.parse_args(argv)
    info = device_info(a.folder)
    print("disk: %s (%s), firmware %s, %s on %s, options %s; %.0f of %.0f GB free; weekly trim timer %s" % (
        info.get("model") or "?", info.get("device") or "?", info.get("firmware") or "?", info.get("fstype") or "?",
        info.get("mount") or "?", info.get("options") or "?", info.get("free_gb") or 0, info.get("total_gb") or 0,
        info.get("fstrim_timer") or "?"), flush=True)
    need = a.gb * 1.074 + 5
    if (info.get("free_gb") or 0) < need:
        raise SystemExit("%.0f GB free, the test needs %.0f" % (info.get("free_gb") or 0, need))
    res: dict = {"device": info, "time": time.strftime("%Y-%m-%d %H:%M:%S"), "temps_before_c": nvme_temps()}
    if a.trim:
        res["trim"] = trim([a.folder])
        for m, r in res["trim"]["mounts"].items():
            print("trim %s: %s (%.0f s)" % (m, r["said"] or ("done" if r["ok"] else "refused"), r["seconds"]), flush=True)
    print("temperatures before: %s" % (", ".join("%s %.0f C" % kv for kv in res["temps_before_c"].items()) or "no NVMe sensor"), flush=True)

    def show(mib, rate):
        t = nvme_temp_max()
        print("%7.1f GB written   %7.0f MB/s%s" % (mib / 1024.0, rate, "   %.0f C" % t if t is not None else ""), flush=True)

    try:
        r = write_probe(a.folder, int(a.gb * 1024), int(a.step_gb * 1024), show)
    except KeyboardInterrupt:
        raise SystemExit("stopped; the test file is removed")
    res["write"] = r
    res["temps_after_c"] = nvme_temps()
    s = sorted(r["steps"] or [r["mb_s"]])
    print("%d MiB in %.0f s: %.0f MB/s overall; steps from %.0f to %.0f MB/s, median %.0f%s" % (
        r["mb"], r["seconds"], r["mb_s"], s[0], s[-1], s[len(s) // 2], "" if r["direct"] else " (no O_DIRECT here: through the page cache)"))
    print("temperatures after: %s" % (", ".join("%s %.0f C" % kv for kv in res["temps_after_c"].items()) or "no NVMe sensor"))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
