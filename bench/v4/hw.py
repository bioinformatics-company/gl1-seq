"""The machine a campaign runs on (5.7).

campaign.py init writes the settings that follow from the machine as "auto", and they are resolved
each time the campaign starts, on the machine it starts on: one configuration runs on a 20-thread
mini PC with 32 GB and on a 32-thread desktop with 48 GB, each with all of its hardware threads and
the sort budget its memory allows. A setting written as a number stays that number (a campaign begun
before 5.7 keeps its settings; repoint.py --auto-hw turns them to "auto").

One campaign, one machine: a campaign compares its arms by their times, so the work folder records
the machine of its first run (hardware.json), and a run on another machine stops unless it is asked
for (--other-hardware; the record then lists both machines, and the report says so).
"""
import glob
import json
import os
import platform
import time
from typing import Dict, List, Optional

AUTO_KEYS = ("threads", "sort_mem_total_mb", "standalone_sort_mem_total_mb", "thread_counts")


def threads() -> int:
    """The hardware threads this process may use (its CPU affinity; all of them normally)."""
    try:
        n = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        n = 0
    return n or os.cpu_count() or 8


def memory_gb() -> float:
    """MemTotal in GiB (32 when it cannot be read)."""
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) / 1024 / 1024
    except (OSError, ValueError, IndexError):
        pass
    return 32.0


def cpu_model() -> str:
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine() or "?"


def sort_budget_mb(mem_gb: float, threads: int = 0) -> int:
    """samtools sort's budget beside the aligner (5.6): minimap2 holds about 12 GB with the GRCh38
    index and its read batches, the engine and the page cache want the rest; 8 GB on 32 GB, 12 GB on
    48 GB, 16 GB on 64 GB or more (MemTotal is a little below the installed memory). A sort that
    runs alone gets twice this. 5.10: 6 GB on 32 GB with more than 24 threads, where minimap2's
    batches and the engine's buffers take about a gigabyte more than on 20 (on the 20-thread mini PC
    with 32 GB, v50's largest steps held 21-26 GB; a gl1-seq arm that re-maps nearly every pair
    holds classify, minimap2, a full sort and merge at once)."""
    if mem_gb >= 60:
        return 16384
    if mem_gb >= 44:
        return 12288
    if mem_gb >= 28:
        return 6144 if threads > 24 else 8192
    return 4096


def thread_counts(n: int) -> List[int]:
    """E4's thread scaling: a fifth of the threads to all of them."""
    return sorted({max(1, n * i // 5) for i in range(1, 6)})


def machine() -> dict:
    return {"cpu": cpu_model(), "threads": threads(), "memory_gb": round(memory_gb(), 1), "host": platform.node()}


def auto_values(m: Optional[dict] = None) -> dict:
    m = m or machine()
    s = sort_budget_mb(m["memory_gb"], int(m.get("threads", 0)))
    return {"threads": m["threads"], "sort_mem_total_mb": s, "standalone_sort_mem_total_mb": 2 * s,
            "thread_counts": thread_counts(m["threads"])}


def resolve(C: dict) -> dict:
    """Settings written "auto" get this machine's values (C["_auto"] lists them); idempotent."""
    if "_machine" in C:
        return C
    m = machine()
    v = auto_values(m)
    done = []
    for k in AUTO_KEYS:
        if C.get(k) == "auto":
            C[k] = v[k]
            done.append(k)
    C["_machine"] = m
    C["_auto"] = done
    return C


def mismatches(C: dict) -> List[str]:
    """Numeric settings that differ from what "auto" gives on this machine (a configuration
    written on another machine): for a note, not an error."""
    m = C.get("_machine") or machine()
    v = auto_values(m)
    out = []
    for k in ("threads", "sort_mem_total_mb", "standalone_sort_mem_total_mb"):
        if k in C and k not in C.get("_auto", []) and str(C[k]) != str(v[k]):
            out.append("%s %s (auto: %s)" % (k, C[k], v[k]))
    return out


def same(a: dict, b: dict) -> bool:
    return a.get("cpu") == b.get("cpu") and int(a.get("threads", 0)) == int(b.get("threads", 0)) \
        and abs(float(a.get("memory_gb", 0)) - float(b.get("memory_gb", 0))) <= 1.0


def describe(m: dict) -> str:
    return "%s, %d threads, %.1f GB" % (m.get("cpu", "?"), int(m.get("threads", 0)), float(m.get("memory_gb", 0)))


# ---------------------------------------------------------------------------- 5.11.13: the whole machine
# What the paper's Methods name, recorded by the check stage: the board and its firmware (DMI, which
# Linux shows without root; the serial numbers, which it does not, are not read), the system, the
# CPU's frequency driver and policy, swap, and the memory modules. The modules need root
# (`dmidecode -t memory`): the campaign reads the output the user saves once as
# HOME/dmidecode-memory.txt (GO.md M0), without the modules' serial numbers.
DMI = "/sys/class/dmi/id"
MODULES_FILE = "dmidecode-memory.txt"
MODULE_FIELDS = ("Size", "Form Factor", "Locator", "Bank Locator", "Type", "Speed", "Configured Memory Speed",
                 "Manufacturer", "Part Number", "Rank")


def _read(path: str) -> Optional[str]:
    try:
        with open(path) as f:
            return f.read().strip()
    except OSError:
        return None


def _gib(text: Optional[str]) -> Optional[float]:
    """A dmidecode size ("32 GB", "16384 MB") in GiB."""
    if not text:
        return None
    parts = text.split()
    try:
        n = float(parts[0])
    except (ValueError, IndexError):
        return None
    unit = parts[1].upper() if len(parts) > 1 else ""
    return {"GB": n, "MB": n / 1024, "TB": n * 1024, "KB": n / 1024 / 1024}.get(unit)


def memory_modules(path: str, mem_gb: Optional[float] = None) -> Optional[dict]:
    """The installed modules of `dmidecode -t memory`'s output (empty slots left out), their total, the
    configured speeds, the file's time, and whether the total fits this machine's memory (a file
    saved before the memory was changed does not). None when there is no such file."""
    try:
        with open(path, errors="replace") as f:
            text = f.read()
        taken = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(path)))
    except OSError:
        return None
    mods, cur = [], None
    for line in text.splitlines():
        if line.strip() == "Memory Device":
            cur = {}
            mods.append(cur)
            continue
        if cur is None:
            continue
        if not line.startswith(("\t", " ")):
            cur = None
            continue
        k, sep, v = line.strip().partition(":")
        if sep and k in MODULE_FIELDS:
            cur[k] = v.strip()
    mods = [m for m in mods if _gib(m.get("Size"))]
    total = sum(_gib(m["Size"]) for m in mods)
    out = {"file": path, "taken": taken, "modules": mods, "count": len(mods), "total_gb": total,
           "configured_speeds": sorted({m.get("Configured Memory Speed") or m.get("Speed") or "?" for m in mods}),
           "types": sorted({m.get("Type") or "?" for m in mods})}
    mem_gb = memory_gb() if mem_gb is None else mem_gb
    # MemTotal is below the installed memory by the firmware's and the integrated graphics' share (a
    # few GB at the BIOS's minimum, more when the graphics are given more); a list saved before the
    # memory was changed (32 GB where there are now 64, or the other way) falls outside these bounds
    out["fits_this_machine"] = bool(mods) and total * 0.6 <= mem_gb <= total * 1.01
    return out


def modules_summary(mm: Optional[dict]) -> str:
    """'2 x 32 GB DDR5 SODIMM at 4800 MT/s (Samsung M425R4GA3BB0-CQKOL)', or why there is none."""
    if not mm:
        return "modules not recorded (sudo dmidecode -t memory > ~/gsq/%s: GO.md M0)" % MODULES_FILE
    by: Dict[tuple, int] = {}
    for m in mm.get("modules") or []:
        k = ("%g GB" % _gib(m.get("Size")) if _gib(m.get("Size")) else m.get("Size"), m.get("Type"), m.get("Form Factor"),
             m.get("Configured Memory Speed") or m.get("Speed"),
             " ".join(x for x in (m.get("Manufacturer"), m.get("Part Number")) if x and x not in ("Unknown", "Not Specified")))
        by[k] = by.get(k, 0) + 1
    parts = ["%d x %s %s %s at %s%s" % (n, size, typ or "", ff or "", speed or "?", " (%s)" % who if who else "")
             for (size, typ, ff, speed, who), n in sorted(by.items(), key=str)]
    s = "; ".join(" ".join(p.split()) for p in parts) or "no installed module listed"
    if mm.get("fits_this_machine") is False:
        s += " [this list does not fit the machine's %.0f GB: saved %s, before a change of memory?]" % (memory_gb(), mm.get("taken"))
    return s


def platform_info(home: Optional[str] = None) -> dict:
    """The machine beyond machine(): board and firmware, system, CPU policy, swap, memory modules."""
    dmi = {k: _read(os.path.join(DMI, k)) for k in ("sys_vendor", "product_name", "board_vendor", "board_name", "board_version",
                                                     "bios_vendor", "bios_version", "bios_date")}
    osr = {}
    for line in (_read("/etc/os-release") or "").splitlines():
        k, sep, v = line.partition("=")
        if sep:
            osr[k] = v.strip().strip('"')
    cpu = "/sys/devices/system/cpu"
    mx = _read(cpu + "/cpu0/cpufreq/cpuinfo_max_freq")
    swap = None
    for line in (_read("/proc/meminfo") or "").splitlines():
        if line.startswith("SwapTotal:"):
            try:
                swap = int(line.split()[1]) / 1024 / 1024
            except (ValueError, IndexError):
                pass
    cores = set()
    for d in glob.glob(cpu + "/cpu[0-9]*/topology"):
        pk, co = _read(d + "/physical_package_id"), _read(d + "/core_id")
        if pk is not None and co is not None:
            cores.add((pk, co))
    info = {"dmi": dmi, "os": osr.get("PRETTY_NAME"), "kernel": platform.release(), "cores": len(cores) or None,
            "cpu_driver": _read(cpu + "/cpu0/cpufreq/scaling_driver"), "amd_pstate": _read(cpu + "/amd_pstate/status"),
            "cpu_governor": _read(cpu + "/cpu0/cpufreq/scaling_governor"),
            "cpu_epp": _read(cpu + "/cpu0/cpufreq/energy_performance_preference"),
            "cpu_boost": _read(cpu + "/cpufreq/boost"), "smt": _read(cpu + "/smt/active"),
            "cpu_max_mhz": int(mx) / 1000 if mx and mx.isdigit() else None,
            "swap_gb": swap, "swappiness": _read("/proc/sys/vm/swappiness"),
            "transparent_hugepages": _read("/sys/kernel/mm/transparent_hugepage/enabled")}
    info["memory_modules"] = memory_modules(os.path.join(home, MODULES_FILE)) if home else None
    return info


def guard(work: str, allow_other: bool = False, m: Optional[dict] = None) -> dict:
    """The work folder's machine: recorded on the first run; a run on another machine stops unless
    allow_other (then the machine is added to the record). Returns the record."""
    m = m or machine()
    p = os.path.join(work, "hardware.json")
    try:
        with open(p) as f:
            rec = json.load(f)
    except (OSError, ValueError):
        rec = None
    if rec is None:
        rec = {"first": m, "since": time.strftime("%Y-%m-%d %H:%M:%S"), "also": []}
    elif not same(rec["first"], m) and not any(same(x, m) for x in rec.get("also", [])):
        if not allow_other:
            raise SystemExit(
                "%s holds results measured on %s; this machine is %s.\n"
                "A campaign compares its arms by their times, so one campaign runs on one machine: give this\n"
                "machine its own campaign (campaign.py init with another work folder, bench/v4/GO.md G), or pass\n"
                "--other-hardware to continue here anyway (the results so far stay; the report names both machines)."
                % (work, describe(rec["first"]), describe(m)))
        rec.setdefault("also", []).append(dict(m, since=time.strftime("%Y-%m-%d %H:%M:%S")))
    else:
        return rec
    os.makedirs(work, exist_ok=True)
    with open(p + ".tmp", "w") as f:
        json.dump(rec, f, indent=1)
    os.replace(p + ".tmp", p)
    return rec
