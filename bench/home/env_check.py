"""What the home machine offers the whole-genome runs: cores, memory, free disk, and the versions
of the outside programs (minimap2 stock and the ht3 build, samtools, bcftools, optional leviosam2),
written to env.json. Usage: python3 -I env_check.py [CONFIG.json]"""
import json
import os
import shutil
import subprocess
import sys


def version(cmd):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        text = (p.stdout + p.stderr).strip().splitlines()
        return text[0] if text else "?"
    except (OSError, subprocess.TimeoutExpired):
        return None


def main():
    cfg = {}
    if len(sys.argv) > 1:
        with open(sys.argv[1]) as f:
            cfg = json.load(f)
    mem = None
    try:
        with open("/proc/meminfo") as f:
            mem = int([x for x in f if x.startswith("MemTotal")][0].split()[1]) / 1024 / 1024
    except OSError:
        pass
    work = cfg.get("work", ".")
    out = {"cores": os.cpu_count(), "memory_gb": mem, "disk_free_gb": shutil.disk_usage(work if os.path.exists(work)
                                                                                         else ".").free / 1e9,
           "python": sys.version.split()[0],
           "minimap2": version([cfg.get("minimap2", "minimap2"), "--version"]),
           "samtools": version([cfg.get("samtools", "samtools"), "--version"]),
           "bcftools": version([cfg.get("bcftools", "bcftools"), "--version"]),
           "leviosam2": version([cfg.get("leviosam2", "leviosam2"), "--version"])}
    try:
        import numpy
        out["numpy"] = numpy.__version__
    except ImportError:
        out["numpy"] = None
    notes = []
    if out["minimap2"] and "gsq-ht3" not in out["minimap2"]:
        notes.append("minimap2 is not the ht3 build: the tie-free rule needs it (the stationary rule does not)")
    if mem and mem < 44:
        notes.append("less than 48 GB: start from config_example_32gb.json (one big step at a time, samtools "
                     "sort -m 1G, gsq --max-memory-gb 20)")
    if out["disk_free_gb"] < 1300:
        notes.append("less than 1.3 TB free where the work goes: a 30x sample needs 0.9-1.2 TB at its peak "
                     "(the runbook's disk table), plus what finished samples keep")
    out["notes"] = notes
    with open("env.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
