"""B27, cost of the tie report: minimap2 2.28 against the patched aligner (bench/minimap2_ht) on the same
reads and index, runs alternating, on an otherwise idle machine.

Each run maps the first B27_OVERHEAD_PAIRS pairs (default 500,000) of B20's simulated reads to B20's
GRCh38 chr21 index with -ax sr -t 2 --secondary=no and writes the SAM to a file, as the benchmarks do.
Wall time and the children's CPU time are recorded per run; runs alternate (stock first in odd
repetitions, patched first in even ones) so that drift affects both alike. The last pair of outputs
is also compared with the ht tags removed. Writes results/b27_overhead.json.

Inputs: B27_MM2_HT and B20's environment (B19_WORK, B20_TOOLS). Run: python3 -I b27_overhead.py
"""
import json
import os
import resource
import statistics
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import save  # noqa: E402

import b20_reads as B20  # noqa: E402
import b27_ties as B27  # noqa: E402

PAIRS = int(os.environ.get("B27_OVERHEAD_PAIRS", "500000"))
REPS = int(os.environ.get("B27_OVERHEAD_REPS", "3"))
OUT = os.environ.get("B27_OVERHEAD_OUT", "b27_overhead")


def head_fastq(src, dst, pairs):
    with open(src) as f, open(dst, "w") as o:
        for i, line in enumerate(f):
            if i >= 4 * pairs:
                break
            o.write(line)


def timed(exe, mmi, r1, r2, out):
    c0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.perf_counter()
    with open(out, "w") as f:
        subprocess.run([exe] + B27.OPTS + [mmi, r1, r2], check=True, stdout=f, stderr=subprocess.DEVNULL)
    wall = time.perf_counter() - t0
    c1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    return wall, (c1.ru_utime - c0.ru_utime) + (c1.ru_stime - c0.ru_stime)


def main():
    if not (B27.MM2_HT and os.path.exists(B27.MM2_HT)):
        raise SystemExit("set B27_MM2_HT to minimap2 built with bench/minimap2_ht")
    os.makedirs(B27.WORK, exist_ok=True)
    ref_fa = os.path.join(B20.WORK, "R.fa")
    mmi = B27.index(ref_fa)
    r1, r2 = B27.J("overhead_1.fq"), B27.J("overhead_2.fq")
    head_fastq(os.path.join(B20.WORK, "reads_1.fq"), r1, PAIRS)
    head_fastq(os.path.join(B20.WORK, "reads_2.fq"), r2, PAIRS)
    out_st, out_ht = B27.J("overhead_stock.sam"), B27.J("overhead_ht.sam")
    timed(B27.MM2, mmi, r1, r2, out_st)                     # warm the page cache for both runs alike
    runs = {"stock": [], "patched": []}
    for rep in range(REPS):
        order = (("stock", B27.MM2, out_st), ("patched", B27.MM2_HT, out_ht))
        for name, exe, out in (order if rep % 2 == 0 else order[::-1]):
            wall, cpu = timed(exe, mmi, r1, r2, out)
            runs[name].append({"wall_s": wall, "cpu_s": cpu})
            print(name, rep, round(wall, 2), round(cpu, 2), flush=True)
    ident = B27.identity(out_st, out_ht)
    res = {"pairs": PAIRS, "reps": REPS, "reference": "B20 GRCh38 chr21 (R.fa)", "options": B27.OPTS,
           "runs": runs, "identity": ident,
           "stock_wall_median_s": statistics.median(x["wall_s"] for x in runs["stock"]),
           "patched_wall_median_s": statistics.median(x["wall_s"] for x in runs["patched"]),
           "stock_cpu_median_s": statistics.median(x["cpu_s"] for x in runs["stock"]),
           "patched_cpu_median_s": statistics.median(x["cpu_s"] for x in runs["patched"])}
    res["wall_ratio"] = res["patched_wall_median_s"] / res["stock_wall_median_s"]
    res["cpu_ratio"] = res["patched_cpu_median_s"] / res["stock_cpu_median_s"]
    for p in (r1, r2, out_st, out_ht):
        os.remove(p)
    save(OUT, res)
    print(json.dumps({k: v for k, v in res.items() if k != "runs"}, indent=1))


if __name__ == "__main__":
    main()
