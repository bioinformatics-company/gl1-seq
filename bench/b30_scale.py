"""B30: memory and time of the reuse steps as the read set grows (synthetic SAM, no aligner).

The sixth review asked for whole-genome readiness on a 48-GB machine. 3.3a3 kept read names in
Python sets and dicts (about 100-200 bytes per read); 3.3a4 keeps sorted 64-bit name hashes (8 bytes
per read) and per-read sums in flat arrays, and checks the files' structure in the same passes
(`SamCheck`). This benchmark measures, for growing numbers of read pairs N, the wall time and the
peak resident memory of `merge_alignments_assembly` (reuse-merge, with every check: read sets,
mates, mate fields, the merged file's completeness) and of `recall_regions_assembly` (reuse-regions)
in a fresh process each, and fits time and memory as a + b N. A 30x human genome of 2 x 150-bp pairs
has about 310 million pairs; the fit says what that costs (records are synthetic but SAM-shaped:
150-base sequence and qualities, mate fields as minimap2 writes them, 10% of the pairs re-mapped,
a fifth of those with changed records).

Each step also runs with worker processes (B30_JOBS, default 1,2: `--jobs`), whose output is the
same; memory is then the parent's plus each worker's.

Run: python3 -I b30_scale.py   (B30_SIZES, default 125000,250000,500000,1000000 pairs; B30_DIR, the
working directory, default $B19_WORK/b30: the largest size needs about 1.6 GB of disk)
"""
import json
import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import save  # noqa: E402

SIZES = [int(x) for x in os.environ.get("B30_SIZES", "125000,250000,500000,1000000").split(",")]
JOBS = [int(x) for x in os.environ.get("B30_JOBS", "1,2").split(",")]
DIR = os.environ.get("B30_DIR", os.path.join(os.environ.get("B19_WORK", "/tmp"), "b30"))
N_REF = 5_000_000
PG = "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax sr -t 8 %s r_1.fq r_2.fq\n"

STEP_PY = r'''
import json, os, resource, sys, threading, time
sys.path.insert(0, sys.argv[1])


def _kb(path, keys):
    try:
        with open(path) as f:
            return sum(int(x.split()[1]) for x in f if x.startswith(keys))
    except OSError:
        return 0


def _children():
    out = []
    for t in os.listdir("/proc/self/task"):
        try:
            with open("/proc/self/task/%s/children" % t) as f:
                out += [int(x) for x in f.read().split()]
        except OSError:
            pass
    return out


# memory of the step and its workers: this process's resident set (pages it shares with forked
# workers counted once) plus each worker's private pages, sampled every 0.1 s
peak = [0]
stop = threading.Event()


def _sample():
    while not stop.is_set():
        tot = _kb("/proc/self/status", ("VmRSS:",)) + sum(
            _kb("/proc/%d/smaps_rollup" % c, ("Private_Clean:", "Private_Dirty:")) for c in _children())
        peak[0] = max(peak[0], tot)
        stop.wait(0.1)


threading.Thread(target=_sample, daemon=True).start()
import numpy as np
from gl1seq import pipeline as PL
from gl1seq import reuse as RU
step, d, jobs = sys.argv[2], sys.argv[3], int(sys.argv[4])
spec = json.load(open(d + "/spec.json"))
ch = RU.Change([tuple(x) for x in spec["segments"]], spec["n"], spec["n"])
asm = PL.AssemblyChange(["S"], {"S": ch}, {"S": spec["n"]})
remap = np.load(d + "/remap_names.npy")
base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
t0 = time.perf_counter()
if step == "merge":
    r = PL.merge_alignments_assembly(asm, d + "/old.sam", d + "/new.sam", d + "/merged.sam", paired=True,
                                     reads=spec["reads"], remap=spec["remap"], remap_names=remap, jobs=jobs)
    out = {"records_kept": r["old_records_kept"], "new_records": r["new_records"]}
else:
    r = PL.recall_regions_assembly(asm, d + "/old.sam", d + "/new.sam", paired=True, reads=spec["reads"],
                                   remap=spec["remap"], remap_names=remap, jobs=jobs)
    out = {"changed_pairs": r["changed_pairs"], "regions": sum(len(v) for v in r["regions"].values())}
stop.set()
out.update({"seconds": time.perf_counter() - t0, "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            "peak_total_mb": peak[0] / 1024,
            "rss_before_mb": base / 1024, "jobs": jobs,
            "peak_worker_rss_mb": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024})
print(json.dumps(out))
'''


def write_files(d, n_pairs, seed=30):
    """old.sam (every pair), new.sam (10% re-mapped, a fifth of them changed), spec.json, remap_names.npy."""
    import numpy as np
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    from gl1seq import pipeline as PL
    rng = random.Random(seed)
    seq = "".join(rng.choice("ACGT") for _ in range(150))
    qual = "".join(rng.choice("?@ABCDEFGHI") for _ in range(150))
    hdr = "@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:S\tLN:%d\n" % N_REF
    reads, remap = PL.NameSet(), PL.NameSet()
    hashes = []
    step = N_REF // 101

    def outside_windows():
        # a kept pair touches no masked window (pairs that do are in the re-map set, as reuse-reads
        # would decide); the pair spans [p, p + 450)
        while True:
            p = rng.randrange(1, N_REF - 600)
            j = (p - 1 + 450) // step        # the last window start at or before the pair's end
            a = j * step
            if j < 1 or j > 100 or not (a < p - 1 + 450 and p - 1 < a + 1000):
                return p

    with open(os.path.join(d, "old.sam"), "w") as fo, open(os.path.join(d, "new.sam"), "w") as fn:
        fo.write(hdr + PG % "old.fa")
        fn.write(hdr + PG % "new.fa")
        for i in range(n_pairs):
            nm = "r%09d" % i
            p = outside_windows() if i % 10 else rng.randrange(1, N_REF - 600)
            rec = ("%s\t99\tS\t%d\t60\t150M\t=\t%d\t450\t%s\t%s\tNM:i:0\tAS:i:300\n"
                   "%s\t147\tS\t%d\t60\t150M\t=\t%d\t-450\t%s\t%s\tNM:i:0\tAS:i:300\n"
                   % (nm, p, p + 300, seq, qual, nm, p + 300, p, seq, qual))
            fo.write(rec)
            h = PL.name_hash(nm.encode())
            reads.add_hash(h)
            if i % 10 == 0:
                remap.add_hash(h)
                hashes.append(h)
                if i % 50 == 0:            # changed records: placed elsewhere
                    q = rng.randrange(1, N_REF - 600)
                    rec = ("%s\t99\tS\t%d\t60\t150M\t=\t%d\t450\t%s\t%s\tNM:i:0\tAS:i:300\n"
                           "%s\t147\tS\t%d\t60\t150M\t=\t%d\t-450\t%s\t%s\tNM:i:0\tAS:i:300\n"
                           % (nm, q, q + 300, seq, qual, nm, q + 300, q, seq, qual))
                fn.write(rec)
    np.save(os.path.join(d, "remap_names.npy"), np.array(sorted(hashes), np.uint64), allow_pickle=False)
    # a coordinate-preserving certificate's segments: 100 masked windows of 1 kb
    segs, pos = [], 0
    for j in range(100):
        a = (j + 1) * (N_REF // 101)
        segs.append([pos, a, 0, pos])
        segs.append([a, a + 1000, None, 0])
        pos = a + 1000
    segs.append([pos, N_REF, 0, pos])
    with open(os.path.join(d, "spec.json"), "w") as f:
        json.dump({"segments": segs, "n": N_REF, "reads": reads.as_dict(), "remap": remap.as_dict()}, f)


def fit(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / max(1e-12, sum((x - mx) ** 2 for x in xs))
    return my - b * mx, b


def main():
    os.makedirs(DIR, exist_ok=True)
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    res = {"sizes": SIZES, "points": []}
    for n in SIZES:
        t0 = time.perf_counter()
        write_files(DIR, n)
        point = {"pairs": n, "generate_s": time.perf_counter() - t0,
                 "old_sam_bytes": os.path.getsize(os.path.join(DIR, "old.sam"))}
        for jobs in JOBS:
            for step in ("merge", "regions"):
                p = subprocess.run([sys.executable, "-I", "-c", STEP_PY, root, step, DIR, str(jobs)],
                                   capture_output=True, text=True)
                if p.returncode:
                    raise SystemExit(p.stderr[-2000:])
                point[step if jobs == 1 else "%s_jobs%d" % (step, jobs)] = json.loads(p.stdout)
        for x in ("old.sam", "new.sam", "merged.sam"):
            if os.path.exists(os.path.join(DIR, x)):
                os.remove(os.path.join(DIR, x))
        res["points"].append(point)
        print(json.dumps(point), flush=True)
    xs = [p["pairs"] for p in res["points"]]
    whole = 310_000_000
    res["cpus"] = os.cpu_count()
    # memory: what the code keeps per pair (the old file's name check, 8 bytes per pair; the
    # re-mapped reads' names, 8 bytes each, and for regions their two sums, 16 bytes each; the changed
    # reads' spans, 64 bytes each) on top of the largest measured peak, whose blocks in flight do not
    # grow with the file
    model = {"merge": 8 + 8 * 0.1, "regions": 8 + 24 * 0.1 + 64 * 0.02}
    for step in ("merge", "regions"):
        for j in JOBS:
            key = step if j == 1 else "%s_jobs%d" % (step, j)
            a, b = fit(xs, [p[key]["seconds"] for p in res["points"]])
            peaks = [p[key]["peak_total_mb"] for p in res["points"]]
            res[key] = {"jobs": j, "seconds_fixed": a, "seconds_per_pair": b,
                        "predicted_30x_human_hours": (a + b * whole) / 3600,
                        "peak_total_mb": peaks, "model_bytes_per_pair": model[step],
                        "predicted_30x_human_peak_gb": (max(peaks) * 2 ** 20 + model[step] * (whole - xs[-1])) / 2 ** 30}
            if j > 1:
                res[key]["speedup_at_largest"] = res["points"][-1][step]["seconds"] / res["points"][-1][key]["seconds"]
    save(os.environ.get("B30_OUT", "b30_scale"), res)     # B30_OUT: another name for a long campaign (home)
    print(json.dumps({k: v for k, v in res.items() if k not in ("points", "sizes")}), flush=True)


if __name__ == "__main__":
    main()
