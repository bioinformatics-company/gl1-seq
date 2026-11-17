"""B31. bcftools mpileup at deep columns: the order of reads and earlier columns change the calls (3.3a6).

The whole-genome smoke run (3.3a5, NA12878's first 2 M pairs on GRCh38) found merged alignments equal to
full re-mapping in every run, yet calls that differed at a few columns covered by 61 to 329 reads in
collapsed repeats. Two mechanisms of htslib 1.21, which bcftools 1.21 builds on, explain them:

1. the per-file depth cap (mpileup -d, 250 by default; sam.c bam_plp_push) skips the reads that start at
   the current column once more than that many are held: which reads count depends on the order of reads
   that start at the same position, and at a region's start on reads outside it;
2. above 255 bases, errmod.c errmod_cal keeps a random 255 for the genotype likelihoods (ks_shuffle with
   hts_drand48, seeded once per mpileup process, --seed 0): such a column's PL and QUAL depend on its bases'
   order and on every earlier such column the process computed.

This script shows both on synthetic data with pysam's bcftools (B20_PYSAM: a directory holding pysam), and
that reuse-merge in read order (3.3a6) gives full recomputation's calls where 3.3a5's layout (kept records,
then re-mapped ones) does not:

* the same reads in two orders of the reads that start at one position (one tie group of 400, or of 200),
  called with the default cap and with none;
* the same BAM called from its start and from a region around a second deep column;
* the same 600 records merged both ways from an "old" file and 250 "re-mapped" ones, sorted and called
  whole with no cap, against the file in input order.

    B20_PYSAM=... python3 -I bench/b31_deep_columns.py      # writes bench/results/b31_deep_columns.json
"""
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from gl1seq import pipeline as PL  # noqa: E402

WRAP = r'''
import sys, pysam
from pysam import bcftools
tool, args = sys.argv[1], sys.argv[2:]
(getattr(pysam, args[0]) if tool == "samtools" else getattr(bcftools, args[0]))(*args[1:], catch_stdout=False)
'''
NO_CAP = "2147483647"


def tool(env, name, *args):
    r = subprocess.run([sys.executable, "-c", WRAP, name] + [str(a) for a in args], capture_output=True, env=env)
    if r.returncode:
        raise SystemExit(r.stderr.decode()[-2000:])
    return r.stdout


def write_ref(env, W, name, rnd, n=3000):
    ref = "".join(rnd.choice("ACGT") for _ in range(n))
    p = os.path.join(W, name)
    with open(p, "w") as f:
        f.write(">chrT\n" + "\n".join(ref[i:i + 60] for i in range(0, n, 60)) + "\n")
    tool(env, "samtools", "faidx", p)
    return ref, p


def bam(env, W, name, recs, n=3000):
    sam = os.path.join(W, name + ".sam")
    with open(sam, "w") as f:
        f.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrT\tLN:%d\n@RG\tID:s\tSM:s\n" % n)
        for r in recs:
            f.write(r + "\tRG:Z:s\n")
    out = os.path.join(W, name + ".bam")
    tool(env, "samtools", "sort", "-o", out, sam)          # stable: ties keep the SAM's order
    tool(env, "samtools", "index", out)
    return out


def call(env, ref, b, region=None, depth=None):
    args = ["mpileup", "-f", ref, "-a", "AD,DP"] + (["-d", depth] if depth else [])
    args += (["-r", region] if region else []) + ["-Ob", "-o", b + ".bcf", b]
    tool(env, "bcftools", *args)
    v = tool(env, "bcftools", "call", "-mv", b + ".bcf").decode()
    return [x for x in v.splitlines() if not x.startswith("#")]


def first_diff(a, b):
    for x, y in zip(a, b):
        if x != y:
            return [x, y]
    return [a[len(b)] if len(a) > len(b) else None, b[len(a)] if len(b) > len(a) else None] if len(a) != len(b) else None


def ndiff(a, b):
    return sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))


def qual(rec):
    return float(rec.split("\t")[5]) if rec else None


def orders_and_regions(env, W):
    rnd = random.Random(7)
    ref, fa = write_ref(env, W, "ref.fa", rnd)

    def group(start, n, tag):
        recs = []
        for i in range(n):
            clip = 10 if i % 7 == 0 else 0
            seq = list(ref[start:start + 100 - clip])
            if i % 2:
                k = 40 - clip
                seq[k] = {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[k]]
            seq = "".join(rnd.choice("ACGT") for _ in range(clip)) + "".join(seq)
            q = "".join(chr(33 + rnd.randint(15, 40)) for _ in range(len(seq)))
            cigar = ("%dS%dM" % (clip, 100 - clip)) if clip else "100M"
            recs.append("%s%d\t0\tchrT\t%d\t%d\t%s\t*\t0\t0\t%s\t%s" % (tag, i, start + 1, rnd.randint(20, 60), cigar,
                                                                       seq, q))
        return recs
    out = []
    for n in (400, 200):
        recs = group(1000, n, "a") + group(2000, n, "b")
        o1, o2 = recs[:], recs[:]
        rnd.shuffle(o1)
        rnd.shuffle(o2)
        b1, b2 = bam(env, W, "o1_%d" % n, o1), bam(env, W, "o2_%d" % n, o2)
        for depth in (None, NO_CAP):
            v1, v2 = call(env, fa, b1, depth=depth), call(env, fa, b2, depth=depth)
            reg = call(env, fa, b1, region="chrT:1990-2200", depth=depth)
            whole = [x for x in v1 if 1990 <= int(x.split("\t")[1]) <= 2200]
            d1, d2 = first_diff(v1, v2), first_diff(whole, reg)
            out.append({"reads_per_start": n, "depth_cap": int(depth) if depth else 250,
                        "tie_orders": {"records": len(v1), "differing": ndiff(v1, v2),
                                       "qual": [qual(x) for x in d1] if d1 else None, "first": d1},
                        "region_vs_whole": {"records": len(whole), "differing": ndiff(whole, reg),
                                            "qual": [qual(x) for x in d2] if d2 else None, "first": d2}})
    return out


def merge_orders(env, W):
    rnd = random.Random(11)
    L = 3000
    ref = "".join(rnd.choice("ACGT") for _ in range(L))
    fa = os.path.join(W, "m_ref.fa")
    with open(fa, "w") as f:
        f.write(">chrT\n" + ref + "\n")
    tool(env, "samtools", "faidx", fa)
    recs = []
    for i in range(600):                              # 600 single reads at one start: one deep tie group
        seq = list(ref[1000:1100])
        if i % 2:
            seq[40] = {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[40]]
        q = "".join(chr(33 + rnd.randint(15, 40)) for _ in range(100))
        recs.append("r%d\t0\tchrT\t1001\t60\t100M\t*\t0\t0\t%s\t%s\tRG:Z:s" % (i, "".join(seq), q))
    rnd.shuffle(recs)                                 # the input order
    head = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrT\tLN:%d\n@RG\tID:s\tSM:s\n" % L
    remapped = set(rnd.sample(range(600), 250))       # re-mapped by the update, to the same place

    def write(path, rows):
        with open(os.path.join(W, path), "w") as f:
            f.write(head + "".join(x + "\n" for x in rows))

    def bam_call(sam):
        b = os.path.join(W, sam[:-4] + ".bam")
        tool(env, "samtools", "sort", "-o", b, os.path.join(W, sam))
        tool(env, "samtools", "index", b)
        return call(env, fa, b, region="chrT", depth=NO_CAP)
    write("full.sam", recs)
    write("old.sam", recs)
    write("new.sam", [x for i, x in enumerate(recs) if i in remapped])
    full = bam_call("full.sam")
    out = {"records": 600, "remapped": 250, "full": full}
    for order in ("appended", "input"):
        PL.merge_alignments(os.path.join(W, "old.sam"), os.path.join(W, "new.sam"), os.path.join(W, "m_%s.sam" % order),
                            unchecked_tools=True, order=order)
        v = bam_call("m_%s.sam" % order)
        out[order] = {"calls_equal": v == full, "calls": v}
    return out


def main():
    env = dict(os.environ, PYTHONPATH=os.environ.get("B20_PYSAM", ""))
    W = tempfile.mkdtemp(prefix="b31_")
    ver = subprocess.run([sys.executable, "-c", "import pysam; print(pysam.__version__); "
                          "print(getattr(pysam, '__htslib_version__', ''))"],
                         capture_output=True, text=True, env=env).stdout.split()
    res = {"bench": "b31_deep_columns", "pysam": ver[0] if ver else None, "htslib": ver[1] if len(ver) > 1 else None,
           "orders_and_regions": orders_and_regions(env, W), "merge_orders": merge_orders(env, W)}
    shutil.rmtree(W, ignore_errors=True)
    out = os.path.join(ROOT, "bench", "results", "b31_deep_columns.json")
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    for x in res["orders_and_regions"]:
        print("%d reads per start, -d %s: two tie orders %d of %d records differ (QUAL %s); region vs whole %d of %d "
              "(QUAL %s)" % (x["reads_per_start"], x["depth_cap"], x["tie_orders"]["differing"],
                             x["tie_orders"]["records"], x["tie_orders"]["qual"], x["region_vs_whole"]["differing"],
                             x["region_vs_whole"]["records"], x["region_vs_whole"]["qual"]))
    m = res["merge_orders"]
    print("merge, 600 records, 250 re-mapped, no cap: appended %s, read order %s" % (
        "equal" if m["appended"]["calls_equal"] else "differ (QUAL %s against %s)" % (
            qual(m["appended"]["calls"][0]), qual(m["full"][0])),
        "equal" if m["input"]["calls_equal"] else "differ"))
    print("wrote", out)


if __name__ == "__main__":
    main()
