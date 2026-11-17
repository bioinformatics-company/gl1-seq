#!/usr/bin/env python3
"""The merge's BAI against htslib's on chromosomes of human length (5.0.1).

Writes a coordinate-sorted BAM of synthetic records over seven references (three longer than 128 Mb,
one empty, one of 50 kb, one with unmapped records only) with every kind of record the index treats
differently: reads across the boundaries of every bin level (64 Mb, 8 Mb, 1 Mb, 128 kb, 16 kb),
long deletions, unmapped reads placed at their mate (some at multiples of 16,384), secondary and
supplementary records, records at both ends of a reference, and unplaced reads at the end. The
engine writes the BAM again as the merge does (engine/src/bamout.rs, test rewrite_bam_from_env):
once compressing every block itself and once copying every block. Each index must equal
`samtools index` of the same file (bench/v4/evaluate.compare_bai, as the campaign checks every arm);
with --bytes, it must also be the same bytes (htslib's order of bins, 5.0.1).

    python3 -I bench/v4/check_bai.py --samtools samtools --work DIR [--seed 1] [--scale 1] [--bytes]
    python3 -I bench/v4/check_bai.py --config ~/gsq/v50.json --work /data/gsq/check_bai --bytes

The stand-in campaign's references are a few megabases long, so it never has records in bin 0 or
the 64-Mb bins; the human runs do, and 5.0.0 joined bin 0's chunks without sorting them first
(htslib 1.21 sorts them), which this check finds. Exit status 0 when both indexes equal htslib's.
The work folder holds about 0.5 GB at --scale 1; remove it afterwards.
"""
import argparse
import json
import os
import random
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import evaluate as E  # noqa: E402

REFS = [("chr1", 248956422, 4000), ("chr2", 242193529, 1500), ("chrEmpty", 1000000, 0),
        ("chr3", 198295559, 20000), ("chrSmall", 50000, 700), ("chrUnmappedOnly", 200000, 0),
        ("chrX", 156040895, 8000)]  # name, length, mean distance between fragments (0: none)
LEVELS = [1 << 26, 1 << 23, 1 << 20, 1 << 17, 1 << 14]  # bin sizes of levels 1..5


def generate(path: str, seed: int, scale: float) -> int:
    R = random.Random(seed)
    pool = "".join(R.choice("ACGT") for _ in range(1 << 16)) * 4
    qpool = "".join(chr(33 + R.randint(2, 40)) for _ in range(1 << 16)) * 4
    recs = []

    def sq(n):
        o = R.randrange(len(pool) - n)
        return pool[o:o + n], qpool[o:o + n]

    def read(name, flag, rname, pos0, cigar, rnext="=", pnext0=-1, tlen=0, seqlen=150, tags=""):
        s, q = sq(seqlen)
        recs.append("%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t%s\tRG:Z:rg1%s" % (
            name, flag, rname, pos0 + 1, 0 if flag & 4 else 60, cigar, rnext if rname != "*" else "*",
            pnext0 + 1, tlen, s, q, tags))

    def pair(name, rname, p1, frag, cig1="150M", cig2="150M", unmapped2=False, rev=False):
        p2 = p1 + frag - 150
        if unmapped2:
            read(name, 0x1 | 0x8 | 0x40, rname, p1, cig1, "=", p1)
            read(name, 0x1 | 0x4 | 0x80, rname, p1, "*", "=", p1)
            return
        f1, f2 = (0x1 | 0x2 | 0x20 | 0x40, 0x1 | 0x2 | 0x10 | 0x80) if not rev else (0x1 | 0x2 | 0x10 | 0x40, 0x1 | 0x2 | 0x20 | 0x80)
        read(name, f1, rname, p1, cig1, "=", p2, frag)
        read(name, f2, rname, p2, cig2, "=", p1, -frag)

    n = 0
    for rname, ln, spacing in REFS:
        if spacing:
            k = int(ln / spacing * scale)
            for _ in range(k):
                n += 1
                p = R.randrange(0, ln - 1200)
                u = R.random()
                cig = "150M"
                if u < 0.05:
                    cig = "70M3D80M"
                elif u < 0.08:
                    cig = "60M2I88M"
                elif u < 0.10:
                    cig = "20S130M"
                elif u < 0.101:
                    cig = "50M30000D100M"  # a 30-kb span: a bin of level 4 or 3
                elif u < 0.1015:
                    cig = "50M300000D100M"  # 300 kb: level 2 or 1
                pair("f%d" % n, rname, p, R.randint(250, 600), cig1=cig, unmapped2=R.random() < 0.02, rev=R.random() < 0.5)
                if R.random() < 0.01:  # a supplementary alignment of read 1 elsewhere
                    o = REFS[R.choice((0, 1, 3, 6))]
                    read("f%d" % n, 0x1 | 0x40 | 0x800, o[0], R.randrange(0, o[1] - 200), "80H70M", "*", -1, 0, seqlen=70)
                if R.random() < 0.005:  # a secondary alignment
                    read("f%d" % n, 0x1 | 0x40 | 0x100, rname, R.randrange(0, ln - 200), "150M", "*", -1, 0)
            # a dense megabase on chr2 (bins whose chunks span more than 64 kB at every level)
            if rname == "chr2":
                for p in range(10_000_000, int(10_000_000 + 1_000_000 * scale), 25):
                    n += 1
                    pair("d%d" % n, rname, p, 400)
            # across bin boundaries: every 64-Mb one (bin 0), two 8-Mb ones (each alone in its
            # 64-Mb bin, which joins bin 0), and a few of each smaller level
            for lvl, size in enumerate(LEVELS):
                bounds = list(range(size, ln, size))
                if lvl == 1:
                    bounds = [b for i, b in enumerate(bounds) if i in (1, 18)]
                elif lvl >= 2:
                    bounds = R.sample(bounds, min(len(bounds), 6))
                for b in bounds:
                    n += 1
                    read("x%d" % n, 0, rname, b - 75, "150M", "*", -1, 0)
            # both ends, and unmapped reads placed at multiples of 16,384
            read("s%d" % n, 0, rname, 0, "150M", "*", -1, 0)
            read("e%d" % n, 16, rname, ln - 150, "150M", "*", -1, 0)
            for j in range(1, 40):
                p = R.randrange(1, ln // 16384) * 16384
                read("u%d_%d" % (n, j), 0x1 | 0x8 | 0x40, rname, p, "150M", "=", p)
                read("u%d_%d" % (n, j), 0x1 | 0x4 | 0x80, rname, p, "*", "=", p)
        elif rname == "chrUnmappedOnly":
            for j in range(50):
                p = 0 if j == 0 else R.randrange(0, ln)
                read("o%d" % j, 0x4, rname, p, "*", "*", -1, 0)
    for j in range(2000):  # unplaced pairs at the end
        read("z%d" % j, 77, "*", -1, "*", "*", -1, 0)
        read("z%d" % j, 141, "*", -1, "*", "*", -1, 0)
    with open(path, "w") as f:
        f.write("@HD\tVN:1.6\tSO:unsorted\n")
        for rname, ln, _ in REFS:
            f.write("@SQ\tSN:%s\tLN:%d\n" % (rname, ln))
        f.write("@RG\tID:rg1\tSM:s1\n")
        f.write("\n".join(recs) + "\n")
    return len(recs)


def levels_used(bai_path: str) -> dict:
    """References with records in bin 0, and the number of bins per level, in an index."""
    refs, _ = E.read_bai(bai_path)
    firsts = [0, 1, 9, 73, 585, 4681, 37449]
    per = [0] * 6
    with_bin0 = []
    for i, (bins, _) in enumerate(refs):
        for b in bins:
            if b < 37449:
                per[max(l for l in range(6) if b >= firsts[l])] += 1
        if 0 in bins:
            with_bin0.append(REFS[i][0] if i < len(REFS) else str(i))
    return {"bins_per_level": per, "references_with_bin0": with_bin0}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--config", help="a campaign configuration: its samtools (tools.samtools)")
    ap.add_argument("--work", required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--scale", type=float, default=1.0, help="fragments per reference times this")
    ap.add_argument("--bytes", action="store_true", help="fail unless the indexes are also the same bytes")
    ap.add_argument("--engine", default=os.path.join(os.path.dirname(os.path.dirname(HERE)), "engine"),
                    help="the engine's crate directory (cargo runs the rewrite test there)")
    a = ap.parse_args()
    if a.config:
        with open(os.path.expanduser(a.config)) as f:
            a.samtools = json.load(f)["tools"]["samtools"]
    v = subprocess.run([a.samtools, "--version"], capture_output=True, text=True).stdout.splitlines()
    print("%s; %s" % (v[0] if v else a.samtools, next((x for x in v if x.startswith("Using htslib")), "htslib ?")), flush=True)
    os.makedirs(a.work, exist_ok=True)
    sam, bam, out = (os.path.join(a.work, x) for x in ("in.sam", "in.bam", "out"))
    print("records: %d" % generate(sam, a.seed, a.scale), flush=True)
    subprocess.run([a.samtools, "sort", "-o", bam, sam], check=True)
    os.remove(sam)
    # the test is built in the work folder, so the engine the campaign runs is left as it is
    env = dict(os.environ, GSQ_REWRITE_IN=bam, GSQ_REWRITE_OUT=out, CARGO_TARGET_DIR=os.path.join(a.work, "target"))
    subprocess.run(["cargo", "test", "--release", "--offline", "--quiet", "--", "--ignored", "--exact",
                    "bamout::tests::rewrite_bam_from_env", "--nocapture"], cwd=a.engine, env=env, check=True)
    ok = True
    for mode in ("new", "copy"):
        p = "%s.%s.bam" % (out, mode)
        ref = "%s.%s.samtools.bai" % (out, mode)
        subprocess.run([a.samtools, "index", "-@", "2", p, ref], check=True)
        r = E.compare_bai(p + ".bai", ref)
        print("%s: index equals samtools': %s; bytes identical: %s; %s%s" % (
            mode, r["equal"], r["bytes_identical"], levels_used(ref), "" if r["equal"] else "; differences: %s" % r["differences"]))
        ok = ok and r["equal"] and (r["bytes_identical"] or not a.bytes)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
