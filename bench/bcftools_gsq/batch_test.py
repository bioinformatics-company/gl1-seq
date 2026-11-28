"""Does a tile's call depend on the batch it is called in?

Per tile: bcftools mpileup -r TILE | bcftools call -mv (call/bcftools-mpileup/4).
Batched: bcftools mpileup -R TILES | bcftools call -mv, records split back to tiles by position.
Batches of non-adjacent tiles (global index parity) and, as a contrast, of adjacent tiles.
Runs bcftools in-process through pysam (one Python, no process start per call). With
STRIP_STALE=1 in the environment, BQBZ and MQSBZ are removed from indel records before comparing:
the two fields stock bcftools carries from one region to the next (README.md).

    python3 -I batch_test.py REF.fa BAM TILES OUTDIR [N_WINDOW] [STRIDE] [BATCH]

A window of N_WINDOW consecutive tiles from the middle, every STRIDE-th tile elsewhere, batches of
BATCH tiles. On the chr21 stand-in at 5-kb tiles: 200/25/40 finds 4 differing tiles (BQBZ and MQSBZ
only); 600/3/60 with STRIP_STALE=1 finds none in about 3,200 tiles.
"""
import os
import sys

from pysam import bcftools

ref, bam, tiles_path, out = sys.argv[1:5]
n_window = int(sys.argv[5]) if len(sys.argv) > 5 else 200
stride = int(sys.argv[6]) if len(sys.argv) > 6 else 25
batch = int(sys.argv[7]) if len(sys.argv) > 7 else 40
os.makedirs(out, exist_ok=True)

tiles = []
with open(tiles_path) as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue
        n, s, e = line.split("\t")
        tiles.append((n, int(s), int(e)))

# a contiguous window in the middle (dense calls) plus a sparse sample elsewhere
mid = len(tiles) // 2
sel = set(range(mid, mid + n_window)) | set(range(0, len(tiles), stride))
sel = sorted(i for i in sel if tiles[i][2] - tiles[i][1] < 100000)   # skip the 5-Mb N run
print("tiles selected:", len(sel), file=sys.stderr)


STRIP = os.environ.get("STRIP_STALE") == "1"
import re
def norm(l):
    if not STRIP: return l
    f = l.split("\t")
    if "INDEL" in f[7].split(";"):
        f[7] = ";".join(x for x in f[7].split(";") if not (x.startswith("MQSBZ=") or x.startswith("BQBZ=")))
    return "\t".join(f)
def body(path):
    with open(path) as f:
        return [norm(l) for l in f if not l.startswith("#")]


def run_regions(regions, tag):
    """mpileup over a regions file (1-based inclusive), then call; returns body lines."""
    rf = os.path.join(out, tag + ".regions.txt")
    with open(rf, "w") as f:
        for n, s, e in regions:
            f.write("%s\t%d\t%d\n" % (n, s + 1, e))
    bcf = os.path.join(out, tag + ".bcf")
    vcf = os.path.join(out, tag + ".vcf")
    bcftools.mpileup("-f", ref, "-a", "AD,DP", "-R", rf, "-Ou", "-o", bcf, bam, catch_stdout=False)
    bcftools.call("-mv", "-Ov", "-o", vcf, bcf, catch_stdout=False)
    os.remove(bcf)
    return body(vcf)


def run_region(t, tag):
    n, s, e = t
    bcf = os.path.join(out, tag + ".bcf")
    vcf = os.path.join(out, tag + ".vcf")
    bcftools.mpileup("-f", ref, "-a", "AD,DP", "-r", "%s:%d-%d" % (n, s + 1, e), "-Ou", "-o", bcf, bam, catch_stdout=False)
    bcftools.call("-mv", "-Ov", "-o", vcf, bcf, catch_stdout=False)
    os.remove(bcf)
    return body(vcf)


def split(lines, tl):
    """records of a batch by tile (every record must fall in exactly one tile)."""
    by = {i: [] for i in tl}
    outside = 0
    for l in lines:
        c, p = l.split("\t", 2)[:2]
        p = int(p) - 1
        hit = [i for i in tl if tiles[i][0] == c and tiles[i][1] <= p < tiles[i][2]]
        if len(hit) != 1:
            outside += 1
            continue
        by[hit[0]].append(l)
    return by, outside


single = {}
for k, i in enumerate(sel):
    single[i] = run_region(tiles[i], "single")
    if k % 50 == 0:
        print("single", k, file=sys.stderr)
recs = sum(len(v) for v in single.values())
print("records from single-tile calls:", recs)

for mode in ("nonadjacent", "adjacent"):
    if mode == "nonadjacent":
        classes = [[i for i in sel if i % 2 == 0], [i for i in sel if i % 2 == 1]]
    else:
        classes = [sel]
    diff_tiles, diff_recs, outside_total, nb = [], 0, 0, 0
    for cl in classes:
        for b in range(0, len(cl), batch):
            tl = cl[b:b + batch]
            nb += 1
            lines = run_regions([tiles[i] for i in tl], "batch")
            by, outside = split(lines, tl)
            outside_total += outside
            for i in tl:
                if by[i] != single[i]:
                    diff_tiles.append(i)
                    if len(diff_tiles) <= 5: print("  %s tile %d %s batch %s..%s (%d tiles)" % (mode, i, tiles[i], tl[0], tl[-1], len(tl)))
                    for l in (single[i] if len(diff_tiles) <= 5 else []):
                        if l not in by[i]: print("    only single:", l[:160].rstrip())
                    for l in (by[i] if len(diff_tiles) <= 5 else []):
                        if l not in single[i]: print("    only batch: ", l[:160].rstrip())
                    diff_recs += abs(len(by[i]) - len(single[i])) + sum(1 for a, c in zip(by[i], single[i]) if a != c)
    print("%s: %d batches, %d tiles differ, ~%d records differ, %d records outside every tile" % (
        mode, nb, len(diff_tiles), diff_recs, outside_total))
    if diff_tiles:
        i = diff_tiles[0]
        print("  first differing tile", i, tiles[i])
