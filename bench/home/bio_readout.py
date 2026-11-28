"""The biological readout of the whole-genome runs: what a reference correction changes in the calls.
Reuse and full reprocessing give the same calls, so this measures the correction itself; the reuse
runs measure exactness, time and memory.

With a benchmark (GIAB HG001 v4.2.1 for NA12878, or any truth VCF with its BED): the allele-level
recall and precision of each call set within the benchmark regions, genome-wide and in the partner
regions of the masked false duplications. Without one (most samples of a cohort): the calls of each
set in those regions, and what each set gains and loses against the first. The partner regions are
where the masked sequence's true copies lie: 1-kb pieces of each masked interval, taken from the
original reference, are mapped to the corrected reference (in which the false copies are N) with
minimap2 -x asm5, and hits with at least 95% identity over at least 900 bases are kept and merged
within 10 kb. With --genes (a GTF such as GENCODE's), the genes overlapping the partner regions are
named, each with its counts in the partner regions (within the benchmark when there is one).

Variants are compared as (sequence, position, REF, ALT) after trimming shared bases and left-aligning
indels in the reference the calls were made on (vt-style); calls below QUAL 20 are left out. Only
updates that keep coordinates are compared with a truth set written on the original reference.

Usage: python3 -I bio_readout.py [--truth T.vcf.gz --bed T.bed] --old-ref old.fa --new-ref new.fa
          --masks duplicated.bed --minimap2 PATH [--genes G.gtf.gz] [--threads 8] [--min-qual 20]
          [--work DIR] --calls LABEL=REF_KIND:VCF ... -o OUT.json
       REF_KIND is old or new: the reference the calls were made on (for left-alignment)."""
import argparse
import bisect
import gzip
import json
import os
import subprocess
import sys
import time

CHUNK, MIN_LEN, MIN_IDENT, MERGE_GAP = 1000, 900, 0.95, 10_000


# ----------------------------------------------------------------------------- sequences
def read_fai(fa):
    """{name: (length, offset, bases per line, bytes per line)} from FASTA.fai (samtools faidx)."""
    out = {}
    with open(fa + ".fai") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 5:
                out[c[0]] = (int(c[1]), int(c[2]), int(c[3]), int(c[4]))
    return out


def make_fai(fa):
    """A .fai for a FASTA whose lines within each sequence have one length (as samtools faidx)."""
    rows, name, length, off, lb, lw = [], None, 0, 0, 0, 0
    with open(fa, "rb") as f:
        pos = 0
        for line in f:
            n = len(line)
            if line.startswith(b">"):
                if name is not None:
                    rows.append((name, length, off, lb, lw))
                name = line[1:].split()[0].decode()
                length, off, lb, lw = 0, pos + n, 0, 0
            else:
                b = len(line.rstrip(b"\r\n"))
                if lb == 0:
                    lb, lw = b, n
                length += b
            pos += n
        if name is not None:
            rows.append((name, length, off, lb, lw))
    with open(fa + ".fai", "w") as f:
        f.writelines("%s\t%d\t%d\t%d\t%d\n" % r for r in rows)


def read_seq(fa, fai, name, a=0, b=None):
    """Bases [a, b) of a sequence, upper case, through the .fai index."""
    length, off, lb, lw = fai[name]
    b = length if b is None else min(b, length)
    if b <= a:
        return b""
    start = off + (a // lb) * lw + a % lb
    end = off + ((b - 1) // lb) * lw + (b - 1) % lb + 1
    with open(fa, "rb") as f:
        f.seek(start)
        raw = f.read(end - start)
    return raw.replace(b"\n", b"").replace(b"\r", b"").upper()


class Genome:
    """One sequence of a FASTA in memory at a time (a human chromosome is at most ~250 MB)."""

    def __init__(self, fa):
        if not os.path.exists(fa + ".fai"):
            make_fai(fa)
        self.fa, self.fai, self.name, self.seq = fa, read_fai(fa), None, b""

    def get(self, name):
        if name != self.name:
            self.name = name
            self.seq = read_seq(self.fa, self.fai, name) if name in self.fai else b""
        return self.seq


# ----------------------------------------------------------------------------- intervals
def merge(iv, gap=0):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + gap:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def read_bed(path):
    out = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c = line.split()                         # tabs or spaces: FixItFelix's BED files use spaces
            out.setdefault(c[0], []).append((int(c[1]), int(c[2])))
    return {k: merge(v) for k, v in out.items()}


def inside(ivs, p):
    i = bisect.bisect_right(ivs, (p, 1 << 62)) - 1
    return i >= 0 and ivs[i][0] <= p < ivs[i][1]


def intersect(a, b):
    out, j = [], 0
    for x, y in a:
        while j < len(b) and b[j][1] <= x:
            j += 1
        k = j
        while k < len(b) and b[k][0] < y:
            lo, hi = max(x, b[k][0]), min(y, b[k][1])
            if lo < hi:
                out.append((lo, hi))
            k += 1
    return out


def total(ivs):
    return sum(b - a for v in ivs.values() for a, b in v)


def read_genes(path):
    """{sequence: sorted [(start, end, name, type)]} of a GTF's gene records (0-based, end-exclusive)."""
    out = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "gene":
                continue
            attrs = {}
            for part in c[8].split(";"):
                kv = part.strip().split(" ", 1)
                if len(kv) == 2:
                    attrs[kv[0]] = kv[1].strip('"')
            name = attrs.get("gene_name") or attrs.get("gene_id", "?")
            out.setdefault(c[0], []).append((int(c[3]) - 1, int(c[4]), name, attrs.get("gene_type", "")))
    return {k: sorted(v) for k, v in out.items()}


# ----------------------------------------------------------------------------- partner regions
def partner_regions(old_fa, new_fa, masks, minimap2, threads, work):
    """Where the masked intervals' true copies lie in the corrected reference (module docstring)."""
    old = Genome(old_fa)
    chunks = os.path.join(work, "mask_pieces.fa")
    n = 0
    with open(chunks, "w") as f:
        for name, ivs in sorted(masks.items()):
            if name not in old.fai:
                continue
            for a, b in ivs:
                for x in range(a, b, CHUNK):
                    s = read_seq(old_fa, old.fai, name, x, min(b, x + CHUNK))
                    if len(s) >= MIN_LEN and s.count(b"N") <= len(s) // 10:
                        f.write(">%s:%d-%d\n%s\n" % (name, a, b, s.decode()))
                        n += 1
    paf = os.path.join(work, "mask_pieces.paf")
    with open(paf, "w") as out:
        subprocess.run([minimap2, "-x", "asm5", "-c", "--secondary=yes", "-N", "20", "-t", str(threads), new_fa, chunks],
                       stdout=out, stderr=subprocess.DEVNULL, check=True)
    hits, sources = {}, {}
    with open(paf) as f:
        for line in f:
            c = line.split("\t")
            matches, alen = int(c[9]), int(c[10])
            if alen < MIN_LEN or matches < MIN_IDENT * alen:
                continue
            t, ts, te = c[5], int(c[7]), int(c[8])
            hits.setdefault(t, []).append((ts, te))
            sources.setdefault(t, set()).add(c[0].split(":")[0] + ":" + c[0].split(":")[1])
    return {t: merge(v, MERGE_GAP) for t, v in hits.items()}, n, {t: sorted(s) for t, s in sources.items()}


# ----------------------------------------------------------------------------- variants
def normalize(seq, pos, ref, alt):
    """Trim shared suffix and prefix, then left-align an indel in `seq` (0-based pos)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if len(ref) != len(alt) and min(len(ref), len(alt)) == 1 and ref[0] == alt[0]:
        while pos > 0 and ref[-1] == alt[-1]:
            prev = chr(seq[pos - 1]) if pos - 1 < len(seq) else "N"
            if prev not in "ACGT":
                break
            ref, alt, pos = prev + ref[:-1], prev + alt[:-1], pos - 1
    return pos, ref, alt


def variants(vcf, genome, min_qual=None, truth=False):
    """{sequence: set((pos, ref, alt))}: every called (QUAL >= min_qual) or, for a truth set, every
    genotyped non-reference allele, normalized."""
    out = {}
    op = gzip.open if vcf.endswith((".gz", ".bgz")) else open
    with op(vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 5:
                continue
            if min_qual is not None and c[5] != "." and float(c[5]) < min_qual:
                continue
            alts = c[4].split(",")
            if truth and len(c) > 9:
                gt = c[9].split(":")[0].replace("|", "/").split("/")
                alts = [alts[int(g) - 1] for g in set(gt) if g not in ("0", ".") and int(g) <= len(alts)]
            seq = genome.get(c[0])
            s = out.setdefault(c[0], set())
            for alt in alts:
                if alt in ("<*>", "*", ".") or alt.startswith("<"):
                    continue
                s.add(normalize(seq, int(c[1]) - 1, c[3].upper(), alt.upper()))
    return out


def within(vs, regions, name):
    ivs = regions.get(name)
    if not ivs:
        return set()
    return {v for v in vs.get(name, ()) if inside(ivs, v[0])}


def evaluate(calls, truth, regions):
    """Allele-level counts and rates within `regions` ({sequence: merged intervals})."""
    tp = fn = fp = 0
    for name in regions:
        t, c = within(truth, regions, name), within(calls, regions, name)
        tp += len(t & c)
        fn += len(t - c)
        fp += len(c - t)
    return {"truth": tp + fn, "tp": tp, "fn": fn, "fp": fp, "recall": tp / max(1, tp + fn),
            "precision": tp / max(1, tp + fp), "bases": total(regions)}


def count(calls, regions, first=None):
    """Calls within `regions`, and against the first call set: gained, lost and shared."""
    n = gained = lost = shared = 0
    for name in regions:
        c = within(calls, regions, name)
        n += len(c)
        if first is not None:
            f = within(first, regions, name)
            gained += len(c - f)
            lost += len(f - c)
            shared += len(c & f)
    out = {"calls": n, "bases": total(regions)}
    if first is not None:
        out.update({"gained": gained, "lost": lost, "shared": shared})
    return out


def gene_regions(genes, partners, bench):
    """{gene label: {sequence: intervals}}: each gene's overlap with the partner regions (and the
    benchmark, when there is one), for the genes that overlap them."""
    out, info = {}, {}
    for name, ivs in partners.items():
        for a, b, gname, gtype in genes.get(name, ()):
            ov = intersect(ivs, [(a, b)])
            if bench is not None:
                ov = intersect(ov, bench.get(name, []))
            if not ov:
                continue
            label = "%s (%s:%d-%d)" % (gname, name, a + 1, b)
            out[label] = {name: merge(ov)}
            info[label] = {"gene": gname, "type": gtype, "sequence": name, "start": a, "end": b,
                           "overlap_bases": sum(y - x for x, y in ov)}
    return out, info


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--truth")
    ap.add_argument("--bed")
    ap.add_argument("--old-ref", required=True)
    ap.add_argument("--new-ref", required=True)
    ap.add_argument("--masks", required=True, help="the masked intervals (FixItFelix's duplicated.bed)")
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--genes", help="a GTF (gene records) to name the genes in the partner regions")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--min-qual", type=float, default=20.0)
    ap.add_argument("--work", default=None)
    ap.add_argument("--calls", action="append", required=True, metavar="LABEL=REF_KIND:VCF")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    if bool(a.truth) != bool(a.bed):
        ap.error("--truth and --bed go together")
    t0 = time.perf_counter()
    work = a.work or os.path.dirname(os.path.abspath(a.out))
    os.makedirs(work, exist_ok=True)
    masks = read_bed(a.masks)
    partners, pieces, sources = partner_regions(a.old_ref, a.new_ref, masks, a.minimap2, a.threads, work)
    old_g, new_g = Genome(a.old_ref), Genome(a.new_ref)
    bench = read_bed(a.bed) if a.bed else None
    if bench is not None:
        regions = {"benchmark": bench,
                   "partner regions": {k: intersect(v, bench.get(k, [])) for k, v in partners.items()},
                   "masked intervals": {k: intersect(v, bench.get(k, [])) for k, v in masks.items()}}
    else:
        regions = {"genome": {k: [(0, v[0])] for k, v in old_g.fai.items()},
                   "partner regions": partners, "masked intervals": masks}
    genes, ginfo = {}, {}
    if a.genes:
        genes, ginfo = gene_regions(read_genes(a.genes), partners, bench)
    res = {"truth": a.truth, "benchmark_bed": a.bed, "masks": a.masks, "mask_bases": total(masks),
           "mask_pieces_mapped": pieces, "partner_regions": {k: v for k, v in partners.items()},
           "partner_bases": total(partners), "partner_sources": sources, "min_qual": a.min_qual,
           "genes": ginfo, "calls": {}}
    truth = variants(a.truth, old_g, truth=True) if a.truth else None
    first = None
    for spec in a.calls:
        label, _, rest = spec.partition("=")
        kind, _, vcf = rest.partition(":")
        calls = variants(vcf, old_g if kind == "old" else new_g, a.min_qual)
        if truth is not None:
            row = {k: evaluate(calls, truth, v) for k, v in regions.items()}
            row["genes"] = {g: evaluate(calls, truth, v) for g, v in genes.items()}
        else:
            row = {k: count(calls, v, first) for k, v in regions.items()}
            row["genes"] = {g: count(calls, v, first) for g, v in genes.items()}
        res["calls"][label] = {"vcf": vcf, "reference": kind, **row}
        if first is None:
            first = calls
        print(label, json.dumps({k: {x: round(y, 4) if isinstance(y, float) else y for x, y in v.items()}
                                 for k, v in row.items() if k != "genes"}), flush=True)
    res["seconds"] = time.perf_counter() - t0
    with open(a.out + ".tmp", "w") as f:
        json.dump(res, f, indent=1)
    os.replace(a.out + ".tmp", a.out)
    print("wrote", a.out)


if __name__ == "__main__":
    sys.exit(main())
