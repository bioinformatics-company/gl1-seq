"""Where each arm's calls differ from full recomputation's, and how many of those differences fall
in medically relevant genes (a BED, e.g. GIAB's stratification of medically relevant genes) and at
ClinVar sites (optional). Reads the VCFs a campaign keeps (`WORK/SAMPLE/UPDATE/*.vcf`); standard
library only. Downloads are data: run it with -I.

    python3 -I bench/v4/clinical.py WORK --bed GENES.bed[.gz] [--clinvar clinvar.vcf.gz]
        [--sample NA12878] [--out clinical.json]

A record is a call at (CHROM, POS, REF, ALT) with its genotype; a difference is a call only in full
recomputation's VCF (missing), only in the arm's (extra), or in both with another genotype. A
difference is in a gene when its position lies in a BED interval (the 4th column names the gene,
when there is one); it is at a ClinVar site when ClinVar has a record at (CHROM, POS, REF, ALT)
(CLNSIG as ClinVar gives it; "pathogenic" counts Pathogenic and Likely_pathogenic, alone or together).
"""
import argparse
import bisect
import gzip
import json
import os
import sys

ARMS = ("gl1seq", "gl1seq.stationary", "gl1seq.tie-free", "leviosam2", "crossmap_bam", "crossmap_vcf", "region_remap")


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def calls(path):
    """{(chrom, pos, ref, alt): genotype} of a VCF's first sample."""
    out = {}
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            gt = x[9].split(":", 1)[0] if len(x) > 9 else "."
            out[(x[0], int(x[1]), x[3], x[4])] = gt
    return out


def load_bed(path):
    """{chrom: (starts, ends, names)} sorted by start; 0-based half-open."""
    by = {}
    with opener(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            x = line.rstrip("\n").split("\t")
            by.setdefault(x[0], []).append((int(x[1]), int(x[2]), x[3] if len(x) > 3 else ""))
    out = {}
    for c, v in by.items():
        v.sort()
        # merge overlapping intervals, keeping every name
        m = []
        for s, e, n in v:
            if m and s <= m[-1][1]:
                m[-1] = (m[-1][0], max(m[-1][1], e), m[-1][2] | ({n} if n else set()))
            else:
                m.append((s, e, {n} if n else set()))
        out[c] = ([a for a, _, _ in m], [b for _, b, _ in m], [n for _, _, n in m])
    return out


def in_bed(bed, chrom, pos1):
    v = bed.get(chrom)
    if not v:
        return None
    k = bisect.bisect_right(v[0], pos1 - 1) - 1
    if k >= 0 and pos1 - 1 < v[1][k]:
        return v[2][k] or {"(unnamed)"}
    return None


def load_clinvar(path, keys):
    """CLNSIG of the ClinVar records at the given (chrom, pos, ref, alt) keys; ClinVar names
    chromosomes without "chr", so both spellings are tried."""
    want = {}
    for k in keys:
        c = k[0][3:] if k[0].startswith("chr") else k[0]
        want[(c, k[1], k[2], k[3])] = k
    out = {}
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.split("\t", 8)
            for alt in x[4].split(","):
                key = (x[0], int(x[1]), x[3], alt)
                if key in want:
                    sig = ""
                    for kv in x[7].split(";"):
                        if kv.startswith("CLNSIG="):
                            sig = kv[7:]
                    out[want[key]] = sig
    return out


def pathogenic(sig):
    s = sig.lower()
    return "pathogenic" in s and "conflicting" not in s and "benign" not in s


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("work")
    ap.add_argument("--bed", required=True)
    ap.add_argument("--clinvar")
    ap.add_argument("--sample", default="NA12878")
    ap.add_argument("--out")
    a = ap.parse_args()
    bed = load_bed(a.bed)
    base = os.path.join(a.work, a.sample)
    res = {"bed": a.bed, "clinvar": a.clinvar, "sample": a.sample, "updates": {}}
    diffs_all = {}
    for upd in sorted(os.listdir(base)):
        d = os.path.join(base, upd)
        full = os.path.join(d, "full.vcf")
        if not os.path.isdir(d) or "." in upd or not os.path.exists(full):
            continue                      # E1's updates only (not .pilot, .e6, .rep2, ...)
        F = calls(full)
        res["updates"][upd] = {"full_calls": len(F), "full_calls_in_genes": sum(1 for k in F if in_bed(bed, k[0], k[1])), "arms": {}}
        for arm in ARMS:
            p = os.path.join(d, arm + ".vcf")
            if not os.path.exists(p):
                continue
            A = calls(p)
            diff = []
            for k, g in F.items():
                if k not in A:
                    diff.append((k, "missing"))
                elif A[k] != g:
                    diff.append((k, "genotype"))
            for k in A:
                if k not in F:
                    diff.append((k, "extra"))
            genes, kinds, in_genes = {}, {"missing": 0, "extra": 0, "genotype": 0}, {"missing": 0, "extra": 0, "genotype": 0}
            for k, kind in diff:
                kinds[kind] += 1
                g = in_bed(bed, k[0], k[1])
                if g:
                    in_genes[kind] += 1
                    for n in g:
                        genes[n] = genes.get(n, 0) + 1
            diffs_all[(upd, arm)] = diff
            res["updates"][upd]["arms"][arm] = {"differences": kinds, "in_genes": in_genes, "genes": len(genes),
                                                "top_genes": sorted(genes.items(), key=lambda kv: -kv[1])[:20]}
    if a.clinvar:
        keys = {k for v in diffs_all.values() for k, _ in v}
        cv = load_clinvar(a.clinvar, keys)
        for (upd, arm), v in diffs_all.items():
            hit = [(k, kind, cv[k]) for k, kind in v if k in cv]
            r = res["updates"][upd]["arms"][arm]
            r["clinvar_sites"] = len(hit)
            r["clinvar_pathogenic"] = [{"site": "%s:%d %s>%s" % k, "difference": kind, "clnsig": s}
                                       for k, kind, s in hit if pathogenic(s)][:50]
    text = json.dumps(res, indent=1)
    if a.out:
        with open(a.out, "w") as f:
            f.write(text)
    # a short table
    print("| update | arm | differences (missing / extra / genotype) | in genes | genes | ClinVar sites | pathogenic |")
    print("|---|---|---|---|---|---|---|")
    for upd, u in res["updates"].items():
        for arm, r in u["arms"].items():
            k, g = r["differences"], r["in_genes"]
            print("| %s | %s | %d (%d / %d / %d) | %d | %d | %s | %s |" % (
                upd, arm, sum(k.values()), k["missing"], k["extra"], k["genotype"], sum(g.values()), r["genes"],
                r.get("clinvar_sites", "–"), len(r["clinvar_pathogenic"]) if "clinvar_pathogenic" in r else "–"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
