"""Synthetic inputs for the genome tests: a reference with N runs and soft-masked runs, and a phased
VCF whose genotypes exercise every case of gl1seq.genome.vcf, plus a naive haplotype builder that
applies alleles as written (no trimming or normalization) to check the deltas against."""
import os
import random


def synthetic(d: str, seed: int = 11) -> dict:
    """Writes ref.fa and g.vcf (samples A and B) in `d`; returns {"refs": {...}, "rows": [...]}."""
    R = random.Random(seed)

    def seq(n):
        s = "".join(R.choice("ACGT") for _ in range(n))
        s = s[:9000] + "N" * 500 + s[9500:]
        return s[:30000] + s[30000:41000].lower() + s[41000:]

    refs = {"chr1": seq(120_000), "chrX": seq(70_000)}
    with open(os.path.join(d, "ref.fa"), "w") as f:
        for k, v in refs.items():
            f.write(">%s synthetic\n" % k)
            for i in range(0, len(v), 70):
                f.write(v[i:i + 70] + "\n")
    rows = []
    for c in refs:
        for p in sorted(R.sample(range(200, len(refs[c]) - 200), 60)):
            r = refs[c][p - 1].upper()
            if r == "N":
                continue
            rows.append((c, p, r, R.choice([x for x in "ACGT" if x != r]), "PASS", R.choice(["0|1", "1|0", "1|1", "0/1"])))
    big = "".join(R.choice("ACGT") for _ in range(4500))
    up = lambda c, p, n=1: refs[c][p - 1:p - 1 + n].upper()
    rows.append(("chr1", 50000, up("chr1", 50000), up("chr1", 50000) + big, "PASS", "1|0"))        # by reference
    rows.append(("chr1", 60000, up("chr1", 60000, 8), up("chr1", 60000), "PASS", "0|1"))          # deletion of 7
    rows.append(("chr1", 64000, up("chr1", 64000), up("chr1", 64000) + "TTAGGG", "PASS", "1|1"))  # insertion
    rows.append(("chr1", 70000, up("chr1", 70000), "<DEL>", "PASS", "1|1"))                       # symbolic
    rows.append(("chr1", 80000, up("chr1", 80000), "A" if up("chr1", 80000) != "A" else "C", "LowQual", "1|1"))
    rows.append(("chr1", 90000, up("chr1", 90000, 3), up("chr1", 90000), "PASS", "1|1"))          # deletion of 2 ...
    rows.append(("chr1", 90001, up("chr1", 90001), "A" if up("chr1", 90001) != "A" else "C", "PASS", "1|1"))  # ... overlapped
    rows.append(("chr1", 95000, "N" if up("chr1", 95000) != "N" else "A", "G", "PASS", "1|1"))  # REF mismatch
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(os.path.join(d, "g.vcf"), "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n")
        for c, p, r, a, flt, gt in rows:
            gb = "1" if c == "chrX" else {"0|1": "1|1", "1|0": "0|1", "1|1": "0|0", "0/1": "1|0"}[gt]
            f.write("%s\t%d\t.\t%s\t%s\t50\t%s\t.\tGT\t%s\t%s\n" % (c, p, r, a, flt, gt, gb))
    return {"refs": refs, "rows": rows}


def naive_haplotype(ref: str, rows, chrom: str, sample_col: int, hap: int) -> str:
    """The haplotype from the VCF rows as written: PASS records, non-symbolic, REF equal to the
    reference, alleles applied from the right so positions stay valid, a record skipped when its
    REF span overlaps one already applied (rows of one chromosome, ascending)."""
    out = ref.upper()
    applied = []
    for c, p, r, a, flt, gt in rows:
        if c != chrom or flt != "PASS" or a.startswith("<"):
            continue
        g = gt if sample_col == 0 else ("1" if c == "chrX" else {"0|1": "1|1", "1|0": "0|1", "1|1": "0|0", "0/1": "1|0"}[gt])
        al = g.replace("|", "/").split("/")
        if hap > len(al) or al[hap - 1] != "1":
            continue
        if out[p - 1:p - 1 + len(r)] != r.upper():
            continue
        if applied and p - 1 < applied[-1][1]:
            continue
        applied.append((p - 1, p - 1 + len(r), a))
    for s, e, a in reversed(applied):
        out = out[:s] + a + out[e:]
    return out
