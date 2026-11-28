"""B20: reads, an established aligner and caller, three arms, and certified reuse of their results.

The 3.2 review asked for a reference-correction experiment with established tools, three arms
(original reference, ordinary corrected reference, the same corrected reference delivered with
gl1-seq certificates), several difficult loci, and the measurable value of verification and reuse:
verification cost, transfer, safe reuse, detection of mismatched inputs, reproducibility across
implementations.

Correction: the five GRCh38 chr21 p-arm segments that are false duplications of q-arm loci (the
GRC exclusion set masks five chr21 regions; Wagner et al. 2022 report that the extra copies of CBS,
U2AF1, CRYAA and KCNE1 do not occur in HG002), replaced by N at unchanged coordinates (B19
MASKS21: the three GRC-flagged intervals and the two that bench/b21_atlas.py finds from CHM13).

Reads: 150-bp pairs simulated with wgsim (Li 2011; -e 0.002, no added mutations) from two HG002
chr21 haplotypes, made by applying HG002's benchmark variants to the corrected sequence: the CMRG
v1.00 records inside the CMRG regions and the GIAB v4.2 records elsewhere (each benchmark's VCF
holds only its own regions), phased genotypes on their haplotype, unphased heterozygous ones at
random. HG002 has one copy of each locus, so no read comes from the false copies. Variants outside
both benchmarks are absent from the simulated genome, so calls are scored inside the benchmark
regions only. Simulated reads are a limitation of this environment (no real WGS reads of chr21 at
depth are reachable from it); what the reads exercise is the reference, which is real.

Pipeline: minimap2 2.28 -ax sr; samtools sort/index and bcftools mpileup -a AD,DP | call -mv
(pysam 0.24.1 builds); a second calling run with -q 20 (minimum mapping quality, as GATK's default
read filter) for the truth comparison. Truth: GIAB HG002 v4.2 benchmark (its BED) and the CMRG
v1.00 small-variant benchmark (its BED); alleles matched after trimming and left-alignment
(genotypes not compared).

Arms:
  original    GRCh38 chr21
  ordinary    GRCh38 chr21 with the five intervals masked by the recipient from a BED
  certified   GRCh38 chr21's id plus a compact certificate: the recipient verifies it and builds
              the corrected sequence from its own copy of GRCh38 (certify.materialize)

Certified reuse (THEORY §14): (1) alignments: a read pair is reused when none of its canonical
21-mers is touched or occurs within 2 kb of a seam (minimap2 sr seeds with k = 21, w = 11
minimizers used when they occur at most 1,000 times, or 5,000 in its second round; chains within
100 bp, pairs within 800 bp); the others are remapped. The merged alignments must equal full
remapping record for record. (2) calls: positions farther than 1 kb from every record that changed
and from every changed reference base keep their calls; bcftools reruns on the rest only (widened
by a 2-kb guard band it computes but does not keep: restricted to a region, bcftools computes some
records within a few hundred bases of the region's start differently). The merged calls must equal
full recalling line for line, in every field; agreement without bcftools' five Mann-Whitney
z-score annotations, once suspected of depending on earlier sites, is reported too (b20_timing.py
probes start-position dependence directly). An unequal record or line is a soundness failure of
the declared semantics and is reported, not hidden.

Fault injection (deliberate, separate from naturally occurring mistakes, whose rate this does not
estimate): a recipient copy of GRCh38 with one substituted base; masking intervals applied off by
one; reuse decided from the wrong change list (the U2AF1-only certificate).

Run: B19 environment plus B20_TOOLS=<dir with bin/minimap2, bin/wgsim> B20_PYSAM=<dir with pysam>
     B20_BED38, B20_CMRG, B20_CMRG_BED; optionally B20_GO (gsq-id binary) and B20_CPP (gsq_id)
     python3 -I b20_reads.py [coverage]
"""
import bisect
import gzip
import itertools
import json
import os
import random
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, save  # noqa: E402

from gl1seq import DNA, build  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as CE  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import render  # noqa: E402
from gl1seq.interop import sha512t24u  # noqa: E402

import b19_reuse as B19  # noqa: E402

TOOLS = os.environ.get("B20_TOOLS", "")
WORK = os.path.join(os.environ.get("B19_WORK", "/tmp"), "b20")
# q-arm partners of the five p-arm false copies (bench/b21_atlas.py; 1-kb boundaries, widened to
# the 10-kb scan), the genes whose reads the false copies capture
PARTNERS = {"partner of copy 1 (5.01-5.17 Mb)": (44_096_000, 44_250_000),
            "partner of copy 2 (5.97-6.16 Mb)": (43_377_000, 43_572_000),
            "partner of copy 3 (6.43-6.58 Mb)": (43_036_000, 43_190_000),
            "partner of copy 4 (6.79-6.93 Mb)": (13_654_000, 13_800_000),
            "partner of copy 5 (7.74-7.87 Mb)": (34_370_000, 34_500_000)}
PAD_CALLS = 1000
GUARD_CALLS = 2000

CALL_PY = r'''
import sys
import pysam
from pysam import bcftools
mode = sys.argv[1]
if mode == "bam":
    pysam.sort("-o", sys.argv[3], sys.argv[2], catch_stdout=False)
    pysam.index(sys.argv[3])
elif mode == "faidx":
    pysam.faidx(sys.argv[2])
elif mode == "call":
    ref, bam, out = sys.argv[2:5]
    extra = sys.argv[5:]
    if "--sample" in extra:          # name the sample (not after the BAM file), so that old and new calls agree
        i = extra.index("--sample")
        if any(c.isspace() for c in bam + extra[i + 1]):
            sys.exit("bcftools' read-group file splits on white space: %r, %r" % (bam, extra[i + 1]))
        with open(out + ".rg.txt", "w") as f:
            f.write("* %s %s\n" % (bam, extra[i + 1]))
        extra = extra[:i] + extra[i + 2:] + ["-G", out + ".rg.txt"]
    bcftools.mpileup("-f", ref, "-a", "AD,DP", *extra, "-Ob", "-o", out + ".bcf", bam, catch_stdout=False)
    bcftools.call("-mv", "-Ov", "-o", out, out + ".bcf", catch_stdout=False)
'''
SAMPLE = "SIM"                       # B20's simulated read set, as its VCFs name it


def run(args, out=None, env=None):
    t0 = time.perf_counter()
    with open(out, "w") if out else open(os.devnull, "w") as f:
        subprocess.run(args, check=True, stdout=f, stderr=subprocess.DEVNULL, env=env)
    return time.perf_counter() - t0


def pysam_run(*args):
    env = dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])
    t0 = time.perf_counter()
    subprocess.run([sys.executable, "-c", CALL_PY] + list(args), check=True, env=env,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return time.perf_counter() - t0


def write_fasta(path, records):
    with open(path, "w") as f:
        for name, codes in records:
            txt = render(codes, DNA)
            f.write(">%s\n" % name)
            for i in range(0, len(txt), 80):
                f.write(txt[i:i + 80] + "\n")


def masked(codes, intervals):
    b = bytearray(codes)
    for a, e in intervals:
        b[a:e] = bytes([15]) * (e - a)
    return bytes(b)


def truth_rows(vcf, bed=None, exclude=None, chrom="chr21"):
    """Genotyped records (0-based position, ref, alts, genotype, phased) of a truth VCF, optionally
    only inside `bed` and outside `exclude` (merged interval lists)."""
    op = gzip.open if vcf.endswith(".gz") else open
    rows = []
    with op(vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if c[0] != chrom:
                continue
            pos = int(c[1]) - 1
            if (bed is not None and not in_ivs(bed, pos)) or (exclude is not None and in_ivs(exclude, pos)):
                continue
            gt = c[9].split(":")[0]
            al = gt.replace("|", "/").split("/")
            if len(al) != 2 or "." in al:
                continue
            rows.append((pos, c[3].upper(), [None] + [x.upper() for x in c[4].split(",")], [int(x) for x in al],
                         "|" in gt))
    return rows


def haplotypes(codes, rows, seed=20):
    """Two haplotypes: the records applied to `codes` (phased genotypes on their haplotype,
    unphased heterozygous ones at random; overlapping records after the first are skipped)."""
    rng = random.Random(seed)
    haps = [bytearray(), bytearray()]
    last = [0, 0]
    applied = [0, 0]
    code = {"A": 1, "C": 2, "G": 4, "T": 8}
    rows = sorted(rows, key=lambda r: r[0])
    gts = []
    for pos, ref, alts, a, phased in rows:
        if not phased and a[0] != a[1] and rng.random() < 0.5:
            a = a[::-1]
        gts.append(a)
    for h in (0, 1):
        for (pos, ref, alts, _, _), a in zip(rows, gts):
            if a[h] == 0:
                continue
            alt = alts[a[h]]
            if pos < last[h] or bytes(codes[pos:pos + len(ref)]) != bytes(code.get(x, 15) for x in ref) or \
                    any(x not in code for x in alt):
                continue
            haps[h].extend(codes[last[h]:pos])
            haps[h].extend(bytes(code[x] for x in alt))
            last[h] = pos + len(ref)
            applied[h] += 1
        haps[h].extend(codes[last[h]:])
    return [bytes(h) for h in haps], applied, len(rows)


def read_fastq_pairs(p1, p2):
    names, seqs1, seqs2 = [], [], []
    with open(p1) as f1, open(p2) as f2:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().strip()
            f1.readline()
            f1.readline()
            f2.readline()
            s2 = f2.readline().strip()
            f2.readline()
            f2.readline()
            names.append(h1[1:].split()[0].rsplit("/", 1)[0])
            seqs1.append(s1.encode())
            seqs2.append(s2.encode())
    return names, seqs1, seqs2


def subset_fastq(src1, src2, keep, dst1, dst2):
    with open(src1) as a, open(src2) as b, open(dst1, "w") as c, open(dst2, "w") as d:
        i = 0
        while True:
            r1 = [a.readline() for _ in range(4)]
            if not r1[0]:
                break
            r2 = [b.readline() for _ in range(4)]
            if keep[i]:
                c.writelines(r1)
                d.writelines(r2)
            i += 1


def sam_groups(path):
    """(read name, [record lines]) in file order: minimap2 writes a pair's records together, in
    input order."""
    name, lines = None, []
    with open(path) as f:
        for line in f:
            if line[0] == "@":
                continue
            q = line[:line.index("\t")]
            if q != name:
                if name is not None:
                    yield name, lines
                name, lines = q, []
            lines.append(line)
    if name is not None:
        yield name, lines


def sam_header(path):
    out = []
    with open(path) as f:
        for line in f:
            if line[0] != "@":
                break
            out.append(line)
    return out


def spans(lines):
    """Reference spans [start, end) of the mapped records."""
    out = []
    for line in lines:
        c = line.split("\t", 6)
        if int(c[1]) & 4:
            continue
        pos, cig, ln, num = int(c[3]) - 1, c[5], 0, 0
        for ch in cig:
            if ch.isdigit():
                num = num * 10 + ord(ch) - 48
            else:
                if ch in "MDN=X":
                    ln += num
                num = 0
        out.append((pos, pos + max(1, ln)))
    return out


def merge_intervals(iv, lo=0, hi=1 << 62):
    out = []
    for a, b in sorted((max(lo, a), min(hi, b)) for a, b in iv if min(hi, b) > max(lo, a)):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def in_ivs(iv, pos):
    i = bisect.bisect_right(iv, (pos, 1 << 62)) - 1
    return i >= 0 and iv[i][0] <= pos < iv[i][1]


Z_SCORES = ("BQBZ", "MQBZ", "MQSBZ", "RPBZ", "SCBZ")


def drop_z(line):
    """A VCF record without bcftools' Mann-Whitney z-score annotations (for the secondary comparison)."""
    c = line.split("\t")
    c[7] = ";".join(x for x in c[7].split(";") if x.split("=", 1)[0] not in Z_SCORES)
    return "\t".join(c)


def vcf_body(path):
    with open(path) as f:
        return [line for line in f if not line.startswith("#")]


def normalize_variant(codes, pos, ref, alt):
    """Trim shared suffix/prefix and left-align indels in the reference (vt-style)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if len(ref) != len(alt) and min(len(ref), len(alt)) == 1 and ref[0] == alt[0]:
        code = {1: "A", 2: "C", 4: "G", 8: "T"}
        while pos > 0 and ref[-1] == alt[-1]:
            prev = code.get(codes[pos - 1], "N")
            if prev == "N":
                break
            ref, alt, pos = prev + ref[:-1], prev + alt[:-1], pos - 1
    return (pos, ref, alt)


def norm_calls(lines, codes, min_qual=20.0):
    out = set()
    for line in lines:
        c = line.split("\t")
        if c[5] != "." and float(c[5]) < min_qual:
            continue
        for alt in c[4].split(","):
            if alt != "<*>":
                out.add(normalize_variant(codes, int(c[1]) - 1, c[3].upper(), alt.upper()))
    return out


def truth_set(vcf, codes, chrom="chr21"):
    out = set()
    op = gzip.open if vcf.endswith(".gz") else open
    with op(vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t")
            if c[0] != chrom:
                continue
            gt = c[9].split(":")[0].replace("|", "/").split("/")
            alts = c[4].split(",")
            for g in set(gt):
                if g not in ("0", "."):
                    out.add(normalize_variant(codes, int(c[1]) - 1, c[3].upper(), alts[int(g) - 1].upper()))
    return out


def read_bed(path, chrom="chr21"):
    iv = []
    with open(path) as f:
        for line in f:
            c = line.split("\t")
            if c[0] == chrom:
                iv.append((int(c[1]), int(c[2])))
    return merge_intervals(iv)


def evaluate(calls, truth, bed, regions):
    """Allele-level comparison inside the benchmark regions, overall and per region."""
    tv = {v for v in truth if in_ivs(bed, v[0])}
    cv = {v for v in calls if in_ivs(bed, v[0])}
    tp = len(tv & cv)
    res = {"truth": len(tv), "tp": tp, "fn": len(tv) - tp, "fp": len(cv - tv),
           "recall": tp / max(1, len(tv)), "precision": tp / max(1, len(cv))}
    per = {}
    for name, (a, b) in regions.items():
        t = {v for v in tv if a <= v[0] < b}
        c = {v for v in cv if a <= v[0] < b}
        if t or c:
            per[name] = {"truth": len(t), "tp": len(t & c), "fp": len(c - t)}
    res["regions"] = per
    return res


def mapq_by_region(sam, regions):
    out = {g: [0, 0] for g in regions}
    items = sorted(regions.items(), key=lambda x: x[1])
    starts = [r[0] for _, r in items]
    with open(sam) as f:
        for line in f:
            if line[0] == "@":
                continue
            c = line.split("\t", 6)
            if int(c[1]) & 0x904:          # unmapped, secondary, supplementary
                continue
            p = int(c[3]) - 1
            i = bisect.bisect_right(starts, p) - 1
            while i >= 0:
                g, (a, b) = items[i]
                if a <= p < b:
                    out[g][0] += 1
                    out[g][1] += int(c[4]) >= 20
                if p - a > 1_000_000:
                    break
                i -= 1
    return {g: {"reads": v[0], "mapq_ge20": v[1]} for g, v in out.items()}


def gene_windows(recs, intervals):
    """Genes whose CDS overlaps any of the intervals, as {gene: (start - 2 kb, end + 2 kb)}."""
    spans_ = {}
    for r in recs.values():
        a, b = min(s for s, e in r["cds"]), max(e for s, e in r["cds"])
        if any(a < y and x < b for x, y in intervals):
            lo, hi = spans_.get(r["gene"], (a, b))
            spans_[r["gene"]] = (min(lo, a), max(hi, b))
    return {g: (a - 2000, b + 2000) for g, (a, b) in spans_.items()}


def stage(path, fn):
    """Run fn unless `path` exists (expensive steps survive a restart); returns seconds or None."""
    if os.path.exists(path):
        return None
    return fn()


def main():
    cov = float(sys.argv[1]) if len(sys.argv) > 1 else 15.0
    os.makedirs(WORK, exist_ok=True)
    mm2 = os.path.join(TOOLS, "bin", "minimap2")
    wgsim = os.path.join(TOOLS, "bin", "wgsim")
    J = lambda *p: os.path.join(WORK, *p)          # noqa: E731
    res = {"coverage": cov, "tools": {"minimap2": subprocess.run([mm2, "--version"], capture_output=True,
                                                                text=True).stdout.strip()}}
    env = dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])
    res["tools"]["pysam"] = subprocess.run([sys.executable, "-c", "import pysam; print(pysam.__version__)"],
                                           capture_output=True, text=True, env=env).stdout.strip()

    # ------------------------------------------------------------------ the correction, three ways
    old = B19.Ref.from_fasta("GRCh38 chr21", CHR21)
    T = S.Tree.of(old.tree)
    masks = B19.MASKS21

    def mask_pieces(intervals):
        pieces, pos = [], 0
        for a, b in intervals:
            pieces += [S.Ref(T, pos, a), S.Lit(bytes([15]) * (b - a))]
            pos = b
        pieces.append(S.Ref(T, pos, old.n))
        return pieces

    ch, new, cert, cost = B19.certify_change(old, mask_pieces(masks))
    compact = BIN.encode_certificate_compact(cert)
    with open(J("correction.gsq"), "wb") as f:
        f.write(compact)
    res["change"] = cost
    res["ids"] = {"original": "0x" + old.tree.id.hex(), "corrected": "0x" + new.tree.id.hex()}
    # ordinary arm: a BED applied by the recipient (maskFastaFromBed semantics)
    bed_text = "".join("chr21\t%d\t%d\n" % (a, b) for a, b in masks)
    t0 = time.perf_counter()
    ordinary = masked(old.codes, masks)
    t_ordinary = time.perf_counter() - t0
    # certified arm: verify the certificate and build the output from the recipient's copy
    t0 = time.perf_counter()
    decoded = BIN.decode(compact)
    summary, certified = CE.materialize(decoded, [old.codes], input_ids=[old.tree.id])
    t_cert = time.perf_counter() - t0
    t0 = time.perf_counter()
    ok_rebuild = build(certified, DNA).id == new.tree.id
    t_rebuild = time.perf_counter() - t0
    t0 = time.perf_counter()
    d_old = sha512t24u(render(old.codes, DNA).encode())
    d_new = sha512t24u(render(ordinary, DNA).encode())
    t_digest = time.perf_counter() - t0
    res["arms"] = {
        "ordinary_equals_certified": ordinary == certified == new.codes,
        "certified_output_id_rebuilt": ok_rebuild,
        "transfer_bytes": {"bed": len(bed_text), "certificate_compact": len(compact),
                           "fasta_uncompressed": None, "fasta_gzip6": None, "twobit": (len(new.codes) + 3) // 4},
        "ordinary_apply_s": t_ordinary, "certified_verify_and_build_s": t_cert,
        "certified_rebuild_id_check_s": t_rebuild,
        "refget_digests": {"original": "SQ." + d_old, "corrected": "SQ." + d_new, "both_s": t_digest},
    }
    ref_fa, new_fa, cert_fa = J("R.fa"), J("R2.fa"), J("R2_certified.fa")
    if not os.path.exists(cert_fa):
        write_fasta(ref_fa, [("chr21", old.codes)])
        write_fasta(new_fa, [("chr21", ordinary)])
        write_fasta(cert_fa, [("chr21", certified)])
    with open(new_fa, "rb") as f:
        raw = f.read()
    res["arms"]["transfer_bytes"]["fasta_uncompressed"] = len(raw)
    res["arms"]["transfer_bytes"]["fasta_gzip6"] = len(gzip.compress(raw, 6))
    del raw
    # other implementations verify the same certificate and identify the built sequence
    res["implementations"] = {}
    for label, binpath, verify_args, id_args in (
            ("go", os.environ.get("B20_GO"), ["-verify-cert"], []),
            ("cpp", os.environ.get("B20_CPP"), ["--verify-cert"], [])):
        if not binpath or not os.path.exists(binpath):
            continue
        t0 = time.perf_counter()
        v = subprocess.run([binpath] + verify_args + [J("correction.gsq")], capture_output=True, text=True)
        t_v = time.perf_counter() - t0
        t0 = time.perf_counter()
        i = subprocess.run([binpath] + id_args + [cert_fa], capture_output=True, text=True)
        t_i = time.perf_counter() - t0
        res["implementations"][label] = {
            "verify_exit": v.returncode, "verify_out": v.stdout.strip()[:400],
            "verify_s": t_v, "output_id_in_verify": res["ids"]["corrected"][2:] in v.stdout,
            "fasta_id_matches": res["ids"]["corrected"][2:] in i.stdout, "id_s": t_i}
    print("arms", json.dumps(res["arms"]), json.dumps(res["implementations"])[:800], flush=True)

    # ------------------------------------------------------------------ reads
    # HG002: the CMRG v1.00 records inside the CMRG regions, the GIAB v4.2 records elsewhere (each
    # benchmark's VCF holds only its own regions, so both are needed for a genome both can score)
    cmrg_bed = read_bed(os.environ["B20_CMRG_BED"])
    rows_cmrg = truth_rows(os.environ["B20_CMRG"], bed=cmrg_bed)
    rows_giab = truth_rows(os.environ["B19_HG002_38"], exclude=cmrg_bed)
    haps, applied, rows = haplotypes(new.codes, rows_cmrg + rows_giab)
    res["haplotypes"] = {"truth_records": rows, "from_cmrg": len(rows_cmrg), "from_giab_v4.2": len(rows_giab),
                         "applied": applied}
    hap_fa = J("hg002_haps.fa")
    nonN = sum(len(h) - h.count(15) for h in haps)
    pairs = int(cov * nonN / 2 / 300)
    r1, r2 = J("reads_1.fq"), J("reads_2.fq")

    def simulate():
        write_fasta(hap_fa, [("hap1", haps[0]), ("hap2", haps[1])])
        return run([wgsim, "-S", "11", "-N", str(pairs), "-1", "150", "-2", "150", "-d", "400", "-s", "50",
                    "-e", "0.002", "-r", "0", "-R", "0", "-X", "0", hap_fa, r1, r2])
    res["wgsim_s"] = stage(r2, simulate)
    del haps
    res["read_pairs"] = pairs
    print("reads", pairs, flush=True)

    # ------------------------------------------------------------------ full mapping, three arms
    opts = ["-ax", "sr", "-t", "2", "--secondary=no"]
    samR, samR2, samC = J("R.sam"), J("R2.sam"), J("R2_certified.sam")
    res["map_s"] = {
        "original": stage(samR, lambda: run([mm2] + opts + [ref_fa, r1, r2], samR)),
        "ordinary": stage(samR2, lambda: run([mm2] + opts + [new_fa, r1, r2], samR2)),
        "certified": stage(samC, lambda: run([mm2] + opts + [cert_fa, r1, r2], samC))}
    same_records = all(a == b for a, b in itertools.zip_longest(sam_groups(samR2), sam_groups(samC)))
    res["arms"]["certified_alignments_identical"] = same_records
    print("mapped", res["map_s"], "certified == ordinary:", same_records, flush=True)
    recs = B19.AN.read_gtf(os.environ["B19_REFSEQ21_GTF"], "chr21")
    genes = gene_windows(recs, list(PARTNERS.values()))
    res["mapq"] = {label: mapq_by_region(sam, {**PARTNERS, **{"gene " + g: w for g, w in genes.items()}})
                   for label, sam in (("original", samR), ("ordinary", samR2))}
    bams = {}
    res["sort_s"] = {"certified": pysam_run("bam", samC, samC[:-4] + ".bam")}
    bams["certified"] = samC[:-4] + ".bam"
    os.remove(samC)

    # ------------------------------------------------------------------ certified reuse of alignments
    t0 = time.perf_counter()
    counts21 = RU.KmerCounts(old.codes, 21)
    t_index = time.perf_counter() - t0
    t0 = time.perf_counter()
    block, st = RU.seed_reuse_set(ch, 21, 2000, old.read, new.read, counts21, 5000)
    t_block = time.perf_counter() - t0
    # the wrong change list (fault injection): the U2AF1-only certificate, as if it described R2
    ch_u, new_u, cert_u, _ = B19.certify_change(old, mask_pieces(masks[2:3]))
    block_u, _ = RU.seed_reuse_set(ch_u, 21, 2000, old.read, new_u.read, counts21, 5000)
    wrong_output = CE.verify_certificate(cert_u)["output"]
    del counts21, new_u
    names, s1, s2 = read_fastq_pairs(r1, r2)
    t0 = time.perf_counter()
    bs = RU.BlockSet(block)
    keep = RU.reads_reusable(s1, 21, bs) & RU.reads_reusable(s2, 21, bs)
    t_classify = time.perf_counter() - t0
    bs_u = RU.BlockSet(block_u)
    keep_u = RU.reads_reusable(s1, 21, bs_u) & RU.reads_reusable(s2, 21, bs_u)
    del bs, bs_u
    del s1, s2
    s1_, s2_ = J("sub_1.fq"), J("sub_2.fq")
    subset_fastq(r1, r2, ~keep, s1_, s2_)
    samSub = J("R2_sub.sam")
    t_remap = run([mm2] + opts + [new_fa, s1_, s2_], samSub)
    # stream the three outputs: reused records must equal full remapping, and so must remapped ones
    gR, gR2, gS = sam_groups(samR), sam_groups(samR2), sam_groups(samSub)
    c = {"reused_differ": 0, "remapped_differ": 0, "changed": 0, "refused_unchanged": 0, "wrong_list_reused": 0,
         "wrong_list_reused_differ": 0}
    changed_spans = []
    merged_sam = J("R2_merged.sam")
    with open(merged_sam, "w") as out:
        out.writelines(sam_header(samR2))
        for nm, k, ku in zip(names, keep, keep_u):
            n1, l1 = next(gR)
            n2, l2 = next(gR2)
            assert n1 == nm == n2, (nm, n1, n2)
            same = l1 == l2
            c["changed"] += not same
            if ku:
                c["wrong_list_reused"] += 1
                c["wrong_list_reused_differ"] += not same
            if k:
                c["reused_differ"] += not same
                out.writelines(l1)
            else:
                n3, l3 = next(gS)
                assert n3 == nm
                c["remapped_differ"] += l3 != l2
                c["refused_unchanged"] += same
                if l3 != l1:
                    changed_spans += spans(l1) + spans(l3)
                out.writelines(l3)
    res["reuse_alignments"] = {
        "kmer_index_s": t_index, "block_set_s": t_block, "classify_s": t_classify, "remap_subset_s": t_remap,
        **st, "pairs": len(names), "pairs_reused": int(keep.sum()), "pairs_remapped": int((~keep).sum()),
        "fraction_reused": float(keep.mean()), "pairs_whose_alignment_changed": c["changed"],
        "reused_pairs_differing_from_full_remap": c["reused_differ"],
        "remapped_pairs_differing_from_full_remap": c["remapped_differ"],
        "remapped_but_unchanged": c["refused_unchanged"]}
    res["fault_injection"] = {"wrong_change_list": {
        "description": "reuse decided from the U2AF1-only certificate while mapping to the five-mask reference",
        "certified_check_refuses": wrong_output != res["ids"]["corrected"],
        "pairs_it_would_reuse": c["wrong_list_reused"],
        "of_which_alignment_differs": c["wrong_list_reused_differ"]}}
    del names, keep, keep_u
    print("reuse", json.dumps(res["reuse_alignments"]), flush=True)

    # ------------------------------------------------------------------ calling
    for fa in (ref_fa, new_fa, cert_fa):
        stage(fa + ".fai", lambda fa=fa: pysam_run("faidx", fa))
    for label, sam in (("original", samR), ("ordinary", samR2), ("merged", merged_sam)):
        bam = sam[:-4] + ".bam"
        res["sort_s"][label] = pysam_run("bam", sam, bam)
        bams[label] = bam
    for path in (samR, samR2, samSub, merged_sam, s1_, s2_):       # disk: the SAM files are large
        os.remove(path)
    calls = {}
    for label, fa, extra in (("original", ref_fa, []), ("ordinary", new_fa, []), ("certified", cert_fa, []),
                             ("original_q20", ref_fa, ["-q", "20"]), ("ordinary_q20", new_fa, ["-q", "20"])):
        vcf = J("calls_%s.vcf" % label)
        res.setdefault("call_s", {})[label] = stage(vcf, lambda vcf=vcf, fa=fa, extra=extra, label=label: pysam_run(
            "call", fa, bams[label.split("_")[0]], vcf, *extra, "--sample", SAMPLE))
        calls[label] = vcf_body(vcf)
    res["arms"]["certified_calls_identical"] = calls["certified"] == calls["ordinary"]

    # ------------------------------------------------------------------ certified reuse of calls
    changed_ref = [(a, b) for a, b in masks]
    regions = merge_intervals([(a - PAD_CALLS, b + PAD_CALLS) for a, b in changed_spans + changed_ref], 0, new.n)
    # bcftools computes a few records differently within a few hundred bases after the start of a
    # region it is restricted to (B20, 3.3): it runs on the regions widened by a guard band, and
    # only records inside the regions are taken from it
    compute = merge_intervals([(a - GUARD_CALLS, b + GUARD_CALLS) for a, b in regions], 0, new.n)
    with open(J("recall.bed"), "w") as f:
        f.writelines("chr21\t%d\t%d\n" % (a, b) for a, b in compute)
    vcf_r = J("calls_regions.vcf")
    if os.path.exists(vcf_r):
        os.remove(vcf_r)
    t_regions = pysam_run("call", new_fa, bams["merged"], vcf_r, "-R", J("recall.bed"), "--sample", SAMPLE)
    fresh = vcf_body(vcf_r)
    kept = [line for line in calls["original"] if not in_ivs(regions, int(line.split("\t", 2)[1]) - 1)]
    merged_calls = sorted(kept + [line for line in fresh if in_ivs(regions, int(line.split("\t", 2)[1]) - 1)],
                          key=lambda line: int(line.split("\t", 2)[1]))
    full = calls["ordinary"]

    def ndiff_lines(x, y):
        return sum(1 for a, b in zip(x, y) if a != b) + abs(len(x) - len(y))
    res["reuse_calls"] = {
        "regions": len(regions), "region_bases": sum(b - a for a, b in regions),
        "computed_bases_with_guard": sum(b - a for a, b in compute),
        "fraction_of_sequence_recalled": sum(b - a for a, b in regions) / new.n,
        "recall_regions_s": t_regions, "full_recall_s": res["call_s"]["ordinary"],
        "records_kept": len(kept), "records_recomputed": len(merged_calls) - len(kept),
        # the declared calling semantics covers every field; agreement without bcftools' five
        # Mann-Whitney z-scores (BQBZ, MQBZ, MQSBZ, RPBZ, SCBZ), which a first run without the guard
        # band suggested might depend on earlier sites, is reported too
        "merged_equals_full": [drop_z(x) for x in merged_calls] == [drop_z(x) for x in full],
        "lines_differing": ndiff_lines([drop_z(x) for x in merged_calls], [drop_z(x) for x in full]),
        "merged_equals_full_with_z_scores": merged_calls == full,
        "lines_differing_with_z_scores": ndiff_lines(merged_calls, full)}
    print("reuse calls", json.dumps(res["reuse_calls"]), flush=True)

    # ------------------------------------------------------------------ truth
    regions_eval = dict(PARTNERS)
    regions_eval.update({"gene " + g: w for g, w in genes.items()})
    regions_eval.update({"false copy %d" % (i + 1): iv for i, iv in enumerate(masks)})
    truth = truth_set(os.environ["B19_HG002_38"], old.codes)
    giab_bed = read_bed(os.environ["B20_BED38"])
    cmrg = truth_set(os.environ["B20_CMRG"], old.codes)
    cmrg_bed = read_bed(os.environ["B20_CMRG_BED"])
    res["truth"] = {}
    for label in ("original", "ordinary", "original_q20", "ordinary_q20"):
        codes = old.codes if label.startswith("original") else new.codes
        cs = norm_calls(calls[label], codes)
        res["truth"][label] = {
            "calls": len(cs),
            "calls_in_false_copies": sum(1 for v in cs if any(a <= v[0] < b for a, b in masks)),
            "giab": evaluate(cs, truth, giab_bed, regions_eval),
            "cmrg": evaluate(cs, cmrg, cmrg_bed, regions_eval)}
        print(label, json.dumps({k: v for k, v in res["truth"][label]["cmrg"].items() if k != "regions"}), flush=True)

    # ------------------------------------------------------------------ fault injection
    rng = random.Random(5)
    while True:
        p = rng.randrange(old.n)
        if old.codes[p] != 15 and not any(a <= p < b for a, b in masks):
            break
    bad = old.codes[:p] + bytes([2 if old.codes[p] != 2 else 4]) + old.codes[p + 1:]
    t0 = time.perf_counter()
    try:
        CE.materialize(decoded, [bad])
        detected = False
    except CE.CertError:
        detected = True
    t_detect = time.perf_counter() - t0

    def ndiff(x, y):
        return int((np.frombuffer(x, np.uint8) != np.frombuffer(y, np.uint8)).sum())
    bad_out = masked(bad, masks)
    off = masked(old.codes, [(a + 1, b + 1) for a, b in masks])
    res["fault_injection"]["corrupted_recipient_reference"] = {
        "position": p, "certified_arm_refuses": detected, "certified_check_s": t_detect,
        "ordinary_result_bases_differing_from_intended": ndiff(bad_out, new.codes),
        "ordinary_detects_with_published_output_digest": sha512t24u(render(bad_out, DNA).encode()) != d_new}
    res["fault_injection"]["off_by_one_masking"] = {
        "bases_differing": ndiff(off, new.codes),
        "id_differs_from_certified_output": build(off, DNA).id != new.tree.id,
        "digest_differs_from_published_output_digest": sha512t24u(render(off, DNA).encode()) != d_new}
    save("b20_reads", res)


if __name__ == "__main__":
    main()
