"""B27: minimap2 states its own reuse condition, and the frozen rules on untouched data.

Moving a pair's old records into new coordinates is exact only if nothing in minimap2's computation
depends on where the locus lies. Scores, filters and alignments depend on the sequence around the
read, which a reused pair's k-mer test keeps unchanged; what can depend on position is the order of
candidates of equal score, which minimap2 takes from a hash of reference positions (hit.c
mm_gen_regs, mm_hit_sort; pe.c mm_pair) or from the order of loci. THEORY Proposition 20 (rule
"unique") argued from the final record that a pair with MAPQ 60, s2 = 0 and no supplementary record
had no such tie, with one path the record cannot exclude, and B25 helped choose that rule. The
fifth review asked for a condition that the aligner itself states and a checker can verify.

bench/minimap2_ht patches minimap2 2.28 (version 2.28-r1209-gsq-ht2) to report, on every mapped
record, the ties whose order decided something while the read's fragment was mapped (tag ht:i:N,
bits: 1 chains, 2 alignments, 4 pairing, 8 rechaining, 16 caps on secondary hits and the order of
printed records, 32 two anchors at one reference position). It flags where an order is consumed,
not where it is made: the first two candidates of equal score, two candidates of equal score that
overlap on the query when one of them became primary, a child that two primaries of equal score
would both have taken, best pairs or best chains of equal score, a cap that dropped a qualifying
candidate, and printed records of equal score; and anchors at one position, whose order follows
the heap that merges occurrence lists by position alone, so that it can change when an update
reorders pieces and other loci of the read's minimizers change sides (B25 found one such pair under
the moved block; THEORY Proposition 21). Rule "tie-free": move a pair whose k-mers allow reuse and
whose records all say ht:i:N with N & mask = 0, mask = bits 1-16, and bit 32 as well when a
certificate reorders copied pieces (`pipeline.tie_mask`); re-map the others (`gsq reuse-reads
--old-sam old.sam --tie-tags`). "Tie-free (hash ties only)" ignores bit 32 everywhere, to show
what it adds.

  A1  identity. With the ht tags removed (and the @PG version), the patched aligner's SAM equals
      stock minimap2's byte for byte, on every read set below against the old reference and one new
      reference.
  A2  development data: B25's three updates that move coordinates and its three read sets. For
      every pair the k-mer test allows, moving its old records against full re-mapping, by whether
      the placement was unique and whether a tie was reported: the rules none, unique, tie-free and
      both, with what a 1% audit of each would have found; and whether every pair whose moved
      records differ had reported a tie.
  B   untouched data, rules frozen before it was made. Reference: GRCh38 chr20:1-2,000,000 (the
      nf-core segment), chr21 and chr22. Updates (seed 27): "scattered indels" (3,000 indels of
      1-30 bp and 3,000 substitutions at uniform non-N positions over the three sequences);
      "chr20 rearrangement" (a 30-kb block moved from 1.70 to 0.30 Mb, a 20-kb inversion at 0.60
      Mb, a 10-kb deletion at 1.00 Mb and a 3-kb insertion of new sequence at 1.20 Mb: every
      position from 0.30 Mb on moves); "dense masks" (200 windows of 2 kb masked on chr21 and chr22,
      coordinates kept). Read sets: real 1000 Genomes low-coverage pairs of four individuals never
      used before (HG00349, HG00350, HG00351, HG00358; GRCh38 chr20:1.40-1.50 Mb, 2 x 101 bp);
      600,000 pairs simulated with wgsim from the whole three-sequence reference (seed 27, 2 x 125
      bp, error 0.004, mutation 0.0015, 20% indels); and the nf-core "normal" and "tumor" test pairs
      (266,736 and 267,721 pairs, a different simulator). For each update and read set: the rules as in A2, and
      the calls after reuse under rule tie-free (B25's procedure: regions, bcftools with the guard
      band, old calls outside the regions kept and moved) against full recalling, every field.

The re-mapped pairs' records are taken from the full re-mapping (minimap2 maps each pair on its
own; B24 and B25 found re-mapping a subset gives the full mapping's records for every pair).
Inputs: B27_MM2_HT (the patched minimap2: built with minimap2-2.28-gsq-ht2.patch it reproduces the
3.3a3 results recorded in results/b27_ties.json; with the ht3 patch, the 3.3a4 home runs), B27_CHR20 (GRCh38_chr20_1_2000000.fasta.gz), B27_1KG
(the four BAMs, colon-separated), B27_SYN_NORMAL and B27_SYN_TUMOR (each "r1:r2" FASTQ.gz), with
B20's environment. Run after b25_assembly.py: python3 -I b27_ties.py
"""
import gzip
import json
import os
import random
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, save  # noqa: E402

from gl1seq import pipeline as PL  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402

import b19_reuse as B19  # noqa: E402
import b20_reads as B20  # noqa: E402
import b24_heldout as B24  # noqa: E402
import b25_assembly as B25  # noqa: E402

WORK = os.path.join(B20.WORK, "b27")
OUT = os.environ.get("B27_OUT", "b27_ties")
MM2 = os.path.join(B20.TOOLS, "bin", "minimap2")
MM2_HT = os.environ.get("B27_MM2_HT", "")
CHR20 = os.environ.get("B27_CHR20", "")
KG_BAMS = [x for x in os.environ.get("B27_1KG", "").split(":") if x]
SYN = {"nf-core normal": os.environ.get("B27_SYN_NORMAL", ""), "nf-core tumor": os.environ.get("B27_SYN_TUMOR", "")}
OPTS = ["-ax", "sr", "-t", "2", "--secondary=no"]
AUDIT_KEY, AUDIT_FRACTION = b"gl1seq-b27-audit", 0.01
HT = re.compile(rb"\tht:i:\d+")
NAMES27 = ["chr20", "chr21", "chr22"]
RULES = ("none", "unique", "tie-free (hash ties only)", "tie-free", "unique and tie-free", "stationary",
         "stationary or tie-free")
# the rule whose merged alignments the calls are tested on: tie-free with the first report (3.3a3,
# results/b27_ties.json); with ht3, what --moving-rule tie-free moves (the stationary pairs and those
# whose report is clear, a superset of the default rule's)
CALL_RULE = {"2.28-r1209-gsq-ht2": "tie-free", "2.28-r1209-gsq-ht3": "stationary or tie-free"}
ONLY_REAL = bool(os.environ.get("B27_ONLY_REAL"))       # bench/reproduce.py quick: the real read sets only
RESUME = bool(os.environ.get("B27_RESUME"))             # continue a stopped run from results/<B27_OUT>.json

FASTQ_PY = r'''
import sys
import pysam
bam, out1, out2 = sys.argv[1:4]
keep = set(sys.argv[4].split(","))
recs = {}
for r in pysam.AlignmentFile(bam).fetch(until_eof=True):
    if r.is_secondary or r.is_supplementary or not r.is_paired:
        continue
    seq, qual = r.get_forward_sequence(), r.get_forward_qualities()
    q = "".join(chr(x + 33) for x in qual)
    recs.setdefault(r.query_name, [None, None, None, None])
    i = 0 if r.is_read1 else 1
    recs[r.query_name][i] = (seq, q)
    recs[r.query_name][2 + i] = r.reference_name
n = 0
with open(out1, "w") as f1, open(out2, "w") as f2:
    for name in sorted(recs):
        a, b, c1, c2 = recs[name]
        if a is None or b is None or c1 not in keep or c2 not in keep:
            continue
        f1.write("@%s/1\n%s\n+\n%s\n" % (name, a[0], a[1]))
        f2.write("@%s/2\n%s\n+\n%s\n" % (name, b[0], b[1]))
        n += 1
print(n)
'''


def J(*p):
    return os.path.join(WORK, *p)


def index(fa):
    mmi = fa + ".mmi"
    if not os.path.exists(mmi):
        B20.run([MM2, "-x", "sr", "-d", mmi, fa])
    return mmi


def mm2(exe, fa, r1, r2, out):
    return B20.run([exe] + OPTS + [index(fa), r1, r2], out)


def groups(sam):
    """(read name, [record lines as bytes]) of a SAM file in file order (minimap2 writes each pair's
    records together, in input order)."""
    name, lines = None, []
    with open(sam, "rb") as f:
        for line in f:
            if line[:1] == b"@":
                continue
            q = line[:line.index(b"\t")]
            if q != name:
                if name is not None:
                    yield name, lines
                name, lines = q, []
            lines.append(line)
    if name is not None:
        yield name, lines


def identity(stock, patched):
    """Byte identity of a stock and a patched SAM once ht tags and @PG lines are removed; the
    number of records and of mapped records without the tag."""
    out = {"identical_without_ht": True, "records": 0, "mapped_records_without_tag": 0}
    with open(stock, "rb") as fa, open(patched, "rb") as fb:
        for la, lb in zip(fa, fb):
            if la.startswith(b"@PG") and lb.startswith(b"@PG"):
                continue
            if lb[:1] != b"@":
                out["records"] += 1
                if not int(lb.split(b"\t", 2)[1]) & 4 and HT.search(lb) is None:
                    out["mapped_records_without_tag"] += 1
            if HT.sub(b"", lb) != la:
                out["identical_without_ht"] = False
        if fa.read(1) or fb.read(1):
            out["identical_without_ht"] = False
    return out


def drop_repeated_names(r1, r2):
    """Drop every pair whose name occurs more than once (3.3a4: the nf-core normal test pairs hold two
    names given to two different pairs each, which the merge's structural checks rightly refuse, a
    name standing for one read); returns the number of pairs dropped."""
    from collections import Counter

    def recs(path):
        with open(path) as f:
            while True:
                rec = [f.readline() for _ in range(4)]
                if not rec[0]:
                    return
                yield rec
    count = Counter()
    for rec in recs(r1):
        nm = rec[0][1:].split()[0]
        count[nm[:-2] if nm.endswith(("/1", "/2")) else nm] += 1
    bad = {n for n, c in count.items() if c > 1}
    if not bad:
        return 0
    for path in (r1, r2):
        with open(path + ".tmp", "w") as o:
            for rec in recs(path):
                nm = rec[0][1:].split()[0]
                if (nm[:-2] if nm.endswith(("/1", "/2")) else nm) not in bad:
                    o.writelines(rec)
        os.replace(path + ".tmp", path)
    return sum(count[n] for n in bad)


def strip_ht(src, dst):
    with open(src, "rb") as f, open(dst, "wb") as o:
        for line in f:
            o.write(HT.sub(b"", line))


def gunzip(src, dst):
    with gzip.open(src, "rb") as f, open(dst, "wb") as o:
        while True:
            b = f.read(1 << 22)
            if not b:
                break
            o.write(b)


# ----------------------------------------------------------------------------- one test
def stationary_pairs(asm, r1, r2):
    """{pair name: no canonical 21-mer of either read lies in a piece copied at a nonzero offset}
    (rule stationary, THEORY Proposition 22), as gsq reuse-reads decides it."""
    mb = PL._moved_set(PL.moved_block(asm, None, 21))
    out = {}
    names, s1 = fastq_seqs(r1)
    _, s2 = fastq_seqs(r2)
    ok = RU.reads_reusable(s1, 21, mb) & RU.reads_reusable(s2, 21, mb)
    for nm, v in zip(names, ok.tolist()):
        out[nm] = bool(v)
    return out


def fastq_seqs(path):
    names, seqs = [], []
    with open(path, "rb") as f:
        while True:
            h = f.readline()
            if not h:
                break
            seqs.append(f.readline().strip())
            f.readline()
            f.readline()
            nm = h[1:].split()[0].decode()
            names.append(nm[:-2] if nm.endswith(("/1", "/2")) else nm)
    return names, seqs


def evaluate(asm, block, reads, old_ht, old_stock, full, tag, merged_out=None, sub_out=None, call_rule="tie-free"):
    """Moving against re-mapping for every pair the k-mer test allows, by unique placement, by the
    tie report and by the stationary test; optionally writes the merged SAM of `call_rule` and the
    re-mapped pairs' SAM."""
    r1, r2 = reads
    sub1, sub2 = J("sub_1.fq"), J("sub_2.fq")
    t0 = time.perf_counter()
    st = PL.reads_to_remap(asm, None, None, r1, r2, sub1, sub2, block=block)
    decide_s = time.perf_counter() - t0
    blocked = B24.fastq_names(sub1)
    os.remove(sub1)
    os.remove(sub2)
    t0 = time.perf_counter()
    notu = {k.decode() for k in PL.ambiguity(old_stock)}
    unique_s = time.perf_counter() - t0
    t0 = time.perf_counter()
    mask = PL.tie_mask(asm)
    tied, by_bit = PL.tie_flagged_pairs(old_ht, detail=True, mask=mask, versions=PL.TIE_REPORT_VERSIONS)
    tied = {k.decode() for k in tied}
    tie_s = time.perf_counter() - t0
    tied_hash = {k.decode() for k in PL.tie_flagged_pairs(old_ht, mask=PL.TIE_MASK_HASH, versions=PL.TIE_REPORT_VERSIONS)}
    t0 = time.perf_counter()
    stationary = stationary_pairs(asm, r1, r2)
    stationary_s = time.perf_counter() - t0
    tr = PL.Translator(asm)
    keeps = asm.coordinate_preserving()
    cells = {(u, t): {"pairs": 0, "differing": 0} for u in (True, False) for t in (True, False)}
    rules = {r: {"pairs_moved": 0, "moved_pairs_differing_from_full_remap": 0,
                 "audit_1pct": {"sampled": 0, "differing": 0}, "examples": []} for r in RULES}
    c = {"pairs": 0, "blocked": 0, "allowed": 0, "refused": 0, "changed": 0, "differ_hash_free": 0}
    hdr = B20.sam_header(full)
    mo = open(merged_out, "w") if merged_out else None
    so = open(sub_out, "w") if sub_out else None
    for f in (mo, so):
        if f:
            f.writelines(hdr)
    names = B24.fastq_order(r1)
    gO, gF = groups(old_stock), groups(full)
    t_tr = 0.0
    for nm in names:
        n1, l1 = next(gO)
        n2, l2 = next(gF)
        n1, n2 = n1.decode(), n2.decode()
        assert n1 == nm == n2, (nm, n1, n2)
        c["pairs"] += 1
        t1 = time.perf_counter()
        try:
            moved = [PL.translate_sam_record(x, tr) for x in l1]
        except RU.ReuseError:
            moved = None
        t_tr += time.perf_counter() - t1
        same = moved == l2
        c["changed"] += l1 != l2
        tie_free = nm not in tied
        hash_free = nm not in tied_hash
        move = False
        if nm in blocked:
            c["blocked"] += 1
        elif moved is None:
            c["refused"] += 1
        else:
            c["allowed"] += 1
            u = nm not in notu
            cell = cells[(u, not tie_free)]
            cell["pairs"] += 1
            cell["differing"] += not same
            c["differ_hash_free"] += hash_free and not same
            pick = PL.audit_pick(AUDIT_KEY, nm.encode(), AUDIT_FRACTION)
            st_ok = stationary[nm]
            verdict = {"none": True, "unique": u, "tie-free (hash ties only)": hash_free, "tie-free": tie_free,
                       "unique and tie-free": u and tie_free, "stationary": st_ok,
                       "stationary or tie-free": st_ok or tie_free}
            for r, ok in verdict.items():
                if not ok:
                    continue
                q = rules[r]
                q["pairs_moved"] += 1
                q["moved_pairs_differing_from_full_remap"] += not same
                q["audit_1pct"]["sampled"] += pick
                q["audit_1pct"]["differing"] += pick and not same
                if not same and len(q["examples"]) < 3:
                    q["examples"].append({"old": [x.decode() for x in l1], "moved": [x.decode() for x in moved],
                                          "full": [x.decode() for x in l2]})
            move = verdict[call_rule] or keeps   # coordinates kept: positions, and so hashes, do not change
        if mo:
            mo.writelines(x.decode() for x in (moved if move else l2))
        if so and not move:
            so.writelines(x.decode() for x in l2)
    for f in (mo, so):
        if f:
            f.close()
    for q in rules.values():
        a = q["audit_1pct"]
        a["rate_upper_95"] = PL.binomial_upper(a["differing"], a["sampled"])
        q["rate_upper_95"] = PL.binomial_upper(q["moved_pairs_differing_from_full_remap"], q["pairs_moved"])
    differing = sum(v["differing"] for v in cells.values())
    differing_tied = sum(v["differing"] for (u, t), v in cells.items() if t)
    return {"pairs": c["pairs"], "pairs_blocked_by_kmers": c["blocked"], "pairs_allowed_by_kmers": c["allowed"],
            "translation_refused": c["refused"], "pairs_whose_records_changed": c["changed"],
            "decide_s": decide_s, "unique_rule_s": unique_s, "tie_report_s": tie_s, "translate_s": t_tr,
            "stationary_s": stationary_s, "stationary_pairs": sum(stationary.values()), "call_rule": call_rule,
            "block_set": st.get("set", 0), "zone_symbols": st.get("zone_symbols", 0),
            "tie_bits_pairs": by_bit, "tie_mask": mask, "order_preserving": asm.order_preserving(),
            "tied_pairs": len(tied), "tied_pairs_hash_only": len(tied_hash), "not_unique_pairs": len(notu),
            "by_placement": {("unique" if u else "not unique") + ", " + ("tie" if t else "no tie"): v
                             for (u, t), v in cells.items()},
            "rules": rules, "allowed_pairs_differing": differing,
            "every_differing_pair_reported_a_tie": differing == differing_tied,
            "differing_pairs_without_a_hash_tie": c["differ_hash_free"]}


def calls_after_reuse(asm, new_fa, old_stock, old_vcf, merged_sam, sub_sam, full_sam, tag, sample):
    """B25's call procedure on the tie-free merged alignments, against full recalling."""
    full_bam, merged_bam = J(tag + "_full.bam"), J(tag + "_merged.bam")
    out = {"full_call_s": 0.0}
    B20.pysam_run("bam", merged_sam, merged_bam)
    B20.pysam_run("bam", full_sam, full_bam)
    t0 = time.perf_counter()
    reg = PL.recall_regions_assembly(asm, old_stock, sub_sam, pad=B20.PAD_CALLS, guard=B20.GUARD_CALLS)
    out["regions_s"] = time.perf_counter() - t0
    full_vcf, reg_vcf, merged_vcf, bed = J(tag + "_full.vcf"), J(tag + "_regions.vcf"), J(tag + "_merged.vcf"), J("c.bed")
    out["full_call_s"] = B20.pysam_run("call", new_fa, full_bam, full_vcf, "--sample", sample)
    PL.write_bed_assembly(bed, reg["compute"], asm.names)
    if reg["compute"]:
        out["region_call_s"] = B20.pysam_run("call", new_fa, merged_bam, reg_vcf, "-R", bed, "--sample", sample)
    else:
        out["region_call_s"] = 0.0
        with open(full_vcf) as f, open(reg_vcf, "w") as o:
            o.writelines(line for line in f if line.startswith("#"))
    mc = PL.merge_calls(asm, old_vcf, reg_vcf, reg["regions"], merged_vcf)
    merged, full = B20.vcf_body(merged_vcf), B20.vcf_body(full_vcf)
    total = sum(asm.n_new.values())
    cb = sum(b - a for v in reg["compute"].values() for a, b in v)
    out.update({"regions": sum(len(v) for v in reg["regions"].values()), "fraction_replaced": reg["region_bases"] / total,
                "fraction_computed": cb / total, "records_full": len(full), "records_kept": mc["records_kept"],
                "records_recomputed": mc["records_recomputed"], "merged_equals_full_every_field": merged == full,
                "lines_differing": sum(1 for a, b in zip(merged, full) if a != b) + abs(len(merged) - len(full))})
    if merged != full:
        out["first_differences"] = [(a, b) for a, b in zip(merged, full) if a != b][:5]
    for p in (full_bam, full_bam + ".bai", merged_bam, merged_bam + ".bai", full_vcf, full_vcf + ".bcf", reg_vcf,
              reg_vcf + ".bcf", merged_vcf, bed):
        if os.path.exists(p):
            os.remove(p)
    return out


# ----------------------------------------------------------------------------- updates of part B
def nonN_positions(ref, rng, k):
    out = set()
    while len(out) < k:
        p = rng.randrange(ref.n)
        if ref.codes[p] in (1, 2, 4, 8):
            out.add(p)
    return sorted(out)


def scattered_indels(refs, seed=27, n_indels=3000, n_snvs=3000):
    rng = random.Random(seed)
    nonN = {nm: refs[nm].n - refs[nm].codes.count(15) for nm in NAMES27}
    tot = sum(nonN.values())
    edits = {}
    cyc = {1: 2, 2: 4, 4: 8, 8: 1}
    for nm in NAMES27:
        ref = refs[nm]
        k_i = round(n_indels * nonN[nm] / tot)
        k_s = round(n_snvs * nonN[nm] / tot)
        pos = nonN_positions(ref, rng, k_i + k_s)
        kinds = ["indel"] * k_i + ["snv"] * k_s
        rng.shuffle(kinds)
        ed, last = [], -1
        for p, kind in zip(pos, kinds):
            if p <= last + 1:
                continue
            if kind == "snv":
                ed.append((p, 1, [cyc[ref.codes[p]]]))
                last = p
            else:
                ln = rng.randint(1, 30)
                if rng.random() < 0.5:
                    ed.append((p, 0, [rng.choice((1, 2, 4, 8)) for _ in range(ln)]))
                    last = p
                else:
                    ln = min(ln, ref.n - p)
                    ed.append((p, ln, []))
                    last = p + ln - 1
        edits[nm] = ed
    return edits


def chr20_rearrangement(ref, seed=27):
    rng = random.Random(seed)
    T = S.Tree.of(ref.tree)
    comp = {1: 8, 2: 4, 4: 2, 8: 1, 15: 15}
    inv = bytes(comp[x] for x in reversed(ref.codes[600_000:620_000]))
    ins = bytes(rng.choice((1, 2, 4, 8)) for _ in range(3000))
    pieces = [S.Ref(T, 0, 300_000), S.Ref(T, 1_700_000, 1_730_000), S.Ref(T, 300_000, 600_000), S.Lit(inv),
              S.Ref(T, 620_000, 1_000_000), S.Ref(T, 1_010_000, 1_200_000), S.Lit(ins), S.Ref(T, 1_200_000, 1_700_000),
              S.Ref(T, 1_730_000, ref.n)]
    return pieces, {"moved": [1_700_000, 1_730_000, 300_000], "inverted": [600_000, 620_000],
                    "deleted": [1_000_000, 1_010_000], "inserted_at": 1_200_000, "inserted": 3000}


def dense_masks(refs, seed=27, n=200, width=2000):
    rng = random.Random(seed)
    out = {}
    tot = refs["chr21"].n + refs["chr22"].n
    for nm in ("chr21", "chr22"):
        ref = refs[nm]
        k = round(n * ref.n / tot)
        starts = set()
        while len(starts) < k:
            p = rng.randrange(ref.n - width)
            if ref.codes[p] in (1, 2, 4, 8) and all(abs(p - q) > 2 * width for q in starts):
                starts.add(p)
        out[nm] = sorted((p, p + width) for p in starts)
    return out


def masks_to_edits(ref, masks):
    return [(a, b - a, [15] * (b - a)) for a, b in masks]


# ----------------------------------------------------------------------------- parts
def sample_name(name):
    """The sample name the calls carry: bcftools' read-group file splits on white space."""
    return "_".join(name.split())


def read_set_runs(name, reads, old_fa, updates, res_sets, res_updates, calls=True, ident_update=None, call_rule="tie-free"):
    """Old mappings (patched and stock), then for each update the full re-mapping and the test."""
    r1, r2 = reads
    old_ht, old_st = J("old_%s_ht.sam" % name), J("old_%s.sam" % name)
    with open(r1) as f:
        info = {"pairs": sum(1 for _ in f) // 4}
    info["old_map_ht_s"] = mm2(MM2_HT, old_fa, r1, r2, old_ht)
    info["old_map_stock_s"] = mm2(MM2, old_fa, r1, r2, old_st)
    info["identity_old"] = identity(old_st, old_ht)
    old_vcf = None
    if calls:
        sorted_bam, old_vcf = J("old_%s.bam" % sample_name(name)), J("old_%s.vcf" % sample_name(name))
        B20.pysam_run("bam", old_st, sorted_bam)
        info["old_call_s"] = B20.pysam_run("call", old_fa, sorted_bam, old_vcf, "--sample", sample_name(name))
        for p in (sorted_bam, sorted_bam + ".bai", old_vcf + ".bcf"):
            os.remove(p)
    res_sets[name] = info
    print("read set", name, json.dumps(info), flush=True)
    for label, asm, fa, block in updates:
        tag = (label + "_" + name).replace(" ", "_").replace("+", "and")
        full = J(tag + "_full.sam")
        r = {"full_map_s": mm2(MM2, fa, r1, r2, full)}
        if label == ident_update:
            full_ht = J(tag + "_full_ht.sam")
            mm2(MM2_HT, fa, r1, r2, full_ht)
            r["identity_new"] = identity(full, full_ht)
            os.remove(full_ht)
        merged, sub = (J(tag + "_merged.sam"), J(tag + "_sub.sam")) if calls else (None, None)
        r.update(evaluate(asm, block, reads, old_ht, old_st, full, tag, merged, sub, call_rule=call_rule))
        if calls:
            r["calls_tie_free"] = calls_after_reuse(asm, fa, old_st, old_vcf, merged, sub, full, tag, sample_name(name))
            r["calls_tie_free"]["rule"] = call_rule
            os.remove(merged)
            os.remove(sub)
        os.remove(full)
        res_updates[label][name] = r
        print("==", label, name, json.dumps({k: v for k, v in r.items() if k in (
            "pairs", "pairs_allowed_by_kmers", "tied_pairs", "not_unique_pairs", "allowed_pairs_differing",
            "every_differing_pair_reported_a_tie", "identity_new")}),
              json.dumps({q: (v["pairs_moved"], v["moved_pairs_differing_from_full_remap"]) for q, v in r["rules"].items()}),
              json.dumps({k: r.get("calls_tie_free", {}).get(k) for k in ("merged_equals_full_every_field", "regions")}),
              flush=True)
        yield
    for p in (old_ht, old_st) + ((old_vcf,) if old_vcf else ()):
        os.remove(p)


def prepare_updates(refs, specs, names, prefix):
    out = []
    info = {}
    for label, pieces_by_name, extra in specs:
        t0 = time.perf_counter()
        asm, costs, _ = B25.certify_assembly(refs, pieces_by_name, names)
        fa = J(prefix + label.replace(" ", "_") + ".fa")
        B20.write_fasta(fa, [(nm, asm.new[nm]) for nm in names])
        index(fa)
        t1 = time.perf_counter()
        block = PL.block_set(asm)
        block_s = time.perf_counter() - t1
        info[label] = dict(extra, certificates=costs, coordinate_preserving=asm.coordinate_preserving(),
                           new_lengths=asm.n_new, block_set=len(block[0]), block_set_s=block_s,
                           prepare_s=time.perf_counter() - t0)
        out.append((label, asm, fa, block))
        print("prepared", label, json.dumps({k: v for k, v in info[label].items() if k != "certificates"}), flush=True)
    return out, info


def part_a2(res):
    refs = {"chr21": B19.Ref.from_fasta("chr21", CHR21), "chr22": B19.Ref.from_fasta("chr22", CHR22)}
    old_fa = J("b25_old.fa")
    if not os.path.exists(old_fa + ".fai"):
        B20.write_fasta(old_fa, [(nm, refs[nm].codes) for nm in B25.NAMES])
        B20.pysam_run("faidx", old_fa)
    specs = [s for s in B25.update_specs(refs) if s[0] != "masks + points"]
    updates, info = prepare_updates(refs, specs, B25.NAMES, "b25_")
    res["A2"] = {"updates": {label: {"info": info[label]} for label, _, _, _ in updates}, "read_sets": {}}
    save(OUT, res)
    sets = [("NA12878", (B25.J("NA12878_1.fq"), B25.J("NA12878_2.fq"))),
            ("NA19401", (B25.J("NA19401_1.fq"), B25.J("NA19401_2.fq"))),
            ("simulated", (B25.J("sim_1.fq"), B25.J("sim_2.fq")))]
    if ONLY_REAL:
        sets = sets[:2]
    for name, reads in sets:
        for _ in read_set_runs(name, reads, old_fa, updates, res["A2"]["read_sets"], res["A2"]["updates"],
                               calls=False, ident_update="homopolymer indels", call_rule=res["call_rule"]):
            save(OUT, res)
    del refs, updates


def part_b(res):
    refs = {"chr20": B19.Ref.from_fasta("chr20", CHR20), "chr21": B19.Ref.from_fasta("chr21", CHR21),
            "chr22": B19.Ref.from_fasta("chr22", CHR22)}
    old_fa = J("b27_old.fa")
    if not os.path.exists(old_fa + ".fai"):
        B20.write_fasta(old_fa, [(nm, refs[nm].codes) for nm in NAMES27])
        B20.pysam_run("faidx", old_fa)
    index(old_fa)
    sc = scattered_indels(refs)
    rearr, rearr_info = chr20_rearrangement(refs["chr20"])
    dm = dense_masks(refs)
    specs = [("scattered indels", {nm: B25.pieces_of_edits(refs[nm], sc[nm]) for nm in NAMES27},
              {"edits": {nm: len(sc[nm]) for nm in NAMES27}}),
             ("chr20 rearrangement", {"chr20": rearr}, rearr_info),
             ("dense masks", {nm: B25.pieces_of_edits(refs[nm], masks_to_edits(refs[nm], dm[nm])) for nm in dm},
              {"windows": {nm: len(v) for nm, v in dm.items()}, "width": 2000})]
    updates, info = prepare_updates(refs, specs, NAMES27, "b27_")
    prev = res.get("B") if RESUME else None
    res["B"] = {"updates": {label: {"info": info[label]} for label, _, _, _ in updates}, "read_sets": {}}
    if prev:                                     # a stopped run: keep what it finished
        for label in res["B"]["updates"]:
            for sname, r in prev["updates"].get(label, {}).items():
                if sname != "info":
                    res["B"]["updates"][label][sname] = r
        res["B"]["read_sets"] = dict(prev["read_sets"])
    save(OUT, res)
    sets = []
    for bam in KG_BAMS:
        sample = os.path.basename(bam).split(".")[0]
        r1, r2 = J(sample + "_1.fq"), J(sample + "_2.fq")
        p = subprocess.run([sys.executable, "-c", FASTQ_PY, bam, r1, r2, "chr20"], check=True, env=B24.pysam_env(),
                           capture_output=True, text=True)
        sets.append((sample, (r1, r2), {"source": os.path.basename(bam), "pairs_extracted": int(p.stdout.strip())}))
    s1, s2 = J("sim27_1.fq"), J("sim27_2.fq")
    if ONLY_REAL:
        pass
    elif not os.path.exists(s2):
        B20.run([os.path.join(B20.TOOLS, "bin", "wgsim"), "-S", "27", "-N", "600000", "-1", "125", "-2", "125", "-d", "350",
                 "-s", "40", "-e", "0.004", "-r", "0.0015", "-R", "0.2", "-X", "0.3", old_fa, s1, s2])
    if not ONLY_REAL:
        sets.append(("simulated", (s1, s2), {"source": "wgsim -S 27 -N 600000 -1 125 -2 125 -d 350 -s 40 -e 0.004 "
                                                        "-r 0.0015 -R 0.2 -X 0.3 (old reference)"}))
    for label, pair in SYN.items():
        if not pair or ONLY_REAL:
            continue
        g1, g2 = pair.split(":")
        r1, r2 = J(label.replace(" ", "_") + "_1.fq"), J(label.replace(" ", "_") + "_2.fq")
        gunzip(g1, r1)
        gunzip(g2, r2)
        dropped = drop_repeated_names(r1, r2)
        sets.append((label, (r1, r2), {"source": os.path.basename(g1) + ", " + os.path.basename(g2),
                                       "pairs_dropped_repeated_name": dropped}))
    for name, reads, src in sets:
        if prev and name in res["B"]["read_sets"] and all(name in v for v in res["B"]["updates"].values()):
            continue
        for _ in read_set_runs(name, reads, old_fa, updates, res["B"]["read_sets"], res["B"]["updates"],
                               calls=True, ident_update="chr20 rearrangement", call_rule=res["call_rule"]):
            res["B"]["read_sets"][name].update(src)
            save(OUT, res)


def summarize(res):
    out = {}
    for part in ("A2", "B"):
        d = res.get(part)
        if not d:
            continue
        tot = {r: {"pairs_moved": 0, "differing": 0} for r in RULES}
        ident = []
        calls_ok, n_tests, every_tie = True, 0, True
        for label, v in d["updates"].items():
            for s, r in v.items():
                if s == "info":
                    continue
                n_tests += 1
                every_tie &= r["every_differing_pair_reported_a_tie"]
                for q in RULES:
                    if q not in r["rules"]:            # results/b27_ties.json (3.3a3) has no stationary rule
                        continue
                    tot[q]["pairs_moved"] += r["rules"][q]["pairs_moved"]
                    tot[q]["differing"] += r["rules"][q]["moved_pairs_differing_from_full_remap"]
                if "identity_new" in r:
                    ident.append(r["identity_new"]["identical_without_ht"])
                if "calls_tie_free" in r:
                    calls_ok &= r["calls_tie_free"]["merged_equals_full_every_field"]
        for s, v in d["read_sets"].items():
            ident.append(v["identity_old"]["identical_without_ht"])
        for q in tot.values():
            q["rate_upper_95"] = PL.binomial_upper(q["differing"], q["pairs_moved"])
        out[part] = {"tests": n_tests, "rules": tot, "identity_checks": len(ident), "all_identical": all(ident),
                     "every_differing_pair_reported_a_tie": every_tie,
                     "calls_equal_full_every_field": calls_ok if part == "B" else None}
    return out


def main():
    if not (MM2_HT and os.path.exists(MM2_HT)):
        raise SystemExit("set B27_MM2_HT to minimap2 built with bench/minimap2_ht")
    ver = subprocess.run([MM2_HT, "--version"], capture_output=True, text=True).stdout.strip()
    if ver not in PL.TIE_REPORT_VERSIONS:      # ht2 reproduces the 3.3a3 results; ht3 is the current report
        raise SystemExit("B27_MM2_HT is minimap2 %s, not one of %s" % (ver, ", ".join(PL.TIE_REPORT_VERSIONS)))
    os.makedirs(WORK, exist_ok=True)
    t0 = time.perf_counter()
    res = {"aligner": {"stock": subprocess.run([MM2, "--version"], capture_output=True, text=True).stdout.strip(),
                       "patched": ver}, "call_rule": CALL_RULE[ver]}
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", OUT + ".json")
    if RESUME and os.path.exists(path):
        with open(path) as f:
            old = json.load(f)
        if old.get("aligner") != res["aligner"]:
            raise SystemExit("%s was made by another aligner build: %s" % (path, old.get("aligner")))
        res = old
    if not os.environ.get("B27_ONLY_B"):
        part_a2(res)
    if not os.environ.get("B27_ONLY_A"):
        part_b(res)
    res["summary"] = summarize(res)
    res["total_s"] = time.perf_counter() - t0
    save(OUT, res)
    print(json.dumps(res["summary"], indent=1))


if __name__ == "__main__":
    main()
