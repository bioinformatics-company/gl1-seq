"""B24: the declared aligner and caller semantics on held-out updates, with simulated and real reads.

The third and fourth reviews asked for stronger validation of the minimap2 and bcftools
declarations across held-out updates, and for real sequencing data. B20 tested one update (five
false duplications masked). B24 applies three further coordinate-preserving updates of GRCh38
chr21, none of them used to design the declarations:

  U2AF1 correction  the false copy of the CBS-U2AF1-CRYAA locus masked alone (6.43-6.58 Mb);
  point corrections 1,000 single-base substitutions at uniformly drawn non-N positions (seed 24);
  major alleles     the 27,013 gnomAD r2.1.1 SNVs whose alternate allele frequency exceeds 0.5,
                    applied where the reference base agrees: a dense update, one change per
                    1.7 kb, where little can be reused.

For each update and read set, the old alignments (minimap2 -ax sr --secondary=no on GRCh38) are
reused or re-mapped by `gsq reuse-reads`' code (gl1seq.pipeline) with the 3.3a3 default
(align/minimap2-sr/2: no exemption for frequent k-mers), the merged alignments are compared with
full re-mapping record for record in input order (every field, as samtools prints each from BAM),
the call regions come from `gsq reuse-regions`' code, bcftools runs on them with the 2-kb guard
band, and the merged calls are compared with full recalling line for line, every field included.

Ablation (fourth review): every update and read set, and B20's own update (five false duplications
masked), is also classified with the 3.3a2 rule (align/minimap2-sr/1: k-mers occurring more than
5,000 times in both sequences exempt, from the old reference's k-mer counts computed once and kept,
as the cache keeps them). It reuses a superset of the default's pairs; the pairs it reuses are
compared with full re-mapping too, and the ablation measures what dropping the assumption costs in
re-mapping.

Read sets: B20's 1,965,868 simulated HG002 pairs; and real Illumina 2 x 150 reads of two 1000
Genomes samples sequenced at the New York Genome Center (NA12878, NA19401; the nf-core test
subsets, chr21:16-17 Mb), the pairs whose two mates lie on chr21.

Run after b20_reads.py, with its environment: python3 -I b24_heldout.py
"""
import gzip
import json
import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, GNOMAD21, RESULTS, save  # noqa: E402

from gl1seq import pipeline as PL  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402

import b19_reuse as B19  # noqa: E402
import b20_reads as B20  # noqa: E402

WORK = os.path.join(B20.WORK, "b24")
REAL = os.environ.get("B24_REAL", "")      # directory holding NA12878.chr21_22.bam and NA19401.chr21_22.bam
OPTS = ["-ax", "sr", "-t", "2", "--secondary=no"]
OUT = os.environ.get("B24_OUT", "b24_heldout")
CODE = {"A": 1, "C": 2, "G": 4, "T": 8}

FASTQ_PY = r'''
import sys
import pysam
bam, out1, out2 = sys.argv[1:4]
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
        if a is None or b is None or c1 != "chr21" or c2 != "chr21":
            continue
        f1.write("@%s/1\n%s\n+\n%s\n" % (name, a[0], a[1]))
        f2.write("@%s/2\n%s\n+\n%s\n" % (name, b[0], b[1]))
        n += 1
print(n)
'''

VIEW_PY = r'''
import sys
import pysam
pysam.samtools.view(*sys.argv[1:], catch_stdout=False)
'''


def J(*p):
    return os.path.join(WORK, *p)


def W20(*p):
    return os.path.join(B20.WORK, *p)


def pysam_env():
    return dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])


def to_bam_unsorted(sam, bam):
    subprocess.run([sys.executable, "-c", VIEW_PY, "-b", "-o", bam, sam], check=True, env=pysam_env())


def bam_to_sam(bam, sam):
    subprocess.run([sys.executable, "-c", VIEW_PY, "-h", "-o", sam, bam], check=True, env=pysam_env())


def mm2_index(fa):
    """minimap2's index of a reference, built once with the short-read preset (-x sr) and reused:
    mapping with it gives the same records as mapping the FASTA."""
    mmi = J(os.path.basename(fa) + ".mmi")
    if not os.path.exists(mmi):
        B20.run([os.path.join(B20.TOOLS, "bin", "minimap2"), "-x", "sr", "-d", mmi, fa])
    return mmi


def mm2(fa, r1, r2, out):
    return B20.run([os.path.join(B20.TOOLS, "bin", "minimap2")] + OPTS + [mm2_index(fa), r1, r2], out)


def fastq_names(path):
    out = set()
    with open(path) as f:
        for k, line in enumerate(f):
            if k % 4 == 0:
                out.add(line[1:].split()[0].rsplit("/", 1)[0])
    return out


def fastq_order(path):
    out = []
    with open(path) as f:
        for k, line in enumerate(f):
            if k % 4 == 0:
                out.append(line[1:].split()[0].rsplit("/", 1)[0])
    return out


# ----------------------------------------------------------------------------- updates
def pieces_masks(old, masks):
    T = S.Tree.of(old.tree)
    pieces, pos = [], 0
    for a, b in masks:
        pieces += [S.Ref(T, pos, a), S.Lit(bytes([15]) * (b - a))]
        pos = b
    pieces.append(S.Ref(T, pos, old.n))
    return pieces


def pieces_subs(old, subs):
    """Substitutions [(pos, code)] as a piece table (adjacent ones in one literal)."""
    T = S.Tree.of(old.tree)
    pieces, pos, i = [], 0, 0
    subs = sorted(subs)
    while i < len(subs):
        p = subs[i][0]
        lit = [subs[i][1]]
        while i + 1 < len(subs) and subs[i + 1][0] == p + len(lit):
            i += 1
            lit.append(subs[i][1])
        if p > pos:
            pieces.append(S.Ref(T, pos, p))
        pieces.append(S.Lit(bytes(lit)))
        pos = p + len(lit)
        i += 1
    if pos < old.n:
        pieces.append(S.Ref(T, pos, old.n))
    return pieces


def point_corrections(old, n=1000, seed=24):
    rng = random.Random(seed)
    chosen = set()
    while len(chosen) < n:
        p = rng.randrange(old.n)
        c = old.codes[p]
        if c in (1, 2, 4, 8) and p not in chosen:
            chosen.add(p)
    cycle = {1: 2, 2: 4, 4: 8, 8: 1}
    return [(p, cycle[old.codes[p]]) for p in sorted(chosen)]


def major_alleles(old, path=GNOMAD21, min_af=0.5):
    subs, mismatched = {}, 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 8)
            if c[0] != "chr21" or len(c[3]) != 1 or len(c[4]) != 1 or c[4] not in CODE or c[3] not in CODE:
                continue
            af = None
            for kv in c[7].split(";"):
                if kv.startswith("AF="):
                    af = float(kv[3:])
                    break
            if af is None or af <= min_af:
                continue
            p = int(c[1]) - 1
            if old.codes[p] != CODE[c[3]]:
                mismatched += 1
                continue
            subs[p] = CODE[c[4]]
    return sorted(subs.items()), mismatched


def update_specs(old):
    """B24's three updates of chr21: (label, pieces, info)."""
    subs_points = point_corrections(old)
    subs_major, mismatched = major_alleles(old)
    return [("U2AF1 correction", pieces_masks(old, [B19.MASKS21[2]]),
             {"masked_bases": B19.MASKS21[2][1] - B19.MASKS21[2][0]}),
            ("point corrections", pieces_subs(old, subs_points), {"substitutions": len(subs_points)}),
            ("major alleles", pieces_subs(old, subs_major), {"substitutions": len(subs_major),
                                                             "gnomad_ref_mismatches_skipped": mismatched})]


# ----------------------------------------------------------------------------- one test
def bam_groups(bam):
    """(read name, [SAM lines]) of an unsorted BAM in file order, streamed through samtools view."""
    p = subprocess.Popen([sys.executable, "-c", VIEW_PY, bam], stdout=subprocess.PIPE, env=pysam_env(), text=True,
                         bufsize=1 << 20)
    name, lines = None, []
    for line in p.stdout:
        q = line[:line.index("\t")]
        if q != name:
            if name is not None:
                yield name, lines
            name, lines = q, []
        lines.append(line)
    if name is not None:
        yield name, lines
    if p.wait():
        raise SystemExit("samtools view failed on " + bam)


def run_update(label, upd, reads, set_name, old_bam, old_calls, counts):
    """Reuse alignments and calls for one update and one read set, against full reprocessing.
    Large files are kept as unsorted BAM and streamed, so that at most two SAM texts exist at once."""
    ch, old, new, new_fa = upd["change"], upd["old"], upd["new"], upd["fasta"]
    r1, r2 = reads
    tag = label.replace(" ", "_") + "_" + set_name
    out = {}
    full_sam, full_u = J(tag + "_full.sam"), J(tag + "_full.unsorted.bam")
    out["full_map_s"] = mm2(new_fa, r1, r2, full_sam)
    to_bam_unsorted(full_sam, full_u)
    os.remove(full_sam)
    sub1, sub2, sub_sam = J("sub_1.fq"), J("sub_2.fq"), J(tag + "_sub.sam")
    t0 = time.perf_counter()
    st = PL.reads_to_remap(ch, old.codes, new.codes, r1, r2, sub1, sub2)       # align/minimap2-sr/2
    out["decide_s"] = time.perf_counter() - t0
    out["pairs"], out["pairs_reused"], out["pairs_remapped"] = st["pairs"], st["reused"], st["to_remap"]
    out["fraction_reused"] = st["reused"] / max(1, st["pairs"])
    out["semantics"], out["block_set"] = st["semantics"], st["set"]
    # ablation: the 3.3a2 rule, frequent k-mers exempt (align/minimap2-sr/1). It reuses a superset of
    # the pairs above; the pairs it reuses are compared with full re-mapping below as well.
    e1 = J("abl_1.fq")
    t0 = time.perf_counter()
    st1 = PL.reads_to_remap(ch, old.codes, new.codes, r1, r2, e1, None, counts=counts, max_occ=5000)
    out["with_exemption"] = {"decide_s": time.perf_counter() - t0, "pairs_reused": st1["reused"],
                             "pairs_remapped": st1["to_remap"], "block_set": st1["set"], "semantics": st1["semantics"]}
    remapped1 = fastq_names(e1)
    os.remove(e1)
    out["remap_s"] = mm2(new_fa, sub1, sub2, sub_sam)
    remapped = fastq_names(sub1)
    os.remove(sub1)
    os.remove(sub2)
    names = fastq_order(r1)
    # every side is compared as samtools prints it from BAM: minimap2 writes de:f with four decimals
    # (0.0200), samtools without trailing zeros (0.02), so raw text against BAM text would differ
    sub_u = J(tag + "_sub.unsorted.bam")
    to_bam_unsorted(sub_sam, sub_u)
    gO, gF, gS = bam_groups(old_bam), bam_groups(full_u), bam_groups(sub_u)
    c = {"reused_differ": 0, "remapped_differ": 0, "changed": 0, "remapped_unchanged": 0, "reused1": 0,
         "reused1_differ": 0}
    merged_sam = J(tag + "_merged.sam")
    with open(merged_sam, "w") as f:
        f.writelines(B20.sam_header(sub_sam))
        for nm in names:
            n1, l1 = next(gO)
            n2, l2 = next(gF)
            assert n1 == nm == n2, (nm, n1, n2)
            same = l1 == l2
            c["changed"] += not same
            if nm not in remapped1:
                c["reused1"] += 1
                c["reused1_differ"] += not same
            if nm not in remapped:
                c["reused_differ"] += not same
                f.writelines(l1)
            else:
                n3, l3 = next(gS)
                assert n3 == nm
                c["remapped_differ"] += l3 != l2
                c["remapped_unchanged"] += same
                f.writelines(l3)
    for g in (gO, gF, gS):
        for _ in g:
            pass
    os.remove(sub_u)
    out["alignments"] = {"pairs_whose_alignment_changed": c["changed"],
                         "reused_pairs_differing_from_full_remap": c["reused_differ"],
                         "remapped_pairs_differing_from_full_remap": c["remapped_differ"],
                         "remapped_but_unchanged": c["remapped_unchanged"],
                         "pairs_reused_with_exemption": c["reused1"],
                         "reused_with_exemption_differing_from_full_remap": c["reused1_differ"]}
    full_bam, merged_bam = J(tag + "_full.bam"), J(tag + "_merged.bam")
    B20.pysam_run("bam", merged_sam, merged_bam)
    os.remove(merged_sam)
    B20.pysam_run("bam", full_u, full_bam)
    os.remove(full_u)
    # call regions from the old records of the re-mapped pairs and their new records
    old_sam = J(tag + "_old.sam")
    bam_to_sam(old_bam, old_sam)
    t0 = time.perf_counter()
    reg = PL.recall_regions(ch, old_sam, sub_sam, pad=B20.PAD_CALLS, guard=B20.GUARD_CALLS)
    out["regions_s"] = time.perf_counter() - t0
    os.remove(old_sam)
    os.remove(sub_sam)
    full_vcf = J(tag + "_full.vcf")
    out["full_call_s"] = B20.pysam_run("call", new_fa, full_bam, full_vcf)
    bed = J("compute.bed")
    PL.write_bed(bed, "chr21", reg["compute"])
    reg_vcf = J(tag + "_regions.vcf")
    if reg["compute"]:
        out["region_call_s"] = B20.pysam_run("call", new_fa, merged_bam, reg_vcf, "-R", bed)
        fresh = B20.vcf_body(reg_vcf)
    else:
        out["region_call_s"], fresh = 0.0, []
    regions = [tuple(x) for x in reg["regions"]]
    kept = [x for x in old_calls if not B20.in_ivs(regions, int(x.split("\t", 2)[1]) - 1)]
    merged = sorted(kept + [x for x in fresh if B20.in_ivs(regions, int(x.split("\t", 2)[1]) - 1)],
                    key=lambda x: int(x.split("\t", 2)[1]))
    full = B20.vcf_body(full_vcf)

    def ndiff(x, y):
        return sum(1 for a, b in zip(x, y) if a != b) + abs(len(x) - len(y))
    out["calls"] = {"regions": len(regions), "region_bases": reg["region_bases"],
                    "fraction_replaced": reg["region_bases"] / new.n,
                    "computed_bases_with_guard": sum(b - a for a, b in reg["compute"]),
                    "fraction_computed": sum(b - a for a, b in reg["compute"]) / new.n,
                    "records_full": len(full), "records_kept": len(kept), "records_recomputed": len(merged) - len(kept),
                    "merged_equals_full_every_field": merged == full,
                    "lines_differing_every_field": ndiff(merged, full),
                    "lines_differing_without_z_scores": ndiff([B20.drop_z(x) for x in merged], [B20.drop_z(x) for x in full])}
    for p in (full_bam, full_bam + ".bai", merged_bam, merged_bam + ".bai", full_vcf, full_vcf + ".bcf", reg_vcf,
              reg_vcf + ".bcf", bed):
        if os.path.exists(p):
            os.remove(p)
    return out


def main():
    os.makedirs(WORK, exist_ok=True)
    t_all = time.perf_counter()
    old = B19.Ref.from_fasta("GRCh38 chr21", CHR21)
    ref_fa = W20("R.fa")
    if not os.path.exists(ref_fa + ".fai"):                 # B20 writes it; a reproduction from scratch does not
        os.makedirs(B20.WORK, exist_ok=True)
        B20.write_fasta(ref_fa, [("chr21", old.codes)])
        B20.pysam_run("faidx", ref_fa)
    res = {"updates": {}, "read_sets": {}}
    resume = None
    if os.environ.get("B24_RESUME"):           # keep the (update, read set) results already recorded
        with open(os.path.join(RESULTS, OUT + ".json")) as f:
            resume = json.load(f)
        res = resume
    t0 = time.perf_counter()
    counts = RU.KmerCounts(old.codes, 21)
    res["kmer_counts_s"] = time.perf_counter() - t0

    if not os.environ.get("B24_SKIP_B20_ABLATION") and not (resume and "b20_update_exemption_ablation" in resume):
        # the exemption ablation on B20's own update (five false duplications masked), classification only
        ch5, new5, _, _ = B19.certify_change(old, pieces_masks(old, B19.MASKS21))
        abl = {}
        for label, mo in (("with exemption (max_occ 5,000)", 5000), ("no exemption", 1 << 62)):
            t0 = time.perf_counter()
            st = PL.reads_to_remap(ch5, old.codes, new5.codes, W20("reads_1.fq"), W20("reads_2.fq"), None, None,
                                   max_occ=None if mo == 1 << 62 else mo, counts=counts)
            abl[label] = {"decide_s": time.perf_counter() - t0, "pairs": st["pairs"], "pairs_reused": st["reused"],
                          "pairs_remapped": st["to_remap"], "block_set": st["set"]}
            print("B20 update,", label, abl[label], flush=True)
        res["b20_update_exemption_ablation"] = abl
        save(OUT, res)
        del ch5, new5

    updates = []
    for label, pieces, info in update_specs(old):
        t0 = time.perf_counter()
        ch, new, cert, cost = B19.certify_change(old, pieces)
        fa = J(label.replace(" ", "_") + ".fa")
        B20.write_fasta(fa, [("chr21", new.codes)])
        B20.pysam_run("faidx", fa)
        info = dict(info, certificate=cost, certify_build_and_write_s=time.perf_counter() - t0)
        updates.append((label, {"change": ch, "old": old, "new": new, "fasta": fa}, info))
        res["updates"].setdefault(label, {})["info"] = info
        print("certified", label, cost["certificate_compact_bytes"], "bytes", flush=True)

    read_sets = [] if os.environ.get("B24_ONLY_REAL") else [("simulated", (W20("reads_1.fq"), W20("reads_2.fq")))]
    if REAL:
        for sample in ("NA12878", "NA19401"):
            r1, r2 = J(sample + "_1.fq"), J(sample + "_2.fq")
            p = subprocess.run([sys.executable, "-c", FASTQ_PY, os.path.join(REAL, sample + ".chr21_22.bam"), r1, r2],
                               check=True, env=pysam_env(), capture_output=True, text=True)
            res["read_sets"][sample] = {"pairs_on_chr21": int(p.stdout.strip())}
            read_sets.append((sample, (r1, r2)))
    for name, (r1, r2) in read_sets[::-1]:             # the small real sets first
        if name == "simulated" and os.environ.get("B24_ONLY_REAL"):
            continue
        todo = [u for u in updates if name not in res["updates"].get(u[0], {})]
        if not todo:
            continue
        old_sam, old_bam = J("old_%s.sam" % name), J("old_%s.bam" % name)
        res["read_sets"].setdefault(name, {})["old_map_s"] = mm2(ref_fa, r1, r2, old_sam)
        to_bam_unsorted(old_sam, old_bam)
        if name == "simulated":
            old_calls = B20.vcf_body(W20("calls_original.vcf"))
            with open(os.path.join(RESULTS, "b20_reads.json")) as f:
                res["read_sets"][name]["old_call_s"] = json.load(f)["call_s"]["original"]     # B20's own run
        else:
            sorted_bam = J("old_%s.sorted.bam" % name)
            B20.pysam_run("bam", old_sam, sorted_bam)
            vcf = J("old_%s.vcf" % name)
            res["read_sets"][name]["old_call_s"] = B20.pysam_run("call", ref_fa, sorted_bam, vcf)
            old_calls = B20.vcf_body(vcf)
        os.remove(old_sam)
        res["read_sets"][name]["old_calls"] = len(old_calls)
        for label, upd, info in todo:
            print("==", label, name, flush=True)
            r = run_update(label, upd, (r1, r2), name, old_bam, old_calls, counts)
            res["updates"][label][name] = r
            print(json.dumps({k: v for k, v in r.items() if k in ("pairs", "pairs_reused", "alignments", "calls")}), flush=True)
            save(OUT, res)
        os.remove(old_bam)
    res["total_s"] = time.perf_counter() - t_all
    save(OUT, res)


if __name__ == "__main__":
    main()
