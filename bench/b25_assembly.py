"""B25: certified reuse on a two-sequence reference, with updates that move coordinates.

The fourth review asked for complete references and real data, and B20/B24 tested only one
sequence and updates that keep coordinates. B25 uses GRCh38 chr21 and chr22 as one reference (two
sequences) and four held-out updates, three of which move coordinates:

  homopolymer indels  1,000 single-base insertions or deletions at the first base of homopolymer
                      runs of at least 5 bases (seed 25), split between the two chromosomes in
                      proportion to their non-N length: the commonest correction of assemblies;
  major alleles       on chr21, the gnomAD r2.1.1 SNVs and indels whose alternate allele frequency
                      exceeds 0.5, where the reference allele matches (non-overlapping): a dense
                      update with real indels, chr22 unchanged;
  chr22 structure     on chr22, a 5-kb deletion (25.000 Mb), a 2-kb insertion of new sequence
                      (30.000 Mb) and a 50-kb block moved from 35.000 to 40.000 Mb; chr21 unchanged;
  masks + points      chr21's five false duplications masked (B20's update) and 500 single-base
                      substitutions on chr22: both sequences changed, coordinates kept.

Each changed sequence has its own certificate; `gl1seq.pipeline.AssemblyChange` binds them to the
old sequences by id. Reads are classified with the 3.3a3 default (align/minimap2-sr/2, no exemption
for frequent k-mers); under a certificate that moves coordinates, pairs whose old placement was not
unique are re-mapped too (`pipeline.tied_pairs`, rule "unique": a primary or supplementary record
with MAPQ below 60, an overlapping other chain s2 > 0, or a supplementary record), because minimap2
orders equal candidates by a hash that includes reference positions. For every pair that rule
re-maps although its k-mers would allow reuse, what moving its old records would have given is
compared with full re-mapping too, so each weaker rule of `pipeline.TIE_RULES` (none; chain ties;
ties = MAPQ 0, chain tie or equal parts; any other chain) is measured in the same run: the pairs it
would move and how many of them differ, and what a 1% audit (`reuse-reads --audit`) of the pairs
each rule moves would have found. The old records of reused pairs are moved into the new coordinates
(`translate_sam_record`) and compared with full re-mapping record for record, as samtools prints
each from BAM; the call regions come from `recall_regions_assembly`, bcftools runs on them with the
2-kb guard band, and the merged calls (`merge_calls`: old records outside the regions, moved; new
ones inside) are compared with full recalling line for line, every field included.

Read sets: simulated, the first 1,000,000 of B20's HG002 chr21 pairs and 500,000 chr22 pairs
simulated from GRCh38 chr22 with wgsim (-e 0.002, mutation rate 0.001, 15% indels, seed 25); and
the real NA12878 and NA19401 pairs of the nf-core test subsets whose mates both lie on chr21 or
chr22 (2 x 150 bp, New York Genome Center).

Run after b20_reads.py and b24_heldout.py, with their environment: python3 -I b25_assembly.py
(B25_RESUME=1 keeps the tests already in the results file and runs only the others; the updates
and read sets are deterministic.)
"""
import gzip
import json
import os
import random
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

WORK = os.path.join(B20.WORK, "b25")
OUT = os.environ.get("B25_OUT", "b25_assembly")
NAMES = ["chr21", "chr22"]
# what a 1% audit (gsq reuse-reads --audit 0.01) would have sampled under each rule; a real run draws
# its key at random, a fixed one keeps this benchmark reproducible
AUDIT_KEY, AUDIT_FRACTION = b"gl1seq-b25-audit", 0.01
CODE = {"A": 1, "C": 2, "G": 4, "T": 8}

FASTQ_PY = r'''
import sys
import pysam
bam, out1, out2 = sys.argv[1:4]
keep = {"chr21", "chr22"}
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


def mm2_index(fa):
    mmi = fa + ".mmi"
    if not os.path.exists(mmi):
        B20.run([os.path.join(B20.TOOLS, "bin", "minimap2"), "-x", "sr", "-d", mmi, fa])
    return mmi


def mm2(fa, r1, r2, out):
    return B20.run([os.path.join(B20.TOOLS, "bin", "minimap2")] + B24.OPTS + [mm2_index(fa), r1, r2], out)


# ----------------------------------------------------------------------------- updates
def pieces_of_edits(ref, edits):
    """Edits [(pos, deleted, inserted codes)], sorted and non-overlapping, as a piece table."""
    T = S.Tree.of(ref.tree)
    pieces, pos = [], 0
    for p, d, ins in sorted(edits):
        if p < pos:
            raise ValueError("overlapping edits")
        if p > pos:
            pieces.append(S.Ref(T, pos, p))
        if ins:
            pieces.append(S.Lit(bytes(ins)))
        pos = p + d
    if pos < ref.n:
        pieces.append(S.Ref(T, pos, ref.n))
    return pieces


def homopolymer_runs(codes, min_len=5):
    out, i, n = [], 0, len(codes)
    while i < n:
        j = i
        while j < n and codes[j] == codes[i]:
            j += 1
        if codes[i] in (1, 2, 4, 8) and j - i >= min_len:
            out.append((i, j - i, codes[i]))
        i = j
    return out


def homopolymer_indels(refs, total=1000, seed=25):
    rng = random.Random(seed)
    nonN = {nm: r.n - r.codes.count(15) for nm, r in refs.items()}
    out = {}
    for nm, r in refs.items():
        k = round(total * nonN[nm] / sum(nonN.values()))
        runs = homopolymer_runs(r.codes)
        chosen = sorted(rng.sample(runs, k))
        edits = []
        for p, ln, c in chosen:
            edits.append((p, 0, [c]) if rng.random() < 0.5 else (p, 1, []))
        out[nm] = edits
    return out


def major_alleles_with_indels(ref, path=B24.GNOMAD21, min_af=0.5):
    edits, last_end, skipped = [], -1, {"ref_mismatch": 0, "overlap": 0}
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 8)
            if c[0] != "chr21" or "," in c[4] or not set(c[3]) <= set(CODE) or not set(c[4]) <= set(CODE):
                continue
            af = None
            for kv in c[7].split(";"):
                if kv.startswith("AF="):
                    af = float(kv[3:])
                    break
            if af is None or af <= min_af:
                continue
            rows.append((int(c[1]) - 1, c[3], c[4]))
    snv = indel = 0
    for p, r, a in sorted(rows):
        if ref.codes[p:p + len(r)] != bytes(CODE[x] for x in r):
            skipped["ref_mismatch"] += 1
            continue
        if p <= last_end:
            skipped["overlap"] += 1
            continue
        # shared first base (VCF anchor) kept as a copy: delete the rest of REF, insert the rest of ALT
        k = 1 if len(r) != len(a) and r[0] == a[0] else 0
        edits.append((p + k, len(r) - k, [CODE[x] for x in a[k:]]))
        last_end = p + len(r) - 1
        if len(r) == len(a) == 1:
            snv += 1
        else:
            indel += 1
    return edits, {"snvs": snv, "indels": indel, **skipped}


def chr22_structure(ref, seed=25):
    rng = random.Random(seed)
    T = S.Tree.of(ref.tree)
    ins = bytes(rng.choice((1, 2, 4, 8)) for _ in range(2000))
    a, b, c, d, e = 25_000_000, 30_000_000, 35_000_000, 35_050_000, 40_000_000
    for p in (a, b, c, d, e):
        assert 15 not in ref.codes[p - 3000:p + 8000], p
    pieces = [S.Ref(T, 0, a), S.Ref(T, a + 5000, b), S.Lit(ins), S.Ref(T, b, c), S.Ref(T, d, e), S.Ref(T, c, d),
              S.Ref(T, e, ref.n)]
    return pieces, {"deleted": 5000, "inserted": 2000, "moved": d - c}


def point_substitutions(ref, n=500, seed=26):
    rng = random.Random(seed)
    chosen = set()
    while len(chosen) < n:
        p = rng.randrange(ref.n)
        if ref.codes[p] in (1, 2, 4, 8):
            chosen.add(p)
    cyc = {1: 2, 2: 4, 4: 8, 8: 1}
    return [(p, 1, [cyc[ref.codes[p]]]) for p in sorted(chosen)]


def masks_pieces(ref):
    return B24.pieces_masks(ref, B19.MASKS21)


def update_specs(refs):
    """B25's four updates: (label, {sequence name: pieces}, info)."""
    hp = homopolymer_indels(refs)
    maj, maj_info = major_alleles_with_indels(refs["chr21"])
    st_pieces, st_info = chr22_structure(refs["chr22"])
    return [
        ("homopolymer indels", {nm: pieces_of_edits(refs[nm], hp[nm]) for nm in NAMES},
         {"indels": {nm: len(hp[nm]) for nm in NAMES}}),
        ("major alleles", {"chr21": pieces_of_edits(refs["chr21"], maj)}, maj_info),
        ("chr22 structure", {"chr22": st_pieces}, st_info),
        ("masks + points", {"chr21": masks_pieces(refs["chr21"]),
                            "chr22": pieces_of_edits(refs["chr22"], point_substitutions(refs["chr22"]))},
         {"masks_chr21": len(B19.MASKS21), "substitutions_chr22": 500}),
    ]


def certify_assembly(refs, pieces_by_name, names=None):
    """One certificate per changed sequence and the AssemblyChange that binds them: (asm, costs,
    {name: certificate})."""
    names = names or NAMES
    changes, new_codes, costs, certs = {}, {}, {}, {}
    for nm, pieces in pieces_by_name.items():
        ch, new, cert, cost = B19.certify_change(refs[nm], pieces)
        changes[nm], new_codes[nm], costs[nm], certs[nm] = ch, new.codes, cost, cert
    asm = PL.AssemblyChange(names, changes, {nm: refs[nm].n for nm in names}, {nm: refs[nm].codes for nm in names},
                            {nm: new_codes.get(nm, refs[nm].codes) for nm in names})
    return asm, costs, certs


# ----------------------------------------------------------------------------- one test
def ambiguity_from_bam(old_bam):
    """`pipeline.ambiguity` over an unsorted BAM streamed through samtools view: read name -> reasons."""
    tmp = J("amb_old.sam")
    B24.bam_to_sam(old_bam, tmp)
    amb = PL.ambiguity(tmp)
    os.remove(tmp)
    return {k.decode(): v for k, v in amb.items()}


def run_update(label, asm, new_fa, reads, set_name, old_bam, old_vcf, amb):
    r1, r2 = reads
    tag = label.replace(" ", "_").replace("+", "and") + "_" + set_name
    out = {}
    moving = not asm.coordinate_preserving()
    full_sam, full_u = J(tag + "_full.sam"), J(tag + "_full.unsorted.bam")
    out["full_map_s"] = mm2(new_fa, r1, r2, full_sam)
    B24.to_bam_unsorted(full_sam, full_u)
    os.remove(full_sam)
    sub1, sub2, sub_sam, sub_u = J("sub_1.fq"), J("sub_2.fq"), J(tag + "_sub.sam"), J(tag + "_sub.unsorted.bam")
    force = {k.encode() for k in amb} if moving else None        # rule "unique": every reason
    t0 = time.perf_counter()
    st = PL.reads_to_remap(asm, None, None, r1, r2, sub1, sub2, names=True, force=force)
    out["decide_s"] = time.perf_counter() - t0
    out.update({"pairs": st["pairs"], "pairs_reused": st["reused"], "pairs_remapped": st["to_remap"],
                "fraction_reused": st["reused"] / max(1, st["pairs"]), "semantics": st["semantics"],
                "coordinates_move": moving, "tied_pairs_forced": st.get("forced", 0), "tie_rule": "unique",
                "block_set": st.get("set", 0), "zone_symbols": st.get("zone_symbols", 0)})
    out["remap_s"] = mm2(new_fa, sub1, sub2, sub_sam)
    remapped = B24.fastq_names(sub1)
    os.remove(sub1)
    os.remove(sub2)
    B24.to_bam_unsorted(sub_sam, sub_u)
    names = B24.fastq_order(r1)
    tr = PL.Translator(asm)
    gO, gF, gS = B24.bam_groups(old_bam), B24.bam_groups(full_u), B24.bam_groups(sub_u)
    c = {"reused_differ": 0, "remapped_differ": 0, "changed": 0, "remapped_unchanged": 0, "translation_refused": 0,
         "reused_moved": 0, "tied_forced_would_differ": 0, "tied_forced": 0}
    # forced pairs: not unique, and not blocked by their k-mers (blocked ones are re-mapped anyway)
    tied_forced = {x.decode() for x in st.get("forced_names", ())}
    rules = {r: set(v) for r, v in PL.TIE_RULES.items()}
    per_rule = {r: {"reasons": sorted(v), "pairs_moved": 0, "moved_pairs_differing_from_full_remap": 0,
                    "audit_1pct": {"sampled": 0, "differing": 0}, "examples": []} for r, v in rules.items()}
    by_reason = {r: {"pairs": 0, "would_differ": 0} for r in PL.AMBIGUITY}
    examples = []
    merged_sam = J(tag + "_merged.sam")
    t_tr = 0.0
    with open(merged_sam, "w") as f:
        f.writelines(B20.sam_header(sub_sam))
        for nm in names:
            n1, l1 = next(gO)
            n2, l2 = next(gF)
            assert n1 == nm == n2, (nm, n1, n2)
            t0 = time.perf_counter()
            try:
                moved = [PL.translate_sam_record(x.encode(), tr).decode() for x in l1]
            except RU.ReuseError:
                moved = None
            t_tr += time.perf_counter() - t0
            same = moved == l2
            c["changed"] += not same
            if nm not in remapped:
                if moved is None:
                    c["translation_refused"] += 1
                    moved = l1
                c["reused_differ"] += not same
                c["reused_moved"] += moved != l1
                if not same and len(examples) < 5:
                    examples.append({"old": l1, "moved": moved, "full": l2})
                if moving:
                    pick = PL.audit_pick(AUDIT_KEY, nm.encode(), AUDIT_FRACTION)
                    for r in rules:
                        per_rule[r]["pairs_moved"] += 1
                        per_rule[r]["moved_pairs_differing_from_full_remap"] += not same
                        per_rule[r]["audit_1pct"]["sampled"] += pick
                        per_rule[r]["audit_1pct"]["differing"] += pick and not same
                f.writelines(moved)
            else:
                n3, l3 = next(gS)
                assert n3 == nm
                c["remapped_differ"] += l3 != l2
                c["remapped_unchanged"] += same
                if nm in tied_forced:
                    # what moving the old records would have given (the rule re-maps the pair)
                    why = amb[nm]
                    c["tied_forced"] += 1
                    c["tied_forced_would_differ"] += not same
                    for x in why:
                        by_reason[x]["pairs"] += 1
                        by_reason[x]["would_differ"] += not same
                    pick = PL.audit_pick(AUDIT_KEY, nm.encode(), AUDIT_FRACTION)
                    for r, keep in rules.items():
                        if not (why & keep):
                            q = per_rule[r]
                            q["pairs_moved"] += 1
                            q["moved_pairs_differing_from_full_remap"] += not same
                            q["audit_1pct"]["sampled"] += pick
                            q["audit_1pct"]["differing"] += pick and not same
                            if not same and len(q["examples"]) < 3:
                                q["examples"].append({"reasons": sorted(why), "old": l1, "moved": moved, "full": l2})
                f.writelines(l3)
    for g in (gO, gF, gS):
        for _ in g:
            pass
    os.remove(sub_u)
    out["translate_s"] = t_tr
    out["alignments"] = {"pairs_whose_alignment_changed": c["changed"],
                         "reused_pairs_differing_from_full_remap": c["reused_differ"],
                         "reused_pairs_moved_to_new_coordinates": c["reused_moved"],
                         "reused_pairs_whose_translation_was_refused": c["translation_refused"],
                         "remapped_pairs_differing_from_full_remap": c["remapped_differ"],
                         "remapped_but_unchanged": c["remapped_unchanged"],
                         "tied_pairs_remapped": c["tied_forced"],
                         "tied_pairs_whose_translation_would_differ": c["tied_forced_would_differ"],
                         "examples": examples}
    if moving:
        for q in per_rule.values():
            a = q["audit_1pct"]
            a["rate_upper_95"] = PL.binomial_upper(a["differing"], a["sampled"])
        out["tie_rules"] = per_rule
        out["not_unique_by_reason"] = by_reason
    full_bam, merged_bam = J(tag + "_full.bam"), J(tag + "_merged.bam")
    B20.pysam_run("bam", merged_sam, merged_bam)
    os.remove(merged_sam)
    B20.pysam_run("bam", full_u, full_bam)
    os.remove(full_u)
    old_sam = J(tag + "_old.sam")
    B24.bam_to_sam(old_bam, old_sam)
    t0 = time.perf_counter()
    reg = PL.recall_regions_assembly(asm, old_sam, sub_sam, pad=B20.PAD_CALLS, guard=B20.GUARD_CALLS)
    out["regions_s"] = time.perf_counter() - t0
    os.remove(old_sam)
    os.remove(sub_sam)
    full_vcf = J(tag + "_full.vcf")
    out["full_call_s"] = B20.pysam_run("call", new_fa, full_bam, full_vcf, "--sample", set_name)
    bed = J("compute.bed")
    PL.write_bed_assembly(bed, reg["compute"], asm.names)
    reg_vcf = J(tag + "_regions.vcf")
    if reg["compute"]:
        out["region_call_s"] = B20.pysam_run("call", new_fa, merged_bam, reg_vcf, "-R", bed, "--sample", set_name)
    else:
        out["region_call_s"] = 0.0
        with open(full_vcf) as f, open(reg_vcf, "w") as o:
            o.writelines(line for line in f if line.startswith("#"))
    merged_vcf = J(tag + "_merged.vcf")
    t0 = time.perf_counter()
    mc = PL.merge_calls(asm, old_vcf, reg_vcf, reg["regions"], merged_vcf)
    out["merge_calls_s"] = time.perf_counter() - t0
    merged, full = B20.vcf_body(merged_vcf), B20.vcf_body(full_vcf)

    def ndiff(x, y):
        return sum(1 for a, b in zip(x, y) if a != b) + abs(len(x) - len(y))
    total = sum(asm.n_new.values())
    rb = reg["region_bases"]
    cb = sum(b - a for v in reg["compute"].values() for a, b in v)
    out["calls"] = {"regions": sum(len(v) for v in reg["regions"].values()), "region_bases": rb,
                    "fraction_replaced": rb / total, "computed_bases_with_guard": cb, "fraction_computed": cb / total,
                    "records_full": len(full), "records_kept": mc["records_kept"],
                    "records_recomputed": mc["records_recomputed"], "merged_equals_full_every_field": merged == full,
                    "lines_differing_every_field": ndiff(merged, full),
                    "lines_differing_without_z_scores": ndiff([B20.drop_z(x) for x in merged],
                                                              [B20.drop_z(x) for x in full])}
    if merged != full:
        out["calls"]["first_differences"] = [(a, b) for a, b in zip(merged, full) if a != b][:5]
    for p in (full_bam, full_bam + ".bai", merged_bam, merged_bam + ".bai", full_vcf, full_vcf + ".bcf", reg_vcf,
              reg_vcf + ".bcf", bed, merged_vcf):
        if os.path.exists(p):
            os.remove(p)
    return out


# ----------------------------------------------------------------------------- main
def main():
    os.makedirs(WORK, exist_ok=True)
    t_all = time.perf_counter()
    refs = {"chr21": B19.Ref.from_fasta("chr21", CHR21), "chr22": B19.Ref.from_fasta("chr22", CHR22)}
    old_fa = J("old.fa")
    if not os.path.exists(old_fa + ".fai"):
        B20.write_fasta(old_fa, [(nm, refs[nm].codes) for nm in NAMES])
        B20.pysam_run("faidx", old_fa)
    res = {"reference": {nm: {"n": refs[nm].n, "id": "0x" + refs[nm].tree.id.hex()} for nm in NAMES},
           "updates": {}, "read_sets": {}}
    prev = None
    if os.environ.get("B25_RESUME"):
        p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", OUT + ".json")
        if os.path.exists(p):
            with open(p) as f:
                prev = json.load(f)
            assert prev["reference"] == res["reference"], "the results file is for another reference"
            res["resumed"] = prev.get("resumed", 0) + 1
            res["earlier_runs_s"] = prev.get("earlier_runs_s", 0.0) + prev.get("total_s", prev.get("partial_s", 0.0))

    updates = []
    for label, pieces_by_name, info in update_specs(refs):
        t0 = time.perf_counter()
        asm, costs, _ = certify_assembly(refs, pieces_by_name)
        fa = J(label.replace(" ", "_").replace("+", "and") + ".fa")
        B20.write_fasta(fa, [(nm, asm.new[nm]) for nm in NAMES])
        B20.pysam_run("faidx", fa)
        mm2_index(fa)
        info = dict(info, certificates=costs, coordinate_preserving=asm.coordinate_preserving(),
                    new_lengths=asm.n_new, prepare_s=time.perf_counter() - t0)
        updates.append((label, asm, fa))
        res["updates"][label] = {"info": info}
        if prev:
            for sname, r in prev["updates"].get(label, {}).items():
                if sname != "info":
                    res["updates"][label][sname] = r
        print("certified", label, {nm: c["certificate_compact_bytes"] for nm, c in costs.items()}, flush=True)
        save(OUT, res)

    read_sets = []
    for sample in ("NA12878", "NA19401"):
        r1, r2 = J(sample + "_1.fq"), J(sample + "_2.fq")
        p = subprocess.run([sys.executable, "-c", FASTQ_PY, os.path.join(B24.REAL, sample + ".chr21_22.bam"), r1, r2],
                           check=True, env=B24.pysam_env(), capture_output=True, text=True)
        res["read_sets"][sample] = {"pairs_on_chr21_chr22": int(p.stdout.strip())}
        read_sets.append((sample, (r1, r2)))
    if not os.environ.get("B25_ONLY_REAL"):
        s1, s2 = J("sim_1.fq"), J("sim_2.fq")
        if not os.path.exists(s2):
            n21 = 1_000_000
            with open(B24.W20("reads_1.fq")) as a, open(B24.W20("reads_2.fq")) as b, open(s1, "w") as o1, \
                    open(s2, "w") as o2:
                for _ in range(4 * n21):
                    o1.write(a.readline())
                    o2.write(b.readline())
            fa22 = J("chr22_only.fa")
            B20.write_fasta(fa22, [("chr22", refs["chr22"].codes)])
            t1, t2 = J("sim22_1.fq"), J("sim22_2.fq")
            B20.run([os.path.join(B20.TOOLS, "bin", "wgsim"), "-S", "25", "-N", "500000", "-1", "150", "-2", "150",
                     "-d", "400", "-s", "50", "-e", "0.002", "-r", "0.001", "-R", "0.15", "-X", "0.3", fa22, t1, t2])
            for src, dst in ((t1, s1), (t2, s2)):
                with open(src) as f, open(dst, "a") as o:
                    for line in f:
                        o.write(line)
                os.remove(src)
            os.remove(fa22)
        res["read_sets"]["simulated"] = {"pairs_chr21_b20": 1_000_000, "pairs_chr22_wgsim": 500_000}
        read_sets.append(("simulated", (s1, s2)))

    for name, (r1, r2) in read_sets:
        todo = [u for u in updates if name not in res["updates"][u[0]]]
        if not todo:
            res["read_sets"][name] = prev["read_sets"][name]
            continue
        old_sam, old_bam = J("old_%s.sam" % name), J("old_%s.bam" % name)
        res["read_sets"][name]["old_map_s"] = mm2(old_fa, r1, r2, old_sam)
        B24.to_bam_unsorted(old_sam, old_bam)
        sorted_bam, old_vcf = J("old_%s.sorted.bam" % name), J("old_%s.vcf" % name)
        B20.pysam_run("bam", old_sam, sorted_bam)
        res["read_sets"][name]["old_call_s"] = B20.pysam_run("call", old_fa, sorted_bam, old_vcf, "--sample", name)
        os.remove(old_sam)
        for p in (sorted_bam, sorted_bam + ".bai"):
            os.remove(p)
        res["read_sets"][name]["old_calls"] = len(B20.vcf_body(old_vcf))
        amb = ambiguity_from_bam(old_bam)
        res["read_sets"][name]["not_unique_pairs"] = {
            "total": len(amb), **{x: sum(1 for v in amb.values() if x in v) for x in PL.AMBIGUITY},
            "by_rule": {r: sum(1 for v in amb.values() if v & set(k)) for r, k in PL.TIE_RULES.items()}}
        for label, asm, fa in todo:
            print("==", label, name, flush=True)
            r = run_update(label, asm, fa, (r1, r2), name, old_bam, old_vcf, amb)
            res["updates"][label][name] = r
            print(json.dumps({k: v for k, v in r.items() if k in ("pairs", "pairs_reused", "alignments", "calls")},
                             default=str)[:1500], flush=True)
            res["partial_s"] = time.perf_counter() - t_all
            save(OUT, res)
        os.remove(old_bam)
    res.pop("partial_s", None)
    res["total_s"] = time.perf_counter() - t_all
    save(OUT, res)


if __name__ == "__main__":
    main()
