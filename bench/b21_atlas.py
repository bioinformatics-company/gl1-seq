"""B21: a pilot atlas of reference and annotation changes and of the results that survive them.

The 3.2 review asked for a designed study of pinned reference and annotation releases that answers
scientific questions: which classes of computational results survive reference changes; which
genomic contexts produce the most consequential changes; how often apparent protein discrepancies
disappear after matching transcript models and releases; which disagreements persist and warrant
curation. Genes are the biological unit counted (a gene is affected when any of its transcripts
is); transcripts are reported too.

Pinned inputs
  assemblies  GRCh37 chr21 (hg19) and chr22; GRCh38 chr21 (analysis set, bwakit hs38DH) and chr22
              (hg38); CHM13 v2.0 chr21 (the only CHM13 chromosome reachable from this environment)
  annotation  Ensembl 75 (GRCh37, chr22), Ensembl 111 (GRCh38.p14, chr22, protein coding), RefSeq
              (GRCh38, chr21)
  chains      Ensembl GRCh37<->GRCh38 chain files (as distributed with CrossMap)

Parts
  A  certified maps GRCh37->GRCh38 (chr21, chr22) and GRCh38->CHM13 (chr21), built from shared
     unique leaves (bench/b16_assembly_sv.py), verified; what changed, and where (contexts)
  B  coordinate conversion: certified lifting against CrossMap 0.7.4 with the Ensembl chains, both
     directions; every interval either tool lifts is checked for identical content
  C  proteins: on chr22 the four conditions (GRCh37+Ens75 -> GRCh38+Ens111) decompose every
     protein discrepancy into reference-driven and annotation-driven parts; on chr21 the
     reference-driven differences of RefSeq proteins between GRCh38 and GRCh37 are adjudicated
     with CHM13 (which assembly's allele a complete, independent assembly carries)
  D  false duplications: GRCh38 chr21 segments present twice in GRCh38 and once in CHM13, with
     their partner copies and genes (the scan behind B19 MASKS21)
  E  global semantics across GRCh38->CHM13: which transcripts' 32-mer uniqueness (uniq/1, within
     the chromosome) changes, decided from the certificate and checked by recounting

Run: B19 environment plus B21_GRCH37_21=<hg19 chr21 FASTA> B21_CHM13_21=<CHM13 v2.0 chr21 FASTA>
     python3 -I b21_atlas.py [A B C D E]
"""
import bisect
import json
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, RESULTS, save  # noqa: E402

from gl1seq import certify as CE  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402

import b16_assembly_sv as B16  # noqa: E402
import b19_reuse as B19  # noqa: E402

AN = B19.AN
WORK = os.path.join(os.environ.get("B19_WORK", "/tmp"), "b21")
PC = {"protein_coding"}
COMP = bytes.maketrans(bytes([1, 2, 4, 8]), bytes([8, 4, 2, 1]))


def rc_codes(c: bytes) -> bytes:
    return c.translate(COMP)[::-1]


_REFS = {}


def ref(label):
    """GRCh37/GRCh38/CHM13 chromosomes, loaded once."""
    if label not in _REFS:
        path = {"GRCh37 chr21": os.environ.get("B21_GRCH37_21"), "GRCh38 chr21": CHR21,
                "CHM13 chr21": os.environ.get("B21_CHM13_21"), "GRCh37 chr22": os.environ.get("B16_GRCH37"),
                "GRCh38 chr22": CHR22}[label]
        _REFS[label] = B19.Ref.from_fasta(label, path)
    return _REFS[label]


_MAPS = {}


# How each piece table is found. Revisions of one assembly share whole leaves, so shared unique
# leaves anchor it (b16); assemblies of different individuals differ about once per kilobase, so few
# leaves are shared and an aligner finds it (minimap2 -x asm5 --eqx, forward primary alignments). Either
# way the certificate is verified on its own: its soundness does not depend on how it was found.
ALIGNER_MAPS = {("GRCh38 chr21", "CHM13 chr21")}


def pieces_from_alignment(ra, rb, tag):
    """Pieces of rb over ra from minimap2's base-level alignment of rb to ra: '=' runs are copies,
    mismatches, insertions and unaligned or reverse-strand query ranges are letters."""
    import re
    os.makedirs(WORK, exist_ok=True)
    fa_a, fa_b, paf = (os.path.join(WORK, tag + x) for x in ("_target.fa", "_query.fa", ".paf"))
    aligned_now = False
    if not os.path.exists(paf):
        for path, r in ((fa_a, ra), (fa_b, rb)):
            with open(path, "w") as f:
                txt = B19.render(r.codes, B19.DNA)
                f.write(">s\n")
                for i in range(0, len(txt), 80):
                    f.write(txt[i:i + 80] + "\n")
        mm2 = os.path.join(os.environ["B20_TOOLS"], "bin", "minimap2")
        t0 = time.perf_counter()
        with open(paf, "w") as out:
            subprocess.run([mm2, "-x", "asm5", "-c", "--eqx", "--secondary=no", "-t", "2", fa_a, fa_b], check=True,
                           stdout=out, stderr=subprocess.DEVNULL)
        with open(paf + ".seconds", "w") as f:
            f.write("%.3f\n" % (time.perf_counter() - t0))
        aligned_now = True
        os.remove(fa_a)
        os.remove(fa_b)
    T = S.Tree.of(ra.tree)
    alns = []
    stats = {"alignments": 0, "reverse_strand_skipped": 0, "overlapping_skipped": 0,
             "aligned_now": aligned_now}         # minimap2 ran inside the caller's timer (counted there once)
    if os.path.exists(paf + ".seconds"):
        with open(paf + ".seconds") as f:
            stats["aligner_s"] = float(f.read())       # minimap2 -t 2, measured when the alignment was made
    with open(paf) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            tags = {x[:2]: x[5:] for x in c[12:]}
            if tags.get("tp") != "P":
                continue
            stats["alignments"] += 1
            if c[4] != "+":
                stats["reverse_strand_skipped"] += 1
                continue
            alns.append((int(c[2]), int(c[3]), int(c[7]), tags["cg"]))
    alns.sort()
    pieces, q = [], 0
    cb = rb.codes
    for qs, qe, ts, cg in alns:
        if qs < q:
            stats["overlapping_skipped"] += 1
            continue
        if qs > q:
            pieces.append(S.Lit(cb[q:qs]))
        t, qq = ts, qs
        for n, op in re.findall(r"(\d+)([=XIDM])", cg):
            n = int(n)
            if op == "=":
                pieces.append(S.Ref(T, t, t + n))
                t, qq = t + n, qq + n
            elif op in "XM":
                pieces.append(S.Lit(cb[qq:qq + n]))
                t, qq = t + n, qq + n
            elif op == "I":
                pieces.append(S.Lit(cb[qq:qq + n]))
                qq += n
            else:
                t += n
        q = qe
    if q < len(cb):
        pieces.append(S.Lit(cb[q:]))
    merged = []
    for pc in pieces:
        if merged and isinstance(pc, S.Lit) and isinstance(merged[-1], S.Lit):
            merged[-1] = S.Lit(merged[-1].codes + pc.codes)
        elif merged and isinstance(pc, S.Ref) and isinstance(merged[-1], S.Ref) and merged[-1].end == pc.start:
            merged[-1] = S.Ref(T, merged[-1].start, pc.end)
        elif len(pc):
            merged.append(pc)
    built = b"".join(ra.codes[p.start:p.end] if isinstance(p, S.Ref) else p.codes for p in merged)
    if built != cb:
        raise AssertionError("the alignment's pieces do not spell the query")
    stats["literal_bases"] = sum(len(p) for p in merged if isinstance(p, S.Lit))
    return merged, stats


def certified_map(a, b):
    """(Change, certificate cost, segments) for the piece table of b over a (cached)."""
    key = (a, b)
    if key not in _MAPS:
        ra, rb = ref(a), ref(b)
        t0 = time.perf_counter()
        if key in ALIGNER_MAPS:
            pieces, stats = pieces_from_alignment(ra, rb, (a + "_" + b).replace(" ", "_"))
            stats["method"] = "minimap2 -x asm5 --eqx"
        else:
            pieces, stats = B16.piece_table_between(ra.codes, ra.tree, rb.codes, rb.tree)
            stats["method"] = "shared unique leaves (b16)"
        t_table = time.perf_counter() - t0
        if not stats.pop("aligned_now", False):
            t_table += stats.get("aligner_s", 0.0)     # a cached alignment: add the time it took when made
        ch, _new, cert, cost = B19.certify_change(ra, pieces, rb.codes)
        cost["change_detection_s"] = t_table
        cost.update({k: v for k, v in stats.items()})
        _MAPS[key] = (ch, cost, ch.segments, cert)
    return _MAPS[key]


# ----------------------------------------------------------------------------- record lifting
def lift_record(rec, segs, n_out):
    """Carry a transcript through a certified map: every CDS interval needs exactly one strict image
    (a proven copy), in order; the TSS is carried when it has one. None when not carried."""
    imgs = CE.lift(segs, [tuple(x) for x in rec["cds"]], 0, True)
    if any(len(i) != 1 for i in imgs):
        return None
    cds = [list(i[0]) for i in imgs]
    if any(c[0] < p[1] for p, c in zip(cds, cds[1:])):
        return None
    t = rec.get("tss")
    tss = None
    if t is not None and t < n_out + 10**12:
        im = CE.lift(segs, [(t, t + 1)], 0, True)[0]
        tss = im[0][0] if len(im) == 1 else None
    return dict(rec, cds=cds, tss=tss)


def origin_record(rec, segs):
    """Carry a transcript of a certificate's output back to its input: every CDS interval must come
    whole from one copied part. None when not carried."""
    parts = CE.origin(segs, [tuple(x) for x in rec["cds"]])
    cds = []
    for (a, b), p in zip(rec["cds"], parts):
        if len(p) != 1 or p[0][2] != 0 or p[0][0] != a or p[0][1] != b:
            return None
        cds.append([p[0][3], p[0][3] + (b - a)])
    if any(c[0] < q[1] for q, c in zip(cds, cds[1:])):
        return None
    t = rec.get("tss")
    tss = None
    if t is not None:
        p = CE.origin(segs, [(t, t + 1)])[0]
        tss = p[0][3] if len(p) == 1 and p[0][2] == 0 else None
    return dict(rec, cds=cds, tss=tss)


def refseq21():
    """RefSeq coding transcripts of GRCh38 chr21 (the Ensembl 111 file holds chr19 and chr22 only, and
    the GENCODE file reachable here is a 30-gene subset)."""
    return AN.read_gtf(os.environ["B19_REFSEQ21_GTF"], "chr21")


def protein(r, rec):
    try:
        return RU.semantics("protein/1").compute(r.read, rec, {}, r.n)
    except (RU.ReuseError, ValueError, KeyError):
        return None


def cds_codes(r, rec):
    return RU._spliced(r.read, rec["cds"], rec["strand"])


def cds_position(rec, off):
    """Genomic position of spliced CDS offset `off` (transcript order)."""
    ivs = rec["cds"] if rec["strand"] == "+" else rec["cds"][::-1]
    for s, e in ivs:
        ln = e - s
        if off < ln:
            return s + off if rec["strand"] == "+" else e - 1 - off
        off -= ln
    return None


def gene_counts(rows, key):
    """Transcripts and genes with rows[i][key] true."""
    genes = {}
    for r in rows:
        genes.setdefault(r["gene"], False)
        genes[r["gene"]] |= bool(r[key])
    return {"transcripts": sum(1 for r in rows if r[key]), "genes": sum(genes.values())}


# ----------------------------------------------------------------------------- A: maps and contexts
def contexts(r, window=10_000, k=32):
    """Per 10-kb window of a sequence: 'gap' (half N or more), 'duplicated' (half or more of its
    32-mers occur again in the chromosome), else 'unique'."""
    counts = RU.KmerCounts(r.codes, k)
    a = np.frombuffer(r.codes, np.uint8)
    nwin = (len(a) + window - 1) // window
    multi = np.zeros(nwin)
    valid = np.zeros(nwin)
    for i in range(0, max(1, len(a) - k + 1), 1 << 22):
        v, ok = RU.kmers(a[i:i + (1 << 22) + k - 1], k)
        pos = np.nonzero(ok)[0] + i
        c = counts.count(v[ok])
        np.add.at(valid, pos // window, 1)
        np.add.at(multi, pos // window, (c >= 2).astype(float))
    nfrac = np.array([np.count_nonzero(a[w * window:(w + 1) * window] == 15) / max(1, len(a[w * window:(w + 1) * window]))
                      for w in range(nwin)])
    lab = np.where(nfrac >= 0.5, 0, np.where(multi / np.maximum(valid, 1) >= 0.5, 1, 2))
    return lab, counts


CTX = ("gap", "duplicated", "unique")


def part_a():
    out = {}
    for a, b in (("GRCh37 chr22", "GRCh38 chr22"), ("GRCh37 chr21", "GRCh38 chr21"), ("GRCh38 chr21", "CHM13 chr21")):
        print("== map", a, "->", b, flush=True)
        ch, cost, segs, cert = certified_map(a, b)
        rb, ra = ref(b), ref(a)
        lab, _ = contexts(rb)
        window = 10_000
        copied = np.zeros(len(lab))
        lit = np.zeros(len(lab))
        for o0, o1, k, s in segs:
            x = o0
            while x < o1:
                w = x // window
                y = min(o1, (w + 1) * window)
                (copied if k is not None else lit)[w] += y - x
                x = y
        # bases of the output that are N in literal pieces (gaps left or opened) vs new sequence
        lit_n = sum(rb.codes[o0:o1].count(15) for o0, o1, k, s in segs if k is None)
        lit_total = sum(o1 - o0 for o0, o1, k, s in segs if k is None)
        # input bases that no piece copies (removed or replaced), and input N bases filled
        covered = sorted((s, s + (o1 - o0)) for o0, o1, k, s in segs if k == 0)
        merged = B19_merge(covered)
        uncopied = ra.n - sum(e - s for s, e in merged)
        in_n_runs = B16.n_runs(ra.codes)
        filled = 0
        for s, e in in_n_runs:
            filled += (e - s) - sum(max(0, min(e, y) - max(s, x)) for x, y in merged)
        ctx = {}
        tot_lit = lit.sum()
        # the baseline for enrichment leaves out gap windows: N runs are copied from any N run of the
        # input and change little by construction (3.3: enrichments over the whole output kept as
        # "enrichment_all_windows")
        ng = lab != CTX.index("gap")
        ng_out, ng_lit = float((copied[ng] + lit[ng]).sum()), float(lit[ng].sum())
        for i, name in enumerate(CTX):
            m = lab == i
            ctx[name] = {"output_bases": int(copied[m].sum() + lit[m].sum()), "changed_bases": int(lit[m].sum()),
                         "share_of_changes": float(lit[m].sum() / max(1, tot_lit)),
                         "share_of_output": float((copied[m].sum() + lit[m].sum()) / max(1, rb.n))}
            ctx[name]["enrichment_all_windows"] = ctx[name]["share_of_changes"] / max(1e-12, ctx[name]["share_of_output"])
            if name != "gap":
                ctx[name]["share_of_nongap_changes"] = float(lit[m].sum() / max(1.0, ng_lit))
                ctx[name]["share_of_nongap_output"] = float((copied[m].sum() + lit[m].sum()) / max(1.0, ng_out))
                ctx[name]["enrichment"] = ctx[name]["share_of_nongap_changes"] / max(1e-12, ctx[name]["share_of_nongap_output"])
        out_N = rb.codes.count(15)
        copied_total = int(sum(o1 - o0 for o0, o1, k, s in segs if k is not None))
        out["%s -> %s" % (a, b)] = {
            "certificate": cost, "input_n": ra.n, "output_n": rb.n,
            "copied_output_bases": copied_total,
            "literal_output_bases": int(lit_total), "literal_output_N": int(lit_n),
            "output_N": int(out_N),
            # copied fraction over non-N bases: N runs are copied by reference from any N run of the input
            "copied_output_nonN": int((rb.n - out_N) - (lit_total - lit_n)),
            "copied_fraction_of_nonN": float(((rb.n - out_N) - (lit_total - lit_n)) / max(1, rb.n - out_N)),
            "input_bases_not_copied": int(uncopied), "input_N_bases_not_copied": int(filled),
            "contexts": ctx}
        print("  ", json.dumps({k: v for k, v in out["%s -> %s" % (a, b)].items() if k != "contexts"})[:900], flush=True)
        print("  ", json.dumps(ctx), flush=True)
    return out


def B19_merge(iv):
    out = []
    for a, b in iv:
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


# ----------------------------------------------------------------------------- B: coordinate conversion
def crossmap_bed(chain, intervals, name):
    os.makedirs(WORK, exist_ok=True)
    src = os.path.join(WORK, name + ".bed")
    dst = os.path.join(WORK, name + ".lifted.bed")
    with open(src, "w") as f:
        for i, (chrom, a, b, strand) in enumerate(intervals):
            f.write("%s\t%d\t%d\ti%d\t0\t%s\n" % (chrom, a, b, i, strand))
    t = B19.crossmap("bed", chain, src, dst)
    hits = {}
    with open(dst) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 6:
                continue
            i = int(c[3].split("(")[0][1:]) if c[3].startswith("i") else None
            if i is None:
                continue
            hits.setdefault(i, []).append((c[0], int(c[1]), int(c[2]), c[5]))
    return hits, t


def compare_lifts(src, dst, intervals, certified, crossmap):
    """Categories for every interval: what each tool returned and whether the content is identical."""
    cat = {"both, same place": 0, "both, different place": 0, "CrossMap only, identical content": 0,
           "CrossMap only, content differs": 0, "CrossMap only, split or resized": 0,
           "certified only": 0, "neither": 0}
    differs_examples = []
    for i, (chrom, a, b, strand) in enumerate(intervals):
        cimg = certified[i]
        hits = crossmap.get(i, [])
        whole = len(hits) == 1 and hits[0][2] - hits[0][1] == b - a
        if cimg is not None and whole:
            cat["both, same place" if (hits[0][1], hits[0][2]) == cimg else "both, different place"] += 1
        elif cimg is not None:
            cat["certified only"] += 1
        elif whole:
            _, x, y, st = hits[0]
            s_codes = src.codes[a:b]
            t_codes = dst.codes[x:y] if st == strand else rc_codes(dst.codes[x:y])
            if s_codes == t_codes:
                cat["CrossMap only, identical content"] += 1
            else:
                cat["CrossMap only, content differs"] += 1
                if len(differs_examples) < 25:
                    nd = sum(1 for p, q in zip(s_codes, t_codes) if p != q)
                    differs_examples.append({"source": [a, b], "crossmap": [x, y], "bases_differing": nd})
        elif hits:
            cat["CrossMap only, split or resized"] += 1
        else:
            cat["neither"] += 1
    return cat, differs_examples


def part_b():
    out = {}
    # GRCh37 -> GRCh38 chr22: Ensembl 75 CDS intervals, forward through the certificate
    os.makedirs(WORK, exist_ok=True)
    g75 = os.path.join(WORK, "ens75_22.gtf")
    B19.rename_gtf(os.environ["B19_ENS75_GTF"], g75, "chr22", "22")
    a75 = AN.read_gtf(g75, "22", PC)
    ch, cost, segs, cert = certified_map("GRCh37 chr22", "GRCh38 chr22")
    ivs = sorted({("22", s, e, r["strand"]) for r in a75.values() for s, e in r["cds"]})
    t0 = time.perf_counter()
    imgs = CE.lift(segs, [(a, b) for _, a, b, _ in ivs], 0, True)
    t_cert = time.perf_counter() - t0
    certified = [tuple(x[0]) if len(x) == 1 else None for x in imgs]
    cm, t_cm = crossmap_bed(os.environ["B19_CHAIN_37_38"], ivs, "cds75_22")
    cat, ex = compare_lifts(ref("GRCh37 chr22"), ref("GRCh38 chr22"), ivs, certified, cm)
    out["GRCh37 -> GRCh38 chr22, Ensembl 75 CDS intervals"] = {"intervals": len(ivs), "categories": cat,
                                                               "certified_s": t_cert, "crossmap_s": t_cm,
                                                               "content_differs_examples": ex}
    print("  B chr22", json.dumps(cat), flush=True)
    # GRCh38 -> GRCh37 chr21: RefSeq CDS intervals, back through the certificate (origin)
    a111 = refseq21()
    ch, cost, segs, cert = certified_map("GRCh37 chr21", "GRCh38 chr21")
    ivs = sorted({("21", s, e, r["strand"]) for r in a111.values() for s, e in r["cds"]})
    t0 = time.perf_counter()
    org = CE.origin(segs, [(a, b) for _, a, b, _ in ivs])
    t_cert = time.perf_counter() - t0
    certified = []
    for (_, a, b, _), p in zip(ivs, org):
        ok = len(p) == 1 and p[0][2] == 0 and p[0][0] == a and p[0][1] == b
        certified.append((p[0][3], p[0][3] + b - a) if ok else None)
    cm, t_cm = crossmap_bed(os.environ["B19_CHAIN_38_37"], ivs, "cds111_21")
    cat, ex = compare_lifts(ref("GRCh38 chr21"), ref("GRCh37 chr21"), ivs, certified, cm)
    out["GRCh38 -> GRCh37 chr21, RefSeq CDS intervals"] = {"intervals": len(ivs), "categories": cat,
                                                                "certified_s": t_cert, "crossmap_s": t_cm,
                                                                "content_differs_examples": ex}
    print("  B chr21", json.dumps(cat), flush=True)
    return out


# ----------------------------------------------------------------------------- C: proteins
def aa_changes(p0, p1, limit=6):
    if p0 is None or p1 is None:
        return "missing"
    if len(p0) == len(p1):
        d = [i for i, (x, y) in enumerate(zip(p0, p1)) if x != y]
        return ";".join("%s%d%s" % (p0[i], i + 1, p1[i]) for i in d[:limit]) + (";..." if len(d) > limit else "")
    i = next((i for i, (x, y) in enumerate(zip(p0, p1)) if x != y), min(len(p0), len(p1)))
    return "length %d->%d, first difference at %d" % (len(p0), len(p1), i + 1)


def base_changes(r0, rec0, r1, rec1):
    """Differing CDS bases (offsets) when the two spliced CDS have equal length; else None."""
    c0, c1 = cds_codes(r0, rec0), cds_codes(r1, rec1)
    if len(c0) != len(c1):
        return None
    return [i for i, (x, y) in enumerate(zip(c0, c1)) if x != y]


def occurrences(hay: bytes, needle: bytes, cap=3) -> int:
    n, i = 0, hay.find(needle)
    while i >= 0 and n < cap:
        n += 1
        i = hay.find(needle, i + 1)
    return n


def adjudicate(r37, p37, r38, p38, r13, flank=20):
    """Which allele CHM13 carries: the GRCh38 or the GRCh37 context of a differing base (both
    strands searched, flanks of 20 bases)."""
    w38 = r38.codes[p38 - flank:p38 + flank + 1]
    w37 = r37.codes[p37 - flank:p37 + flank + 1]
    n38 = occurrences(r13.codes, w38) + occurrences(r13.codes, rc_codes(w38))
    n37 = occurrences(r13.codes, w37) + occurrences(r13.codes, rc_codes(w37))
    if n38 and not n37:
        return "CHM13 has the GRCh38 allele"
    if n37 and not n38:
        return "CHM13 has the GRCh37 allele"
    if n37 and n38:
        return "both contexts in CHM13"
    return "neither context in CHM13"


def part_c():
    out = {}
    # ---- chr22: four conditions
    g75 = os.path.join(WORK, "ens75_22.gtf")
    if not os.path.exists(g75):
        os.makedirs(WORK, exist_ok=True)
        B19.rename_gtf(os.environ["B19_ENS75_GTF"], g75, "chr22", "22")
    a75 = AN.read_gtf(g75, "22", PC)
    g75l = os.path.join(WORK, "ens75_lifted_GRCh38.gtf")
    if not os.path.exists(g75l):
        B19.crossmap("gff", os.environ["B19_CHAIN_37_38"], g75, g75l)
    a75cm = AN.read_gtf(g75l, "22", PC)
    a111 = AN.read_gtf(os.environ["B18_ENSEMBL_GTF"], "22", PC)
    r37, r38 = ref("GRCh37 chr22"), ref("GRCh38 chr22")
    ch, cost, segs, cert = certified_map("GRCh37 chr22", "GRCh38 chr22")
    rows = []
    for tid in sorted(set(a75) & set(a111)):
        rec0 = a75[tid]
        lifted = lift_record(rec0, segs, r38.n)
        how = "certified"
        if lifted is None:
            lifted, how = a75cm.get(tid), "CrossMap"
        p0, p2 = protein(r37, rec0), protein(r38, a111[tid])
        p1 = protein(r38, lifted) if lifted is not None else None
        row = {"id": tid, "gene": rec0["gene"] or a111[tid]["gene"], "lift": how if lifted is not None else "none",
               "differs": p0 != p2, "reference": p1 is not None and p0 != p1,
               "annotation": p1 is not None and p1 != p2}
        row["undecided"] = row["differs"] and p1 is None
        if row["reference"]:
            row["aa"] = aa_changes(p0, p1)
        rows.append(row)
    total = gene_counts(rows, "differs")
    ref_only = [r for r in rows if r["differs"] and r["reference"] and not r["annotation"]]
    ann_only = [r for r in rows if r["differs"] and r["annotation"] and not r["reference"]]
    both = [r for r in rows if r["differs"] and r["annotation"] and r["reference"]]
    for r in rows:
        r["ref_only"] = r in ref_only
        r["ann_only"] = r in ann_only
        r["both"] = r in both
    out["chr22 four conditions"] = {
        "transcripts_matched": len(rows), "genes_matched": len({r["gene"] for r in rows}),
        "lift": {k: sum(1 for r in rows if r["lift"] == k) for k in ("certified", "CrossMap", "none")},
        "protein_differs": total,
        "reference_only": gene_counts(rows, "ref_only"), "annotation_only": gene_counts(rows, "ann_only"),
        "both": gene_counts(rows, "both"), "undecided": gene_counts(rows, "undecided"),
        "fraction_of_discrepant_transcripts_resolved_by_matching_models":
            len(ann_only) / max(1, total["transcripts"]),
        "reference_driven": [{k: r[k] for k in ("id", "gene", "aa", "lift")} for r in rows if r["reference"]]}
    print("  C chr22", json.dumps({k: v for k, v in out["chr22 four conditions"].items() if k != "reference_driven"}), flush=True)

    # ---- chr21: reference-driven differences GRCh38 vs GRCh37 for RefSeq models, adjudicated with CHM13
    a111_21 = refseq21()
    r37, r38, r13 = ref("GRCh37 chr21"), ref("GRCh38 chr21"), ref("CHM13 chr21")
    ch, cost, segs, cert = certified_map("GRCh37 chr21", "GRCh38 chr21")
    ch13, cost13, segs13, cert13 = certified_map("GRCh38 chr21", "CHM13 chr21")
    g111 = os.path.join(WORK, "refseq_21.gtf")
    g111d = os.path.join(WORK, "refseq_21_GRCh37.gtf")
    if not os.path.exists(g111d):
        B19.rename_gtf(os.environ["B19_REFSEQ21_GTF"], g111, "chr21", "21")
        B19.crossmap("gff", os.environ["B19_CHAIN_38_37"], g111, g111d)
    a111_37cm = AN.read_gtf(g111d, "21")
    rows21 = []
    verdicts = {}
    for tid, rec in sorted(a111_21.items()):
        down = origin_record(rec, segs)
        how = "certified"
        if down is None:
            down, how = a111_37cm.get(tid), "CrossMap"
        p38 = protein(r38, rec)
        p37 = protein(r37, down) if down is not None else None
        up13 = lift_record(rec, segs13, r13.n)
        row = {"id": tid, "gene": rec["gene"], "lift": how if down is not None else "none",
               "differs": p37 is not None and p37 != p38, "carried_to_chm13": up13 is not None}
        if row["differs"]:
            row["aa"] = aa_changes(p37, p38)
            offs = base_changes(r37, down, r38, rec)
            row["verdicts"] = []
            if offs is not None and len(offs) <= 20:
                for off in offs:
                    q38, q37 = cds_position(rec, off), cds_position(down, off)
                    v = adjudicate(r37, q37, r38, q38, r13)
                    row["verdicts"].append({"cds_offset": off, "grch38": q38, "grch37": q37, "verdict": v})
                    verdicts[v] = verdicts.get(v, 0) + 1
            else:
                row["verdicts"].append({"verdict": "length change or many differences: not adjudicated"})
                verdicts["not adjudicated"] = verdicts.get("not adjudicated", 0) + 1
        rows21.append(row)
    genes_chm13 = {}
    for r in rows21:
        genes_chm13.setdefault(r["gene"], True)
        genes_chm13[r["gene"]] &= r["carried_to_chm13"]
    out["chr21 GRCh38 vs GRCh37, RefSeq, adjudicated by CHM13"] = {
        "transcripts": len(rows21), "genes": len({r["gene"] for r in rows21}),
        "lift": {k: sum(1 for r in rows21 if r["lift"] == k) for k in ("certified", "CrossMap", "none")},
        "protein_differs": gene_counts(rows21, "differs"), "base_verdicts": verdicts,
        "carried_to_chm13_as_proven_copies": {"transcripts": sum(r["carried_to_chm13"] for r in rows21),
                                              "genes_all_transcripts": sum(genes_chm13.values())},
        "differences": [r for r in rows21 if r["differs"]]}
    print("  C chr21", json.dumps({k: v for k, v in out["chr21 GRCh38 vs GRCh37, RefSeq, adjudicated by CHM13"].items()
                                  if k != "differences"}), flush=True)
    return out


# ----------------------------------------------------------------------------- D: false duplications
def part_d():
    r38, r13 = ref("GRCh38 chr21"), ref("CHM13 chr21")
    k = 32
    K38, K13 = RU.KmerCounts(r38.codes, k), RU.KmerCounts(r13.codes, k)
    a = np.frombuffer(r38.codes, np.uint8)
    W = 10_000
    nwin = len(a) // W + 1
    frac, valid = np.zeros(nwin), np.zeros(nwin)
    for i in range(0, len(a) - k, 1 << 22):
        v, ok = RU.kmers(a[i:i + (1 << 22) + k - 1], k)
        pos = np.nonzero(ok)[0] + i
        vv = v[ok]
        flag = (K38.count(vv) >= 2) & (K13.count(vv) == 1)
        np.add.at(valid, pos // W, 1)
        np.add.at(frac, pos // W, flag.astype(float))
    f = np.where(valid > 1000, frac / np.maximum(valid, 1), 0)
    blocks, cur = [], None
    for w in range(nwin):
        if f[w] >= 0.5:
            cur = [w, w + 1] if cur is None else [cur[0], w + 1]
        elif cur is not None:
            blocks.append(cur)
            cur = None
    if cur:
        blocks.append(cur)
    recs = AN.read_gtf(os.environ["B19_REFSEQ21_GTF"], "chr21")
    out = []
    for b0, b1 in blocks:
        if (b1 - b0) * W < 20_000:
            continue
        s, e = b0 * W, b1 * W
        v, ok = RU.kmers(a[s:e + k - 1], k)
        q = np.unique(v[ok])
        hits = {}
        for i in range(0, len(a) - k, 1 << 22):
            vv, okk = RU.kmers(a[i:i + (1 << 22) + k - 1], k)
            idx = np.nonzero(okk & np.isin(vv, q))[0] + i
            idx = idx[(idx < s) | (idx >= e)]
            for p, c in zip(*np.unique(idx // 1_000_000, return_counts=True)):
                hits[int(p)] = hits.get(int(p), 0) + int(c)
        top = sorted(hits.items(), key=lambda x: -x[1])[:3]
        genes = sorted({r["gene"] for r in recs.values() if s <= r["cds"][0][0] < e})
        out.append({"start": s, "end": e, "kb": (e - s) // 1000, "mean_flag_fraction": float(f[b0:b1].mean()),
                    "partner_Mb_bins": top, "genes_with_cds": genes})
    pairs = [x for x in out if x["partner_Mb_bins"] and abs(x["partner_Mb_bins"][0][0] - x["start"] // 1_000_000) > 3]
    print("  D blocks", len(out), "with a distant partner", len(pairs), flush=True)
    return {"blocks": out, "with_distant_partner": pairs, "masks_used_by_b19": B19.MASKS21}


# ----------------------------------------------------------------------------- E: global semantics
def part_e():
    r38, r13 = ref("GRCh38 chr21"), ref("CHM13 chr21")
    ch, cost, segs, cert = certified_map("GRCh38 chr21", "CHM13 chr21")
    a111 = refseq21()
    recs = {}
    for tid, rec in a111.items():
        rec = dict(rec)
        if rec.get("tss") is None:
            continue
        up = lift_record(rec, segs, r13.n)
        if up is not None and up["tss"] is not None:
            recs[tid] = (rec, up)
    pairs = [recs[t] for t in sorted(recs)]
    rows = {}
    for name, params in (("protein/1", {}), ("promoter/1", {"up": 1000, "down": 200}), ("uniq/1", {"k": 32})):
        rows[name] = B19.evaluate(ch, RU.semantics(name), pairs, params, r38, r13, B19._COUNTS)
    # which genes' uniqueness changed, and how
    sem = RU.semantics("uniq/1")
    c38 = B19._COUNTS.get((id(r38), 32)) or RU.KmerCounts(r38.codes, 32)
    c13 = RU.KmerCounts(r13.codes, 32)
    changed = []
    for rec, up in pairs:
        w0 = [r38.codes[s:e] for s, e in sem.footprint(rec, {"k": 32})]
        w1 = [r13.codes[s:e] for s, e in sem.footprint(up, {"k": 32})]
        y0 = sem.compute_with_counts(w0, {"k": 32}, c38.count)
        y1 = sem.compute_with_counts(w1, {"k": 32}, c13.count)
        if y0 != y1:
            changed.append({"id": rec["id"], "gene": rec["gene"], "unique_grch38": y0["unique"],
                            "unique_chm13": y1["unique"], "positions": y0["positions"]})
    genes = sorted({c["gene"] for c in changed})
    return {"certificate": cost, "transcripts_carried": len(pairs), "transcripts": len(a111), "semantics": rows,
            "uniqueness_changed": {"transcripts": len(changed), "genes": genes,
                                   "more_unique_in_chm13": sum(1 for c in changed if c["unique_chm13"] > c["unique_grch38"]),
                                   "less_unique_in_chm13": sum(1 for c in changed if c["unique_chm13"] < c["unique_grch38"]),
                                   "rows": changed}}


def main():
    want = sys.argv[1:] or ["A", "B", "C", "D", "E"]
    path = os.path.join(RESULTS, "b21_atlas.json")
    res = json.load(open(path)) if os.path.exists(path) else {}
    for name in want:
        t0 = time.perf_counter()
        res[name] = {"A": part_a, "B": part_b, "C": part_c, "D": part_d, "E": part_e}[name]()
        res[name + "_s"] = time.perf_counter() - t0
        save("b21_atlas", res)


if __name__ == "__main__":
    main()
