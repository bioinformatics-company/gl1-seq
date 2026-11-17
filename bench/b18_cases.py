"""B18: biological case studies with independent curation and criteria stated in advance.

A review of v3.1 noted that the curation workflow (B15) showed that operations were performed
consistently, not that any sequence became more accurate, and asked for an independently curated
case study with explicit correctness criteria. Each part below takes its biology from an
independent source, states its criteria before any number is computed, and separates what the
certificates prove (sequence integrity) from what the criteria measure (biology).

Part A — a documented error of the reference genome. GRCh38 chr21 carries a false duplication: the
interval chr21:6,427,259-6,580,181 (1-based) copies the CBS-U2AF1-CRYAA locus
(chr21:43,035,875-43,187,577), so that short reads from U2AF1 map to two places with equal scores
and the recurrent myeloid-neoplasm mutations U2AF1 S34F and Q157 are missed (Miller et al., J. Mol.
Diagn. 2022; GRC issue HG-2544; their corrected reference masks the interval with N). The
correction is applied here as a certified edit of GRCh38 chr21 (the analysis-set copy in
bwakit's hs38DH). Criteria:
  A1 the certificate verifies, and every base outside the interval has a proven image at its own
     coordinate (the edit changes nothing else);
  A2 150-mers of the true locus that occur once in chr21 (either strand): the fraction must rise to
     about 1 after the correction, overall and over the coding bases of U2AF1, CBS and CRYAA
     (located by exact matching of their Swiss-Prot sequences, so no annotation is assumed);
  A3 simulated 150-bp reads carrying S34F, Q157P or Q157R (every read covering the mutated base,
     both strands) must have a unique best placement, at the true locus, after the correction;
     before it they are expected to tie between the two copies.

Part B — derived proteins against curated proteins. Every protein-coding transcript of chr22
(Ensembl 111) and of the chr21 genes in the GENCODE subset is derived from the chromosome with a
certified piece table (CDS = slices of the chromosome) and certified recomputation (reverse
complement, translation), and compared with the Swiss-Prot canonical sequence of its gene
(UniProt reference proteome UP000005640). Criterion stated in advance: a gene agrees if one of
its transcripts derives exactly the Swiss-Prot sequence (selenocysteine U at annotated sites);
disagreements are classified (residue differences that one base change of the reference codon
explains; length differences; incomplete CDS) rather than counted as errors. A gene that agrees
only when UGA codons at annotated selenocysteine sites are read as U is reported apart: that step is
outside the certified translation. The certificates make every derived protein checkable from the
chromosome id alone (the third-party check also verifies that the steps chain from the chromosome
id to the compared protein): disagreements are about biology or curation, not about the derivation.

Part C — what an assembly revision changed. GRCh38 chr22 is a certified piece table over GRCh37
chr22 (B16). Criterion: a transcript's protein is unchanged between assemblies, with proof, when
every CDS interval of GRCh38 is a proven copy of one GRCh37 interval of the same length (every base
copied, with one constant offset); the rest are the transcripts a migration must re-examine. (The
first 3.2 criterion, no CDS base from letters, missed 11 transcripts in which two overlapping
copies stand for a GRCh38 insertion of bases equal to their neighbours; the review of 3.2 found
them.)

Run: GSQ_DATA=... B16_GRCH37=... B18_ENSEMBL_GTF=.../Homo_sapiens.GRCh38.111_chr19_22.pc.gtf.gz
     B15_GTF=.../chr21_gencode.gtf python3 -I b18_cases.py
"""
import gzip
import os
import random
import re
import statistics
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, PROTEOME, read_one, save  # noqa: E402

from gl1seq import DNA, PROTEIN, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import render  # noqa: E402

DUP = (6427258, 6580181)            # 0-based, end-exclusive (Miller et al.: chr21:6,427,259-6,580,181)
TRUE_LOCUS = (43035874, 43187577)   # chr21:43,035,875-43,187,577
K = 150


# ----------------------------------------------------------------------------- inputs
def uniprot(path):
    by_gene, by_acc = {}, {}
    name, buf = None, []

    def flush():
        if name and name.startswith("sp|"):
            m = re.search(r" GN=(\S+)", head)
            seq = "".join(buf)
            acc = name.split("|")[1]
            by_acc[acc] = seq
            if m:
                by_gene.setdefault(m.group(1), []).append((acc, seq))
    head = ""
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                flush()
                head = line
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    flush()
    return by_gene, by_acc


def gtf_transcripts(path, chrom):
    """{transcript: {gene, strand, cds: [(s, e)] 0-based, sec: [codon start], frame0, nf}} for one chromosome."""
    op = gzip.open if path.endswith(".gz") else open
    tx = {}
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[0] != chrom or c[2] not in ("CDS", "Selenocysteine"):
                continue
            a = dict(re.findall(r'(\S+) "([^"]*)"', c[8]))
            t = tx.setdefault(a["transcript_id"], {"gene": a.get("gene_name", a.get("gene_id")), "strand": c[6],
                                                   "cds": [], "sec": [], "frames": {}, "nf": "cds_start_NF" in c[8]})
            s, e = int(c[3]) - 1, int(c[4])
            if c[2] == "CDS":
                t["cds"].append((s, e))
                t["frames"][(s, e)] = int(c[7]) if c[7] in "012" else 0
            else:
                t["sec"].append(s)
    for t in tx.values():
        t["cds"].sort()
        first = t["cds"][0] if t["strand"] == "+" else t["cds"][-1]
        t["frame0"] = t["frames"].get(first, 0)
    return {k: v for k, v in tx.items() if v["cds"]}


# ----------------------------------------------------------------------------- k-mers (numpy)
_B = (0x9E3779B97F4A7C15 | 1)
_BINV = pow(_B, -1, 1 << 64)


def _window_hashes(v: np.ndarray, k: int) -> np.ndarray:
    """Polynomial hashes (mod 2^64) of every k-window of the 2-bit array v (values 0..3)."""
    n = len(v)
    if n < k:
        return np.zeros(0, np.uint64)
    with np.errstate(over="ignore"):
        ip = np.empty(n, np.uint64)
        ip[0] = 1
        if n > 1:
            ip[1:] = np.cumprod(np.full(n - 1, _BINV, np.uint64))
        pre = np.empty(n + 1, np.uint64)
        pre[0] = 0
        np.cumsum((v.astype(np.uint64) + np.uint64(1)) * ip, out=pre[1:])
        pw = np.empty(n, np.uint64)
        pw[0] = 1
        if n > 1:
            pw[1:] = np.cumprod(np.full(n - 1, _B, np.uint64))
        return (pre[k:] - pre[:-k]) * pw[k - 1:]


def _two_bit(codes: bytes):
    a = np.frombuffer(codes, dtype=np.uint8)
    v = np.zeros(len(a), np.uint8)
    v[a == 2], v[a == 4], v[a == 8] = 1, 2, 3
    bad = ~np.isin(a, (1, 2, 4, 8))
    return v, bad


def kmer_counts(codes: bytes, targets: np.ndarray, k: int, canonical: bool = True, block: int = 1 << 22) -> np.ndarray:
    """Occurrences in `codes` (either strand when canonical) of each hash in sorted `targets`."""
    counts = np.zeros(len(targets), np.int64)
    n = len(codes)
    for o in range(0, max(1, n - k + 1), block):
        chunk = codes[o:min(n, o + block + k - 1)]
        v, bad = _two_bit(chunk)
        hf = _window_hashes(v, k)
        if canonical:
            hr = _window_hashes((3 - v)[::-1].copy(), k)[::-1]
            h = np.minimum(hf, hr)
        else:
            h = hf
        cb = np.concatenate(([0], np.cumsum(bad)))
        ok = (cb[k:] - cb[:-k]) == 0
        h = h[ok]
        idx = np.searchsorted(targets, h)
        idx[idx >= len(targets)] = 0
        hit = targets[idx] == h
        np.add.at(counts, idx[hit], 1)
    return counts


def window_hashes_of(codes: bytes, k: int, canonical: bool = True):
    v, bad = _two_bit(codes)
    hf = _window_hashes(v, k)
    h = np.minimum(hf, _window_hashes((3 - v)[::-1].copy(), k)[::-1]) if canonical else hf
    cb = np.concatenate(([0], np.cumsum(bad)))
    return h, (cb[k:] - cb[:-k]) == 0


def seed_positions(codes: bytes, seeds: np.ndarray, k: int, block: int = 1 << 22):
    """{seed hash: [positions]} of forward-strand k-windows of `codes` whose hash is in sorted `seeds`."""
    out = {}
    n = len(codes)
    for o in range(0, max(1, n - k + 1), block):
        chunk = codes[o:min(n, o + block + k - 1)]
        h, ok = window_hashes_of(chunk, k, canonical=False)
        idx = np.searchsorted(seeds, h)
        idx[idx >= len(seeds)] = 0
        hit = np.flatnonzero((seeds[idx] == h) & ok)
        for p in hit.tolist():
            out.setdefault(int(h[p]), []).append(o + p)
    return out


# ----------------------------------------------------------------------------- proteins in DNA
def six_frames(codes: bytes):
    rc = DV.revcomp(codes)
    out = []
    for strand, src in (("+", codes), ("-", rc)):
        for f in range(3):
            out.append((strand, f, render(DV.translate(src, f, 1, False), PROTEIN)))
    return out


def protein_hits(protein: str, region: bytes, region_start: int, w: int = 8):
    """Plus-strand coordinates of codons of `protein` found by exact matching of w-residue windows
    in the six frames of `region`: {residue index: (strand, first base of the codon on the plus strand)}."""
    L = len(region)
    hits = {}
    frames = six_frames(region)
    for r in range(0, len(protein) - w + 1):
        pep = protein[r:r + w]
        found = []
        for strand, f, tr in frames:
            i = tr.find(pep)
            while i >= 0:
                found.append((strand, f, i))
                i = tr.find(pep, i + 1)
        if len(found) != 1:
            continue
        strand, f, i = found[0]
        for t in range(w):
            a = f + 3 * (i + t)                       # codon start in the frame's own coordinates
            gpos = region_start + a if strand == "+" else region_start + L - 1 - (a + 2)
            hits.setdefault(r + t, (strand, gpos))
    return hits


def codon_bases(strand: str, gpos: int):
    """Plus-strand positions of a codon's three bases in coding order."""
    return [gpos, gpos + 1, gpos + 2] if strand == "+" else [gpos + 2, gpos + 1, gpos]


# ----------------------------------------------------------------------------- reads
def place_reads(chrom: bytes, reads, true_pos, k_seed: int = 30, max_mm: int = 4):
    """Best ungapped placements (both strands) of each read with at most max_mm mismatches.
    Returns per read (best mismatches, number of best placements, unique best at true_pos)."""
    seeds, plan = [], []
    for read in reads:
        for orient, r in (("+", read), ("-", DV.revcomp(read))):
            for off in range(0, len(r) - k_seed + 1, k_seed):
                h, ok = window_hashes_of(r[off:off + k_seed], k_seed, canonical=False)
                if len(h) and ok[0]:
                    seeds.append(int(h[0]))
                    plan.append((len(plan), orient, off, int(h[0])))
    arr = np.array(sorted(set(seeds)), np.uint64)
    where = seed_positions(chrom, arr, k_seed)
    res = []
    by_read = {}
    j = 0
    for read in reads:
        cands = set()
        for orient, r in (("+", read), ("-", DV.revcomp(read))):
            for off in range(0, len(r) - k_seed + 1, k_seed):
                h, ok = window_hashes_of(r[off:off + k_seed], k_seed, canonical=False)
                if not (len(h) and ok[0]):
                    continue
                for p in where.get(int(h[0]), ()):
                    q = p - off
                    if 0 <= q <= len(chrom) - len(r):
                        cands.add((orient, q))
        scored = []
        for orient, q in cands:
            r = read if orient == "+" else DV.revcomp(read)
            ref = chrom[q:q + len(r)]
            mm = sum(1 for x, y in zip(r, ref) if x != y)
            if mm <= max_mm:
                scored.append((mm, orient, q))
        if not scored:
            res.append((None, 0, False))
            continue
        best = min(s[0] for s in scored)
        bests = [s for s in scored if s[0] == best]
        res.append((best, len(bests), len(bests) == 1 and bests[0][2] in true_pos))
        j += 1
    return res


# ----------------------------------------------------------------------------- part A
def part_a(by_acc):
    _, _, seq = read_one(CHR21)
    c21, _ = normalize(seq, DNA)
    n = len(c21)
    a, b = DUP
    L = b - a
    assert c21[:L].count(15) == L, "chr21 does not start with a long enough run of N"
    t0 = time.perf_counter()
    t21 = build(c21, DNA)
    store = dict(t21.objects)
    T = S.Tree.of(t21)
    out = {"chromosome": {"n": n, "id": "0x" + t21.id.hex(), "source": "bwakit hs38DH chr21 (GRCh38 analysis set)"},
           "interval": {"start0": a, "end0": b, "length": L, "N_before": c21[a:b].count(15)}}
    res = {}
    for label, pieces in (("ref_to_N_run", [S.Ref(T, 0, a), S.Ref(T, 0, L), S.Ref(T, b, n)]),
                          ("literal_N", [S.Ref(T, 0, a), S.Lit(b"\x0f" * L), S.Ref(T, b, n)])):
        r = S.splice(store.get, pieces, DNA)
        cert = C.certify(lambda h: r.objects.get(h) or store.get(h), pieces, r.tree, r.objects)
        comp = BIN.encode_certificate_compact(cert)
        t1 = time.perf_counter()
        summ = C.verify_certificate(BIN.decode(comp))
        tv = time.perf_counter() - t1
        _, segs = C.coordinate_map(BIN.decode(comp))
        lifted = C.lift(segs, [(0, a), (b, n)], 0, True)
        res[label] = {"output_id": "0x" + r.tree.id.hex(), "plain_bytes": len(BIN.encode_certificate(cert)),
                      "compact_bytes": len(comp), "verify_ms": 1e3 * tv, "new_objects": len(r.objects),
                      "outside_images": [[list(x) for x in im] for im in lifted],
                      "outside_identity_proven": lifted == [[(0, a)], [(b, n)]]}
        fixed_tree = r.tree
    out["certificates"] = res
    ids = {v["output_id"] for v in res.values()}
    assert len(ids) == 1
    c21f = c21[:a] + b"\x0f" * L + c21[b:]
    assert build(c21f, DNA).id == fixed_tree.id
    # proteins located by exact matching (no annotation assumed)
    lo, hi = TRUE_LOCUS
    genes = {"U2AF1": "Q01081", "CBS": "P35520", "CRYAA": "P02489"}
    coding = {}
    for g, acc in genes.items():
        prot = by_acc[acc]
        hits_true = protein_hits(prot, c21[lo:hi], lo)
        hits_dup = protein_hits(prot, c21[a:b], a)
        coding[g] = {"accession": acc, "residues": len(prot),
                     "residues_located_true_locus": len(hits_true), "residues_located_in_duplicate": len(hits_dup),
                     "bases": sorted({p for r_, (st, gp) in hits_true.items() for p in codon_bases(st, gp)})}
    out["proteins"] = {g: {k: v for k, v in d.items() if k != "bases"} for g, d in coding.items()}
    for acc, name in (("P0DN76", "U2AF1L5"), ("P0DN79", "CBSL")):
        out["proteins"][name] = {"accession": acc, "identical_to": "U2AF1" if name == "U2AF1L5" else "CBS",
                                 "same_sequence": by_acc.get(acc) == by_acc[genes["U2AF1" if name == "U2AF1L5" else "CBS"]]}
    # A2: uniqueness of the true locus's 150-mers in chr21, before and after
    h_loc, ok_loc = window_hashes_of(c21[lo:hi], K)
    starts = np.flatnonzero(ok_loc)
    targets = np.unique(h_loc[ok_loc])
    a2 = {}
    for label, chrom in (("before", c21), ("after", c21f)):
        cnt = kmer_counts(chrom, targets, K)
        mult = cnt[np.searchsorted(targets, h_loc[ok_loc])]
        uniq = mult == 1
        row = {"windows": int(len(starts)), "unique_fraction": float(uniq.mean())}
        for g, d in coding.items():
            cb = np.array(d["bases"], np.int64) - lo
            sel = np.isin(starts, cb)            # windows that start on a coding base of the gene
            row[g + "_coding_windows"] = int(sel.sum())
            row[g + "_unique_fraction"] = float(uniq[sel].mean()) if sel.any() else None
        a2[label] = row
    out["A2_unique_150mers"] = a2
    # A3: reads with the hotspot mutations
    prot = by_acc["Q01081"]
    hits = protein_hits(prot, c21[lo:hi], lo)
    muts = []
    for name, res_ix, coding_new in (("S34F", 33, "T"), ("Q157P", 156, "C"), ("Q157R", 156, "G")):
        st, gp = hits[res_ix]
        bases = codon_bases(st, gp)
        cod = bytes(c21[p] for p in bases) if st == "+" else bytes(DV.revcomp(bytes([c21[p]]))[0] for p in bases)
        aa = render(DV.translate(cod, 0, 1, False), PROTEIN)
        mid = bases[1]
        newcode = {"A": 1, "C": 2, "G": 4, "T": 8}[coding_new]
        plus_new = newcode if st == "+" else DV.revcomp(bytes([newcode]))[0]
        mcod = bytearray(cod)
        mcod[1] = newcode
        muts.append({"name": name, "residue": res_ix + 1, "strand": st, "position0": mid,
                     "position_1based": mid + 1, "reference_codon_translates_to": aa,
                     "ref_base_plus": render(bytes([c21[mid]]), DNA), "alt_base_plus": render(bytes([plus_new]), DNA),
                     "mutant_codon_translates_to": render(DV.translate(bytes(mcod), 0, 1, False), PROTEIN)})
    a3 = {}
    for m in muts:
        mid, alt = m["position0"], normalize(m["alt_base_plus"], DNA)[0][0]
        reads, true_pos = [], set()
        for s0 in range(mid - K + 1, mid + 1):
            r = bytearray(c21[s0:s0 + K])
            r[mid - s0] = alt
            reads.append(bytes(r))
            true_pos.add(s0)
        row = {}
        for label, chrom in (("before", c21), ("after", c21f)):
            pl = place_reads(chrom, reads, true_pos)
            row[label] = {"reads": len(reads) * 1, "unique_at_true_locus": sum(1 for x in pl if x[2]),
                          "tied_best": sum(1 for x in pl if x[1] > 1), "unplaced": sum(1 for x in pl if x[1] == 0),
                          "best_mismatches_median": statistics.median([x[0] for x in pl if x[0] is not None])}
        a3[m["name"]] = row
    out["A3_mutations"] = muts
    out["A3_reads"] = a3
    out["seconds"] = time.perf_counter() - t0
    print("A", {k: v for k, v in out.items() if k in ("certificates", "A2_unique_150mers", "A3_reads")}, flush=True)
    return out


# ----------------------------------------------------------------------------- part B
def derive_all(codes, tree, store, txs, by_gene):
    T = S.Tree.of(tree)
    rows, bundles = [], []
    t_cert = 0.0
    for tid, t in sorted(txs.items()):
        pieces = [S.Ref(T, s, e) for s, e in t["cds"]]
        t1 = time.perf_counter()
        r = S.splice(store.get, pieces, DNA)
        get2 = lambda h, r=r: r.objects.get(h) or store.get(h)       # noqa: E731
        cert = C.certify(get2, pieces, r.tree, r.objects)
        cds_plus = b"".join(codes[s:e] for s, e in t["cds"])
        tp = build(cds_plus, DNA)
        assert tp.id == r.tree.id
        store.update(tp.objects)
        parts = [("certificate", BIN.encode_certificate_compact(cert))]
        cur = S.Tree.of(tp)
        cds = cds_plus
        if t["strand"] == "-":
            rc = C.certify_recompute(store.get, DV.OP_REVCOMP, [cur], b"")
            cds = DV.revcomp(cds_plus)
            trc = build(cds, DNA)
            store.update(trc.objects)
            cur = S.Tree.of(trc)
            parts.append(("revcomp", rc))
        tr = C.certify_recompute(store.get, DV.OP_TRANSLATE, [cur], bytes([t["frame0"], 1, 0]))
        parts.append(("translate", tr))
        t_cert += time.perf_counter() - t1
        tcodes = DV.translate(cds, t["frame0"], 1, False)
        prot = render(tcodes, PROTEIN)
        if prot.endswith("*"):
            prot = prot[:-1]
        certified = prot                    # exactly what the certified translation outputs (stop removed)
        sec_ix = []
        for sp in t["sec"]:
            off, acc = 0, 0
            order = t["cds"] if t["strand"] == "+" else list(reversed(t["cds"]))
            for s, e in order:
                if s <= sp < e:
                    acc += (sp - s) if t["strand"] == "+" else (e - 3 - sp)
                    break
                acc += e - s
            sec_ix.append((acc - t["frame0"]) // 3)
        p = list(prot)
        for i in sec_ix:
            if 0 <= i < len(p) and p[i] == "*":
                p[i] = "U"
        prot = "".join(p)
        rows.append({"transcript": tid, "gene": t["gene"], "strand": t["strand"], "protein": certified,
                     "protein_sec": prot, "nf": t["nf"], "frame0": t["frame0"]})
        bundles.append({"parts": parts, "cds_id": tp.id, "protein_id": build(tcodes, PROTEIN).id})
    return rows, bundles, t_cert


def snv_explains(prot_res: str, codon: bytes, target: str) -> bool:
    for i in range(3):
        for c in (1, 2, 4, 8):
            if c == codon[i]:
                continue
            m = bytearray(codon)
            m[i] = c
            if render(DV.translate(bytes(m), 0, 1, False), PROTEIN) == target:
                return True
    return False


def classify(rows, by_gene, codes_of):
    genes = {}
    for r in rows:
        genes.setdefault(r["gene"], []).append(r)
    out = {"genes_with_transcripts": len(genes), "genes_with_swissprot": 0, "agree": 0, "classes": {}}
    examples = {}
    for g, rs in sorted(genes.items()):
        sp = by_gene.get(g)
        if not sp:
            continue
        out["genes_with_swissprot"] += 1
        target = sp[0][1]
        if any(r["protein"] == target for r in rs):
            out["agree"] += 1
            continue
        if any(r.get("protein_sec") == target for r in rs):
            # agrees once UGA codons at annotated selenocysteine sites are read as U: a step outside
            # the certified translation, so not counted as agreement of the certified derivation
            out["classes"]["selenocysteine_read_through"] = out["classes"].get("selenocysteine_read_through", 0) + 1
            examples.setdefault("selenocysteine_read_through", []).append(g)
            continue
        same_len = [r for r in rs if len(r["protein"]) == len(target)]
        if same_len:
            best = min(same_len, key=lambda r: sum(x != y for x, y in zip(r["protein"], target)))
            diffs = [i for i, (x, y) in enumerate(zip(best["protein"], target)) if x != y]
            cls = "residue_differences" if len(diffs) <= 5 else "same_length_divergent"
            if cls == "residue_differences":
                cod = codes_of(best["transcript"])
                expl = all(snv_explains(best["protein"][i], cod[best["frame0"] + 3 * i: best["frame0"] + 3 * i + 3], target[i])
                           for i in diffs)
                cls = "residue_differences_one_base" if expl else "residue_differences_other"
        elif any(r["nf"] or r["frame0"] for r in rs):
            cls = "incomplete_cds"
        else:
            cls = "length_differs"
        out["classes"][cls] = out["classes"].get(cls, 0) + 1
        examples.setdefault(cls, []).append(g)
    out["agree_fraction"] = out["agree"] / max(1, out["genes_with_swissprot"])
    out["examples"] = {k: v[:12] for k, v in examples.items()}
    return out


def part_b(by_gene):
    res = {}
    gtf_e = os.environ.get("B18_ENSEMBL_GTF", "")
    gtf_g = os.environ.get("B15_GTF", "")
    for label, fasta, gtf, chrom in (("chr22_ensembl111", CHR22, gtf_e, "22"), ("chr21_gencode_subset", CHR21, gtf_g, "chr21")):
        if not gtf:
            continue
        _, _, seq = read_one(fasta)
        codes, _ = normalize(seq, DNA)
        tree = build(codes, DNA)
        store = dict(tree.objects)
        txs = gtf_transcripts(gtf, chrom)
        t0 = time.perf_counter()
        rows, bundles, t_cert = derive_all(codes, tree, store, txs, by_gene)
        # a third party checks every derivation from the chromosome id alone: each step verifies,
        # the CDS certificate's only input is the chromosome, each receipt takes the previous step's
        # output, and the last output is the protein compared with Swiss-Prot
        t1 = time.perf_counter()
        nbytes, chain_breaks = 0, 0
        chrom = "0x" + tree.id.hex()
        for b in bundles:
            cur = None
            for kind, x in b["parts"]:
                if kind == "certificate":
                    d = BIN.decode(x)
                    summ = C.verify_certificate(d)
                    if [i["id"] for i in d["inputs"]] != [chrom] or summ["output"] != "0x" + b["cds_id"].hex():
                        chain_breaks += 1
                    cur = summ["output"]
                    nbytes += len(x)
                else:
                    summ = C.verify_receipt_bundle(x)
                    if x["inputs"] != [cur]:
                        chain_breaks += 1
                    cur = summ["output"]
                    nbytes += len(BIN.encode_proof(x["recompute"]["proofs"][0]))
            if cur != "0x" + b["protein_id"].hex():
                chain_breaks += 1
        t_ver = time.perf_counter() - t1

        def codes_of(tid, txs=txs, codes=codes):
            t = txs[tid]
            c = b"".join(codes[s:e] for s, e in t["cds"])
            return c if t["strand"] == "+" else DV.revcomp(c)
        cls = classify(rows, by_gene, codes_of)
        res[label] = {"transcripts": len(rows), "chromosome_id": "0x" + tree.id.hex(), "certify_s": t_cert,
                      "third_party_verify_s": t_ver, "proof_bytes": nbytes, "chain_breaks": chain_breaks, **cls}
        print("B", label, {k: v for k, v in res[label].items() if k != "examples"}, flush=True)
        res[label]["_rows"] = rows
    return res


# ----------------------------------------------------------------------------- part C
def grch37_protein(t, segs, c37):
    """The protein of a GRCh38 transcript derived from GRCh37 through the certified map, when every
    CDS interval maps collinearly with its ends copied from GRCh37 and its length unchanged (so a
    changed base inside has its GRCh37 counterpart between the copied ends); None otherwise."""
    out = []
    for s, e in t["cds"]:
        parts = C.origin(segs, [(s, e)])[0]
        a0, _, k0, i0 = parts[0]
        a1, _, k1, i1 = parts[-1]
        if k0 is None or k1 is None:
            return None
        s37, e37 = i0 + (s - a0), i1 + (e - 1 - a1) + 1
        if e37 - s37 != e - s or any(k is not None and st - a != s37 - s for a, b, k, st in parts):
            return None
        out.append(c37[s37:e37])
    cds = b"".join(out)
    if t["strand"] == "-":
        cds = DV.revcomp(cds)
    prot = render(DV.translate(cds, t["frame0"], 1, False), PROTEIN)
    return prot[:-1] if prot.endswith("*") else prot


def collinear_image(segs, s, e):
    """The GRCh37 interval that GRCh38 [s, e) is a proven copy of, with one constant offset (every
    part copied, from one input, contiguous), or None. A copied interval that steps back or jumps in
    GRCh37 (two overlapping copies stand for an insertion of bases equal to their neighbours) has
    no such image even though no base comes from letters (3.2 review)."""
    parts = C.origin(segs, [(s, e)])[0]
    if not parts or any(k is None for _, _, k, _ in parts):
        return None
    a0, _, k0, i0 = parts[0]
    off = i0 - a0
    if any(k != k0 or st - a != off for a, _, k, st in parts):
        return None
    return s + off, e + off


def part_c(b_rows, by_gene=None):
    g37 = os.environ.get("B16_GRCH37", "")
    gtf_e = os.environ.get("B18_ENSEMBL_GTF", "")
    if not (g37 and gtf_e):
        return None
    import b16_assembly_sv as B16
    _, _, s37 = read_one(g37)
    _, _, s38 = read_one(CHR22)
    c37, c38 = normalize(s37, DNA)[0], normalize(s38, DNA)[0]
    t37, t38 = build(c37, DNA), build(c38, DNA)
    st = dict(t37.objects)
    pieces, _ = B16.piece_table_between(c37, t37, c38, t38)
    r = S.splice(st.get, pieces, DNA)
    assert r.tree.id == t38.id
    cert = C.certify(st.get, pieces, r.tree, r.objects)
    t0 = time.perf_counter()
    _, segs = C.coordinate_map(BIN.decode(BIN.encode_certificate_compact(cert)))
    txs = gtf_transcripts(gtf_e, "22")
    unchanged, changed = [], []
    letters_bases, noncollinear = 0, 0
    for tid, t in sorted(txs.items()):
        parts = C.origin(segs, t["cds"])
        lit = sum(b - a for ps in parts for a, b, k, _ in ps if k is None)
        letters_bases += lit
        ok = all(collinear_image(segs, a, b) is not None for a, b in t["cds"])
        if not ok and not lit:
            noncollinear += 1
        (unchanged if ok else changed).append((tid, t["gene"], lit))
    t_map = time.perf_counter() - t0
    genes_all = {g for _, g, _ in unchanged + changed}
    genes_changed = {g for _, g, _ in changed}
    genes_any_unchanged = {g for _, g, _ in unchanged}
    agree = {}
    for r_ in b_rows or []:
        agree.setdefault(r_["gene"], set()).add(r_["transcript"])
    # disagreements with Swiss-Prot (part B) at genes the revision changed: does GRCh37 agree?
    resolved = {}
    if by_gene and b_rows:
        prot38 = {r_["transcript"]: r_["protein"] for r_ in b_rows}
        for g in sorted(genes_changed):
            sp = by_gene.get(g)
            if not sp:
                continue
            target = sp[0][1]
            mine = [tid for tid, t in txs.items() if t["gene"] == g]
            if any(prot38.get(tid) == target for tid in mine):
                resolved[g] = "GRCh38 agrees"
                continue
            p37 = [grch37_protein(txs[tid], segs, c37) for tid in mine]
            if any(p == target for p in p37 if p):
                resolved[g] = "GRCh37 agrees"
            elif any(p is not None for p in p37):
                resolved[g] = "neither agrees"
            else:
                resolved[g] = "no collinear GRCh37 CDS"
    out = {"transcripts": len(txs), "transcripts_proven_unchanged": len(unchanged), "transcripts_with_new_bases": len(changed),
           "transcripts_changed_without_letters": noncollinear,
           "genes": len(genes_all), "genes_all_transcripts_unchanged": len(genes_all - genes_changed),
           "genes_with_a_changed_transcript": len(genes_changed),
           "genes_with_every_transcript_changed": len(genes_changed - genes_any_unchanged),
           "cds_bases_without_grch37_origin": letters_bases, "map_and_classify_s": t_map,
           "changed_genes": sorted(genes_changed)[:60], "changed_genes_vs_swissprot": resolved,
           "changed_genes_vs_swissprot_counts": {v: sum(1 for x in resolved.values() if x == v)
                                                 for v in sorted(set(resolved.values()))}}
    print("C", {k: v for k, v in out.items() if k != "changed_genes"}, flush=True)
    return out


def main():
    by_gene, by_acc = uniprot(PROTEOME)
    res = {"swissprot_entries": len(by_acc)}
    res["A"] = part_a(by_acc)
    res["B"] = part_b(by_gene)
    rows22 = res["B"].get("chr22_ensembl111", {}).get("_rows")
    res["C"] = part_c(rows22, by_gene)
    for v in res["B"].values():
        v.pop("_rows", None)
    save("b18_cases", res)


if __name__ == "__main__":
    main()
