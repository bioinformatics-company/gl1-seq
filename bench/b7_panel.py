#!/usr/bin/env python3
"""B7. Real phased haplotypes: the 1000 Genomes high-coverage panel shipped with GLIMPSE's test data
(chr21:16.6-16.8 Mb of GRCh38, 3,199 samples, 6,398 haplotypes, linkage intact).

Each haplotype's alleles are applied to the reference region. As haplotypes accumulate we measure
the new bytes each representation needs: gl1-seq objects (leaves and nodes, deduplicated across
the cohort), fixed 1-kb chunks (deduplicated), one delta per haplotype, and zstd --long over the
reference and the haplotypes (one byte per base). Chunks are stored with gl1-seq's own leaf codec
and hash, so the comparison is between chunkings, not encodings; their index is given both as flat
manifests and as a content-defined tree over the chunk hashes. Per haplotype we measure the share of its
non-N bases that lie in leaves (or chunks) identical to the reference's. The same is repeated
with haplotypes drawn independently from the panel's allele frequencies, which keeps every
site's frequency but removes linkage, to show what the joint distribution does to sharing.

The panel is a BCF file; a small BCF 2.2 reader below decodes the GT field (no htslib needed).
Run with GSQ_DATA pointing at a directory holding `1000GP.chr21.noNA12878.s.bcf` (from
nf-core/test-datasets, data/delete_me/glimpse) next to the chr21 FASTA, or set GSQ_PANEL."""
import gzip
import os
import re
import struct
import sys

import numpy as np
import zstandard as zstd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, DATA, Timer, chunk_index_nodes, chunk_items, read_one, save  # noqa: E402
from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import tree as T  # noqa: E402

PANEL = os.environ.get("GSQ_PANEL", os.path.join(DATA, "delete_me/glimpse/1000GP.chr21.noNA12878.s.bcf"))
LO, HI = 16_600_000, 16_800_000                 # 0-based region holding every site of the panel
SIZE = {1: 1, 2: 2, 3: 4, 5: 4, 7: 1}
CODE = {c: A.normalize(c, A.DNA)[0][0] for c in "ACGTN"}
NCODE = CODE["N"]
CHECKPOINTS = (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 4000, 6398)


def _typed_int(buf, p):
    t = buf[p] & 15
    v = struct.unpack_from({1: "<b", 2: "<h", 3: "<i"}[t], buf, p + 1)[0]
    return v, p + 1 + SIZE[t]


def _typed(buf, p):
    t = buf[p]
    typ, cnt, p = t & 15, t >> 4, p + 1
    if cnt == 15:
        cnt, p = _typed_int(buf, p)
    raw = buf[p:p + cnt * SIZE[typ]]
    return (raw.rstrip(b"\0").decode() if typ == 7 else raw), p + cnt * SIZE[typ]


def read_bcf(path):
    """Sites of a BCF 2.2 file as (pos0, alleles, gt) with gt an int8 array (samples x 2) of BCF
    genotype codes ((allele + 1) << 1 | phased; 0 missing)."""
    with gzip.open(path, "rb") as f:
        data = f.read()
    if data[:5] != b"BCF\x02\x02":
        raise ValueError("not a BCF 2.2 file")
    lt = struct.unpack_from("<I", data, 5)[0]
    header = data[9:9 + lt].rstrip(b"\0").decode()
    m = re.search(r"##FORMAT=<ID=GT,[^>]*IDX=(\d+)", header)
    gt_key = int(m.group(1))
    samples = header.strip().split("\n")[-1].split("\t")[9:]
    off, sites = 9 + lt, []
    while off < len(data):
        l_shared, l_indiv = struct.unpack_from("<II", data, off)
        sh = data[off + 8:off + 8 + l_shared]
        ind = data[off + 8 + l_shared:off + 8 + l_shared + l_indiv]
        off += 8 + l_shared + l_indiv
        _, pos, _ = struct.unpack_from("<iii", sh, 0)
        n_allele_info, n_fmt_sample = struct.unpack_from("<II", sh, 16)
        n_allele, n_sample, n_fmt = n_allele_info >> 16, n_fmt_sample & 0xFFFFFF, n_fmt_sample >> 24
        _, p = _typed(sh, 24)                                   # ID
        alleles = []
        for _ in range(n_allele):
            a, p = _typed(sh, p)
            alleles.append(a)
        q, gt = 0, None
        for _ in range(n_fmt):
            key, q = _typed_int(ind, q)
            t = ind[q]
            typ, cnt, q = t & 15, t >> 4, q + 1
            if cnt == 15:
                cnt, q = _typed_int(ind, q)
            n = cnt * SIZE[typ] * n_sample
            if key == gt_key:
                if typ != 1 or cnt != 2:
                    raise ValueError("expected diploid int8 GT")
                gt = np.frombuffer(ind, dtype=np.int8, count=2 * n_sample, offset=q).reshape(n_sample, 2)
            q += n
        sites.append((pos, alleles, gt))
    return samples, sites


def edits_for(ref, site_alleles, chosen, stats):
    """Canonical edits of one haplotype in region coordinates (sites in VCF order): `chosen[i]` is the
    allele index carried at site i. Overlapping or touching variants after the first are skipped."""
    eds, last_end = [], -1
    for (p, alleles), a in zip(site_alleles, chosen):
        if a <= 0:
            continue
        r, x = alleles[0], alleles[a]
        if any(c not in "ACGTN" for c in r + x):
            stats["symbolic or invalid allele"] = stats.get("symbolic or invalid allele", 0) + 1
            continue
        rc = bytes(CODE[c] for c in r)
        if ref[p:p + len(rc)] != rc:
            stats["reference mismatch"] = stats.get("reference mismatch", 0) + 1
            continue
        e = DL.normalize_edit(ref, DL.Edit(p, len(rc), bytes(CODE[c] for c in x)), max(0, last_end + 1))
        if e.dellen == 0 and not e.ins:
            continue
        if e.pos <= last_end:
            stats["skipped (overlap or contact)"] = stats.get("skipped (overlap or contact)", 0) + 1
            continue
        eds.append(e)
        last_end = e.pos + e.dellen
    return DL.canonicalize(eds, len(ref))


def chunks(codes, size=1000):
    return chunk_items(codes, size)


def non_n_shared(codes, bounds, shared):
    sh = tot = 0
    for (a, b), hit in zip(bounds, shared):
        nn = (b - a) - codes.count(NCODE, a, b)
        tot += nn
        sh += nn if hit else 0
    return sh, tot


def cohort(ref, ref_tree, haps, label):
    """Accumulate haplotypes (lists of edits); returns growth checkpoints and per-haplotype sharing."""
    ref_leaves = {h for h, _ in ref_tree.leaves}
    ref_ck = chunks(ref)
    ref_chunks = {h for h, _, _ in ref_ck}
    seen_obj, seen_chunk, seen_ids = set(ref_tree.objects), set(ref_chunks), set()
    seen_index = set(chunk_index_nodes(ref_ck))
    cum = {"v3 leaves": 0, "v3 nodes": 0, "1 kb chunks (same leaf codec)": 0,
           "1 kb chunk index nodes (content-defined tree over chunk hashes)": 0,
           "1 kb chunk manifests (flat, 32-byte hashes)": 0, "deltas": 0}
    growth, share_v3, share_fx, nvar = [], [], [], []
    for k, eds in enumerate(haps, 1):
        hc = DL.apply(ref, eds)
        ht = T.build(hc, A.DNA)
        nvar.append(len(eds))
        ck = chunks(hc)
        if ht.id not in seen_ids:
            seen_ids.add(ht.id)
            leafset = {h for h, _ in ht.leaves}
            for h, v in ht.objects.items():
                if h not in seen_obj:
                    seen_obj.add(h)
                    cum["v3 leaves" if h in leafset else "v3 nodes"] += len(v)
            cum["1 kb chunk manifests (flat, 32-byte hashes)"] += 32 * len(ck)
            for h, v in chunk_index_nodes(ck).items():
                if h not in seen_index:
                    seen_index.add(h)
                    cum["1 kb chunk index nodes (content-defined tree over chunk hashes)"] += len(v)
        for h, ln, nb in ck:
            if h not in seen_chunk:
                seen_chunk.add(h)
                cum["1 kb chunks (same leaf codec)"] += nb
        if eds:
            cum["deltas"] += sum(len(v) for v in DL.build_delta(eds, "nuc").objects.values())
        bounds = [(e - ln, e) for (_, ln), e in zip(ht.leaves, ht.cuts)]
        a, b = non_n_shared(hc, bounds, [h in ref_leaves for h, _ in ht.leaves])
        share_v3.append(100 * a / max(1, b))
        cb = [(i, min(i + 1000, len(hc))) for i in range(0, len(hc), 1000)]
        a, b = non_n_shared(hc, cb, [h in ref_chunks for h, _, _ in ck])
        share_fx.append(100 * a / max(1, b))
        if k in CHECKPOINTS or k == len(haps):
            growth.append({"haplotypes": k, "distinct haplotype sequences": len(seen_ids),
                           **{f"cumulative new bytes: {kk}": v for kk, v in cum.items()}})
            print(label, growth[-1], flush=True)
    return {"haplotypes": len(haps), "variants per haplotype (mean)": round(float(np.mean(nvar)), 1),
            "shared non-N bases with the reference %: v3 leaves (mean)": round(float(np.mean(share_v3)), 2),
            "shared non-N bases with the reference %: 1 kb fixed chunks (mean)": round(float(np.mean(share_fx)), 2),
            "growth": growth}


def main():
    _, name, seq = read_one(CHR21)
    full, _ = A.normalize(seq, A.DNA)
    ref = full[LO:HI]
    ref_tree = T.build(ref, A.DNA)
    with Timer() as tb:
        samples, sites = read_bcf(PANEL)
    site_alleles = [(p - LO, al) for p, al, _ in sites]
    gts = np.stack([gt for _, _, gt in sites], axis=1)          # samples x sites x 2
    alle = (gts.astype(np.int16) >> 1) - 1                       # allele index, -1 missing
    hap = alle.transpose(0, 2, 1).reshape(-1, len(sites))         # haplotypes x sites
    stats = {}
    real = [edits_for(ref, site_alleles, hap[i], stats) for i in range(hap.shape[0])]
    # linkage removed: each site drawn independently with the panel's allele frequencies
    rng = np.random.default_rng(16)
    freqs = []
    for j, (_, al) in enumerate(site_alleles):
        col = hap[:, j]
        col = col[col >= 0]
        freqs.append(np.bincount(col, minlength=len(al)) / max(1, len(col)))
    n_ind = 1000
    indep_choice = np.stack([rng.choice(len(f), size=n_ind, p=f) for f in freqs], axis=1)
    indep_stats = {}
    indep = [edits_for(ref, site_alleles, indep_choice[i], indep_stats) for i in range(n_ind)]
    out = {"panel": {"file": os.path.basename(PANEL), "file bytes (BCF: every haplotype's genotypes, with annotations)":
                     os.path.getsize(PANEL), "samples": len(samples), "haplotypes": hap.shape[0],
                     "sites": len(sites), "region (0-based, end-exclusive)": [LO, HI],
                     "reference N bases": ref.count(NCODE), "parse seconds": round(tb.s, 1),
                     "allele filtering": stats},
           "real phased haplotypes": cohort(ref, ref_tree, real, "real"),
           "first 1000 real haplotypes": None,
           "1000 haplotypes with independent sites": cohort(ref, ref_tree, indep, "indep"),
           "independent allele filtering": indep_stats}
    out["first 1000 real haplotypes"] = next(g for g in out["real phased haplotypes"]["growth"] if g["haplotypes"] == 1000)
    # zstd --long over the reference and the first 1000 haplotypes of each kind, one byte per base
    params = zstd.ZstdCompressionParameters.from_level(19, window_log=27, enable_ldm=True, ldm_hash_log=24)
    zc = zstd.ZstdCompressor(compression_params=params)
    one = len(zc.compress(bytes(ref)))
    for label, haps in (("real", real[:1000]), ("independent", indep[:1000])):
        blob = bytes(ref) + b"".join(bytes(DL.apply(ref, e)) for e in haps)
        with Timer() as tz:
            out[f"zstd -19 --long, 1000 {label} haplotypes: bytes beyond the reference"] = len(zc.compress(blob)) - one
        out[f"zstd seconds ({label})"] = round(tz.s, 1)
    save("b7_panel", out)


if __name__ == "__main__":
    main()
