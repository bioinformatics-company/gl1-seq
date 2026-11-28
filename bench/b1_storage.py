#!/usr/bin/env python3
"""B1. Storage of real chromosomes and a real proteome: gl1-seq v3 against common formats.

For every input it reports bytes and bits per symbol of: plain FASTA, gzip -9, xz -9e and
zstd -19 --long (whole-file compressors: no random access, no ids), UCSC .2bit (random access,
no ids), GL1ENCv2/SeqNFT as shipped (from the review, identical chunks stored once), and v3:
unique leaves + internal nodes (+ the soft-mask layer), which is what a node, a repository or
the chain stores, with random access, range proofs and a canonical id.
"""
import lzma
import zlib

import zstandard as zstd

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # runs under python -I too
from common import CHR21, CHR22, PROTEOME, RESULTS, Timer, read_one, save, twobit_bytes
from gl1seq import alphabet as A
from gl1seq import records as RC
from gl1seq import tree as T
from gl1seq.fasta import read_fasta

# GL1ENCv2 + SeqNFT sizes measured in the review (bench_storage_dedup.py, identical chunks once)
GL1V2 = {"chr21": 21985178, "chr22": 19920473}


def chromosome(path):
    raw, name, seq = read_one(path)
    codes, mask = A.normalize(seq, A.DNA)
    with Timer() as tb:
        t = T.build(codes, A.DNA)
    st = t.stats()
    uniq_leaves = st["unique_leaf_bytes"]
    nodes = st["unique_node_bytes"]          # each stored object once (identical nodes in runs of N repeat)
    mt = RC.build_rtree(RC.KIND_MASK, RC.mask_track(t.cuts, mask)) if mask else None    # leaf-aligned
    mask_bytes = sum(len(v) for v in mt.objects.values()) if mt else 0
    fasta = len(raw)
    res = {
        "record": name, "length": len(codes), "mask_runs": len(mask),
        "FASTA": fasta,
        "gzip -9 (whole file)": len(zlib.compress(raw, 9)),
        "xz -9e (whole file)": len(lzma.compress(raw, preset=9 | lzma.PRESET_EXTREME)),
        "zstd -19 --long (whole file)": len(zstd.ZstdCompressor(
            compression_params=zstd.ZstdCompressionParameters.from_level(19, window_log=27, enable_ldm=True)).compress(raw)),
        "UCSC .2bit": twobit_bytes(name, seq),
        "GL1ENCv2/SeqNFT as shipped (dedup)": GL1V2.get(name),
        "v3 leaves (unique)": uniq_leaves,
        "v3 nodes": nodes,
        "v3 soft-mask layer": mask_bytes,
        "v3 total": uniq_leaves + nodes + mask_bytes,
        "v3 leaves": st["leaves"], "v3 depth": st["depth"], "v3 mean leaf": round(st["mean_leaf"], 1),
        "v3 build seconds": round(tb.s, 2),
        "v3 id": "0x" + t.id.hex(),
    }
    res["bits/base"] = {k: round(8 * v / len(codes), 4) for k, v in res.items()
                        if isinstance(v, int) and k not in ("length", "mask_runs", "v3 leaves", "v3 depth") and v}
    return res


def proteome(path):
    recs = list(read_fasta(path))
    total_aa = 0
    v3 = nodes = 0
    ids = set()
    raw = open(path, "rb").read()
    seqs = []
    for name, s in recs:
        codes, _ = A.normalize(s, A.PROTEIN)
        t = T.build(codes, A.PROTEIN)
        total_aa += len(codes)
        if t.id in ids:
            continue
        ids.add(t.id)
        st = t.stats()
        v3 += st["unique_leaf_bytes"]
        nodes += st["unique_node_bytes"]
        seqs.append(codes)
    names = sum(len(n) for n, _ in recs)
    asm = RC.build_rtree(RC.KIND_LIST, [bytes(32) + n.encode()[:200] for n, _ in recs])
    coll = sum(len(v) for v in asm.objects.values())
    res = {"proteins": len(recs), "unique proteins": len(ids), "residues": total_aa,
           "FASTA (with headers)": len(raw),
           "sequences only, 8 bit": total_aa,
           "SIXBIT (GL1ENCv2, payload only)": sum((6 * len(s) + 7) // 8 for s in seqs),
           "v3 leaves (P5, 5 bits + 5-byte header)": v3,
           "v3 nodes (long proteins only)": nodes,
           "v3 collection (name -> id record tree)": coll,
           "GL1 SeqNFT deployed (review)": 29392366}
    res["bits/aa (sequence bytes only)"] = {k: round(8 * res[k] / total_aa, 3) for k in
                                            ("sequences only, 8 bit", "SIXBIT (GL1ENCv2, payload only)",
                                             "v3 leaves (P5, 5 bits + 5-byte header)")}
    return res


if __name__ == "__main__":
    out = {"chr21": chromosome(CHR21), "chr22": chromosome(CHR22), "human proteome": proteome(PROTEOME)}
    save("b1_storage", out)
