#!/usr/bin/env python3
"""B2. Many genomes: chr21 haplotypes drawn from real gnomAD allele frequencies.

Each haplotype carries every PASS gnomAD r2.1.1 variant of chr21 independently with probability
AF (real positions, real alleles, real SNV/indel mix; linkage between sites is ignored). For each
haplotype the benchmark measures how much new storage each representation needs:
  * fixed-size chunks (1 Mb ... 1 kb) and gl1-seq leaves (content-defined, ~4.4 kb): the share of
    the haplotype's bases lying in pieces identical to a piece of the reference, with one metric
    for both (bases, not distinct pieces), over all bases and over pieces that are not all N;
  * a gl1-seq delta (DELTA record tree: canonical, verifiable, applies to the reference id), as
    stored and zstd-compressed for transport;
  * the same variants as a gzipped VCF (the usual exchange format);
  * a collection compressor baseline: zstd --long over the reference + all haplotypes, one byte
    per base (the reviewer's fairer setting) and 2-bit packed.
It also checks that diff(reference, haplotype) recovers exactly the normalized variant set, and
times build, apply, diff and a three-way merge of two haplotypes.
"""
import gzip
import hashlib
import io
import os
import sys

import numpy as np
import zstandard as zstd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, GNOMAD21, Timer, chunk_index_nodes, chunk_items, read_one, save
from gl1seq import alphabet as A
from gl1seq import delta as DL
from gl1seq import derive as DV
from gl1seq import tree as T

K = int(os.environ.get("HAPLOTYPES", "8"))
SEED = 21
CODE = {c: A.normalize(c, A.DNA)[0][0] for c in "ACGTN"}
NCODE = CODE["N"]


def load_gnomad(path, ref_codes):
    pos, ref, alt, af = [], [], [], []
    bad = 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            c = line.split("\t", 8)
            if c[6] != "PASS":
                continue
            info = c[7]
            i = info.find("AF=")
            if i < 0:
                continue
            j = info.find(";", i)
            a = float(info[i + 3:j if j > 0 else None])
            if a <= 0:
                continue
            r, x = c[3].upper(), c[4].upper()
            if any(ch not in "ACGTN" for ch in r + x) or "," in x:
                continue
            p0 = int(c[1]) - 1
            rc = bytes(CODE[ch] for ch in r)
            if ref_codes[p0:p0 + len(r)] != rc:
                bad += 1
                continue
            pos.append(p0)
            ref.append(rc)
            alt.append(bytes(CODE[ch] for ch in x))
            af.append(min(a, 1.0))
    return np.array(pos), ref, alt, np.array(af), bad


def haplotype_edits(rng, pos, ref, alt, af, ref_codes, stats=None, take=None):
    """Edits of one haplotype: every site independently with probability AF (or the sites in
    `take`), normalized; a variant that overlaps or touches the previous one is skipped (counted in
    `stats`)."""
    if take is None:
        take = np.flatnonzero(rng.random(len(af)) < af)
    eds = []
    last_end = -1
    noop = skipped = 0
    for i in take:                      # sorted by position already (VCF order)
        p = int(pos[i])
        e = DL.normalize_edit(ref_codes, DL.Edit(p, len(ref[i]), alt[i]), max(0, last_end + 1))
        if e.dellen == 0 and not e.ins:
            noop += 1
            continue
        if e.pos <= last_end:           # overlaps or touches the previous variant: skip it
            skipped += 1
            continue
        eds.append(e)
        last_end = e.pos + e.dellen
    if stats is not None:
        stats["sampled"] = stats.get("sampled", 0) + len(take)
        stats["skipped (overlap or contact)"] = stats.get("skipped (overlap or contact)", 0) + skipped
        stats["skipped (no-op)"] = stats.get("skipped (no-op)", 0) + noop
    return DL.canonicalize(eds, len(ref_codes))


def fixed_chunks(codes, size):
    return {hashlib.blake2b(codes[i:i + size], digest_size=16).digest() for i in range(0, len(codes), size)}


def shared_bases(codes, bounds, is_shared):
    """Bases of a haplotype lying in pieces identical to a piece of the reference, as [numerator,
    denominator] over all bases and over bases that are not N (one per-base N mask, the same for
    every chunking)."""
    tot = sh = tot_n = sh_n = 0
    for k, (a, b) in enumerate(bounds):
        ln = b - a
        nn = ln - codes.count(NCODE, a, b)
        hit = is_shared(k, a, b)
        tot += ln
        tot_n += nn
        if hit:
            sh += ln
            sh_n += nn
    return {"all": [sh, tot], "non_n": [sh_n, tot_n]}


def pct(x):
    return round(100 * x[0] / max(1, x[1]), 2)


def fixed_share(codes, size, ref_set):
    bounds = [(i, min(i + size, len(codes))) for i in range(0, len(codes), size)]
    return shared_bases(codes, bounds,
                        lambda k, a, b: hashlib.blake2b(codes[a:b], digest_size=16).digest() in ref_set)


def leaf_share(tree, codes, ref_leaves):
    bounds = [(end - ln, end) for (_, ln), end in zip(tree.leaves, tree.cuts)]
    return shared_bases(codes, bounds, lambda k, a, b: tree.leaves[k][0] in ref_leaves)


def structural_variants(ref_codes, ref_tree, ref_leaves, ref_chunk1k):
    """Structural variants on chr21, eight of each class at random positions outside runs of N:
    deletions of 1-100 kb, novel insertions of 1-10 kb, tandem duplications and inversions of
    1-10 kb. Per class: objects written, shared non-N bases, delta size and the diff."""
    rng = np.random.default_rng(7)
    n = len(ref_codes)
    nmask = np.frombuffer(ref_codes, np.uint8) == NCODE
    out = {}
    for kind in ("deletion", "insertion", "duplication", "inversion"):
        eds, used = [], []
        while len(eds) < 8:
            L = int(10 ** rng.uniform(3, 5)) if kind == "deletion" else int(10 ** rng.uniform(3, 4))
            p = int(rng.integers(0, n - 2 * L - 1))
            if nmask[p:p + 2 * L].any() or any(p < b + 2000 and a < p + 2 * L + 2000 for a, b in used):
                continue
            used.append((p, p + 2 * L))
            if kind == "deletion":
                eds.append(DL.Edit(p, L, b""))
            elif kind == "insertion":
                eds.append(DL.Edit(p, 0, rng.choice(np.array([1, 2, 4, 8], np.uint8), L).tobytes()))
            elif kind == "duplication":
                eds.append(DL.Edit(p + L, 0, ref_codes[p:p + L]))
            else:
                eds.append(DL.Edit(p, L, DV.revcomp(ref_codes[p:p + L])))
        eds = DL.canonicalize(sorted(eds, key=lambda e: e.pos), n)
        hc = DL.apply(ref_codes, eds)
        with Timer() as ti:
            t2, _ = T.edit_many(ref_tree, lambda a, b: ref_codes[a:b], [(e.pos, e.dellen, e.ins) for e in eds])
        ht = T.build(hc, A.DNA)
        assert t2.id == ht.id
        new_objs = [h for h in ht.objects if h not in ref_tree.objects]
        leaves = leaf_share(ht, hc, ref_leaves)
        fixed = fixed_share(hc, 1000, ref_chunk1k)
        ref_bytes = [0]

        def by_ref(c):                       # a long insertion is a sequence of its own, referenced by id
            t = T.build(c, A.DNA)
            ref_bytes[0] += sum(len(v) for v in t.objects.values())
            return t.id
        dt = DL.build_delta(eds, "nuc", by_ref=by_ref)
        with Timer() as td:
            back = DL.diff_trees(ref_tree, ref_codes, ht, hc)
        out[kind] = {"events": len(eds), "bases affected": sum(max(e.dellen, len(e.ins)) for e in eds),
                     "new objects": len(new_objs), "new object bytes": sum(len(ht.objects[h]) for h in new_objs),
                     "incremental edit s": round(ti.s, 3),
                     "shared non-N bases %: v3 leaves": pct(leaves["non_n"]),
                     "shared non-N bases %: 1 kb fixed chunks": pct(fixed["non_n"]),
                     "delta bytes (record tree + referenced insertions)": sum(len(v) for v in dt.objects.values()) + ref_bytes[0],
                     "diff s": round(td.s, 2), "diff edits": len(back), "diff exact": DL.apply(ref_codes, back) == hc}
        print("SV", kind, out[kind], flush=True)
    return out


def vcf_gz(edits, ref_codes):
    out = io.StringIO()
    out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    L = A.render
    for e in edits:
        if e.dellen and e.ins and e.dellen == len(e.ins):
            r, a, p = L(ref_codes[e.pos:e.pos + e.dellen], A.DNA), L(e.ins, A.DNA), e.pos
        else:                            # VCF anchors indels on the preceding base
            p = e.pos - 1
            r = L(ref_codes[p:e.pos + e.dellen], A.DNA)
            a = L(ref_codes[p:e.pos] + e.ins, A.DNA)
        out.write(f"chr21\t{p + 1}\t.\t{r}\t{a}\t.\tPASS\t.\n")
    return len(gzip.compress(out.getvalue().encode(), 6))


def main():
    _, name, seq = read_one(CHR21)
    ref_codes, mask = A.normalize(seq, A.DNA)
    with Timer() as t0:
        ref_tree = T.build(ref_codes, A.DNA)
    ref_leaves = {h for h, _ in ref_tree.leaves}
    with Timer() as tg:
        pos, ref, alt, af, bad = load_gnomad(GNOMAD21, ref_codes)
    rng = np.random.default_rng(SEED)
    sizes = (1_000_000, 100_000, 10_000, 1_000)
    ref_chunks = {s: fixed_chunks(ref_codes, s) for s in sizes}
    haps, rows, growth = [], [], []
    seen_objects = set(ref_tree.objects)
    ref_ck = chunk_items(ref_codes, 1000)
    seen_chunks = {h for h, _, _ in ref_ck}
    seen_index = set(chunk_index_nodes(ref_ck))
    filt = {}
    for k in range(K):
        eds = haplotype_edits(rng, pos, ref, alt, af, ref_codes, filt)
        with Timer() as ta:
            hc = DL.apply(ref_codes, eds)
        with Timer() as tb:
            ht = T.build(hc, A.DNA)
        new_leaf_bytes = sum(len(ht.objects[h]) for h in {h for h, _ in ht.leaves} - ref_leaves)
        with Timer() as td:
            dt = DL.build_delta(eds, "nuc")
        delta_blob = b"".join(dt.objects.values())
        fixed = {f"{s // 1000} kb": fixed_share(hc, s, ref_chunks[s]) for s in sizes}
        leaves = leaf_share(ht, hc, ref_leaves)
        new_objs = [h for h in ht.objects if h not in seen_objects]
        hleaves = {h for h, _ in ht.leaves}
        ck = chunk_items(hc, 1000)
        idx = chunk_index_nodes(ck)
        growth.append({"haplotypes": k + 1,
                       "v3 new leaf bytes": sum(len(ht.objects[h]) for h in new_objs if h in hleaves),
                       "v3 new node bytes": sum(len(ht.objects[h]) for h in new_objs if h not in hleaves),
                       "1 kb chunks: new chunk bytes (same leaf codec)": sum(nb for h, _, nb in
                                                                             {x[0]: x for x in ck}.values()
                                                                             if h not in seen_chunks),
                       "1 kb chunks: new index node bytes (content-defined tree over chunk hashes)":
                           sum(len(v) for h, v in idx.items() if h not in seen_index),
                       "1 kb chunks: flat manifest bytes (32-byte hashes)": 32 * len(ck)})
        seen_objects.update(new_objs)
        seen_chunks.update(h for h, _, _ in ck)
        seen_index.update(idx)
        row = {"haplotype": k, "variants": len(eds),
               "snv": sum(1 for e in eds if e.dellen == 1 and len(e.ins) == 1),
               "indel": sum(1 for e in eds if e.dellen != len(e.ins)),
               "length": len(hc),
               "shared bases %: fixed chunks": {kk: pct(v["all"]) for kk, v in fixed.items()},
               "shared non-N bases %: fixed chunks": {kk: pct(v["non_n"]) for kk, v in fixed.items()},
               "shared bases %: v3 leaves": pct(leaves["all"]),
               "shared non-N bases %: v3 leaves": pct(leaves["non_n"]),
               "shared non-N bases [numerator, denominator]": {"v3 leaves": leaves["non_n"],
                                                               **{kk: v["non_n"] for kk, v in fixed.items()}},
               "v3 new leaf bytes (materialized)": new_leaf_bytes,
               "v3 delta bytes (record tree)": len(delta_blob),
               "v3 delta bytes, zstd -19 (transport)": len(zstd.ZstdCompressor(level=19).compress(delta_blob)),
               "VCF.gz bytes": vcf_gz(eds, ref_codes),
               "seconds": {"apply": round(ta.s, 2), "build": round(tb.s, 2), "delta": round(td.s, 2)},
               "id": "0x" + ht.id.hex()}
        if k < 2:
            with Timer() as tdf:
                back = DL.diff_trees(ref_tree, ref_codes, ht, hc)
            row["diff seconds"] = round(tdf.s, 2)
            row["diff applies exactly"] = DL.apply(ref_codes, back) == hc
            row["diff edits"] = len(back)
            nb = set(DL.normalize(ref_codes, back))
            ne = DL.normalize(ref_codes, eds)
            row["applied variants found verbatim in diff (%)"] = round(100 * sum(1 for e in ne if e in nb) / max(1, len(ne)), 2)
        haps.append((eds, hc, ht))
        rows.append(row)
        print(k, row["variants"], row["shared bases %: v3 leaves"], row["shared non-N bases %: v3 leaves"],
              row["shared non-N bases %: fixed chunks"], row["v3 delta bytes (record tree)"],
              row["v3 delta bytes, zstd -19 (transport)"], row["VCF.gz bytes"], flush=True)
    svs = structural_variants(ref_codes, ref_tree, ref_leaves, ref_chunks[1000])
    # three-way merge of the first two haplotypes' edit scripts against the reference
    (e1, h1, t1), (e2, h2, t2) = haps[0], haps[1]
    with Timer() as tm:
        merged, conflicts = DL.merge3(ref_codes, e1, e2)
    with Timer() as tm2:
        merged_p, _ = DL.merge3(ref_codes, e1, e2, prefer="ours")
    # collection-compressor baseline: zstd --long over reference + haplotypes (2 bits/base packed)
    def pack2(c):
        a = np.frombuffer(c, np.uint8)
        lut = np.zeros(256, np.uint8)
        lut[[1, 2, 4, 8]] = [0, 1, 2, 3]
        v = lut[a]
        v = np.concatenate([v, np.zeros((-len(v)) % 4, np.uint8)]).reshape(-1, 4)
        return ((v[:, 0] << 6) | (v[:, 1] << 4) | (v[:, 2] << 2) | v[:, 3]).astype(np.uint8).tobytes()
    params = zstd.ZstdCompressionParameters.from_level(19, window_log=27, enable_ldm=True, ldm_hash_log=24)
    zc = zstd.ZstdCompressor(compression_params=params)
    zstd_inc = {}
    first = len(zc.compress(bytes(ref_codes) + bytes(haps[0][1]))) - len(zc.compress(bytes(ref_codes)))
    with Timer() as tz:
        for label, enc in (("1 byte per base", bytes), ("2-bit packed", pack2)):
            one = len(zc.compress(enc(ref_codes)))
            allb = len(zc.compress(enc(ref_codes) + b"".join(enc(h) for _, h, _ in haps)))
            zstd_inc[label] = round((allb - one) / len(haps))
            print("zstd", label, zstd_inc[label], flush=True)
    n = len(rows)
    summary = {
        "reference": {"name": name, "length": len(ref_codes), "id": "0x" + ref_tree.id.hex(),
                      "build seconds": round(t0.s, 2)},
        "gnomad": {"pass_sites_used": int(len(af)), "ref_mismatches_skipped": bad, "parse seconds": round(tg.s, 1),
                   "expected alt alleles per haplotype": round(float(af.sum()), 1)},
        "haplotypes": rows,
        "mean": {
            "variants": round(sum(r["variants"] for r in rows) / n, 1),
            "shared bases %: v3 leaves": round(sum(r["shared bases %: v3 leaves"] for r in rows) / n, 2),
            "shared non-N bases %: v3 leaves": round(sum(r["shared non-N bases %: v3 leaves"] for r in rows) / n, 2),
            "shared bases %: fixed chunks": {kk: round(sum(r["shared bases %: fixed chunks"][kk] for r in rows) / n, 2)
                                            for kk in rows[0]["shared bases %: fixed chunks"]},
            "shared non-N bases %: fixed chunks":
                {kk: round(sum(r["shared non-N bases %: fixed chunks"][kk] for r in rows) / n, 2)
                 for kk in rows[0]["shared bases %: fixed chunks"]},
            "v3 new leaf bytes (materialized)": round(sum(r["v3 new leaf bytes (materialized)"] for r in rows) / n),
            "v3 delta bytes": round(sum(r["v3 delta bytes (record tree)"] for r in rows) / n),
            "v3 delta bytes, zstd -19 (transport)": round(sum(r["v3 delta bytes, zstd -19 (transport)"] for r in rows) / n),
            "VCF.gz bytes": round(sum(r["VCF.gz bytes"] for r in rows) / n),
            "zstd --long collection, bytes per extra haplotype (1 byte per base)": zstd_inc["1 byte per base"],
            "zstd --long collection, bytes per extra haplotype (2-bit packed)": zstd_inc["2-bit packed"],
            "2-bit fresh copy bytes": (len(ref_codes) + 3) // 4,
            "reference N bases (%)": round(100 * ref_codes.count(NCODE) / len(ref_codes), 2),
        },
        "variant filtering (all haplotypes)": filt,
        "structural variants": svs,
        "cohort growth (independent haplotypes)": growth,
        "merge of haplotypes 0 and 1": {"conflicts": len(conflicts), "seconds": round(tm.s, 2),
                                        "with prefer=ours: edits": len(merged_p or []), "seconds_prefer": round(tm2.s, 2)},
        "zstd collection seconds": round(tz.s, 1),
        "zstd -19 --long, 1 byte/base: increment of haplotype 0 over the reference": first,
    }
    save("b2_cohort", summary)


if __name__ == "__main__":
    main()
