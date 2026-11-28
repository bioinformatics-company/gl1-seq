"""B16: real assembly revisions and structural variants as certified piece tables.

Part A — GRCh37 to GRCh38, chromosome 22 (both from nf-core/test-datasets). GRCh38 chr22 is
expressed as a piece table over GRCh37 chr22: identical leaves anchor collinear blocks, blocks are
extended base by base, nearby collinear blocks are bridged by a base-level diff, runs of N reuse
GRCh37's runs, and whatever remains is literal sequence. The splice engine must rebuild exactly
GRCh38's canonical tree from that table (checked against the id of a full build), and a splice
certificate then proves "GRCh38 chr22 = this table over GRCh37 chr22" to anyone holding the
GRCh37 id. The verified certificate doubles as a liftover that carries its own proof (certify.coordinate_map):
every GRCh37 base inside a copied block has an image whose identity the certificate establishes.

Part B — simulated structural variants on GRCh38 chr21 (deletions, tandem duplications,
translocations, inversions, novel insertions; sizes log-uniform from 1 kb to 1 Mb). Inversions are
content transforms, not piece tables: they enter as literal sequence and cost their length. GENCODE
CDS segments are lifted through the table and their content checked.

Run: GSQ_DATA=... B16_GRCH37=.../GRCh37_chr22.fasta.gz B15_GTF=.../chr21_gencode.gtf python3 -I b16_assembly_sv.py
"""
import bisect
import os
import random
import statistics
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, read_one, save  # noqa: E402

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.derive import revcomp  # noqa: E402

GRCH37 = os.environ.get("B16_GRCH37", "")
GTF = os.environ.get("B15_GTF", "")


def leaf_index(t):
    out, s = [], 0
    for h, ln in t.leaves:
        out.append((h, s, ln))
        s += ln
    return out


def n_runs(codes, min_len=1000):
    out, i, n = [], 0, len(codes)
    while True:
        i = codes.find(b"\x0f" * min_len, i)
        if i < 0:
            return out
        j = i
        while j < n and codes[j] == 15:
            j += 1
        out.append((i, j))
        i = j


def piece_table_between(c37, t37, c38, t38, bridge=60000):
    """Pieces whose concatenation is c38, made of ranges of c37 wherever the assemblies agree."""
    T37 = S.Tree.of(t37)
    L37, L38 = leaf_index(t37), leaf_index(t38)
    count37, count38 = {}, {}
    for h, s, ln in L37:
        count37[h] = count37.get(h, 0) + 1
    for h, s, ln in L38:
        count38[h] = count38.get(h, 0) + 1
    pos37 = {h: s for h, s, ln in L37 if count37[h] == 1}
    anchors = [(s, pos37[h], ln) for h, s, ln in L38 if count38[h] == 1 and h in pos37]
    blocks = []                     # [s38, e38, s37]
    for s38, s37, ln in anchors:
        if blocks and blocks[-1][1] == s38 and blocks[-1][1] - blocks[-1][0] + blocks[-1][2] == s37:
            blocks[-1][1] = s38 + ln
        else:
            blocks.append([s38, s38 + ln, s37])
    # extend every block base by base towards its neighbours
    for i, b in enumerate(blocks):
        lo38 = blocks[i - 1][1] if i else 0
        while b[0] > lo38 and b[2] > 0 and c38[b[0] - 1] == c37[b[2] - 1]:
            b[0] -= 1
            b[2] -= 1
        hi38 = blocks[i + 1][0] if i + 1 < len(blocks) else len(c38)
        e37 = b[2] + b[1] - b[0]
        while b[1] < hi38 and e37 < len(c37) and c38[b[1]] == c37[e37]:
            b[1] += 1
            e37 += 1
    runs37 = n_runs(c37)
    longest37 = max(runs37, key=lambda r: r[1] - r[0]) if runs37 else None
    pieces = []
    stats = {"anchor_leaves": len(anchors), "blocks": len(blocks), "bridged": 0, "bridge_edits": 0,
             "literal_bases": 0, "n_bases_by_reference": 0}

    def literal(a, b):
        """c38[a:b] as pieces: long runs of N taken from GRCh37's longest run, the rest literal."""
        x = a
        for s, e in n_runs(c38[a:b]):
            s, e = s + a, e + a
            if x < s:
                pieces.append(S.Lit(bytes(c38[x:s])))
                stats["literal_bases"] += s - x
            k = s
            while k < e and longest37:
                take = min(e - k, longest37[1] - longest37[0])
                pieces.append(S.Ref(T37, longest37[0], longest37[0] + take))
                stats["n_bases_by_reference"] += take
                k += take
            x = e
        if x < b:
            pieces.append(S.Lit(bytes(c38[x:b])))
            stats["literal_bases"] += b - x

    prev38 = 0
    prev_block = None
    for b in blocks:
        s38, e38, s37 = b
        if prev_block is not None:
            p38e, p37e = prev_block
            gap38, gap37 = s38 - p38e, s37 - p37e
            if 0 <= gap38 <= bridge and 0 <= gap37 <= bridge and gap38 + gap37 > 0:
                # collinear neighbours: a base-level diff turns the gap into refs and literals
                eds = DL.diff_codes(bytes(c37[p37e:s37]), bytes(c38[p38e:s38]))
                stats["bridged"] += 1
                stats["bridge_edits"] += len(eds)
                x37 = p37e
                for e in eds:
                    if e.pos + p37e > x37:
                        pieces.append(S.Ref(T37, x37, p37e + e.pos))
                    if e.ins:
                        pieces.append(S.Lit(bytes(e.ins)))
                        stats["literal_bases"] += len(e.ins)
                    x37 = p37e + e.pos + e.dellen
                if x37 < s37:
                    pieces.append(S.Ref(T37, x37, s37))
                prev38 = s38
        if prev38 < s38:
            literal(prev38, s38)
        pieces.append(S.Ref(T37, s37, s37 + e38 - s38))
        prev38 = e38
        prev_block = (e38, s37 + e38 - s38)
    if prev38 < len(c38):
        literal(prev38, len(c38))
    # merge adjacent refs that continue each other
    merged = []
    for pc in pieces:
        if merged and isinstance(pc, S.Ref) and isinstance(merged[-1], S.Ref) and merged[-1].tree == pc.tree \
                and merged[-1].end == pc.start:
            merged[-1] = S.Ref(pc.tree, merged[-1].start, pc.end)
        elif merged and isinstance(pc, S.Lit) and isinstance(merged[-1], S.Lit):
            merged[-1] = S.Lit(merged[-1].codes + pc.codes)
        elif len(pc):
            merged.append(pc)
    return merged, stats


def part_a():
    _, n37, s37 = read_one(GRCH37)
    _, n38, s38 = read_one(CHR22)
    c37, _ = normalize(s37, DNA)
    c38, _ = normalize(s38, DNA)
    t0 = time.perf_counter()
    t37, t38 = build(c37, DNA), build(c38, DNA)
    store = dict(t37.objects)
    t_build = time.perf_counter() - t0
    h37 = {h for h, _ in t37.leaves}
    shared = sum(ln for h, ln in t38.leaves if h in h37)
    shared_nonN = sum(ln for (h, ln), s in zip(t38.leaves, [0] + t38.cuts[:-1])
                      if h in h37 and c38[s:s + ln].count(15) < ln)
    t0 = time.perf_counter()
    pieces, st = piece_table_between(c37, t37, c38, t38)
    t_table = time.perf_counter() - t0
    t0 = time.perf_counter()
    r = S.splice(store.get, pieces, DNA)
    t_splice = time.perf_counter() - t0
    assert r.tree.id == t38.id, "the piece table does not rebuild GRCh38"
    t0 = time.perf_counter()
    cert = C.certify(store.get, pieces, r.tree, r.objects)
    t_cert = time.perf_counter() - t0
    t0 = time.perf_counter()
    v = C.verify_certificate(cert)
    t_ver = time.perf_counter() - t0
    ref_bases = sum(len(p) for p in pieces if isinstance(p, S.Ref))
    full = sum(len(x) for x in t38.objects.values())
    # the certificate as a proven coordinate map (certified liftover GRCh37 -> GRCh38)
    import numpy as np
    t0 = time.perf_counter()
    _, segs = C.coordinate_map(cert)
    t_map = time.perf_counter() - t0
    a37 = np.frombuffer(c37, dtype=np.uint8) != 15
    cov = np.zeros(len(c37), dtype=bool)
    for o0, o1, k, i0 in segs:
        if k is not None:
            cov[i0:i0 + o1 - o0] = True
    rng = random.Random(37)
    probes = []
    while len(probes) < 10000:
        x = rng.randrange(0, len(c37) - 100)
        if a37[x:x + 100].all():
            probes.append((x, x + 100))
    t0 = time.perf_counter()
    imgs = C.lift(segs, probes)
    t_lift = time.perf_counter() - t0
    mism = sum(c38[y0:y1] != c37[a:b] for (a, b), im in zip(probes, imgs) for y0, y1 in im)
    # the same map as a UCSC chain file, for liftOver and CrossMap (every block a proven copy)
    t0 = time.perf_counter()
    chain = C.chain_file(segs, [len(c37)], len(c38), ["chr22"], "chr22")
    t_chain = time.perf_counter() - t0
    lines = [x for x in chain.splitlines() if x and not x.startswith("#")]
    chain_stats = {"chains": sum(x.startswith("chain ") for x in lines),
                   "blocks": sum(not x.startswith("chain ") for x in lines), "bytes": len(chain), "seconds": t_chain}
    certified_map = {"grch37_nonN": int(a37.sum()), "grch37_nonN_with_certified_image": int((cov & a37).sum()),
                     "probes_100bp": len(probes), "probes_one_image": sum(len(i) == 1 for i in imgs),
                     "probes_several_images": sum(len(i) > 1 for i in imgs), "probes_no_strict_image": sum(not i for i in imgs),
                     "probe_content_mismatches": mism, "map_s": t_map, "lift_10000_s": t_lift, "chain_file": chain_stats}
    out = {"grch37": {"n": len(c37), "N": c37.count(15), "leaves": len(t37.leaves), "id": "0x" + t37.id.hex()},
           "grch38": {"n": len(c38), "N": c38.count(15), "leaves": len(t38.leaves), "id": "0x" + t38.id.hex(),
                      "object_bytes": full},
           "shared_leaf_bases": shared, "shared_leaf_bases_nonN": shared_nonN,
           "grch38_nonN": len(c38) - c38.count(15),
           "pieces": len(pieces), "ref_pieces": sum(isinstance(p, S.Ref) for p in pieces),
           "literal_pieces": sum(isinstance(p, S.Lit) for p in pieces), "bases_from_grch37": ref_bases,
           **st, "splice_new_objects": len(r.objects), "splice_objects_read": r.stats["objects_read"],
           "certificate_object_bytes": v["bytes"], "certificate_binary_bytes": len(BIN.encode_certificate(cert)), "certificate_compact_bytes": len(BIN.encode_certificate_compact(cert)),
           "certificate_objects": v["nodes"] + v["leaves"], "build_s": t_build, "table_s": t_table,
           "splice_s": t_splice, "certify_s": t_cert, "verify_s": t_ver,
           "symbols_compared": v["symbols_compared"], "walk_steps": v["steps"], "certified_map": certified_map}
    print("A", {k: v for k, v in out.items() if not isinstance(v, dict)}, certified_map, flush=True)
    return out


def sv_pieces(c, T, rng, count=40):
    """The simulated structural variants of part B: non-overlapping events at positions outside
    runs of N, as a piece table over chr21. Returns (pieces, new codes, sizes by kind, events)."""
    n = len(c)
    kinds = ["deletion"] * 14 + ["duplication"] * 10 + ["translocation"] * 8 + ["inversion"] * 6 + ["insertion"] * 2
    events, taken = [], []
    while len(events) < count:
        k = rng.choice(kinds)
        size = int(10 ** rng.uniform(3, 6))
        a = rng.randrange(10_000_000, n - size - 2_000_000)
        span = (a, a + size + (size if k == "translocation" else 0))
        if c[span[0]:span[1]].count(15) > 0 or any(not (span[1] + 1000 < x or y + 1000 < span[0]) for x, y in taken):
            continue
        taken.append(span)
        events.append((a, k, size))
    events.sort()
    pieces, new, last = [], bytearray(), 0
    sizes = {k: [] for k in set(kinds)}

    def ref(a, b):
        pieces.append(S.Ref(T, a, b))
        new.extend(c[a:b])

    def lit(x):
        pieces.append(S.Lit(bytes(x)))
        new.extend(x)

    for a, k, size in events:
        ref(last, a)
        sizes[k].append(size)
        if k == "deletion":
            last = a + size
        elif k == "duplication":
            ref(a, a + size)
            ref(a, a + size)
            last = a + size
        elif k == "translocation":
            ref(a + size, a + 2 * size)       # the second block moves before the first
            ref(a, a + size)
            last = a + 2 * size
        elif k == "inversion":
            lit(revcomp(c[a:a + size]))
            last = a + size
        else:
            lit(bytes(rng.choice((1, 2, 4, 8)) for _ in range(size)))
            last = a
    ref(last, n)
    return pieces, bytes(new), sizes, events


def part_b(seed=16, count=40):
    rng = random.Random(seed)
    _, name, seq = read_one(CHR21)
    c, _ = normalize(seq, DNA)
    n = len(c)
    t = build(c, DNA)
    T = S.Tree.of(t)
    store = dict(t.objects)
    pieces, new, sizes, events = sv_pieces(c, T, rng, count)
    t0 = time.perf_counter()
    r = S.splice(store.get, pieces, DNA)
    t_splice = time.perf_counter() - t0
    want = build(bytes(new), DNA)
    assert r.tree.id == want.id, "splice differs from rebuild"
    t0 = time.perf_counter()
    cert = C.certify(store.get, pieces, r.tree, r.objects)
    t_cert = time.perf_counter() - t0
    t0 = time.perf_counter()
    v = C.verify_certificate(cert)
    t_ver = time.perf_counter() - t0
    lit_bytes = sum(len(p) for p in pieces if isinstance(p, S.Lit))
    # liftover of GENCODE CDS segments through the table, checked base for base
    lifted = {"segments": 0, "deleted": 0, "one_image": 0, "two_images": 0, "split_by_breakpoint": 0,
              "content_mismatch": 0}
    if GTF and os.path.exists(GTF):
        segs = []
        with open(GTF) as f:
            for line in f:
                tt = line.split("\t")
                if len(tt) > 8 and tt[2] == "CDS":
                    segs.append((int(tt[3]) - 1, int(tt[4])))
        segs = sorted(set(segs))
        # lifted through the verified certificate itself (certify.coordinate_map / lift)
        _, cmap = C.coordinate_map(cert)
        strict = C.lift(cmap, segs)
        loose = C.lift(cmap, segs, strict=False)
        for (s, e), images, parts in zip(segs, strict, loose):
            lifted["segments"] += 1
            if not images:
                lifted["split_by_breakpoint" if parts else "deleted"] += 1
                continue
            lifted["one_image" if len(images) == 1 else "two_images"] += 1
            for y0, y1 in images:
                if new[y0:y1] != c[s:e]:
                    lifted["content_mismatch"] += 1
    out = {"events": len(events), "event_sizes": {k: {"count": len(v), "median": statistics.median(v) if v else 0}
                                                  for k, v in sizes.items()},
           "pieces": len(pieces), "literal_bases": lit_bytes, "new_n": len(new),
           "splice_new_objects": len(r.objects), "splice_objects_read": r.stats["objects_read"], "splice_s": t_splice,
           "certificate_object_bytes": v["bytes"], "certificate_binary_bytes": len(BIN.encode_certificate(cert)), "certificate_compact_bytes": len(BIN.encode_certificate_compact(cert)),
           "certificate_bytes_without_literals": v["bytes"], "certificate_objects": v["nodes"] + v["leaves"],
           "symbols_compared": v["symbols_compared"], "walk_steps": v["steps"], "bases_copied": sum(len(p) for p in pieces if isinstance(p, S.Ref)),
           "certify_s": t_cert, "verify_s": t_ver,
           "liftover": lifted, "rebuild_objects_bytes": sum(len(x) for x in want.objects.values())}
    print("B", {k: v for k, v in out.items() if k not in ("event_sizes",)}, flush=True)
    return out


def main():
    res = {}
    if GRCH37 and os.path.exists(GRCH37):
        res["grch37_to_grch38_chr22"] = part_a()
    res["structural_variants_chr21"] = part_b()
    save("b16_assembly_sv", res)


if __name__ == "__main__":
    main()
