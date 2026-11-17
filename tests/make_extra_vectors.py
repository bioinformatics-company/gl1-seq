"""Generate the extended conformance vectors (tests/vectors/extra_vectors.json).

The core and layer vectors fix every format by example; these exercise the rules that examples on
random data rarely reach, and every rejection path: an anchor exactly at s + Lmin - 1 (and one at
Lmin - 2, which must not cut), leaves and nodes valid as non-last, nodes of G_MAX children, the
B_CAP page rule, the tie between the two mask-record forms, escaping in canonical JSON, strict
decoders fed mutated leaves, mask records, delta records and varints, and randomized cases for
normalization, liftover, three-way merges, translation, receipts, aliases and CIDs. They began as
the Go port's differential tests (a mutation run showed the core and layer vectors alone missed
rules that change ids on real data) and were moved here so that every implementation runs them.

Long inputs are recipes, so no implementation needs this generator's random-number generator:

    ["rnd", seed, alphabet, n]   n letters: letter i = alphabet[b_i mod len(alphabet)], where
                                 b_0 b_1 ... is the byte stream K("gl1-seq vectors" | u64(seed) | u64(j))
                                 for j = 0, 1, 2, ... (32 bytes per block, integers big-endian)
    ["lit", letters]             the letters themselves
    ["rep", letter, n]           letter repeated n times

Record contents in `pages` are consecutive slices of the same byte stream for the case's seed.
Deterministic: python3 tests/make_extra_vectors.py rewrites the same file.
"""
import copy
import json
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import interop as IO  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq import segment as S  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.hashing import K, u64  # noqa: E402
from gl1seq.repo import canonical_json, commit_id, meta_digest, parse_metadata_json, view_id  # noqa: E402

AA_STD = A.AA_LETTERS[1:21]
PRINTABLE = "".join(chr(c) for c in range(0x21, 0x7F))
FAMILY_PROFILE = {"nuc": A.DNA, "aa": A.PROTEIN, "byte": A.TEXT}


def hx(b):
    return None if b is None else "0x" + bytes(b).hex()


def stream(seed, n):
    """n bytes of K(b"gl1-seq vectors" | u64(seed) | u64(j)), j = 0, 1, 2, ..."""
    out, j = bytearray(), 0
    while len(out) < n:
        out += K(b"gl1-seq vectors" + u64(seed) + u64(j))
        j += 1
    return bytes(out[:n])


def letters(pieces):
    out = []
    for p in pieces:
        if p[0] == "rnd":
            alpha = p[2]
            out.append("".join(alpha[b % len(alpha)] for b in stream(p[1], p[3])))
        elif p[0] == "lit":
            out.append(p[1])
        elif p[0] == "rep":
            out.append(p[1] * p[2])
        else:
            raise ValueError(p)
    return "".join(out)


def codes_of(pieces, prof):
    return A.normalize(letters(pieces), prof)[0]


def tree_summary(t):
    nodes = [t.objects[h] for lvl in t.levels[1:] for h, _ in lvl]
    return {"n": t.n, "id": hx(t.id), "top": hx(t.top), "depth": t.depth, "leaves": len(t.leaves),
            "cuts": t.cuts, "leaf_hashes_keccak": hx(K(b"".join(h for h, _ in t.leaves))),
            "nodes_keccak": hx(K(b"".join(nodes))), "node_count": len(nodes),
            "max_children": max([n[2] for n in nodes] or [0])}


def anchor_kmer(fam, alphabet, seed):
    """A k-mer whose last position is an anchor."""
    p = S.SEG[fam]
    r = random.Random(seed)
    while True:
        s = "".join(r.choices(alphabet, k=p.k))
        c = A.normalize(s, FAMILY_PROFILE[fam])[0]
        if S.anchors_py(c, p) == [p.k - 1]:
            return s


# ----------------------------------------------------------------------------- segmentation
def segmentation():
    out = []
    for fam, alpha, run, seed in (("nuc", "ACGT", "N", 100), ("aa", AA_STD, "X", 200), ("byte", PRINTABLE, "A", 300)):
        p = S.SEG[fam]
        prof = FAMILY_PROFILE[fam]
        a1, a2 = anchor_kmer(fam, alpha, seed), anchor_kmer(fam, alpha, seed + 1)
        tail_alpha = "ACGTRYN" if fam == "nuc" else alpha
        pieces = [["rnd", seed + 2, alpha, p.lmin - p.k], ["lit", a1],              # anchor at Lmin-1
                  ["rnd", seed + 3, alpha, p.lmin - 2 - (p.k - 1)], ["lit", a2],    # anchor at Lmin-2 of leaf 2
                  ["rnd", seed + 4, alpha, 3000],
                  ["rep", run, 3 * p.lmax + 77],                                     # anchor-free: Lmax cuts
                  ["rnd", seed + 5, tail_alpha, 2500]]
        c = codes_of(pieces, prof)
        t = T.build(c, prof)
        assert t.cuts[0] == p.lmin and t.cuts[1] != p.lmin + p.lmin - 1, t.cuts[:3]
        assert S.anchors_py(c[:p.lmin + p.lmin - 1], p)[-1] == p.lmin + p.lmin - 2
        segs = []
        starts = [0] + t.cuts[:-1]
        for s, e in zip(starts, t.cuts):
            segs.append((s, e))
        run_start = next(s for s, e in zip(starts, t.cuts) if e - s == p.lmax)
        segs += [(0, p.lmin + 1), (0, p.lmin - 1), (0, p.lmin), (p.lmin, 2 * p.lmin), (p.lmin, 2 * p.lmin - 1),
                 (run_start, run_start + p.lmax + 1), (run_start, run_start + p.lmax - 1),
                 (run_start + 1, run_start + 1 + p.lmax), (5, 5)]
        seg_out = [{"start": s, "end": e, "valid_last": S.leaf_is_valid(c[s:e], fam, True),
                    "valid_nonlast": S.leaf_is_valid(c[s:e], fam, False)} for s, e in segs]
        assert any(x["valid_nonlast"] for x in seg_out) and not all(x["valid_last"] for x in seg_out)
        out.append({"profile": prof, "pieces": pieces, "anchors": [p.lmin - 1, 2 * p.lmin - 2],
                    "tree": tree_summary(t), "segments": seg_out})
    return out


# ----------------------------------------------------------------------------- big trees, G_MAX nodes, proofs
def letters_only_runs(pieces):
    return any(p[0] == "rep" for p in pieces)


def big_trees():
    out = []
    cases = [(A.DNA, [["rnd", 401, "ACGT", 1300000]]),
             (A.DNA, [["rnd", 402, "ACGT", 1000], ["rep", "N", 70 * 16384 + 123], ["rnd", 403, "ACGT", 5000]]),
             (A.PROTEIN, [["rnd", 404, AA_STD, 3000], ["rep", "X", 70 * 8192 + 5], ["rnd", 405, AA_STD, 3000]]),
             (A.TEXT, [["rnd", 406, PRINTABLE, 2000], ["rep", "A", 70 * 16384], ["rnd", 407, PRINTABLE, 2000]])]
    for prof, pieces in cases:
        c = codes_of(pieces, prof)
        t = T.build(c, prof)
        n = t.n
        wide = (n // 7, min(n, n // 7 + 900000)) if letters_only_runs(pieces) else (n // 7, n // 7 + 30000)
        ranges = [wide, (n - 1, n)]
        proofs = [P.prove(t, s, e) for s, e in ranges]
        paths = []
        for pos in (n // 3,):
            nodes, leaf, off = P.path_proof(t, pos)
            paths.append({"pos": pos, "nodes": [hx(x) for x in nodes], "leaf": hx(leaf), "leaf_offset": off,
                          "symbol": c[pos]})
        out.append({"profile": prof, "pieces": pieces, "tree": tree_summary(t), "range_proofs": proofs,
                    "path_proofs": paths})
    assert any(x["tree"]["max_children"] == 64 for x in out)
    return out


# ----------------------------------------------------------------------------- record pages
def pages():
    out = []
    size_sets = [[4096, 4096, 5, 4096, 4095, 1, 0, 0, 0, 0, 0, 3000, 3000, 2192, 7, 4096, 4096, 4096, 2, 3],
                 [2048] * 9 + [0] * 70 + [8] * 3,
                 [8192 // 6] * 13,
                 [100] * 200]
    for i, sizes in enumerate(size_sets):
        data = stream(500 + i, sum(sizes))
        offs = [sum(sizes[:j]) for j in range(len(sizes))]
        recs = [data[o:o + sz] for o, sz in zip(offs, sizes)]
        rt = RC.build_rtree(RC.KIND_LIST, recs)
        out.append({"kind": RC.KIND_LIST, "seed": 500 + i, "sizes": sizes, "page_ends": rt.page_ends,
                    "id": hx(rt.id), "valid": True})
    data = stream(510, 500 * 32)
    ids = sorted(data[32 * j:32 * j + 32] for j in range(500))
    rt = RC.build_rtree(RC.KIND_SET, ids)
    out.append({"kind": RC.KIND_SET, "seed": 510, "sizes": [32] * 500, "sorted": True, "page_ends": rt.page_ends,
                "id": hx(rt.id), "valid": True})
    # rejected lists: an oversized record, unsorted or duplicate keys of sorted kinds, a short SET id
    bad = [(RC.KIND_LIST, [hx(b"\x01" * 4097)]),
           (RC.KIND_MAP, [hx(RC.map_record(b"b", b"1")), hx(RC.map_record(b"a", b"2"))]),
           (RC.KIND_DELTA, [hx(b"\x00" * 9), hx(b"\x00" * 9)]),
           (RC.KIND_SET, [hx(b"\x02" * 31)]),
           (RC.KIND_MASK, [hx(b"\x00\x05\x00\x01\x00\x05\x00\x02")])]
    for kind, recs in bad:
        try:
            RC.build_rtree(kind, [bytes.fromhex(x[2:]) for x in recs])
            ok = True
        except (RC.RecordError, ValueError):
            ok = False
        assert not ok
        out.append({"kind": kind, "records": recs, "valid": False})
    return out


# ----------------------------------------------------------------------------- strict leaf decoder
def leaf_decode():
    r = random.Random(600)
    cases = []

    def add(b):
        try:
            fam, codes = LC.decode_leaf(bytes(b))
            cases.append({"leaf": hx(b), "ok": True, "family": fam, "codes": hx(codes)})
        except LC.LeafError:
            cases.append({"leaf": hx(b), "ok": False})

    for i in range(160):
        fam = ("nuc", "nuc", "aa", "byte")[i % 4]
        if fam == "nuc":
            n = r.randint(0, 130)
            if i % 8 == 0:
                codes = bytes(r.choice((1, 2, 4, 8, 15, 0, 5, 10)) for _ in range(n))
            else:
                codes = bytearray(r.choice((1, 2, 4, 8)) for _ in range(n))
                for _ in range(r.randint(0, 3)):
                    if n:
                        a = r.randrange(n)
                        c = r.choice((0, 15, 15, 3, 5))
                        for j in range(a, min(n, a + r.randint(1, 6))):
                            codes[j] = c
                codes = bytes(codes)
        elif fam == "aa":
            codes = bytes(r.randrange(28) for _ in range(r.randint(0, 70)))
        else:
            codes = bytes(r.randrange(0x21, 0x7F) for _ in range(r.randint(0, 40)))
        leaf = bytearray(LC.encode_leaf(fam, codes))
        add(leaf)
        for _ in range(3):
            m = bytearray(leaf)
            k = r.randrange(7)
            if k == 0:
                i2 = r.randrange(len(m))
                m[i2] ^= 1 << r.randrange(8)
            elif k == 1:
                m[1:5] = (int.from_bytes(m[1:5], "big") + r.choice((-1, 1))).to_bytes(4, "big", signed=True) \
                    if int.from_bytes(m[1:5], "big") > 0 else (1).to_bytes(4, "big")
            elif k == 2:
                m = m[:-1]
            elif k == 3:
                m = m + bytes([r.randrange(256)])
            elif k == 4 and m[0] == LC.TAG_N2R and len(m) >= 7:
                m[5:7] = (int.from_bytes(m[5:7], "big") + 1).to_bytes(2, "big")
            elif k == 5:
                m[0] = r.choice((1, 2, 3, 4, 0, 5, 0x10))
            else:
                m[-1] |= 1 << r.randrange(8)
            add(m)
    for _ in range(60):
        add(bytes([r.choice((1, 2, 3, 4))]) + bytes(r.randrange(256) for _ in range(r.randint(0, 14))))
    return cases


# ----------------------------------------------------------------------------- mask records
def mask_parse():
    r = random.Random(700)
    cases = []
    for _ in range(320):
        L = None if r.random() < 0.2 else r.randint(0, 130)
        k = r.random()
        if k < 0.35 and L:
            runs, x = [], 0
            while x < L and len(runs) < 20:
                a = x + r.randint(0, 6)
                ln = r.randint(1, 5)
                if a + ln > L:
                    break
                runs.append((a, ln))
                x = a + ln + 1
            rec = bytearray(RC.mask_record(runs, L))
            if r.random() < 0.5 and rec:
                rec[r.randrange(len(rec))] ^= 1 << r.randrange(8)
        elif k < 0.6:
            nb = (L + 7) // 8 if L is not None else r.randint(0, 6)
            rec = bytearray([0xFF]) + bytearray(r.randrange(256) for _ in range(max(0, nb + r.choice((0, 0, 0, -1, 1)))))
        else:
            rec = bytearray(r.randrange(256) if r.random() < 0.3 else r.randrange(8) for _ in range(r.choice((0, 4, 8, 12, 5))))
        try:
            runs = RC.parse_mask_record(bytes(rec), L)
            cases.append({"record": hx(rec), "leaf_len": L, "ok": True, "runs": [list(x) for x in runs]})
        except RC.RecordError:
            cases.append({"record": hx(rec), "leaf_len": L, "ok": False})
    forms = []
    for L, runs in ((88, [(0, 1), (2, 1), (4, 1)]), (88, [(0, 1), (2, 1), (4, 1), (6, 1)]), (96, [(0, 1), (2, 1), (4, 1)]),
                    (96, [(1, 1), (3, 1), (5, 1), (7, 2)]), (0, []), (16384, [(i, 1) for i in range(0, 16384, 2)][:513]), (16384, [(i, 1) for i in range(0, 16384, 2)][:512]),
                    (8, [(0, 1), (7, 1)]), (7, [(0, 1), (2, 1), (4, 1), (6, 1)])):
        rec = RC.mask_record(runs, L)
        assert RC.parse_mask_record(rec, L) == runs
        forms.append({"leaf_len": L, "runs": [list(x) for x in runs], "record": hx(rec)})
    return cases, forms


# ----------------------------------------------------------------------------- delta records and varints
def delta_records():
    r = random.Random(800)
    cases = []

    def add(b):
        try:
            pos, dl, sh, ins = DL.decode_record(bytes(b), "nuc", None)
            cases.append({"record": hx(b), "ok": True, "pos": pos, "del": dl, "shift": sh, "ins": hx(ins)})
        except DL.DeltaError:
            cases.append({"record": hx(b), "ok": False})

    for i in range(150):
        n = 4000 if i == 3 else r.choice((0, 1, 5, 127, 128, 200, 4001)) if i % 3 == 0 else r.randint(0, 12)
        ins = bytes(r.choice((1, 2, 4, 8, 15)) for _ in range(n))
        if n <= 127:
            tag, payload = n, ins
        elif n <= 4000:
            tag, payload = 128, LC.encode_leaf("nuc", ins)
        else:
            tag, payload = 129, bytes(32)
        rec = bytearray(DL.encode_record(r.randrange(1 << 40), r.choice((0, 1, 300, 1 << 35, (1 << 64) - 1)),
                                         r.randint(-(1 << 40), 1 << 40), tag, payload))
        add(rec)
        m = bytearray(rec)
        k = r.randrange(5)
        if k == 0:
            m[r.randrange(len(m))] ^= 1 << r.randrange(8)
        elif k == 1:
            m = m[:-1]
        elif k == 2:
            m.append(r.randrange(256))
        elif k == 3:
            m[5:5] = b"\x80"
        else:
            m[-1] = 16 + r.randrange(240) if tag < 128 and n else m[-1]
        add(m)
    varints = []
    edge = [b"\xff" * 9 + bytes([x]) for x in (0x00, 0x01, 0x02, 0x7f, 0x80, 0x81)] + \
           [b"\x80" * 9 + b"\x01", b"\x80" * 9 + b"\x00", b"\xff" * 10 + b"\x01", b"\xff" * 8 + b"\x7f", b"\x80\x00",
            b"\x00", b"\x80", b""]
    for b in edge + [bytes(r.choice((0x80, 0xFF, 0x00, 0x01, 0x7F, r.randrange(256))) for _ in range(r.randint(1, 11)))
                     for _ in range(200)]:
        try:
            v, e = DL.read_uvarint(b, 0)
            varints.append({"bytes": hx(b), "ok": True, "value": str(v), "end": e})
        except DL.DeltaError:
            varints.append({"bytes": hx(b), "ok": False})
    return cases, varints


# ----------------------------------------------------------------------------- normalization, liftover, merges
def rand_script(r, n, alpha, k, maxdel=4, maxins=4):
    edits = []
    for _ in range(k):
        p = r.randint(0, n)
        d = r.randint(0, min(maxdel, n - p))
        ins = A.normalize("".join(r.choice(alpha) for _ in range(r.randint(0, maxins))), A.DNA)[0]
        edits.append(DL.Edit(p, d, ins))
    try:
        return DL.canonicalize(edits, n)
    except DL.DeltaError:
        return None


def edits_json(es):
    return None if es is None else [[e.pos, e.dellen, hx(e.ins)] for e in es]


def normalize_cases():
    r = random.Random(900)
    out = []
    while len(out) < 200:
        n = r.randint(5, 40)
        base = A.normalize("".join(r.choice("AC" if len(out) % 2 else "ACGT") for _ in range(n)), A.DNA)[0]
        es = rand_script(r, n, "AC", r.randint(1, 4))
        if not es:
            continue
        out.append({"base": hx(base), "edits": edits_json(es), "normalized": edits_json(DL.normalize(base, es)),
                    "single": [edits_json([DL.normalize_edit(base, e, lo)]) for e, lo in
                               zip(es, (0, 3, 7, 100))]})
    return out


def liftover_cases():
    r = random.Random(1000)
    out = []
    while len(out) < 25:
        es = rand_script(r, 1000, "ACGT", r.randint(1, 8), maxdel=30, maxins=12)
        if not es:
            continue
        lf = DL.Lifter(es)
        q = []
        for _ in range(25):
            a = r.randint(0, 1000)
            b = r.randint(a, min(1000, a + 60))
            q.append({"in": [a, b], "strict": list(lf.interval(a, b) or []) or None,
                      "loose": list(lf.interval(a, b, strict=False) or []) or None})
        pts = [[x, lf.point(x)] for x in sorted({r.randint(0, 999) for _ in range(20)} | {e.pos for e in es})]
        out.append({"edits": edits_json(es), "intervals": q, "points": pts})
    return out


def merge_cases():
    r = random.Random(1100)
    out = []
    while len(out) < 150:
        n = r.randint(8, 30)
        base = A.normalize("".join(r.choice("ACGT") for _ in range(n)), A.DNA)[0]
        o = rand_script(r, n, "ACGT", r.randint(0, 3), maxdel=3, maxins=2)
        t = rand_script(r, n, "ACGT", r.randint(0, 3), maxdel=3, maxins=2)
        if o is None or t is None:
            continue
        res = {}
        for prefer in (None, "ours", "theirs"):
            m, c = DL.merge3(base, o, t, prefer)
            res[prefer or "none"] = {"merged": edits_json(m), "conflicts": len(c)}
        out.append({"base": hx(base), "ours": edits_json(o), "theirs": edits_json(t), "results": res})
    return out


# ----------------------------------------------------------------------------- derivations, metadata, aliases
def derivations():
    table = bytes(DV.translate_codon(a, b, c) for a in range(16) for b in range(16) for c in range(16))
    r = random.Random(1200)
    x_txt = "".join(r.choice("ACGTACGTACGTNRYKM-") for _ in range(301))
    y_txt = "".join(r.choice("ACGT") for _ in range(4100))
    x = A.normalize(x_txt, A.DNA)[0]
    y = A.normalize(y_txt, A.DNA)[0]
    xid, yid = T.build(x, A.DNA).id, T.build(y, A.DNA).id
    edits = [DL.Edit(3, 2, b"\x01\x02"), DL.Edit(50, 0, bytes([4] * 200)), DL.Edit(299, 2, b"")]
    dt = DL.build_delta(edits, "nuc")
    cases = []
    for op, ins, params in ((DV.OP_CONCAT, [("x", A.DNA), ("y", A.DNA)], b""),
                            (DV.OP_SLICE, [("x", A.DNA)], DV.slice_params(0, 0)),
                            (DV.OP_SLICE, [("y", A.DNA)], DV.slice_params(17, 4100)),
                            (DV.OP_REVCOMP, [("x", A.DNA)], b""),
                            (DV.OP_TRANSLATE, [("x", A.DNA)], DV.translate_params(1, 11, False)),
                            (DV.OP_TRANSLATE, [("x", A.DNA)], DV.translate_params(2, 1, True)),
                            (DV.OP_TRANSLATE, [("y", A.DNA)], DV.translate_params(0, 1, False)),
                            (DV.OP_CONVERT, [("x", A.DNA)], bytes([A.RNA])),
                            (DV.OP_CONVERT, [("x", A.RNA)], bytes([A.DNA])),
                            (DV.OP_APPLY, [("x", A.DNA)], dt.id)):
        inputs = [(p, {"x": x, "y": y}[nm]) for nm, p in ins]
        ids = [T.build(c, p).id for p, c in inputs]
        prof, out = DV.run(op, inputs, params, resolve_delta=lambda rid, fam: DL.from_records(dt.records, family=fam))
        oid = T.build(out, prof).id
        cases.append({"op": op, "inputs": [[nm, p] for nm, p in ins], "input_ids": [hx(i) for i in ids],
                      "params": hx(params), "output_profile": prof, "output_codes_keccak": hx(K(out)),
                      "output": hx(oid), "receipt": hx(DV.receipt_id(op, ids, params, oid))})
    return {"codon_table": A.render(table, A.PROTEIN), "x": x_txt, "y": y_txt,
            "delta_edits": edits_json(edits), "delta_id": hx(dt.id), "cases": cases}


def metadata():
    objs = [{"a": "x\"y\\z\n\t\r\b\f\x01\x1f\x7f~ end", "b": [1, -2, 0, 9007199254740991, True, False, None],
             "c": {"z": 1, "a": [], "m": {}}, "": "empty key", "B": "upper before lower"},
            {"agent": "a", "evidence": ["PMID:1", "PMID:2"], "n": -7, "nested": {"k": [[], [{}]]}},
            [], {}, "just a string", 0, -9007199254740991,
            {"name": "caf\u00e9 \u00df \u0416 \u4e2d \U0001d11e \U0001f9ec \U0001f600 \U0010fffd",
             "text": "\u00a0\u2028\u2029\ufeff\uffff"},
            [[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]       # nested 32 deep: the limit
    canon = [{"input": json.dumps(o), "canonical": canonical_json(o).decode(), "digest": hx(meta_digest(o))} for o in objs]
    # JSON texts every reader of metadata must refuse (SPEC 10.1), and texts it must accept as given
    rejects = ['{"x": 1.5}', '[-0.25]', '{"x": 9007199254740992}', '[-9007199254740992]',
               '{"x": 12345678901234567890123}', '{"caf\\u00e9": 1}', '{"x": "\\ud800"}', '["a\\udc00b"]',
               '["\\ud800zz\\udc00"]', '["\\ude00\\ud83d"]', '{"a": 1, "a": 2}', '{"a": {"b": 1, "b": 1}}',
               '{"A": 1, "\\u0041": 2}',
               '{"x": 1.0}', '[1e2]', '[1E+2]', '[-0.0]', '[NaN]', '[Infinity]', '[-Infinity]', '"a\x01b"',
               '"tab\there"', '[1] x', '', ' ', '{"a": 1,}', '[01]', "'single'", '[' * 33 + ']' * 33]
    for t in rejects:
        try:
            parse_metadata_json(t)
            raise AssertionError(t)
        except ValueError:
            pass
    rejects_utf8 = [b'["\xff"]', b'\xef\xbb\xbf[1]', b'["\xed\xa0\x80"]', b'["\xc0\xaf"]', b'["\xf4\x90\x80\x80"]',
                    b'["\xe2\x82"]', b'["caf\xe9"]']
    for b in rejects_utf8:
        try:
            parse_metadata_json(b)
            raise AssertionError(b)
        except ValueError:
            pass
    texts = ['{"x": -0}', '-0', ' \n\t{"k" : "\\u00e9\\ud83d\\ude00", "j": [ 1 , 2 ]}\r\n ', '"\\u0041\\/"',
             '{"\\u0041": "upper key written as an escape"}', '[' * 32 + ']' * 32]
    text_accept = [{"text": t, "canonical": canonical_json(parse_metadata_json(t)).decode(),
                    "digest": hx(meta_digest(parse_metadata_json(t)))} for t in texts]
    md = meta_digest(objs[1])
    tree = b"\x55" * 32
    commits = []
    for k in range(9):
        parents = [bytes([0x10 + i]) * 32 for i in range(k)]
        commits.append({"parents": [hx(p) for p in parents], "author": hx(bytes([k]) * 20), "time": 1700000000 + k,
                        "meta": hx(md), "tree": hx(tree), "id": hx(commit_id(tree, parents, bytes([k]) * 20, 1700000000 + k, md))})
    views = []
    for layers in ([], [(4, b"\x01" * 32)], [(4, b"\x01" * 32), (6, b"\x02" * 32)]):
        views.append({"seq": hx(tree), "layers": [[k, hx(rid)] for k, rid in layers], "id": hx(view_id(tree, layers))})
    return {"canonical": canon, "rejects": rejects, "rejects_utf8": [hx(b) for b in rejects_utf8],
            "text_accept": text_accept, "commits": commits, "views": views}


def aliases_cids():
    al = []
    for txt, prof in (("Hello", A.TEXT), ("abc", A.TEXT), ("ABC", A.TEXT), ("A1", A.TEXT), ("", A.DNA), ("", A.TEXT),
                      ("MKX*", A.PROTEIN), ("MKXBZJUO", A.PROTEIN), ("acgu", A.RNA), ("NNNN", A.DNA), ("-", A.PROTEIN)):
        c = A.normalize(txt, prof)[0]
        al.append({"letters": txt, "profile": prof, "refget": IO.refget_id(c, prof), "md5": IO.md5_id(c, prof)})
    c = codes_of([["rnd", 1300, "ACGT", 6000]], A.DNA)
    t = T.build(c, A.DNA)
    cids = [{"object": hx(t.objects[h]), "leaf": True, "cid": IO.cid_raw_keccak(b"\x00" + t.objects[h])} for h, _ in t.leaves]
    cids += [{"object": hx(t.objects[h]), "leaf": False, "cid": IO.cid_raw_keccak(t.objects[h])}
             for lvl in t.levels[1:] for h, _ in lvl]
    return al, cids


# ----------------------------------------------------------------------------- proofs every verifier must refuse
def _flip(hexstr, i):
    b = bytearray(bytes.fromhex(hexstr[2:]))
    b[i % len(b)] ^= 0x01
    return hx(b)


def proof_rejects():
    """Valid range, path, record and lookup proofs, each with one thing changed. A verifier must
    refuse every case; the reference refuses each with the error named in `why`."""
    c = codes_of([["rnd", 1400, "ACGT", 40000], ["rep", "N", 3 * 16384 + 7], ["rnd", 1401, "ACGT", 30000]], A.DNA)
    t = T.build(c, A.DNA)
    assert t.depth >= 1 and len(t.leaves) > 8
    good = P.prove(t, 5000, 9000)
    P.verify(good)
    other_leaf = hx(t.objects[t.leaves[-1][0]])
    rng = []

    def add_range(why, f):
        pr = copy.deepcopy(good)
        f(pr)
        try:
            P.verify(pr)
        except (P.ProofError, ValueError, KeyError):
            rng.append({"why": why, "proof": pr})
            return
        raise AssertionError("the reference accepted a range proof: " + why)
    add_range("n changed: the header no longer hashes to the id", lambda p: p.update(n=p["n"] + 1))
    add_range("profile changed", lambda p: p.update(profile=A.RNA))
    add_range("top changed", lambda p: p.update(top=_flip(p["top"], 5)))
    add_range("id of another sequence", lambda p: p.update(id=hx(K(b"another"))))
    add_range("end past n", lambda p: p.update(end=p["n"] + 1))
    add_range("start after end", lambda p: p.update(start=9000, end=5000))
    add_range("range wider than the leaves given", lambda p: p.update(end=p["n"]))
    add_range("a leaf byte flipped", lambda p: p["leaves"].__setitem__(0, _flip(p["leaves"][0], 40)))
    add_range("a node byte flipped", lambda p: p["nodes"].__setitem__(0, _flip(p["nodes"][0], 20)))
    add_range("a leaf missing", lambda p: p["leaves"].pop())
    add_range("the top node missing", lambda p: p["nodes"].pop(0))
    add_range("a leaf replaced by another leaf of the sequence",
              lambda p: p["leaves"].__setitem__(0, other_leaf))
    add_range("an empty object among the leaves", lambda p: p["leaves"].append("0x"))
    add_range("an object longer than any valid leaf", lambda p: p["leaves"].append("0x" + "01" * 16390))
    empty_top = K(b"not the empty leaf")
    rng_empty = {"gsq": 3, "kind": "range", "id": hx(T.seq_id(A.DNA, 0, empty_top)), "profile": A.DNA, "n": 0,
                 "top": hx(empty_top), "start": 0, "end": 0, "nodes": [], "leaves": []}
    try:
        P.verify(rng_empty)
    except P.ProofError:
        rng.append({"why": "an empty sequence whose top is not the empty leaf (a second id for it)", "proof": rng_empty})
    else:
        raise AssertionError("the reference accepted a forged empty sequence")
    # forged ids over structures no builder makes: each id hashes correctly, the structure does not
    lf = LC.encode_leaf("nuc", A.normalize("ACGT" * 300, A.DNA)[0])
    lh = LC.leaf_hash(lf)

    def forged(why, profile, n, nodes, leaves, start=0, end=None):
        top = K(nodes[0])
        pr = {"gsq": 3, "kind": "range", "id": hx(T.seq_id(profile, n, top)), "profile": profile, "n": n,
              "top": hx(top), "start": start, "end": n if end is None else end,
              "nodes": [hx(x) for x in nodes], "leaves": [hx(x) for x in leaves]}
        try:
            P.verify(pr)
        except (P.ProofError, ValueError):
            rng.append({"why": why, "proof": pr})
            return
        raise AssertionError("the reference accepted a forged range proof: " + why)
    inner = T.encode_node(2, [(lh, 1200)])                 # claims level 2, sits at level 1
    forged("a node at the wrong level", A.DNA, 1200, [T.encode_node(2, [(K(inner), 1200)]), inner], [lf])
    forged("a leaf where the level requires a node", A.DNA, 1200, [T.encode_node(2, [(lh, 1200)])], [lf])
    low = T.encode_node(1, [(lh, 1200)])                   # a level-1 node directly under a level-3 top
    forged("a node whose level skips one", A.DNA, 1200, [T.encode_node(3, [(K(low), 1200)]), low], [lf])
    forged("a leaf of another family (DNA leaf under a protein id)", A.PROTEIN, 1200,
           [T.encode_node(1, [(lh, 1200)])], [lf])

    pos = 33333
    nodes, leaf, off = P.path_proof(t, pos)
    assert P.verify_path(t.id, A.DNA, t.n, t.top, nodes, leaf, pos) == c[pos]
    base = {"id": hx(t.id), "profile": A.DNA, "n": t.n, "top": hx(t.top), "nodes": [hx(x) for x in nodes],
            "leaf": hx(leaf), "pos": pos}
    path = []

    def add_path(why, f):
        pp = copy.deepcopy(base)
        f(pp)
        try:
            P.verify_path(bytes.fromhex(pp["id"][2:]), pp["profile"], pp["n"], bytes.fromhex(pp["top"][2:]),
                          [bytes.fromhex(x[2:]) for x in pp["nodes"]], bytes.fromhex(pp["leaf"][2:]), pp["pos"])
        except (P.ProofError, ValueError):
            path.append({"why": why, **pp})
            return
        raise AssertionError("the reference accepted a path proof: " + why)
    add_path("position in another leaf", lambda p: p.update(pos=pos + 40000))
    add_path("position past n", lambda p: p.update(pos=t.n))
    add_path("a node byte flipped", lambda p: p["nodes"].__setitem__(0, _flip(p["nodes"][0], 30)))
    add_path("a leaf byte flipped", lambda p: p.update(leaf=_flip(p["leaf"], 50)))
    add_path("no nodes: the leaf is not the top", lambda p: p.update(nodes=[]))
    add_path("n changed", lambda p: p.update(n=p["n"] - 1))
    add_path("only the id changed", lambda p: p.update(id=hx(K(b"some other sequence"))))
    # forged ids over non-canonical nodes: an empty child, and a node one level too high
    lf = LC.encode_leaf("nuc", A.normalize("ACGT" * 300, A.DNA)[0])
    lh = LC.leaf_hash(lf)
    empty_child = bytes([0x01, 1, 2]) + u64(1200) + lh + u64(0) + bytes(32)
    path.append({"why": "a forged id over a node with an empty child", "id": hx(T.seq_id(A.DNA, 1200, K(empty_child))),
                 "profile": A.DNA, "n": 1200, "top": hx(K(empty_child)), "nodes": [hx(empty_child)], "leaf": hx(lf), "pos": 7})
    high = bytes([0x01, 2, 1]) + u64(1200) + lh
    path.append({"why": "a forged id over a node whose level is not its height", "id": hx(T.seq_id(A.DNA, 1200, K(high))),
                 "profile": A.DNA, "n": 1200, "top": hx(K(high)), "nodes": [hx(high)], "leaf": hx(lf), "pos": 7})
    for pp in path[-2:]:
        try:
            P.verify_path(bytes.fromhex(pp["id"][2:]), pp["profile"], pp["n"], bytes.fromhex(pp["top"][2:]),
                          [bytes.fromhex(x[2:]) for x in pp["nodes"]], bytes.fromhex(pp["leaf"][2:]), pp["pos"])
        except P.ProofError:
            continue
        raise AssertionError("the reference accepted a forged path proof: " + pp["why"])

    data = stream(1402, 300 * 40)
    recs = [data[40 * j:40 * j + 1 + j % 39] for j in range(300)]
    rt = RC.build_rtree(RC.KIND_LIST, recs)
    gp = RC.prove_index(rt, 123)
    assert RC.verify_index(gp) == recs[123]
    recs_bad = []

    def add_rec(why, f):
        pr = copy.deepcopy(gp)
        f(pr)
        try:
            RC.verify_index(pr)
        except (RC.RecordError, ValueError, KeyError, IndexError):
            recs_bad.append({"why": why, "proof": pr})
            return
        raise AssertionError("the reference accepted a record proof: " + why)
    add_rec("index -1", lambda p: p.update(index=-1))
    add_rec("index equal to the count", lambda p: p.update(index=p["count"]))
    add_rec("index outside the page given", lambda p: p.update(index=250))
    add_rec("count changed", lambda p: p.update(count=p["count"] + 1))
    add_rec("kind changed", lambda p: p.update(rkind=RC.KIND_SET))
    add_rec("a page byte flipped", lambda p: p.update(page=_flip(p["page"], 10)))
    add_rec("a node byte flipped", lambda p: p["nodes"].__setitem__(0, _flip(p["nodes"][0], 12)))
    # a forged record tree whose node claims a level it does not have
    pg = RC.encode_page([b"a", b"b"])
    bad_node = T.encode_node(2, [(K(bytes([0]) + pg), 2)])
    bad = {"gsq": 3, "kind": "record", "rtree": hx(RC.rtree_id(RC.KIND_LIST, 2, K(bad_node))), "rkind": RC.KIND_LIST,
           "count": 2, "top": hx(K(bad_node)), "index": 1, "nodes": [hx(bad_node)], "page": hx(pg), "page_offset": 0}
    try:
        RC.verify_index(bad)
    except (RC.RecordError, ValueError):
        recs_bad.append({"why": "a forged record tree whose node is not at its level", "proof": bad})
    else:
        raise AssertionError("the reference accepted a forged record proof")

    keys = sorted({("K%04d" % j).encode() for j in range(0, 2000, 7)})
    mp = RC.build_rtree(RC.KIND_MAP, [RC.map_record(k, k[::-1]) for k in keys])
    look = []

    def add_look(why, res, key):
        try:
            RC.verify_lookup(res, key)
        except (RC.RecordError, ValueError, KeyError):
            look.append({"why": why, "key": hx(key), "result": res})
            return
        raise AssertionError("the reference accepted a lookup: " + why)
    absent = RC.lookup(mp, b"K0010")                    # between K0007 and K0014
    present = RC.lookup(mp, b"K0014")
    far = RC.lookup(mp, b"K0101")
    add_look("absence claimed for a key that is present", copy.deepcopy(absent), b"K0007")
    add_look("brackets that are not adjacent", dict(copy.deepcopy(absent), right=copy.deepcopy(far["right"])), b"K0010")
    add_look("only a left bracket, which is not the last record", dict(copy.deepcopy(absent), right=None), b"K0010")
    add_look("only a right bracket, which is not the first record", dict(copy.deepcopy(absent), left=None), b"K0010")
    add_look("a found record whose key is not the key asked", copy.deepcopy(present), b"K0021")
    add_look("no brackets at all", {"found": False, "left": None, "right": None, "key": hx(b"K0010".ljust(32, b"\0"))}, b"K0010")
    return {"range": rng, "path": path, "record": recs_bad, "lookup": look}


def main():
    out = {"spec": "gl1-seq v3.0 extended", "hash": "keccak256",
           "note": "inputs given as recipes (rnd, lit, rep); see tests/make_extra_vectors.py"}
    out["segmentation"] = segmentation()
    out["big_trees"] = big_trees()
    out["pages"] = pages()
    out["leaf_decode"] = leaf_decode()
    out["mask_parse"], out["mask_forms"] = mask_parse()
    out["delta_records"], out["uvarint_decode"] = delta_records()
    out["normalize_edits"] = normalize_cases()
    out["liftover"] = liftover_cases()
    out["merge3"] = merge_cases()
    out["derivations"] = derivations()
    out["metadata"] = metadata()
    out["aliases"], out["cids"] = aliases_cids()
    out["proof_reject"] = proof_rejects()
    path = os.path.join(os.path.dirname(__file__), "vectors", "extra_vectors.json")
    with open(path, "w") as f:
        json.dump(out, f, separators=(",", ":"))
    print("wrote", path, os.path.getsize(path), "bytes")


if __name__ == "__main__":
    main()
