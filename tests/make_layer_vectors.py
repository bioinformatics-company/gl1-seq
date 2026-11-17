"""Generate conformance vectors for the layers above the core (tests/vectors/layer_vectors.json):
record pages and record-tree ids, delta records, derivation receipts, commits, metadata digests,
views, leaf-aligned soft masks, normalization of variants, three-way merges, liftover and
interoperability aliases.
Deterministic (fixed seeds); every implementation must reproduce every value."""
import json
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A
from gl1seq import delta as DL
from gl1seq import derive as DV
from gl1seq import interop as IO
from gl1seq import records as RC
from gl1seq import tree as T
from gl1seq.repo import canonical_json, commit_id, meta_digest, parse_metadata_json, view_id

rng = random.Random(11)


def hx(b):
    return None if b is None else "0x" + bytes(b).hex()


def codes(txt, prof=A.DNA):
    return A.normalize(txt, prof)[0]


def stream(seed, n):
    """n bytes of K(b"gl1-seq vectors" | u64(seed) | u64(j)), j = 0, 1, 2, ... (see make_extra_vectors.py)"""
    out, j = bytearray(), 0
    while len(out) < n:
        out += __import__("gl1seq").hashing.K(b"gl1-seq vectors" + seed.to_bytes(8, "big") + j.to_bytes(8, "big"))
        j += 1
    return bytes(out[:n])


def rnd(seed, alphabet, n):
    """The letters of the recipe ["rnd", seed, alphabet, n]."""
    return "".join(alphabet[b % len(alphabet)] for b in stream(seed, n))


def main():
    out = {"spec": "gl1-seq v3.0 layers", "hash": "keccak256"}
    # ---- record pages and record trees
    recs = [rng.randbytes(rng.randint(0, 90)) for _ in range(300)]
    rt = RC.build_rtree(RC.KIND_LIST, recs)
    out["record_flags"] = [{"record": hx(r), "flag": RC.record_flag(r)} for r in recs[:12]]
    out["list_tree"] = {"records": [hx(r) for r in recs], "page_ends": rt.page_ends, "top": hx(rt.top),
                        "id": hx(rt.id), "pages": [hx(rt.objects[h]) for h, _ in rt.levels[0]],
                        "nodes": [hx(rt.objects[h]) for lvl in rt.levels[1:] for h, _ in lvl],
                        "proof_17": RC.prove_index(rt, 17)}
    keys = sorted({("K%05d" % rng.randrange(100000)).encode() for _ in range(200)})
    mp = RC.build_rtree(RC.KIND_MAP, [RC.map_record(k, k[::-1]) for k in keys])
    out["map_tree"] = {"keys": [k.decode() for k in keys], "id": hx(mp.id), "top": hx(mp.top),
                       "absent_lookup": RC.lookup(mp, b"K00000x")}
    asm = RC.build_rtree(RC.KIND_ASSEMBLY, [RC.assembly_record("chr1", b"\x11" * 32, 1000),
                                             RC.assembly_record("chrM", b"\x22" * 32, 16569, b"\x33" * 32)])
    out["assembly_tree"] = {"records": [hx(r) for r in asm.records], "id": hx(asm.id)}
    out["empty_trees"] = {RC.KIND_NAMES[k]: hx(RC.build_rtree(k, []).id) for k in RC.KIND_NAMES}
    # pages cut by the byte cap B_CAP before R_MIN records; record i is `fill` repeated `length` times
    spec = [(1, 4096), (2, 4096), (3, 100), (4, 3000), (5, 3000), (6, 3000), (7, 2500), (8, 50), (9, 4096),
            (10, 1), (11, 0), (12, 4000), (13, 4000), (14, 192), (15, 5)]
    big = [bytes([b]) * n for b, n in spec]
    bg = RC.build_rtree(RC.KIND_LIST, big)
    out["list_tree_bcap"] = {"records": [list(s) for s in spec], "page_ends": bg.page_ends, "top": hx(bg.top),
                             "id": hx(bg.id)}
    # pages every reader must reject
    out["page_reject"] = [
        {"page": hx(b"\x10\x00\x41" + b"\x00\x00" * 65), "why": "65 records: a page holds at most R_MAX = 64"},
        {"page": hx(b"\x10\x00\x01\x10\x01" + b"\x00" * 4097), "why": "a record of 4,097 bytes"},
        {"page": hx(b"\x10\x00\x02\x00\x01\xaa"), "why": "truncated: two records announced, one given"},
        {"page": hx(b"\x10\x00\x01\x00\x01\xaa\xbb"), "why": "trailing byte"},
        {"page": hx(b"\x11\x00\x00"), "why": "wrong tag"}]
    sid8 = RC.u64(5)
    out["assembly_reject"] = [{"record": hx(r), "why": why} for r, why in (
        (b"\x00" + b"\x11" * 32 + sid8, "an empty name"),
        (b"\x02a " + b"\x11" * 32 + sid8, "a space in the name"),
        (b"\x02a\x7f" + b"\x11" * 32 + sid8, "a byte 0x7F in the name"),
        (b"\x04chr1" + b"\x11" * 32 + sid8 + b"\x00", "a byte after the length"),
        (b"\x04chr1" + b"\x11" * 32 + sid8 + b"\x33" * 31, "a soft-mask id one byte short"),
        (b"\x04chr1" + b"\x11" * 31, "truncated"),
        (b"", "an empty record"))]
    for case in out["assembly_reject"]:
        try:
            RC.parse_assembly_record(bytes.fromhex(case["record"][2:]))
        except RC.RecordError:
            pass
        else:
            raise AssertionError("the reference accepted an assembly record the vectors reject: " + case["why"])
    for case in out["page_reject"]:
        try:
            RC.decode_page(bytes.fromhex(case["page"][2:]))
        except RC.RecordError:
            pass
        else:
            raise AssertionError("the reference accepted a page the vectors reject: " + case["why"])
    bad_index = dict(out["list_tree"]["proof_17"], index=-1)
    try:
        RC.verify_index(bad_index)
    except RC.RecordError:
        pass
    else:
        raise AssertionError("the reference accepted an inclusion proof of index -1")
    # ---- deltas
    base = codes(rnd(20, "ACGT", 20000))
    long_ins = codes("".join(rng.choice("ACGT") for _ in range(300)))
    edits = [DL.Edit(5, 1, codes("T")), DL.Edit(100, 3, b""), DL.Edit(200, 0, codes("ACG")),
             DL.Edit(5000, 2, long_ins), DL.Edit(19990, 10, codes("N"))]
    recs = DL.to_records(edits, "nuc")
    dt = DL.build_delta(edits, "nuc")
    out["varints"] = [{"value": v, "uvarint": hx(DL.uvarint(v))} for v in (0, 1, 127, 128, 300, 2 ** 32, 2 ** 64 - 1)]
    out["zigzag"] = [{"shift": s, "zigzag": DL.zigzag(s)} for s in (0, -1, 1, -2, 63, -64, 10 ** 6, -(10 ** 6))]
    out["delta"] = {"base_pieces": [["rnd", 20, "ACGT", 20000]], "base_keccak_codes": hx(__import__("gl1seq").hashing.K(base)),
                    "edits": [{"pos": e.pos, "del": e.dellen, "ins": hx(e.ins)} for e in edits],
                    "records": [hx(r) for r in recs], "id": hx(dt.id),
                    "result_id": hx(T.build(DL.apply(base, edits), A.DNA).id)}
    out["delta_reject"] = [hx(DL.encode_record(5, 1, 1, 1, b"\x08")),          # running shift must start at 0
                           hx(b"\x00\x00\x00\x00\x05\x81\x00\x00\x01\x08"),       # non-minimal varint
                           hx(DL.encode_record(5, 1, 0, 2, b"\x08"))]            # raw length mismatch
    # deltas over the other two families (raw and inline-leaf insertions)
    fams, frng = [], random.Random(23)          # its own stream: the draws below leave rng untouched
    for prof, alphabet, short, longer in ((A.PROTEIN, "ACDEFGHIKLMNPQRSTVWY", "W", 400),
                                          (A.TEXT, "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789", "x!", 900)):
        fb = codes("".join(frng.choice(alphabet) for _ in range(3000)), prof)
        fins = codes("".join(frng.choice(alphabet) for _ in range(longer)), prof)
        feds = [DL.Edit(10, 1, codes(short, prof)), DL.Edit(500, 4, b""), DL.Edit(1200, 0, fins), DL.Edit(2990, 10, b"")]
        fam = A.get_profile(prof).family
        fams.append({"profile": prof, "base": hx(fb), "edits": [{"pos": e.pos, "del": e.dellen, "ins": hx(e.ins)} for e in feds],
                     "records": [hx(r) for r in DL.to_records(feds, fam)], "id": hx(DL.build_delta(feds, fam).id),
                     "result_id": hx(T.build(DL.apply(fb, feds), prof).id)})
    out["delta_families"] = fams
    # ---- variant normalization (VCF convention) and three-way merges
    ctx = codes("GATTTTTCAGCAGCAGT")
    norm = [DL.Edit(5, 1, b""), DL.Edit(6, 0, codes("T")), DL.Edit(13, 3, b""), DL.Edit(9, 2, codes("AG"))]
    out["normalize_edit"] = {"base": hx(ctx), "cases": [{"in": [e.pos, e.dellen, hx(e.ins)],
                                                         "out": [n.pos, n.dellen, hx(n.ins)]}
                                                        for e, n in ((e, DL.normalize_edit(ctx, e)) for e in norm)]}
    mb = codes("ACGTACGTACGTACGTACGT")
    cases = [([DL.Edit(4, 1, codes("T"))], [DL.Edit(4, 2, codes("TG"))]),
             ([DL.Edit(8, 0, codes("T"))], [DL.Edit(8, 0, codes("G"))]),
             ([DL.Edit(13, 0, codes("T"))], [DL.Edit(8, 5, b"")]),
             ([DL.Edit(2, 1, codes("A"))], [DL.Edit(15, 2, b"")]),
             ([DL.Edit(4, 2, codes("TG"))], [DL.Edit(4, 1, codes("T"))]),          # theirs keeps a base ours changed
             ([DL.Edit(6, 2, codes("AA"))], [DL.Edit(6, 2, codes("CC"))])]         # a real conflict (with prefer below)
    mo = []
    for o, t in cases:
        m, c = DL.merge3(mb, o, t)
        mo.append({"ours": [[e.pos, e.dellen, hx(e.ins)] for e in o], "theirs": [[e.pos, e.dellen, hx(e.ins)] for e in t],
                   "merged": None if m is None else [[e.pos, e.dellen, hx(e.ins)] for e in m], "conflicts": len(c)})
    for prefer in ("ours", "theirs"):
        o, t = [DL.Edit(6, 2, codes("AA")), DL.Edit(12, 0, codes("G"))], [DL.Edit(6, 2, codes("CC")), DL.Edit(16, 1, b"")]
        m, c = DL.merge3(mb, o, t, prefer=prefer)
        mo.append({"ours": [[e.pos, e.dellen, hx(e.ins)] for e in o], "theirs": [[e.pos, e.dellen, hx(e.ins)] for e in t],
                   "prefer": prefer, "merged": None if m is None else [[e.pos, e.dellen, hx(e.ins)] for e in m],
                   "conflicts": len(c)})
    out["merge3"] = {"base": hx(mb), "cases": mo}
    lf = DL.Lifter([DL.Edit(1000, 10, b""), DL.Edit(2000, 0, codes("ACGTA"))])
    out["liftover"] = {"edits": [[1000, 10, "0x"], [2000, 0, hx(codes("ACGTA"))]],
                       "cases": [{"in": iv, "strict": list(lf.interval(*iv) or []) or None,
                                  "loose": list(lf.interval(*iv, strict=False) or []) or None}
                                 for iv in ([0, 500], [995, 1005], [1500, 2500], [2000, 2001], [1005, 1010])]}
    # ---- receipts, commits, metadata, views, aliases
    x = codes("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
    xid = T.build(x, A.DNA).id
    rec = []
    for op, params, (prof, outc) in (
            (DV.OP_SLICE, DV.slice_params(3, 21), (A.DNA, x[3:21])),
            (DV.OP_REVCOMP, b"", (A.DNA, DV.revcomp(x))),
            (DV.OP_TRANSLATE, DV.translate_params(0, 1, True), (A.PROTEIN, DV.translate(x, 0, 1, True))),
            (DV.OP_CONVERT, bytes([A.RNA]), (A.RNA, x))):
        oid = T.build(outc, prof).id
        rec.append({"op": DV.OP_NAMES[op], "inputs": [hx(xid)], "params": hx(params), "output": hx(oid),
                    "receipt": hx(DV.receipt_id(op, [xid], params, oid))})
    # APPLY: the parameter is the id of a DELTA record tree, given here by its records
    aeds = [DL.Edit(3, 2, codes("GG")), DL.Edit(20, 0, codes("TTT")), DL.Edit(36, 3, b"")]
    adt = DL.build_delta(aeds, "nuc")
    aout = T.build(DL.apply(x, aeds), A.DNA).id
    rec.append({"op": "apply", "inputs": [hx(xid)], "params": hx(adt.id), "output": hx(aout),
                "receipt": hx(DV.receipt_id(DV.OP_APPLY, [xid], adt.id, aout)),
                "delta_records": [hx(r) for r in DL.to_records(aeds, "nuc")]})
    # derivations every implementation must refuse (the checks of GsqOps.output_length_ok)
    bad = [("translate", [x], bytes([3, 1, 0]), "frame 3"),
           ("translate", [x], bytes([0, 2, 0]), "genetic code 2"),
           ("translate", [x], bytes([0, 1]), "two parameter bytes"),
           ("translate", [x], bytes([0, 1, 2]), "to_stop 2"),
           ("slice", [x], DV.slice_params(3, 21) + b"\x00", "17 parameter bytes"),
           ("slice", [x], DV.slice_params(30, 40), "end past the input"),
           ("revcomp", [x], b"\x00", "a parameter byte"),
           ("convert", [x], bytes([A.DNA]), "DNA to DNA"),
           ("concat", [], b"", "no inputs"),
           ("slice", [x, x], DV.slice_params(0, 1), "two inputs")]
    names = {v: k for k, v in DV.OP_NAMES.items()}
    for op, ins, params, why in bad:
        try:
            DV.run(names[op], [(A.DNA, c) for c in ins], params)
        except ValueError:
            pass
        else:
            raise AssertionError("the reference accepted a derivation the vectors reject: " + why)
    out["receipts"] = {"input_codes": hx(x), "cases": rec,
                       "reject": [{"op": op, "n_inputs": len(ins), "params": hx(params), "why": why}
                                  for op, ins, params, why in bad]}
    meta = {"agent": "vector-gen", "message": "first", "tool": "gl1seq/3.0.0", "n": 7}
    md = meta_digest(meta)
    c1 = commit_id(xid, [], b"\x01" * 20, 1700000000, md)
    c2 = commit_id(xid, [c1, b"\x07" * 32], b"\x02" * 20, 1700000100, md)
    c8 = commit_id(xid, [bytes([i]) * 32 for i in range(1, 9)], b"\x03" * 20, 1700000200, md)
    try:
        commit_id(xid, [bytes([i]) * 32 for i in range(1, 10)], b"\x03" * 20, 1700000200, md)
    except ValueError:
        pass
    else:
        raise AssertionError("the reference accepted a commit with 9 parents")
    out["commits"] = {"meta_json": canonical_json(meta).decode(), "meta_digest": hx(md),
                      "c1": hx(c1), "c2": hx(c2), "c8": hx(c8), "c8_parents": [hx(bytes([i]) * 32) for i in range(1, 9)],
                      "reject_parents": 9}
    # canonical metadata JSON: accepted values with their canonical text and digest, and refused ones
    accept = [{"message": "edit", "n": -12, "ok": True, "none": None, "list": [1, "a", {"b": 2, "a": []}], "z": {}},
              {"message": "Müller ändert Base 5"},
              {"message": "Привет, мир", "lang": "ru"},
              {"emoji": "\U0001f9ec DNA \U0001f600", "cjk": "\u65e5\u672c"},
              {"ctl": "tab\there\nnew \"q\" back\\slash \u0001 \u007f \u0008\u000c\r /"},
              {"max": 2 ** 53 - 1, "min": -(2 ** 53 - 1), "zero": 0},
              {"B": 1, "a": 2, "_": 3, "A": 4, "b": [True, False]},
              {"deep": [[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]}]      # 32 levels: the limit
    out["canonical_json"] = {
        "accept": [{"meta": m, "json": canonical_json(m).decode(), "digest": hx(meta_digest(m))} for m in accept],
        "reject": [{"json": t, "why": why} for t, why in (
            ('{"x": 1.5}', "a number that is not an integer"),
            ('{"x": 1.0}', "a number written with a fraction"),
            ('[1e2]', "a number written with an exponent"),
            ('[-0.0]', "minus zero written with a fraction"),
            ('{"x": 9007199254740992}', "an integer above 2^53 - 1"),
            ('{"x": -9007199254740992}', "an integer below -(2^53 - 1)"),
            ('{"\u043a\u043b\u044e\u0447": 1}', "a non-ASCII key"),
            ('{"a": 1, "a": 2}', "a repeated key"),
            ('["\\ud800"]', "an unpaired surrogate"),
            ('[' * 33 + ']' * 33, "arrays nested 33 deep"))],
        "reject_bytes": [{"hex": hx(b), "why": why} for b, why in (
            (b'["\xff"]', "invalid UTF-8"), (b'\xef\xbb\xbf{}', "a byte-order mark"))],
        "text_accept": [{"text": t, "json": canonical_json(parse_metadata_json(t)).decode(),
                         "digest": hx(meta_digest(parse_metadata_json(t)))}
                        for t in ('{"x": -0, "b": [ 1 , 2 ]}', ' "\\u00e9\\ud83d\\ude00" ')]}
    for case in out["canonical_json"]["reject"]:
        try:
            parse_metadata_json(case["json"])
        except ValueError:
            pass
        else:
            raise AssertionError("the reference accepted metadata the vectors reject: " + case["why"])
    for case in out["canonical_json"]["reject_bytes"]:
        try:
            parse_metadata_json(bytes.fromhex(case["hex"][2:]))
        except ValueError:
            pass
        else:
            raise AssertionError("the reference accepted metadata the vectors reject: " + case["why"])
    out["views"] = {"seq": hx(xid), "mask": hx(b"\x44" * 32), "id": hx(view_id(xid, [(RC.KIND_MASK, b"\x44" * 32)]))}
    out["aliases"] = [{"letters": t, "profile": p, "refget": IO.refget_id(codes(t, p), p), "md5": IO.md5_id(codes(t, p), p)}
                      for t, p in (("ACGT", A.DNA), ("acgtNNNN", A.DNA), ("ACGU", A.RNA), ("MKWVTF", A.PROTEIN),
                                   ("ACGT-", A.DNA), ("HELLOWORLD", A.TEXT), ("HelloWorld", A.TEXT),
                                   ("ACGT1", A.TEXT))]
    # ---- leaf-aligned soft mask: one record per leaf, (offset:u16 | length:u16) runs inside it
    ms = codes(rnd(30, "ACGT", 30000))
    mt = T.build(ms, A.DNA)
    runs = [(0, 50), (mt.cuts[0] - 10, 25), (12000, 3000), (29990, 10)]   # runs cross leaf boundaries
    mk = RC.build_rtree(RC.KIND_MASK, RC.mask_track(mt.cuts, runs))
    out["mask_layer"] = {"pieces": [["rnd", 30, "ACGT", 30000]], "codes_keccak": hx(__import__("gl1seq").hashing.K(ms)),
                         "seq_id": hx(mt.id), "cuts": mt.cuts,
                         "runs": [list(r) for r in runs], "records": [hx(r) for r in mk.records], "id": hx(mk.id)}
    # ---- a leaf too fragmented for a run list: 16,384 alternating masked N gives one Lmax leaf with
    # 8,192 runs (32 kB as runs, over the 4,096-byte record limit); its record is a 0xFF bitmap
    bm_codes, bm_mask = A.normalize("nN" * 8192, A.DNA)
    bt = T.build(bm_codes, A.DNA)
    bk = RC.build_rtree(RC.KIND_MASK, RC.mask_track(bt.cuts, bm_mask))
    rec = bk.records[0]
    out["mask_bitmap"] = {"letters": '"nN" x 8192', "seq_id": hx(bt.id), "cuts": bt.cuts, "runs": len(bm_mask),
                          "record_bytes": len(rec), "record_keccak": hx(__import__("gl1seq").hashing.K(rec)),
                          "id": hx(bk.id)}
    # ---- the choice of form, and records every reader must reject (leaf of 400 symbols: a bitmap is
    # 1 + 50 bytes, so run lists of up to 12 runs, bitmaps from 13 runs on)
    many = [(i, 1) for i in range(0, 60, 4)]              # 15 runs: bitmap form
    few = [(0, 3), (10, 2)]                               # 2 runs: run-list form
    bm = RC.mask_record(many, 400)
    padded = bytearray(RC.mask_record(many, 397))         # 50-byte bitmap with 3 padding bits
    padded[-1] |= 0x01
    rl_long = b"".join(RC.u16(a) + RC.u16(n) for a, n in many)
    bms = bytearray([RC.MASK_BITMAP]) + bytearray(50)
    for a, n in few:
        for i in range(a, a + n):
            bms[1 + i // 8] |= 0x80 >> (i % 8)
    out["mask_records"] = {
        "accept": [{"leaf_len": 400, "runs": [list(r) for r in many], "record": hx(bm)},
                   {"leaf_len": 400, "runs": [list(r) for r in few], "record": hx(RC.mask_record(few, 400))}],
        "reject": [{"leaf_len": 397, "record": hx(bytes(padded)), "why": "bitmap padding bits set"},
                   {"leaf_len": 400, "record": hx(rl_long), "why": "run list where the bitmap is shorter"},
                   {"leaf_len": 400, "record": hx(bytes(bms)), "why": "bitmap where the run list is not longer"},
                   {"leaf_len": 409, "record": hx(bm), "why": "bitmap of the wrong length for the leaf"}]}
    path = os.path.join(os.path.dirname(__file__), "vectors", "layer_vectors.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", path, os.path.getsize(path), "bytes")


if __name__ == "__main__":
    main()
