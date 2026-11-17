"""Differential cross-check cases for the C++ port, computed with the Python reference (gl1seq).

Beyond the fixed conformance vectors (tests/vectors), this script draws fresh random cases with a
seed of your choice, runs the Python reference on them and writes inputs and expected outputs as
JSON; `gsq_test --xcheck FILE` must reproduce every value. Changing the seed or the scale gives new
sequences, record trees, deltas, merges, receipts, metadata, splice certificates (honest, tampered
and forged), certified receipts and binary encodings every time.

    python3 tools/xcheck_gen.py [--repo ../..] [--seed 1] [--scale 1] [--out xcheck_cases.json]
"""
import argparse
import json
import os
import random
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--scale", type=int, default=1, help="multiplies the number of cases")
    ap.add_argument("--out", default="xcheck_cases.json")
    a = ap.parse_args()
    sys.path.insert(0, os.path.abspath(a.repo))
    from gl1seq import alphabet as A
    from gl1seq import delta as DL
    from gl1seq import derive as DV
    from gl1seq import interop as IO
    from gl1seq import proof as P
    from gl1seq import records as RC
    from gl1seq import tree as T
    from gl1seq.hashing import K
    from gl1seq.repo import canonical_json, commit_id, merge_runs, meta_digest, parse_metadata_json, view_id

    rng = random.Random(a.seed)
    S = a.scale

    def hx(b):
        return None if b is None else "0x" + bytes(b).hex()

    def letters(prof, n):
        """Letters with the features segmentation and leaf codecs care about."""
        out, size = [], 0
        while size < n:
            k = min(n - size, rng.choice([1, 3, 20, 200, 2000, 9000, 20000]))
            r = rng.random()
            if prof in (A.DNA, A.RNA):
                t = "U" if prof == A.RNA else "T"
                if r < 0.55:
                    s = "".join(rng.choice("AC" + "G" + t) for _ in range(k))
                elif r < 0.65:
                    s = "N" * k
                elif r < 0.75:
                    s = "".join(rng.choice("ACGNRYKMSWBDHV-" + t) for _ in range(k))
                elif r < 0.85:
                    s = rng.choice(["AC", "ACG", "A", "GATTACA"]) * (k // 2 + 1)
                    s = s[:k]
                else:
                    s = "".join(rng.choice("acgn" + t.lower()) for _ in range(k))
            elif prof == A.PROTEIN:
                if r < 0.8:
                    s = "".join(rng.choice(A.AA_LETTERS[1:21]) for _ in range(k))
                elif r < 0.9:
                    s = "".join(rng.choice(A.AA_LETTERS[1:]) for _ in range(k)).lower()
                else:
                    s = rng.choice("AXG") * k
            else:
                if r < 0.9:
                    s = "".join(chr(rng.randint(0x21, 0x7E)) for _ in range(k))
                else:
                    s = rng.choice("ab~") * k
            if rng.random() < 0.05:
                s = s[: len(s) // 2] + rng.choice([" ", "\n", "\r\n", "\t"]) + s[len(s) // 2:]
            out.append(s)
            size += k
        return "".join(out)

    def edits_json(es):
        return [[e.pos, e.dellen, hx(e.ins)] for e in es]

    cases = {"seed": a.seed}

    # ---- sequences: ids, trees, masks, aliases, proofs
    seqs = []
    lengths = [0, 1, 2, 15, 16, 1023, 1024, 1025, 2047, 2048, 2049, 8192, 8193, 16384, 16385, 40000, 70000]
    fixed = [(A.TEXT, "HelloWorld"), (A.TEXT, "HELLOWORLD"), (A.PROTEIN, "mkwv"), (A.DNA, "")]
    for i in range(30 * S + len(fixed)):
        if i >= 30 * S:
            prof, txt = fixed[i - 30 * S]
        else:
            prof = rng.choice([A.DNA, A.DNA, A.RNA, A.PROTEIN, A.TEXT])
            n = lengths[i] if i < len(lengths) else rng.randint(0, 60000)
            txt = letters(prof, n)
        codes, mask = A.normalize(txt, prof)
        t = T.build(codes, prof)
        rec = {"profile": prof, "letters": txt, "n": len(codes), "id": hx(t.id), "top": hx(t.top), "depth": t.depth,
               "cuts": t.cuts, "leaves_k": hx(K(b"".join(h for h, _ in t.levels[0]))),
               "nodes_k": hx(K(b"".join(t.objects[h] for lvl in t.levels[1:] for h, _ in lvl))),
               "refget": IO.refget_id(codes, prof), "md5": IO.md5_id(codes, prof)}
        top_obj = t.objects[t.top]
        rec["cid_top"] = IO.cid_raw_keccak(top_obj if t.depth else b"\x00" + top_obj)
        runs = merge_runs(mask)
        if runs:
            mk = RC.build_rtree(RC.KIND_MASK, RC.mask_track(t.cuts, runs))
            rec.update({"mask_runs": [list(r) for r in runs], "mask_id": hx(mk.id),
                        "view_id": hx(view_id(t.id, [(RC.KIND_MASK, mk.id)]))})
        if t.n:
            s = rng.randint(0, t.n)
            e = rng.randint(s, min(t.n, s + rng.choice([1, 50, 5000, 40000])))
            rec["proof"] = P.prove(t, s, e)
            pos = rng.randrange(t.n)
            nodes, leaf, off = P.path_proof(t, pos)
            rec["path"] = {"pos": pos, "nodes": [hx(x) for x in nodes], "leaf": hx(leaf), "leaf_offset": off,
                           "symbol": codes[pos]}
        seqs.append(rec)
    cases["sequences"] = seqs

    # ---- record trees, including pages cut by the 8,192-byte cap
    rts = []
    for i in range(24 * S):
        kind = rng.choice([RC.KIND_LIST, RC.KIND_LIST, RC.KIND_SET, RC.KIND_MAP])
        m = rng.choice([0, 1, 3, 4, 5, 63, 64, 65, rng.randint(0, 400)])
        if kind == RC.KIND_LIST:
            big = rng.random() < 0.6
            recs = [rng.randbytes(rng.choice([0, 1, 31, 900, 2000, 4096]) if big else rng.randint(0, 40)) for _ in range(m)]
        elif kind == RC.KIND_SET:
            recs = sorted({rng.randbytes(32) for _ in range(m)})
        else:
            keys = sorted({"".join(rng.choice("abcXYZ09_-") for _ in range(rng.randint(1, 32))).encode() for _ in range(m)})
            recs = [RC.map_record(k, rng.randbytes(rng.randint(0, 60))) for k in keys]
        rt = RC.build_rtree(kind, recs)
        rec = {"kind": kind, "records": [hx(r) for r in recs], "id": hx(rt.id), "top": hx(rt.top),
               "page_ends": rt.page_ends, "pages_k": hx(K(b"".join(rt.objects[h] for h, _ in rt.levels[0])))}
        if rt.count:
            rec["proof"] = RC.prove_index(rt, rng.randrange(rt.count))
        if kind == RC.KIND_MAP and rt.count:
            k = rng.choice([recs[rng.randrange(len(recs))][:32].rstrip(b"\0"), b"a", b"zzz", b"Y"])
            rec["lookup_key"] = k.decode()
            rec["lookup"] = RC.lookup(rt, k)
        rts.append(rec)
    cases["rtrees"] = rts

    # ---- deltas in every family, with inline leaves; normalization and liftover through them
    dls = []
    for i in range(30 * S):
        prof = rng.choice([A.DNA, A.PROTEIN, A.TEXT])
        fam = A.get_profile(prof).family
        base, _ = A.normalize(letters(prof, rng.randint(1, 9000)), prof)
        alpha = {"nuc": list(range(16)), "aa": list(range(28)), "byte": list(range(33, 127))}[fam]
        edits, p = [], 0
        while True:
            p += rng.randint(0, 600)
            if p > len(base):
                break
            d = min(len(base) - p, rng.choice([0, 0, 1, 1, 2, 5, 40]))
            ni = rng.choice([0, 1, 1, 3, 127, 128, rng.randint(129, 4000)])
            ins = bytes(rng.choice(alpha) for _ in range(ni))
            if d or ins:
                edits.append(DL.Edit(p, d, ins))
            p += d + 1
        recs = DL.to_records(edits, fam)
        out = DL.apply(base, edits)
        rec = {"profile": prof, "base": hx(base), "edits": edits_json(edits), "records": [hx(r) for r in recs],
               "id": hx(DL.build_delta(edits, fam).id), "result_id": hx(T.build(out, prof).id),
               "normalized": edits_json(DL.normalize(base, edits))}
        lf = DL.Lifter(edits)
        ivs = []
        for _ in range(12):
            s = rng.randint(0, len(base))
            e = rng.randint(s, min(len(base), s + rng.choice([1, 2, 10, 700])))
            ivs.append({"in": [s, e], "strict": list(lf.interval(s, e) or []) or None,
                        "loose": list(lf.interval(s, e, strict=False) or []) or None})
        rec["liftover"] = ivs
        dls.append(rec)
    cases["deltas"] = dls

    # ---- single-edit normalization in repeats (VCF left alignment)
    ne = []
    for i in range(200 * S):
        unit = rng.choice(["A", "AC", "CAG", "ACGT", "AAC"])
        base, _ = A.normalize("G" + unit * rng.randint(1, 12) + "T" + unit * rng.randint(0, 5), A.DNA)
        p = rng.randint(0, len(base))
        d = rng.randint(0, min(4, len(base) - p))
        ins = bytes(rng.choice([1, 2, 4, 8]) for _ in range(rng.choice([0, 0, 1, 2, 3])))
        if not d and not ins:
            d = 1 if p < len(base) else 0
            if not d:
                ins = b"\x01"
        e = DL.Edit(p, d, ins)
        lo = rng.choice([0, 0, rng.randint(0, p)])
        n = DL.normalize_edit(base, e, lo)
        ne.append({"base": hx(base), "in": [p, d, hx(ins)], "lo": lo, "out": [n.pos, n.dellen, hx(n.ins)]})
    cases["normalize_edit"] = ne

    # ---- three-way merges, with and without a preferred side
    mg = []
    for i in range(300 * S):
        base, _ = A.normalize("".join(rng.choice("ACGT") for _ in range(rng.randint(0, 24))), A.DNA)

        def side():
            es, q = [], 0
            for _ in range(rng.randint(0, 3)):
                q += rng.randint(0, 6)
                if q > len(base):
                    break
                d = min(len(base) - q, rng.choice([0, 1, 1, 2, 3]))
                ins = bytes(rng.choice([1, 2, 4, 8]) for _ in range(rng.choice([0, 1, 1, 2])))
                if d or ins:
                    es.append(DL.Edit(q, d, ins))
                q += d + 1
            return es

        o, t = side(), side()
        prefer = rng.choice([None, None, "ours", "theirs"])
        m, c = DL.merge3(base, o, t, prefer)
        mg.append({"base": hx(base), "ours": edits_json(o), "theirs": edits_json(t), "prefer": prefer,
                   "merged": None if m is None else edits_json(m), "conflicts": len(c)})
    cases["merge3"] = mg

    # ---- receipts for every op except apply (covered by the deltas)
    rc = []
    for i in range(40 * S):
        prof = rng.choice([A.DNA, A.RNA])
        x, _ = A.normalize(letters(prof, rng.randint(0, 3000)), prof)
        xid = T.build(x, prof).id
        op = rng.choice([DV.OP_SLICE, DV.OP_REVCOMP, DV.OP_TRANSLATE, DV.OP_CONVERT, DV.OP_CONCAT, DV.OP_APPLY])
        inputs = [(prof, x)]
        delta_edits = None
        if op == DV.OP_APPLY:
            delta_edits, q = [], 0
            while True:
                q += rng.randint(0, 400)
                if q > len(x):
                    break
                d = min(len(x) - q, rng.choice([0, 1, 3]))
                ins = bytes(rng.choice(range(16)) for _ in range(rng.choice([0, 1, 2, 200])))
                if d or ins:
                    delta_edits.append(DL.Edit(q, d, ins))
                q += d + 1
            params = DL.build_delta(delta_edits, "nuc").id
        elif op == DV.OP_SLICE:
            s = rng.randint(0, len(x))
            params = DV.slice_params(s, rng.randint(s, len(x)))
        elif op == DV.OP_TRANSLATE:
            params = DV.translate_params(rng.randint(0, 2), rng.choice([1, 11]), rng.random() < 0.5)
        elif op == DV.OP_CONVERT:
            params = bytes([A.RNA if prof == A.DNA else A.DNA])
        elif op == DV.OP_CONCAT:
            y, _ = A.normalize(letters(prof, rng.randint(0, 3000)), prof)
            inputs.append((prof, y))
            params = b""
        else:
            params = b""
        oprof, out = DV.run(op, inputs, params, lambda rid, fam: delta_edits)
        oid = T.build(out, oprof).id
        ids = [T.build(c, p).id for p, c in inputs]
        rc.append({"op": DV.OP_NAMES[op], "inputs": [{"profile": p, "codes": hx(c)} for p, c in inputs],
                   "input_ids": [hx(h) for h in ids], "params": hx(params), "output": hx(oid),
                   "receipt": hx(DV.receipt_id(op, ids, params, oid)),
                   "delta_records": None if delta_edits is None else [hx(r) for r in DL.to_records(delta_edits, "nuc")]})
    cases["receipts"] = rc

    # ---- canonical metadata (SPEC §10.1) and commits
    MAX_SAFE = (1 << 53) - 1

    def rand_char():
        r = rng.random()
        if r < 0.6:
            return chr(rng.randint(0, 127))                       # ASCII, controls and DEL included
        if r < 0.85:
            c = rng.randint(0x80, 0xFFFF)                         # BMP, never a lone surrogate
            return chr(c) if not 0xD800 <= c <= 0xDFFF else "\ufffd"
        return chr(rng.randint(0x10000, 0x10FFFF))                # astral: a surrogate pair when escaped

    def rand_json(depth=0):
        r = rng.random()
        if depth > 2 or r < 0.3:
            return rng.choice([None, True, False, rng.randint(-MAX_SAFE, MAX_SAFE), rng.randint(-5, 5),
                               rng.choice([MAX_SAFE, -MAX_SAFE, 0]),
                               "".join(rand_char() for _ in range(rng.randint(0, 12)))])
        if r < 0.65:
            return [rand_json(depth + 1) for _ in range(rng.randint(0, 4))]
        return {"".join(chr(rng.randint(0, 127)) for _ in range(rng.randint(0, 6))): rand_json(depth + 1)
                for _ in range(rng.randint(0, 5))}

    cm = []
    for i in range(60 * S):
        meta = rand_json()
        md = meta_digest(meta)
        tree = rng.randbytes(32)
        parents = [rng.randbytes(32) for _ in range(rng.randint(0, 8))]
        author = rng.randbytes(20)
        tm = rng.randrange(1 << 64)
        # the metadata travels as JSON text, half of it with raw UTF-8 instead of \\u escapes
        text = json.dumps(meta, ensure_ascii=bool(i % 2))
        cm.append({"meta": text, "canonical": canonical_json(meta).decode(), "digest": hx(md),
                   "tree": hx(tree), "parents": [hx(p) for p in parents], "author": hx(author), "time": tm,
                   "commit": hx(commit_id(tree, parents, author, tm, md))})
    cases["commits"] = cm

    # ---- metadata given as JSON text (SPEC 10.1 readers): valid texts and texts broken along every
    # rule (encoding, grammar, repeated keys, number forms, depth), with the reference's verdict
    def deep(d, obj=False):
        return ('{"k":' * d + "0" + "}" * d) if obj else ("[" * d + "]" * d)

    def mutate(text):
        b = text.encode("utf-8")
        k = rng.randrange(23)
        if k == 0:
            return b"\xef\xbb\xbf" + b                                        # byte-order mark
        if k == 1:
            bad = rng.choice([b"\xff", b"\xc0\xaf", b"\xed\xa0\x80", b"\xf4\x90\x80\x80", b"\xe2\x82", b"\xe9"])
            i = b.find(b'"')
            return b if i < 0 else b[:i + 1] + bad + b[i + 1:]                # invalid UTF-8 in a string
        if k == 2:
            i = b.find(b"{")
            return b if i < 0 else b[:i + 1] + b'"dup": 1, "dup": 2' + (b", " if b[i + 1:i + 2] != b"}" else b"") + b[i + 1:]
        if k == 3:
            return b.replace(b"]", b",]", 1)                                  # trailing comma
        if k == 4:
            return b"/* c */ " + b
        if k == 5:
            return b"[" + rng.choice([b"1.0", b"1e2", b"-0.0", b"1E+2", b"0.5", b"-1e-3"]) + b"]"
        if k == 6:
            return b"[" + rng.choice([b"01", b"-01", b"NaN", b"Infinity", b"-Infinity", b"+1", b".5", b"1.", b"0x10"]) + b"]"
        if k == 7:
            return b"['x']"
        if k == 8:
            return b'["a' + bytes([rng.randrange(0x20)]) + b'b"]'               # raw control character
        if k == 9:
            return deep(rng.choice([31, 32, 33, 34]), rng.random() < 0.5).encode()
        if k == 10:
            return rng.choice([b'["\\ud800"]', b'["\\udc00\\ud800"]', b'["\\ud83d\\ude00"]', b'["\\ud83d"]', b'{"\\u00e9": 1}',
                               b'{"\\u0041": 1, "A": 2}', b'{"A": {"A": 1}}'])
        if k == 11:
            return rng.choice([b"[9007199254740991]", b"[-9007199254740991]", b"[9007199254740992]", b"[-9007199254740992]",
                               b"[-0]", b"-0", b"[18446744073709551616]"])
        if k == 12:
            return b + rng.choice([b" x", b",", b"]", b"}"])                     # trailing garbage
        if k == 13:
            return rng.choice([b"", b" ", b"\t\n", b"nul", b"tru", b'"open'])
        if k == 14:
            return (" " * rng.randint(0, 3) + text + "\r\n").encode()           # whitespace: valid
        if k == 15:                                                            # ASCII written as \u escapes: valid
            return text.replace("a", "\\u0061").encode() if '"' in text else b
        if k == 16:
            return b.replace(b":", b" : ").replace(b",", b" ,\n ")              # valid spacing
        if k == 17:
            return text.encode("utf-8")                                         # unchanged
        if k == 18:
            return json.dumps(json.loads(text), ensure_ascii=False).encode("utf-8")   # raw non-ASCII: valid
        if k == 19:
            return b'{"' + "ключ".encode() + b'": 1}'                               # raw non-ASCII key
        if k == 20:
            return b"[1, 2" if rng.random() < 0.5 else b'{"a" 1}'
        if k == 21:
            return b'"\\x"' if rng.random() < 0.5 else b'"\\u12g4"'
        keys = ["k%d" % j for j in range(rng.randint(9, 40))]                  # a large object, maybe
        body = ", ".join('"%s": %d' % (kk, j) for j, kk in enumerate(keys))     # with a key repeated last
        if rng.random() < 0.6:
            dup = rng.choice(keys)
            body += ', "%s": 0' % (dup if rng.random() < 0.5 else dup.replace("k", "\\u006b", 1))
        return ("{" + body + "}").encode()

    mt = []
    for i in range(150 * S):
        base_text = json.dumps(rand_json(), ensure_ascii=rng.random() < 0.5)
        b = mutate(base_text)
        try:
            v = parse_metadata_json(b)
            mt.append({"bytes": hx(b), "ok": True, "canonical": canonical_json(v).decode(), "digest": hx(meta_digest(v))})
        except ValueError:
            mt.append({"bytes": hx(b), "ok": False})
    cases["metadata_texts"] = mt

    # ---- assembly records read back (SPEC §7: name 1..255 bytes 0x21..0x7E), valid and broken
    ar = []
    for i in range(60 * S):
        name = "".join(chr(rng.randint(0x21, 0x7E)) for _ in range(rng.choice([1, 2, 5, 30, 255])))
        rec = bytearray(RC.assembly_record(name, rng.randbytes(32), rng.randrange(1 << 64),
                                           rng.randbytes(32) if rng.random() < 0.5 else None))
        k = rng.randrange(8)
        if k == 0:
            rec[1 + rng.randrange(rec[0])] = rng.choice([0x00, 0x09, 0x20, 0x7F, 0x80, 0xFF, rng.randrange(256)])
        elif k == 1:
            rec[0] = rng.choice([0, max(0, rec[0] - 1), min(255, rec[0] + 1), rng.randrange(256)])
        elif k == 2:
            rec = rec[:rng.randrange(len(rec) + 1)]
        elif k == 3:
            rec += rng.randbytes(rng.choice([1, 31, 32, 33]))
        try:
            nm, sid, n, mask = RC.parse_assembly_record(bytes(rec))
            ar.append({"record": hx(rec), "ok": True, "name": nm, "id": hx(sid), "n": n, "mask": hx(mask)})
        except (RC.RecordError, UnicodeDecodeError, IndexError):
            ar.append({"record": hx(rec), "ok": False})
    cases["assembly_records"] = ar

    import time
    t0 = time.time()
    certificate_cases(rng, S, cases, letters, hx)
    t1 = time.time()
    history_cases(rng, S, cases, letters, hx)
    t2 = time.time()
    json_text_cases(rng, S, cases)
    print("certificates %.0f s, histories %.0f s, JSON texts %.0f s" % (t1 - t0, t2 - t1, time.time() - t2), file=sys.stderr)

    with open(a.out, "w") as f:
        json.dump(cases, f)
    print("wrote", a.out, os.path.getsize(a.out), "bytes", file=sys.stderr)


def certificate_cases(rng, S, cases, letters, hx):
    """SPEC 3.1: splice certificates (§9.1) for random piece tables, the same certificates tampered
    with, outputs with the right content that are not canonical, certified receipts in both forms,
    and binary encodings (§6.1) with mutated byte strings. Every case carries the reference's verdict,
    its error message and, when accepted, its summary."""
    from gl1seq import alphabet as A
    from gl1seq import binary as BIN
    from gl1seq import certify as CE
    from gl1seq import delta as DL
    from gl1seq import derive as DV
    from gl1seq import proof as P
    from gl1seq import splice as SP
    from gl1seq import tree as T
    from gl1seq.leafcodec import encode_leaf, leaf_hash

    S = min(S, 4)                                 # every case carries its objects: keep the file in tens of MB
    store = {}
    trees = []                                    # (SeqTree, codes)
    sizes = [(A.DNA, rng.randint(20000, 90000)), (A.DNA, rng.randint(20000, 90000)), (A.DNA, rng.randint(100000, 400000)),
             (A.DNA, 1100000), (A.RNA, rng.randint(20000, 60000)), (A.PROTEIN, rng.randint(30000, 90000)),
             (A.TEXT, rng.randint(30000, 90000)), (A.DNA, 6000)]
    for prof, n in sizes:
        codes, _ = A.normalize(letters(prof, n), prof)
        t = T.build(codes, prof)
        store.update(t.objects)
        trees.append((t, codes))

    def tree_of(t):
        return SP.Tree.of(t)

    def rand_codes(prof, k):
        return A.normalize(letters(prof, k), prof)[0][:k] if k else b""

    def run(f):
        """(ok, error, error_type, result)"""
        try:
            return True, None, None, f()
        except Exception as e:  # noqa: BLE001 - every refusal counts; the type says which ones carry a message
            return False, str(e), type(e).__name__, None

    def rand_pieces():
        kind = rng.randrange(8)
        t, codes = rng.choice(trees[:-1])
        prof, n, tt = t.profile, t.n, tree_of(t)
        if kind == 0:                             # an edit script
            edits, p = [], 0
            while True:
                p += rng.randint(0, max(1, n // rng.choice([2, 4, 30])))
                if p > n:
                    break
                d = min(n - p, rng.choice([0, 1, 1, 3, 50, 5000]))
                ins = rand_codes(prof, rng.choice([0, 1, 5, 200, 3000]))
                if d or ins:
                    edits.append((p, d, ins))
                p += d + 1
            pieces = SP.edit_pieces(tt, edits)
        elif kind == 1:                           # a slice
            a = rng.randint(0, n)
            pieces = [SP.Ref(tt, a, rng.randint(a, n))]
        elif kind == 2:                           # a concatenation of trees of one profile
            same = [x for x, _ in trees[:-1] if x.profile == prof]
            pieces = [SP.Ref(tree_of(x), 0, x.n) for x in (rng.choice(same) for _ in range(rng.randint(2, 3)))]
        elif kind == 3:                           # a translocation
            a, b, c = sorted(rng.randint(0, n) for _ in range(3))
            pieces = [SP.Ref(tt, 0, a), SP.Ref(tt, b, c), SP.Ref(tt, a, b), SP.Ref(tt, c, n)]
        elif kind == 4:                           # a duplication
            a = rng.randint(0, n)
            b = rng.randint(0, n)
            pieces = [SP.Ref(tt, 0, max(a, b)), SP.Ref(tt, min(a, b), n)]
        elif kind == 5:                           # literals only
            pieces = [SP.Lit(rand_codes(prof, rng.choice([1, 100, 3000, 20000])))]
        elif kind == 6:                           # seams at leaf and node boundaries
            cuts = [0] + list(t.cuts)
            ups = [0]
            for _, ln in t.levels[min(1, t.depth)]:
                ups.append(ups[-1] + ln)
            pts = sorted(rng.choice(cuts if rng.random() < 0.6 else ups) for _ in range(rng.choice([1, 2, 3])))
            pieces = [SP.Ref(tt, 0, pts[0])] + [SP.Lit(rand_codes(prof, rng.choice([0, 1, 7])))] + [SP.Ref(tt, pts[-1], n)]
        else:                                     # a piece cutting inside the anchor-free N runs, or a short tree
            short = trees[-1][0]
            pieces = [SP.Ref(tree_of(short), rng.randint(0, 100), short.n), SP.Ref(tt, rng.randint(0, n), n)] \
                if prof in (A.DNA,) else [SP.Ref(tt, 0, rng.randint(0, n))]
        for _ in range(rng.choice([0, 0, 1])):    # empty pieces are allowed and dropped
            j = rng.randint(0, len(pieces))
            pieces.insert(j, SP.Lit(b"") if rng.random() < 0.5 else SP.Ref(tt, 5, 5))
        return prof, pieces

    def value(pieces):
        codes_of = {tree_of(t): c for t, c in trees}
        return b"".join(codes_of[pc.tree][pc.start:pc.end] if isinstance(pc, SP.Ref) else pc.codes for pc in pieces)

    def forged_cert(source, prof, pieces, out_tree):
        """What a cheating prover sends: the objects the walk opens, up to the check that fails."""
        src = CE._StoreSource(source.get)
        walk = CE._Walk(src, prof)
        ins = []
        for pc in pieces:
            if isinstance(pc, SP.Ref) and pc.tree not in ins:
                ins.append(pc.tree)
                walk.top_level(pc.tree.top, pc.tree.n, "input")
        try:
            walk.run(out_tree, CE._input_deque(walk, pieces))
        except CE.CertError:
            pass
        return {"gsq": 3, "kind": "splice", "profile": prof,
                "inputs": [{"id": hx(t.id), "n": t.n, "top": hx(t.top)} for t in ins],
                "pieces": [{"input": ins.index(pc.tree), "start": pc.start, "end": pc.end} if isinstance(pc, SP.Ref)
                           else {"letters": A.render(pc.codes, prof)} for pc in pieces],
                "output": {"id": hx(out_tree.id), "n": out_tree.n, "top": hx(out_tree.top)},
                "nodes": [hx(x) for x in src.used_nodes.values()], "leaves": [hx(x) for x in src.used_leaves.values()]}

    certs_out, honest = [], []

    def add_cert(name, cert):
        ok, err, et, s = run(lambda: CE.verify_certificate(json.loads(json.dumps(cert))))
        certs_out.append({"name": name, "certificate": cert, "ok": ok, "error": err, "error_type": et, "summary": s})

    for i in range(24 * S):
        prof, pieces = rand_pieces()
        r = SP.splice(store.get, pieces, prof)
        cert = CE.certify(store.get, pieces, r.tree, r.objects)
        honest.append((prof, pieces, r, cert))
        add_cert("honest[%d]" % i, cert)

    def mutate_cert(cert):
        c = json.loads(json.dumps(cert))
        k = rng.randrange(26)
        lits = [j for j, pc in enumerate(c["pieces"]) if "letters" in pc and pc["letters"]]
        refs = [j for j, pc in enumerate(c["pieces"]) if "input" in pc]
        if k == 0 and c["nodes"]:
            del c["nodes"][rng.randrange(len(c["nodes"]))]
        elif k == 1 and c["leaves"]:
            del c["leaves"][rng.randrange(len(c["leaves"]))]
        elif k == 2 and (c["nodes"] or c["leaves"]):
            key = "nodes" if c["nodes"] and (not c["leaves"] or rng.random() < 0.5) else "leaves"
            j = rng.randrange(len(c[key]))
            b = bytearray.fromhex(c[key][j][2:])
            b[rng.randrange(len(b))] ^= 1 << rng.randrange(8)
            c[key][j] = hx(b)
        elif k == 3 and refs:
            pc = c["pieces"][rng.choice(refs)]
            pc[rng.choice(["start", "end"])] += rng.choice([-1, 1, 2, 1000])
            for f in ("start", "end"):
                pc[f] = max(0, pc[f])
        elif k == 4 and lits:
            pc = c["pieces"][rng.choice(lits)]
            alpha = {A.DNA: "ACGTN", A.RNA: "ACGUN", A.PROTEIN: "ACDEW", A.TEXT: "abcXYZ!~"}[c["profile"]]
            j = rng.randrange(len(pc["letters"]))
            pc["letters"] = pc["letters"][:j] + rng.choice(alpha) + pc["letters"][j + 1:] if rng.random() < 0.7 \
                else pc["letters"] + rng.choice(alpha)
        elif k == 5 and len(c["pieces"]) >= 2:
            i, j = rng.sample(range(len(c["pieces"])), 2)
            c["pieces"][i], c["pieces"][j] = c["pieces"][j], c["pieces"][i]
        elif k == 6 and c["pieces"]:
            del c["pieces"][rng.choice([0, -1])]
        elif k == 7:
            c["output"]["n"] = max(0, c["output"]["n"] + rng.choice([-1, 1]))
            del c["output"]["id"]
        elif k == 8 and c["inputs"]:
            t = rng.choice(c["inputs"])
            c["output"] = {"n": t["n"], "top": t["top"]}
        elif k == 9:
            c["nodes"] = c["nodes"] + c["nodes"][:3]
            c["leaves"] = c["leaves"] + c["leaves"][:2]
        elif k == 10:
            other = rng.choice(trees)[0]
            c["nodes"].append(hx(rng.randbytes(rng.choice([1, 43, 300]))))
            c["nodes"].append(hx(b"\x01" + rng.randbytes(42)))
            c["leaves"].append(hx(other.objects[other.leaves[0][0]]))
        elif k == 11 and refs:
            c["pieces"][rng.choice(refs)]["input"] = rng.randint(0, len(c["inputs"]))
        elif k == 12:
            c["output"]["id"] = hx(rng.randbytes(32))
        elif k == 13 and c["inputs"]:
            c["inputs"][0]["id"] = hx(rng.randbytes(32))
        elif k == 14 and lits:
            pc = c["pieces"][rng.choice(lits)]
            pc["letters"] = pc["letters"].lower() if rng.random() < 0.5 else pc["letters"][:1] + " " + pc["letters"][1:]
        elif k == 15:
            rng.shuffle(c["nodes"])
            rng.shuffle(c["leaves"])
        elif k == 16:
            for t in c["inputs"] + [c["output"]]:
                t.pop("id", None)
        elif k == 17 and refs:
            pc = c["pieces"][rng.choice(refs)]
            pc["end"] = c["inputs"][pc["input"]]["n"] + 1
        elif k == 18 and c["profile"] in (A.DNA, A.RNA):
            c["profile"] = A.RNA if c["profile"] == A.DNA else A.DNA
            for t in c["inputs"] + [c["output"]]:
                t.pop("id", None)
            for pc in c["pieces"]:
                if "letters" in pc:
                    pc["letters"] = A.render(A.normalize(pc["letters"], A.DNA)[0], c["profile"])
        elif k == 19:                              # integers as strings of decimal digits (SPEC 3.1)
            c["profile"] = str(c["profile"])
            for t in c["inputs"] + [c["output"]]:
                t["n"] = ("0" if rng.random() < 0.3 else "") + str(t["n"])
            for pc in c["pieces"]:
                for f in ("input", "start", "end"):
                    if f in pc:
                        pc[f] = str(pc[f])
        elif k == 20 and (c["nodes"] or c["leaves"]):   # hex spellings: either case, 0x optional; 0X is not
            key = "nodes" if c["nodes"] and (not c["leaves"] or rng.random() < 0.5) else "leaves"
            j = rng.randrange(len(c[key]))
            body = c[key][j][2:]
            c[key][j] = rng.choice([body, "0x" + body.upper(), "0X" + body, "0x" + body + "0", "0x" + body[:10] + " " + body[11:]])
        elif k == 21:                              # integers in other forms
            target = rng.choice([c["output"]] + c["inputs"] + [pc for pc in c["pieces"] if "input" in pc])
            f = "n" if "n" in target else rng.choice(["input", "start", "end"])
            target[f] = rng.choice([True, 1.0, -1, "-1", "", " 1", "1e3", 2 ** 64, None])
        elif k == 22:                              # a top or an id of 31 bytes
            t = rng.choice([c["output"]] + c["inputs"])
            f = rng.choice(["top", "id"])
            if f in t:
                t[f] = t[f][:-2]
        elif k == 24:                              # an empty or oversized object (never valid; no binary form carries one)
            f = rng.choice(["nodes", "leaves"])
            big = "0x01" + "00" * (2563 if f == "nodes" else 16389)
            c[f].insert(rng.randint(0, 2), rng.choice(["0x", "", big, big[:-2]]))
        elif k == 25 and c["inputs"]:              # an empty input whose top is not the empty leaf
            t = rng.choice(c["inputs"])
            t["n"] = 0
            if rng.random() < 0.7:
                t.pop("id", None)
        else:
            c["gsq"] = rng.choice([2, 4])
        return c, k

    for i in range(len(honest)):
        cert = honest[i][3]
        for _ in range(2 * S):
            c, k = mutate_cert(cert)
            add_cert("honest[%d] mutation %d" % (i, k), c)

    # right content, not canonical: forged outputs over the same pieces
    for i, (prof, pieces, r, cert) in enumerate(honest):
        if not 4000 <= r.tree.n <= 400000:       # forged trees are built in full here
            continue
        val = value(pieces)
        canon = T.build(val, prof)
        fam = A.get_profile(prof).family
        everything = dict(store)
        everything.update(r.objects)
        leaves = list(canon.levels[0])
        k = rng.randrange(4)
        if k == 0:                                # a leaf split where the cut rule does not cut
            off = sum(ln for _, ln in leaves[:1])
            x = val[:off]
            j = rng.randint(1, len(x) - 1)
            a_, b_ = encode_leaf(fam, x[:j]), encode_leaf(fam, x[j:])
            everything[leaf_hash(a_)], everything[leaf_hash(b_)] = a_, b_
            new = [(leaf_hash(a_), j), (leaf_hash(b_), len(x) - j)] + leaves[1:]
        elif k == 1 and len(leaves) >= 2 and leaves[0][1] + leaves[1][1] <= 16384 * (fam != "aa") + 8192 * (fam == "aa"):
            x = val[:leaves[0][1] + leaves[1][1]]       # two leaves joined over a mandatory cut
            m = encode_leaf(fam, x)
            everything[leaf_hash(m)] = m
            new = [(leaf_hash(m), len(x))] + leaves[2:]
        elif k == 2:                              # the canonical top under a one-child node
            node = T.encode_node(canon.depth + 1, [(canon.top, canon.n)])
            everything[T.K(node)] = node
            forged = SP.Tree(prof, canon.n, T.K(node))
            add_cert("forged[%d] extra level" % i, forged_cert(everything, prof, pieces, forged))
            continue
        else:                                     # level 1 regrouped: the first two groups as one node
            lv1 = canon.levels[1] if canon.depth >= 2 else None
            if not lv1 or len(lv1) < 2:
                continue
            kids = []
            for h, _ in lv1[:2]:
                kids += T.decode_node(canon.objects[h])[1]
            if len(kids) > 64:
                continue
            node = T.encode_node(1, kids)
            everything[T.K(node)] = node
            new_lv1 = [(T.K(node), sum(ln for _, ln in kids))] + list(lv1[2:])
            objs = {}
            levels = T.build_levels(new_lv1, objs, base=1)
            everything.update(objs)
            forged = SP.Tree(prof, canon.n, levels[-1][0][0])
            add_cert("forged[%d] regrouped" % i, forged_cert(everything, prof, pieces, forged))
            continue
        objs = {}
        levels = T.build_levels(new, objs)
        everything.update(objs)
        forged = SP.Tree(prof, canon.n, levels[-1][0][0])
        if forged.top != canon.top:
            add_cert("forged[%d] %s" % (i, "split" if k == 0 else "joined"), forged_cert(everything, prof, pieces, forged))
    cases["certificates"] = certs_out

    # ---- certified receipts: certificate form (slice, concat, apply) and recomputation
    rcs = []

    def add_receipt(name, bundle, max_symbols=None):
        ok, err, et, s = run(lambda: CE.verify_receipt_bundle(json.loads(json.dumps(bundle)), max_symbols))
        case = {"name": name, "bundle": bundle, "ok": ok, "error": err, "error_type": et, "summary": s}
        if max_symbols is not None:
            case["max_symbols"] = max_symbols
        rcs.append(case)

    small = [t for t, _ in trees if t.n <= 90000]
    long_dna = [(t, c) for t, c in trees if t.profile == A.DNA and 4000 < t.n <= 90000]
    for i in range(10 * S):
        t, codes = rng.choice([(t, c) for t, c in trees[:-1] if t.n <= 400000])
        tt, prof, fam = tree_of(t), t.profile, A.get_profile(t.profile).family
        k = rng.randrange(7)
        if k == 6:                                 # recomputation over several inputs: one symbol budget for all
            same = [x for x, _ in trees[:-1] if x.profile == prof and x.n <= 90000]
            b = CE.certify_recompute(store.get, DV.OP_CONCAT, [tree_of(rng.choice(same)) for _ in range(rng.randint(1, 3))], b"")
            lens = [p["n"] for p in b["recompute"]["proofs"]]
            for m in sorted({sum(lens), sum(lens) - 1, max(lens), max(lens) - 1, sum(lens) - min(lens), 0} - {-1}):
                add_receipt("receipt[%d] concat by recomputation, %d symbols allowed" % (i, m), b, m)
        elif k == 0:
            a = rng.randint(0, t.n)
            b = CE.certify_receipt(store.get, DV.OP_SLICE, [tt], DV.slice_params(a, rng.randint(a, t.n)))
        elif k == 1:
            same = [x for x, _ in trees[:-1] if x.profile == prof and x.n <= 400000]
            b = CE.certify_receipt(store.get, DV.OP_CONCAT, [tree_of(rng.choice(same)) for _ in range(rng.randint(1, 3))], b"")
        elif k == 2:
            ref_t, ref_codes = rng.choice(long_dna) if prof == A.DNA else (None, None)
            edits, p = [], 0
            while True:
                p += rng.randint(1, max(2, t.n // 4))
                if p > t.n:
                    break
                d = min(t.n - p, rng.choice([0, 1, 4]))
                ins = rng.choice([rand_codes(prof, rng.choice([0, 1, 100, 128, 2000, 4000])),
                                  ref_codes if ref_codes is not None else b""])
                if d or ins:
                    edits.append(DL.Edit(p, d, ins))
                p += d + 1
            refs = {tree_of(ref_t).id: tree_of(ref_t)} if ref_t is not None else {}
            dt = DL.build_delta(edits, fam, by_ref=lambda c: tree_of(ref_t).id if ref_t is not None and c == ref_codes else None)
            b = CE.certify_receipt(store.get, DV.OP_APPLY, [tt], dt.id, dt.records, refs)
        else:
            t, codes = rng.choice([(x, c) for x, c in trees if x.n <= 90000 and x.profile in (A.DNA, A.RNA)])
            tt, prof = tree_of(t), t.profile
            op = [DV.OP_REVCOMP, DV.OP_TRANSLATE, DV.OP_CONVERT, DV.OP_SLICE][k - 3 + rng.randrange(2)]
            params = {DV.OP_REVCOMP: b"", DV.OP_CONVERT: bytes([A.RNA if prof == A.DNA else A.DNA]),
                      DV.OP_TRANSLATE: DV.translate_params(rng.randint(0, 2), rng.choice([1, 11]), rng.random() < 0.5),
                      DV.OP_SLICE: DV.slice_params(10, t.n - 10)}[op]
            b = CE.certify_recompute(store.get, op, [tt], params)
        add_receipt("receipt[%d] %s" % (i, b["op"]), b)
        for _ in range(2 * S):
            m = json.loads(json.dumps(b))
            j = rng.randrange(13)
            if j == 0:
                m["receipt"] = hx(rng.randbytes(32))
            elif j == 1 and m["op"] == "slice" and "certificate" in m:
                pr = bytearray.fromhex(m["params"][2:])
                pr[15] ^= 1
                m["params"] = hx(pr)
            elif j == 2 and m.get("delta_records"):
                del m["delta_records"][rng.randrange(len(m["delta_records"]))]
            elif j == 3 and len(m["inputs"]) >= 2:
                m["inputs"] = m["inputs"][::-1]
            elif j == 4 and "recompute" in m:
                m["recompute"]["output"]["id"] = hx(rng.randbytes(32))
            elif j == 5:
                m["op"] = rng.choice(["slice", "concat", "apply", "revcomp", "translate", "convert", "splice"])
            elif j == 7:                           # hex spellings the reference accepts
                m["params"] = rng.choice([m["params"][2:], "0x" + m["params"][2:].upper()])
                m["receipt"] = "0x" + m["receipt"][2:].upper()
            elif j == 8:                           # and ones it refuses
                f = rng.choice(["params", "receipt"])
                m[f] = rng.choice(["0X" + m[f][2:], m[f] + "0", 7])
            elif j == 9 and m["inputs"]:
                m["inputs"][0] = rng.choice([m["inputs"][0][:-2], m["inputs"][0][2:], m["inputs"][0] + "0"])
            elif j == 10 and m.get("input_certificates"):    # SPEC 9.1: certified from letters, or assumed
                key = next(iter(m["input_certificates"]))
                w = rng.randrange(4)
                if w == 0:
                    del m["input_certificates"]
                elif w == 1:
                    m["input_certificates"][hx(rng.randbytes(32))] = m["input_certificates"][key]
                elif w == 2:
                    m["input_certificates"][key] = m["certificate"]
                else:
                    m["input_certificates"] = rng.choice([[], "x", {key.upper(): m["input_certificates"][key]}])
            elif j == 11 and "certificate" in m:            # a certificate input the derivation does not use
                extra_t = rng.choice(trees)[0]
                m["certificate"]["inputs"].append({"id": hx(extra_t.id), "n": extra_t.n, "top": hx(extra_t.top)})
            elif j == 12:                                   # fields of the wrong JSON type
                f = rng.choice(["inputs", "params", "receipt", "certificate", "delta_records", "op"])
                m[f] = rng.choice([None, 5, [], {}, "x"])
            else:
                m["params"] = hx(rng.randbytes(rng.choice([0, 1, 3, 16, 32])))
            add_receipt("receipt[%d] mutation %d" % (i, j), m)
    cases["cert_receipts"] = rcs

    # ---- binary encodings: exact bytes, and mutated byte strings
    bins = []
    for prof, pieces, r, cert in honest[: 12 * S]:
        bins.append({"json": cert, "hex": hx(BIN.encode_certificate(cert))})
    for i in range(8 * S):
        t = rng.choice(trees)[0]
        s = rng.randint(0, t.n)
        p = P.prove(t, s, rng.randint(s, min(t.n, s + rng.choice([0, 1, 5000, 40000]))))
        bins.append({"json": p, "hex": hx(BIN.encode_proof(p))})
    muts = []
    for i in range(150 * S):
        b = bytearray.fromhex(rng.choice(bins)["hex"][2:])
        for _ in range(rng.randint(1, 3)):
            k = rng.randrange(6)
            if k == 0 and b:
                b[rng.randrange(len(b))] ^= 1 << rng.randrange(8)
            elif k == 1:
                b = b[:rng.randrange(len(b) + 1)]
            elif k == 2:
                b.insert(rng.randrange(len(b) + 1), rng.randrange(256))
            elif k == 3 and len(b) > 1:
                del b[rng.randrange(len(b))]
            elif k == 4 and len(b) > 6:
                b[rng.randrange(4, 7)] = rng.randrange(256)
            elif len(b) > 50:                     # a count or length byte in the body
                j = rng.randrange(50, len(b))
                b[j] = (b[j] + rng.choice([-1, 1])) % 256
        ok, err, et, dec = run(lambda: BIN.decode(bytes(b)))
        muts.append({"hex": hx(b), "ok": ok, "json": dec})
    cases["binary"] = {"encodings": bins, "mutations": muts}

    # ---- encoders refuse what the verifier refuses (SPEC 6.1): JSON forms with one field changed
    refusals = []
    for i in range(30 * S):
        src = rng.choice(bins)["json"]
        doc = json.loads(json.dumps(src))
        rng_kind = rng.randrange(12)
        if doc["kind"] == "range":
            if rng_kind == 0:
                doc["n"] = rng.choice([True, 1.0, -1, "-1", "", " 1", 2 ** 64, None, "0" + str(doc["n"])])
            elif rng_kind == 1:
                doc["top"] = rng.choice([doc["top"][:-2], doc["top"][2:], "0X" + doc["top"][2:], 5, doc["top"].upper()])
            elif rng_kind == 2:
                doc["id"] = rng.choice([hx(rng.randbytes(32)), doc["id"][2:], doc["id"] + "0"])
            elif rng_kind == 3:
                doc.pop(rng.choice(["profile", "n", "top", "start", "end", "id"]))
            elif rng_kind == 4:
                doc["profile"] = rng.choice([0, 5, 9, "1", True, 2 ** 64])
            elif rng_kind == 5:
                doc[rng.choice(["nodes", "leaves"])] = rng.choice([{}, None, "0x00"])
            elif rng_kind == 6 and doc["leaves"]:
                doc["leaves"][0] = rng.choice(["0X" + doc["leaves"][0][2:], doc["leaves"][0] + "0", 7, "0x", "",
                                               "0x" + "01" * 16390, "0x" + "01" * 16389])
            elif rng_kind == 7:
                doc["gsq"] = rng.choice([2, "3", 3.0])
            elif rng_kind == 8:                    # n = 0 with some other top: encoded (the verifier refuses it)
                doc["n"], doc["start"], doc["end"] = 0, 0, 0
                doc.pop("id")
            else:
                doc[rng.choice(["start", "end"])] = rng.choice([2 ** 64, -1, "00", True])
            enc = BIN.encode_proof
        else:
            if rng_kind == 0:
                doc["output"]["n"] = rng.choice([True, 1.0, -1, "", 2 ** 64, "0" + str(doc["output"]["n"])])
            elif rng_kind == 1 and doc["inputs"]:
                doc["inputs"][0]["id"] = hx(rng.randbytes(32))
            elif rng_kind == 2:
                lits = [pc for pc in doc["pieces"] if "letters" in pc and pc["letters"]]
                if lits:
                    pc = rng.choice(lits)
                    pc["letters"] = rng.choice([pc["letters"].lower(), pc["letters"].replace("T", "U").replace("A", "U"),
                                                pc["letters"] + " ", pc["letters"] + "é"])
            elif rng_kind == 3:
                doc["gsq"] = rng.choice([2, 3.0, "3"])
            elif rng_kind == 4 and doc["nodes"]:
                doc["nodes"][0] = rng.choice(["0X" + doc["nodes"][0][2:], doc["nodes"][0] + "0", 9])
            elif rng_kind == 5:
                doc["profile"] = rng.choice([0, 9, "1", True])
            elif rng_kind == 6 and doc["pieces"]:
                pc = rng.choice(doc["pieces"])
                if "input" in pc:
                    pc[rng.choice(["input", "start", "end"])] = rng.choice([2 ** 64, -1, "7", 1.0])
            elif rng_kind == 7:
                doc["output"]["top"] = doc["output"]["top"][:-2]
            elif rng_kind == 8:
                doc.pop(rng.choice(["output", "profile", "pieces"]))
            elif rng_kind == 9:                    # an empty or oversized object: refused (no binary form carries one)
                f = rng.choice(["nodes", "leaves"])
                doc[f].insert(0, rng.choice(["0x", "0x" + "01" * (2564 if f == "nodes" else 16390)]))
            elif rng_kind == 10 and doc["inputs"]:  # an empty input whose top is not the empty leaf
                doc["inputs"][0]["n"] = 0
                doc["inputs"][0].pop("id")
            enc = BIN.encode_certificate
        ok, err, et, b = run(lambda: enc(json.loads(json.dumps(doc))))
        refusals.append({"json": doc, "ok": ok, "error": err, "error_type": et, "hex": hx(b) if ok else None})
    cases["binary"]["json_refusals"] = refusals

    # ---- coordinate maps of honest certificates (SPEC 9.1, informative): lifts and origins
    maps = []
    for i, (prof, pieces, r, cert) in enumerate(honest):
        if i % 2:
            continue
        summary, segs = CE.coordinate_map(json.loads(json.dumps(cert)))
        n_out, ins = summary["n"], cert["inputs"]
        lifts = []
        for _ in range(3):
            k = rng.randrange(len(ins) + 1) if ins and rng.random() < 0.9 else len(ins)
            n_in = ins[k]["n"] if k < len(ins) else 1000
            pts = [0, n_in] + [s for o0, o1, kk, s in segs if kk == k] + [s + o1 - o0 for o0, o1, kk, s in segs if kk == k]
            ivs = []
            for _ in range(rng.choice([1, 5, 20])):
                a = max(0, min(n_in, rng.choice(pts + [rng.randint(0, n_in)]) + rng.choice([0, 0, -1, 1, -7, 7])))
                b = min(n_in, a + rng.choice([0, 0, 1, 2, 10, 1000, n_in]))
                ivs.append([a, b])
            lifts.append({"input": k, "intervals": ivs,
                          "strict": [[list(x) for x in im] for im in CE.lift(segs, ivs, k, True)],
                          "loose": [[list(x) for x in im] for im in CE.lift(segs, ivs, k, False)]})
        opts = [0, n_out] + [sg[0] for sg in segs] + [sg[1] for sg in segs]
        oivs = []
        for _ in range(rng.choice([1, 5, 20])):
            a = max(0, min(n_out, rng.choice(opts + [rng.randint(0, n_out)]) + rng.choice([0, -1, 1, -5, 5])))
            oivs.append([a, min(n_out, a + rng.choice([0, 1, 3, 100, n_out]))])
        maps.append({"cert": i, "segments": [list(sg) for sg in segs], "lifts": lifts,
                     "origin": {"intervals": oivs, "parts": [[list(x) for x in parts] for parts in CE.origin(segs, oivs)]}})
    cases["maps"] = maps


def history_cases(rng, S, cases, letters, hx):
    """SPEC 3.1 §10.4: verifiable histories made through the service layer with a fixed clock (random
    edits, long insertions by reference, branches and merges, commits that keep the sequence, views
    and assembly members), lifted from root to head, then changed field by field (some resealed so
    that only the certification is wrong). Every case carries the reference's verdict, message,
    summary and lifts."""
    import itertools
    import shutil
    import tempfile
    import types
    from gl1seq import alphabet as A
    from gl1seq import certify as CE
    from gl1seq import repo as RP
    from gl1seq import splice as SP
    from gl1seq.api import Service
    from gl1seq.history import lift_history, verify_history
    from gl1seq.repo import commit_id, meta_digest

    S = min(S, 4)
    out = []
    clock = itertools.count(1761264000 + 60 * rng.randrange(10 ** 6), 60)
    saved = RP._time
    RP._time = types.SimpleNamespace(time=lambda: next(clock))

    def run(f):
        try:
            return True, None, None, f()
        except Exception as e:  # noqa: BLE001 - every refusal counts
            return False, str(e), type(e).__name__, None

    def plain(prof, n):
        return "".join(letters(prof, n).split())

    def alphabet(prof):
        return {A.DNA: "ACGT", A.RNA: "ACGU", A.PROTEIN: "ACDEFGHIKLMNPQRSTVWY"}[prof]

    def reseal(b):
        prev = None
        for e in b["entries"]:
            if prev is not None:
                if e["parents"]:
                    e["parents"][0] = hx(prev)
                else:
                    e["parents"] = [hx(prev)]
            f = lambda x: bytes.fromhex(x[2:])
            prev = commit_id(f(e["tree"]), [f(x) for x in e["parents"]], f(e["author"]), int(e["time"]), meta_digest(e["meta"]))
            e["commit"] = hx(prev)
        if prev is not None:
            b["head"] = hx(prev)

    try:
        for hi in range(3 * S):
            d = tempfile.mkdtemp()
            try:
                svc = Service(os.path.join(d, "h.gsq"))
                prof = rng.choice([A.DNA, A.DNA, A.DNA, A.RNA, A.PROTEIN])
                pname = A.get_profile(prof).name
                view = rng.random() < 0.3
                n0 = rng.randint(20000, 80000)
                if view:                            # a soft-masked sequence: its commits name a view
                    text = plain(prof, n0)
                    text = text[:100] + text[100:400].lower() + text[400:]
                    svc.add(sequence=text, profile=pname, message="root", branch="main")
                    ref, member, others = "main", None, []
                else:
                    names = ["chr%s" % c for c in "ABC"[:rng.randint(1, 3)]]
                    fa = os.path.join(d, "h.fa")
                    with open(fa, "w") as f:
                        for nm in names:
                            f.write(">%s\n%s\n" % (nm, plain(prof, n0 if nm == names[0] else rng.randint(5000, 20000))))
                    svc.add(fasta_path=fa, profile=pname, message="root", branch="main")
                    member, others = names[0], names[1:]
                    ref = "main:" + member
                n_cur = n0
                positions = []
                skipped = [0]

                def edits(n):
                    es, p = [], 0
                    for _ in range(rng.randint(1, 3)):
                        p = rng.randint(p, max(p, n - 1))
                        k = rng.randrange(6)
                        if k == 0:
                            e = {"pos": p, "del": 1, "ins": rng.choice(alphabet(prof))}
                        elif k == 1:
                            e = {"pos": p, "del": min(n - p, rng.randint(1, 60))}
                        elif k == 2:
                            e = {"pos": p, "ins": "".join(rng.choice(alphabet(prof)) for _ in range(rng.randint(1, 200)))}
                        elif k == 3:                # long: inserted by reference
                            e = {"pos": p, "ins": plain(prof, rng.randint(4100, 6000))}
                        elif k == 4:
                            e = {"pos": p, "del": min(n - p, rng.randint(1, 30)), "ins": "".join(rng.choice(alphabet(prof)) for _ in range(5))}
                        else:
                            e = {"pos": p, "del": min(n - p, 1)}
                        es.append(e)
                        positions.append(p)
                        p = p + e.get("del", 0) + 1
                        if p >= n:
                            break
                    return es

                for oi in range(rng.randint(2, 6)):
                    k = rng.randrange(10)
                    try:
                        if k <= 4:
                            r = svc.edit(ref, edits(n_cur), message="edit %d" % oi, branch="main", meta={"agent": "a%d" % oi})
                        elif k == 5 and others:
                            svc.edit("main:" + rng.choice(others), edits(5000), message="other member", branch="main")
                        elif k in (6, 9):           # a branch, an edit on each side, a merge (certified by a certificate)
                            side = "side%d" % oi
                            svc.branch(side, "main")
                            sref = side + (":" + member if member else "")
                            svc.edit(sref, [{"pos": rng.randint(0, n_cur // 3), "del": rng.randint(1, 40)}], message="side edit", branch=side)
                            p2 = rng.randint(2 * n_cur // 3, n_cur - 1)
                            here = svc.get(ref, p2, p2 + 1)["sequence"].upper()
                            alt = next(c for c in alphabet(prof) if c != here)
                            svc.edit(ref, [{"pos": p2, "del": 1, "ins": alt}], message="main edit", branch="main")
                            svc.merge("main", side, message="merge " + side, branch="main")
                        elif k == 7:                # a commit that keeps every sequence
                            head = svc.branch("main")["commit"]
                            svc.commit(hx(svc.repo.tree_of(bytes.fromhex(head[2:]))), "keep", branch="main")
                        elif k == 8 and rng.random() < 0.3:   # the whole sequence replaced
                            svc.edit(ref, [{"pos": 0, "del": n_cur, "ins": plain(prof, rng.randint(100, 3000))}], message="replace",
                                     branch="main")
                        else:
                            svc.edit(ref, edits(n_cur), message="edit %d" % oi, branch="main")
                    except Exception:      # noqa: BLE001 - a merge conflict or an edit that changes nothing: skip it
                        skipped[0] += 1
                    try:
                        n_cur = svc.get(ref, 0, 1)["n"]
                    except Exception:      # noqa: BLE001
                        pass
                h = json.loads(json.dumps(svc.history(ref)))
                root = h["entries"][0]["sequence"]
                n_root = svc.repo.seq_info(bytes.fromhex(root[2:]))["n"]
                # a letters-only certificate of a changed sequence (for one mutation)
                letters_cert = None
                ch = [j for j, e in enumerate(h["entries"]) if "certificate" in e]
                if ch:
                    sid = bytes.fromhex(h["entries"][ch[0]]["sequence"][2:])
                    letters_cert = CE.certify(svc.repo.get, [SP.Lit(svc.repo.codes(sid))], svc.repo.seq_tree(sid))
                svc.repo.close()
            finally:
                shutil.rmtree(d, ignore_errors=True)

            def lifts_of(b):
                res = []
                pts = [0, n_root] + positions
                for _ in range(3):
                    ivs = []
                    for _ in range(rng.choice([1, 4, 12])):
                        a = max(0, min(n_root, rng.choice(pts + [rng.randint(0, n_root)]) + rng.choice([0, -2, 2, -50, 50])))
                        ivs.append([a, min(n_root, a + rng.choice([0, 1, 5, 100, 5000]))])
                    item = {"intervals": ivs}
                    for strict, key in ((True, "strict"), (False, "loose")):
                        ok, err, et, r = run(lambda: lift_history(json.loads(json.dumps(b)), ivs, strict))
                        item[key] = r["lifted"] if ok else None
                        item[key + "_error"] = err
                    res.append(item)
                return res

            def add(name, b, trusted=None, lifts=False):
                ok, err, et, s = run(lambda: verify_history(json.loads(json.dumps(b)), trusted))
                out.append({"name": name, "bundle": b, "trusted_root": trusted, "ok": ok, "error": err, "error_type": et,
                            "summary": s, "lifts": lifts_of(b) if ok and lifts else []})

            add("history[%d]" % hi, h, rng.choice([root, None]), lifts=True)
            changes = [j for j, e in enumerate(h["entries"]) if j and e["sequence"] != h["entries"][j - 1]["sequence"]]
            for _ in range(8 * S):
                b = json.loads(json.dumps(h))
                es = b["entries"]
                j = rng.randrange(1, len(es)) if len(es) > 1 else 0
                c = rng.choice(changes) if changes else j
                k = rng.randrange(19)
                trusted = None
                if k == 0:
                    es[j]["meta"]["agent"] = "mallory"
                elif k == 1 and len(es) > 2:
                    del es[rng.randrange(1, len(es) - 1)]
                elif k == 2 and changes:
                    es[c].pop("certificate", None)
                    es[c].pop("certified_receipt", None)
                elif k == 3 and changes:
                    r = es[c].get("certified_receipt")
                    if r is not None:
                        r.pop("input_certificates", None)
                elif k == 4 and len(es) > 1:
                    es[j]["sequence"] = es[j - 1]["sequence"]
                elif k == 5 and changes:
                    cert = es[c]["certified_receipt"]["certificate"] if "certified_receipt" in es[c] else es[c].get("certificate")
                    if cert and cert["leaves"]:
                        x = bytearray.fromhex(cert["leaves"][0][2:])
                        x[rng.randrange(len(x))] ^= 1 << rng.randrange(8)
                        cert["leaves"][0] = hx(x)
                elif k == 6 and changes and isinstance(es[c]["meta"], dict) and "edit_script" in es[c]["meta"]:
                    sc = es[c]["meta"]["edit_script"]
                    w = rng.randrange(4)
                    if w == 0:
                        sc["base"] = es[c]["sequence"]
                    elif w == 1:
                        sc["delta"] = hx(rng.randbytes(32))
                    elif w == 2:
                        sc["member"] = "x"
                    else:
                        del es[c]["meta"]["edit_script"]
                    reseal(b)
                elif k == 7:
                    b["member"] = rng.choice(["x", None, 5, member])
                elif k == 8:
                    es[0]["time"] = rng.choice([str(es[0]["time"]), -1, 2 ** 64, 1.5, True, "1e3"])
                elif k == 9:
                    f = rng.choice(["commit", "tree", "sequence", "author"])
                    v0 = es[j][f]
                    es[j][f] = rng.choice(["0x" + v0[2:].upper(), v0[2:], "0X" + v0[2:], v0 + "0", v0[:-2], v0[:12] + " " + v0[13:]])
                elif k == 10:
                    trusted = hx(rng.randbytes(32))
                elif k == 11 and len(changes) >= 2:
                    a_, b_ = rng.sample(changes, 2)
                    for f in ("certificate", "certified_receipt"):
                        es[a_][f], es[b_][f] = es[b_].get(f), es[a_].get(f)
                        for e_ in (es[a_], es[b_]):
                            if e_[f] is None:
                                del e_[f]
                elif k == 12:
                    w = rng.randrange(4)
                    if w == 0:
                        b["kind"] = "splice"
                    elif w == 1:
                        b["gsq"] = rng.choice([2, 3.0, "3"])
                    elif w == 2:
                        b["entries"] = rng.choice([[], {}, None, "x"])
                    else:
                        es[j] = rng.choice([[], "x", 5])
                elif k == 13 and "member_proof" in es[j]:
                    mp = es[j]["member_proof"]
                    w = rng.randrange(4)
                    if w == 0:
                        mp["rkind"] = rng.choice([2, True, 1.0, "1"])
                    elif w == 1:
                        x = bytearray.fromhex(mp["page"][2:])
                        x[rng.randrange(len(x))] ^= 1 << rng.randrange(8)
                        mp["page"] = hx(x)
                    elif w == 2:
                        mp.pop(rng.choice(["page", "nodes", "index", "count", "top"]))
                    else:
                        mp["index"] = rng.choice([mp["index"] + 1, -1, True, "0"])
                elif k == 14 and changes and "certified_receipt" in es[c]:
                    es[c]["certified_receipt"]["op"] = rng.choice(["slice", "concat", None])
                elif k == 15:
                    w = rng.randrange(4)
                    if w == 0:
                        b["head"] = es[0]["commit"]
                    elif w == 1:
                        b["root_sequence"] = es[-1]["sequence"]
                    elif w == 2:
                        b.pop("head", None)
                        b.pop("root_sequence", None)
                    else:
                        b["head"] = None
                elif k == 16 and letters_cert is not None and changes:
                    cj = [x for x in changes if "certificate" in es[x]]
                    if cj:
                        es[cj[0]]["certificate"] = letters_cert
                elif k == 17 and "view" in es[0]:
                    ly = es[0]["view"]["layers"]
                    if ly:
                        ly[0][0] = rng.choice([str(ly[0][0]), 256, -1, True])
                    else:
                        es[0]["view"]["layers"] = [[4]]
                elif k == 18 and len(es) > 2:
                    del es[rng.randrange(1, len(es) - 1)]
                    reseal(b)
                add("history[%d] mutation %d" % (hi, k), b, trusted)
    finally:
        RP._time = saved
    cases["histories"] = out


def json_text_cases(rng, S, cases):
    """gl1seq.certify.loads on texts made from documents and mutated: repeated keys, numbers with a
    fraction or exponent, NaN, a byte-order mark, invalid UTF-8, and syntax errors of every kind.
    The reference's verdict and message (with its positions)."""
    from gl1seq import certify as CE
    seeds = [cases["certificates"][0]["certificate"], cases["cert_receipts"][0]["bundle"]] if cases.get("certificates") else []
    if cases.get("histories"):
        seeds.append(cases["histories"][0]["bundle"])
    seeds.append({"a": [1, -0, 18446744073709551616, "\u00e9\u20ac\U0001F600", {"b": None, "c": True}], "d": "x\ny"})
    out = []
    for i in range(80 * S):
        base = rng.choice(seeds)
        text = json.dumps(base, ensure_ascii=rng.random() < 0.5, indent=rng.choice([None, None, 1]))
        if len(text) > 4000:                      # keep each case small: a piece of the document
            cut = rng.randrange(0, len(text) - 2000)
            text = text[:cut][-1000:] + text[cut:cut + 1000] if rng.random() < 0.3 else text[:2000]
        b = text.encode("utf-8")
        wrapped = False
        for _ in range(rng.randint(1, 2)):
            k = rng.randrange(14)
            if k == 9 and wrapped:                # one deep wrap per text: nesting stays within 1,000 levels
                k = 8
            wrapped = wrapped or k == 9
            pos = rng.randrange(len(b) + 1)
            if k == 0:
                b = b[:pos] + rng.choice([b",", b"}", b"]", b":", b"\"", b"\\", b" ", b"\n", b"{", b"["]) + b[pos:]
            elif k == 1 and b:
                b = b[:pos] + b[pos + 1:]
            elif k == 2:
                b = b[:pos] + rng.choice([b"1.5", b"1e3", b"-0.0", b"2E-1", b"1.", b"-", b"01"]) + b[pos:]
            elif k == 3:
                b = b[:pos] + rng.choice([b"NaN", b"Infinity", b"-Infinity", b"nul", b"tru", b"fals"]) + b[pos:]
            elif k == 4:
                b = b"\xef\xbb\xbf" + b
            elif k == 5:
                b = b[:pos] + rng.choice([b"\xff", b"\xc3", b"\xe2\x82", b"\xed\xa0\x80", b"\xf0\x90\x80", b"\xc0\x80", b"\xf5"]) + b[pos:]
            elif k == 6:
                b = b"{\"k\": 1, \"k\": 2, \"v\": " + b + b"}"
            elif k == 7:
                b = b[:pos] + rng.choice([b"\"\\x\"", b"\"\\u12\"", b"\"\\ud800\"", b"\"\x01\"", b"\"abc"]) + b[pos:]
            elif k == 8:
                b = b + rng.choice([b" x", b"\n\n]", b"  "])
            elif k == 9:
                depth = rng.choice([10, 60, 500, 900])   # within the port's limit of 1,000 levels (any limit >= 64 conforms)
                b = b"[" * depth + b + b"]" * depth
            elif k == 10:
                b = b"[" + b"9" * rng.choice([4300, 4301]) + b"]"
            elif k == 11:
                b = b.replace(b", ", b",", 1).replace(b"[", b"[ ,", 1) if rng.random() < 0.5 else b.replace(b"]", b",]", 1)
            elif k == 12:
                b = b.replace(b"}", b",}", 1)
        def lone(x):                              # a string holding an unpaired surrogate
            todo = [x]
            while todo:
                y = todo.pop()
                if isinstance(y, str) and any(0xD800 <= ord(ch) <= 0xDFFF for ch in y):
                    return True
                if isinstance(y, list):
                    todo.extend(y)
                elif isinstance(y, dict):
                    todo.extend(y.keys())
                    todo.extend(y.values())
            return False
        ok, err, val = True, None, None
        try:
            v = CE.loads(bytes(b))
            try:
                val = None if lone(v) else json.dumps(v)   # a lone surrogate: compare the verdict only
            except RecursionError:                # too deep for json.dumps: the verdict only
                val = None
        except CE.CertError as e:
            ok, err = False, str(e)
        out.append({"hex": "0x" + bytes(b).hex(), "ok": ok, "error": err, "value": val})
    cases["json_texts"] = out


if __name__ == "__main__":
    main()
