"""B12: sizes of range proofs and splice certificates, binary and JSON, on human chr21.

The reviewer of v3.0 noted that `proof_size()` counts object payload bytes while the JSON
interface carries them as hexadecimal strings, about twice as large. This benchmark reports the
three numbers side by side for every artifact: object bytes, the binary encoding (SPEC §6.1) and
compact JSON. It also measures splice certificates (SPEC §9.1) for typical edits, slices,
concatenations and rearrangements of chr21, with generation and verification times.

Run: GSQ_DATA=... python3 -I b12_formats.py   (~3 min)
"""
import json
import os
import random
import statistics
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, Timer, read_one, save  # noqa: E402

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import splice as S  # noqa: E402


def jbytes(obj) -> int:
    return len(json.dumps(obj, separators=(",", ":")).encode())


def summarize(rows):
    keys = rows[0].keys()
    out = {}
    for k in keys:
        vals = [r[k] for r in rows]
        if isinstance(vals[0], (int, float)):
            out[k] = {"mean": statistics.fmean(vals), "max": max(vals)}
    return out


def main():
    rng = random.Random(12)
    _, name, seq = read_one(CHR21)
    codes, _ = normalize(seq, DNA)
    with Timer() as tb:
        t = build(codes, DNA)
    T = S.Tree.of(t)
    store = dict(t.objects)
    n = len(codes)
    nonN = [i for i in range(0, n, 997) if codes[i] != 15]
    res = {"sequence": name, "n": n, "leaves": len(t.leaves), "depth": t.depth, "build_s": tb.s,
           "range_proofs": {}, "certificates": {}}
    # ---------------------------------------------------------------- range proofs
    for width, count in [(1, 200), (1000, 200), (10000, 100), (100000, 50), (1000000, 20)]:
        rows = []
        for _ in range(count):
            a = rng.choice(nonN)
            a = min(a, n - width)
            p = P.prove(t, a, a + width)
            b = BIN.encode_proof(p)
            assert BIN.decode_proof(b)["nodes"] == p["nodes"]
            with Timer() as tv:
                P.verify(BIN.decode_proof(b))
            rows.append({"object_bytes": P.proof_size(p), "binary_bytes": len(b), "json_bytes": jbytes(p),
                         "objects": len(p["nodes"]) + len(p["leaves"]), "verify_ms": 1e3 * tv.s})
        res["range_proofs"][str(width)] = summarize(rows)
        r = res["range_proofs"][str(width)]
        print("range %8d: objects %.0f B, binary %.0f B, JSON %.0f B (x%.2f), verify %.2f ms" % (
            width, r["object_bytes"]["mean"], r["binary_bytes"]["mean"], r["json_bytes"]["mean"],
            r["json_bytes"]["mean"] / r["binary_bytes"]["mean"], r["verify_ms"]["mean"]), flush=True)
    # ---------------------------------------------------------------- certificates
    _, _, seq22 = read_one(CHR22)
    c22, _ = normalize(seq22, DNA)
    t22 = build(c22, DNA)
    store.update(t22.objects)
    T22 = S.Tree.of(t22)

    def pos():
        return rng.choice(nonN)

    def alt(p):
        return bytes([rng.choice([c for c in (1, 2, 4, 8) if c != codes[p]])])

    def rnd(k):
        return bytes(rng.choice((1, 2, 4, 8)) for _ in range(k))

    cases = {
        "snv": lambda: S.edit_pieces(T, [(p, 1, alt(p)) for p in [pos()]]),
        "indel_20bp": lambda: S.edit_pieces(T, [(pos(), 20, b"")] if rng.random() < 0.5 else [(pos(), 0, rnd(20))]),
        "insertion_1kb": lambda: S.edit_pieces(T, [(pos(), 0, rnd(1000))]),
        "ten_scattered_snvs": lambda: S.edit_pieces(T, sorted({(p, 1, alt(p)) for p in (pos() for _ in range(10))})),
        "slice_50kb": lambda: (lambda a: [S.Ref(T, a, a + 50000)])(min(pos(), n - 50000)),
        "slice_5mb": lambda: (lambda a: [S.Ref(T, a, a + 5000000)])(min(pos(), n - 5000000)),
        "concat_chr21_chr22": lambda: [S.Ref(T, 0, n), S.Ref(T22, 0, T22.n)],
        "translocation_1mb": lambda: (lambda a, b: [S.Ref(T, 0, a), S.Ref(T, b, b + 1000000), S.Ref(T, a, b),
                                                     S.Ref(T, b + 1000000, n)])(*sorted(rng.sample(range(10_000_000, n - 2_000_000, 1000), 2))),
        "inversion_free_duplication_100kb": lambda: (lambda a: [S.Ref(T, 0, a + 100000), S.Ref(T, a, n)])(min(pos(), n - 200000)),
    }
    for name_, make in cases.items():
        rows = []
        reps = 3 if name_ == "concat_chr21_chr22" else 12
        for _ in range(reps):
            pieces = make()
            with Timer() as ts:
                r = S.splice(store.get, pieces, DNA)
            with Timer() as tc:
                cert = C.certify(store.get, pieces, r.tree, r.objects)
            b = BIN.encode_certificate(cert)
            bc = BIN.encode_certificate_compact(cert)
            with Timer() as tv:
                summ = C.verify_certificate(BIN.decode(bc))
            rows.append({"pieces": len(pieces), "new_objects": len(r.objects), "objects_read": r.stats["objects_read"],
                         "object_bytes": summ["bytes"], "binary_bytes": len(b), "compact_bytes": len(bc), "json_bytes": jbytes(cert),
                         "cert_objects": summ["nodes"] + summ["leaves"], "symbols_compared": summ["symbols_compared"], "walk_steps": summ["steps"],
                         "splice_ms": 1e3 * ts.s, "certify_ms": 1e3 * tc.s, "verify_ms": 1e3 * tv.s})
        res["certificates"][name_] = summarize(rows)
        r = res["certificates"][name_]
        print("%-34s new objs %4.1f  cert %6.0f B compact, %6.0f B binary, %6.0f B JSON, verify %.1f ms, splice %.1f ms" % (
            name_, r["new_objects"]["mean"], r["compact_bytes"]["mean"], r["binary_bytes"]["mean"], r["json_bytes"]["mean"],
            r["verify_ms"]["mean"], r["splice_ms"]["mean"]), flush=True)
    save("b12_formats", res)


if __name__ == "__main__":
    main()
