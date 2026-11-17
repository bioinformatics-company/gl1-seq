"""Generate the normative conformance vectors (tests/vectors/core_vectors.json).

Any implementation of gl1-seq v3 (Python, EVM, Rust, Go, ...) must reproduce every value.
The generator is deterministic (fixed seeds)."""
import json
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A
from gl1seq import leafcodec as LC
from gl1seq import proof as P
from gl1seq import segment as S
from gl1seq import tree as T
from gl1seq.hashing import keccak256, mix64

rng = random.Random(3)


def hx(b):
    return "0x" + bytes(b).hex()


def rand_str(alpha, n, weights=None):
    return "".join(rng.choices(alpha, weights=weights, k=n))


def stream(seed, n):
    """n bytes of K(b"gl1-seq vectors" | u64(seed) | u64(j)), j = 0, 1, 2, ... (see make_extra_vectors.py)"""
    out, j = bytearray(), 0
    while len(out) < n:
        out += keccak256(b"gl1-seq vectors" + seed.to_bytes(8, "big") + j.to_bytes(8, "big"))
        j += 1
    return bytes(out[:n])


def recipe(pieces):
    """Letters of a recipe: ["rnd", seed, alphabet, n], ["lit", letters] or ["rep", letter, n] pieces."""
    out = []
    for p in pieces:
        if p[0] == "rnd":
            out.append("".join(p[2][b % len(p[2])] for b in stream(p[1], p[3])))
        elif p[0] == "lit":
            out.append(p[1])
        else:
            out.append(p[1] * p[2])
    return "".join(out)


def main():
    out = {"spec": "gl1-seq v3.0", "hash": "keccak256", "note": "all integers big-endian"}
    out["keccak256"] = [{"in": hx(m), "out": hx(keccak256(m))} for m in
                        (b"", b"abc", b"gl1seq", bytes(range(200)))]
    out["mix64"] = [{"in": str(x), "out": str(mix64(x))} for x in
                    (0, 1, 12345, 2 ** 63, 2 ** 64 - 1, 0x0123456789ABCDEF)]
    out["seeds"] = {"anchor/nuc": str(S.SEG["nuc"].sigma), "anchor/aa": str(S.SEG["aa"].sigma),
                    "anchor/byte": str(S.SEG["byte"].sigma), "group": str(S.G_SIGMA)}
    norm = []
    for prof, txt in ((A.DNA, "acgtNNNNrykm\nACGT  -"), (A.RNA, "ACGUacgu"), (A.PROTEIN, "mkwv tfis*X"),
                      (A.TEXT, "Hello-World:1")):
        codes, mask = A.normalize(txt, prof)
        norm.append({"profile": prof, "in": txt, "codes": hx(codes), "mask": mask})
    bad = [(A.DNA, "ACGTſ"), (A.DNA, "ACXT"), (A.PROTEIN, "MK1"), (A.DNA, "AC\x0bGT")]
    out["normalize"] = {"valid": norm, "invalid": [{"profile": p, "in": t} for p, t in bad]}

    leaves = []
    cases = [
        (A.DNA, ""), (A.DNA, "A"), (A.DNA, "ACGT"), (A.DNA, "ACGTACGT"), (A.DNA, "ACGTN"),
        (A.DNA, rand_str("ACGT", 1000)), (A.DNA, rand_str("ACGT", 997) + "NNN"),
        (A.DNA, rand_str("ACGTN-RY", 500)), (A.DNA, "N" * 1024),
        (A.PROTEIN, "MKWVTFISLLFLFSSAYS"), (A.PROTEIN, rand_str(A.AA_LETTERS, 777)),
        (A.TEXT, "gl1-seq/v3:hello"),
    ]
    for prof, txt in cases:
        codes, _ = A.normalize(txt, prof)
        fam = A.get_profile(prof).family
        leaf = LC.encode_leaf(fam, codes)
        leaves.append({"profile": prof, "codes": hx(codes), "leaf": hx(leaf), "leaf_hash": hx(LC.leaf_hash(leaf)),
                       "valid_last": S.leaf_is_valid(codes, fam, True),
                       "valid_nonlast": S.leaf_is_valid(codes, fam, False)})
    out["leaves"] = leaves

    # non-canonical leaves every decoder must reject
    acgt = A.normalize("ACGT" * 10, A.DNA)[0]
    rej = [
        bytes([LC.TAG_N4]) + len(acgt).to_bytes(4, "big") + LC._pack4(acgt),         # wrong form
        LC.encode_leaf("nuc", A.normalize("ACG", A.DNA)[0])[:-1] + b"\x07",           # padding bits
        bytes([LC.TAG_P5]) + (2).to_bytes(4, "big") + bytes([0xFF, 0xC0]),             # code 31 invalid
        bytes([LC.TAG_B8]) + (1).to_bytes(4, "big") + b" ",                            # space not allowed
        bytes([0x09]) + (0).to_bytes(4, "big"),                                        # unknown tag
    ]
    # N2R: the 2-bit placeholders under an exception run must be 00; runs must be maximal
    nnn = A.normalize("ACGT" * 100 + "NNNN" + "ACGT" * 100, A.DNA)[0]
    good = LC.encode_leaf("nuc", nnn)
    assert good[0] == LC.TAG_N2R
    tl = (len(nnn) + 3) // 4
    track = bytearray(good[7:7 + tl])
    track[100] |= 0x40                                     # symbol 400 (first N): placeholder set to C
    rej.append(good[:7] + bytes(track) + good[7 + tl:])
    runs2 = (400).to_bytes(2, "big") + (2).to_bytes(2, "big") + bytes([15]) + \
        (402).to_bytes(2, "big") + (2).to_bytes(2, "big") + bytes([15])        # the N run split in two
    rej.append(good[:5] + (2).to_bytes(2, "big") + good[7:7 + tl] + runs2)
    # an anchor before the last symbol makes a leaf an invalid segment, but its encoding must still
    # be checked to the end (inline delta insertions are canonical leaves that need not be segments):
    # N4 where N2R is required, a P5 code 31 and a B8 byte 0x7F, each after an internal anchor
    r2 = random.Random(11)

    def with_inner_anchor(fam, alphabet, n):
        p = S.SEG[fam]
        while True:
            codes = bytes(r2.choice(alphabet) for _ in range(n))
            if any(p.lmin - 1 <= a < n - 2 for a in S.anchors_py(codes, p)):
                return codes
    c4 = with_inner_anchor("nuc", (1, 2, 4, 8), 3000)
    rej.append(bytes([LC.TAG_N4]) + len(c4).to_bytes(4, "big") + LC._pack4(c4))
    c5 = bytearray(with_inner_anchor("aa", range(1, 21), 4000))
    c5[-1] = 31
    rej.append(bytes([LC.TAG_P5]) + len(c5).to_bytes(4, "big") + LC._pack5(bytes(c5)))
    c8 = bytearray(with_inner_anchor("byte", range(33, 127), 3000))
    c8[-1] = 0x7F
    rej.append(bytes([LC.TAG_B8]) + len(c8).to_bytes(4, "big") + bytes(c8))
    # one symbol longer than the family's Lmax, every other rule kept: no tree can hold such a leaf
    rej.append(LC.encode_leaf("nuc", A.normalize("NR" * 8192 + "N", A.DNA)[0]))       # N4, L = 16,385
    rej.append(LC.encode_leaf("aa", A.normalize("A" * 8193, A.PROTEIN)[0]))            # P5, L = 8,193
    rej.append(LC.encode_leaf("byte", A.normalize("A" * 16385, A.TEXT)[0]))           # B8, L = 16,385
    for x in rej:
        try:
            LC.decode_leaf(x)
        except LC.LeafError:
            pass
        else:
            raise AssertionError("the reference decoder accepted a leaf the vectors reject")
    out["reject_leaves"] = [hx(x) for x in rej]

    seqs = []
    # long inputs are recipes (letters are not listed); shorter ones list their codes
    long_inputs = {(A.DNA, 150000): [["rnd", 150, "ACGT", 50000], ["rep", "N", 20000], ["rnd", 151, "ACGT", 80000]],
                   (A.TEXT, 40000): [["rnd", 40, "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_.", 40000]]}
    for prof, n in ((A.DNA, 0), (A.DNA, 10), (A.DNA, 6000), (A.DNA, 150000), (A.PROTEIN, 9000), (A.TEXT, 40000)):
        pieces = long_inputs.get((prof, n))
        if pieces:
            txt = recipe(pieces)
        elif prof == A.DNA:
            txt = rand_str("ACGT", n)
        elif prof == A.PROTEIN:
            txt = rand_str(A.AA_LETTERS[1:21], n)
        else:
            txt = rand_str("ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_.", n)
        codes, _ = A.normalize(txt, prof)
        t = T.build(codes, prof)
        nodes = [hx(t.objects[h]) for lvl in t.levels[1:] for h, _ in lvl]
        pr = P.prove(t, n // 3, min(n, n // 3 + 50))
        nodes_path, leaf, off = P.path_proof(t, n // 2) if n else ([], t.objects[t.top], 0)
        seqs.append({"profile": prof, "n": n, "codes_keccak": hx(keccak256(codes)), "cuts": t.cuts,
                     "leaf_hashes": [hx(h) for h, _ in t.leaves], "nodes": nodes, "top": hx(t.top),
                     "id": hx(t.id), "depth": t.depth, "range_proof": pr,
                     "path_proof": {"pos": n // 2, "nodes": [hx(x) for x in nodes_path], "leaf": hx(leaf),
                                    "leaf_offset": off,
                                    "symbol": (codes[n // 2] if n else None)},
                     "codes": hx(codes) if n <= 10000 else None, "pieces": pieces})
    out["sequences"] = seqs
    path = os.path.join(os.path.dirname(__file__), "vectors", "core_vectors.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", path, os.path.getsize(path), "bytes")


if __name__ == "__main__":
    main()
