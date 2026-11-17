"""Decoder fuzz fixture for the JavaScript port.

Strict decoders are where implementations must agree exactly: a byte string one accepts and
another rejects would let a proof verify in one language and fail in the other. This script
mutates valid leaves, nodes, pages, soft-mask records, delta records and varints (bit flips,
byte changes, truncation, extension, length fields off by one, swapped tags) and stores each
mutant with the Python reference's verdict: rejected, or accepted with what it decodes to.
Metadata JSON texts (hand-picked edge cases, then random metadata as typed and mutated, as
strings and as UTF-8 bytes with byte-level damage) are stored the same way, with the verdict of
the reference's metadata reader: canonical_json(parse_metadata_json(text)) (SPEC §10.1).

    python3 ports/js/fixtures/make_fuzz.py           # rewrite fuzz_expected.json
    python3 ports/js/fixtures/make_fuzz.py --check   # compare with the stored file
"""
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, ROOT)

from gl1seq import delta as DL            # noqa: E402
from gl1seq import leafcodec as LC        # noqa: E402
from gl1seq import records as RC          # noqa: E402
from gl1seq import repo as RP             # noqa: E402
from gl1seq import tree as T              # noqa: E402

SEED = 9000

# JSON texts for SPEC §10.1 that JSON.parse alone would judge differently from the reference's
# reader: integral floats, the ±(2^53 - 1) bounds, escaped and raw surrogates (paired, lone, and
# an escaped half next to a raw half), control characters, non-ASCII keys, repeated keys (also
# through escapes and in nested objects), byte-order marks, comments, nesting around 32 deep
FIXED_META = [
    "0", "-0", "7", "-12", "1.0", "-0.0", "1e2", "1E2", "1e-2", "1.5", "[1.0]", '{"a": 1.0}', '{"a": "1.0"}',
    '{"a": "1e2", "b": -0}', "9007199254740991", "-9007199254740991", "9007199254740992", "-9007199254740992",
    "12345678901234567890123", "1e400", "-1e400", "NaN", "Infinity", "-Infinity", "null", "true", "false",
    "[]", "{}", '""', "", " ", "[1,]", '{"a":1}x', "01", "-", "+1", ".5", "1.", "0x10",
    '{"a":1,"a":2}', '{"b":1,"a":2,"A":3,"_":4,"~":5}', ' { "a" : [ 1 , 2 ] , "b" : { } } ',
    '{"__proto__": 1}', '{"__proto__": {"x": [true]}}', '{"constructor": null}',
    '"\\ud83e\\uddec DNA"', '"\\ud800"', '"\\udc00"', '"\\ud800\\ud800"', '"\\udc00\\ud800"', '"x\\ud83e"',
    '"a\\u0000b"', '"\\u007f"', '"\\u001f"', '"\\/"', '"tab\\there"', '"tab\there"', '"line\nbreak"',
    '"café"', '"日本"', '"\U0001f9ec"', '{"café": 1}', '{"caf\\u00e9": 1}',
    '{"\\u0000": 1}', '{"\\u007f": 1}', '"  "', '"\x7f"',
    '"\\ud83e' + "\udc00" + '"', '"' + "\ud83e" + '\\udc00"', '"' + "\udc00" + '"', '"' + "\ud83e" + '"',
    "[" * 40 + "]" * 40, '{"a":' * 30 + "1" + "}" * 30,
    "[" * 31 + "]" * 31, "[" * 32 + "]" * 32, "[" * 33 + "]" * 33, '{"a":' * 32 + "1" + "}" * 32,
    '{"a":' * 33 + "1" + "}" * 33, '{"a":' + "[" * 31 + "]" * 31 + "}", '{"a":' + "[" * 32 + "]" * 32 + "}",
    '{"\\u0041": 1, "A": 2}', '{"a": {"b": 1, "b": 1}}', '[{"a": 1}, {"a": 1}]', '{"a": "a", "b": "a"}',
    '{"a": {"a": {"a": 1}}}', '{"x": [{"k": 1, "k": 2}]}', '{"__proto__": 1, "__proto__": 2}',
    "\ufeff{}", "\ufeff", '["\ufeff"]', "[1] // c", "/* c */ [1]", "['a']", "[00]", "[-01]", "[1.]",
    "[1,2,]", '{"a":1,,"b":2}', "[1e2]", "[1E+2]", "[-0.0]", "[-0]", "[0.0]", "[1.5e3]",
]



def meta_texts(rng):
    def value(depth):
        r = rng.random()
        if depth >= 3 or r < 0.45:
            return rng.choice([None, True, False, 0, -1, 42, 2 ** 53 - 1, -(2 ** 53 - 1), "", "a", "x y",
                               "café", "日本", "\U0001f9ec", 'q"b\\s', "t\tn\nc\x01d\x7f", "1.5", "e5", "/"])
        if r < 0.7:
            return [value(depth + 1) for _ in range(rng.randint(0, 3))]
        keys = ["a", "b", "aa", "A", "Z", "_", "~", "a b", "0", "\x00", "\x7f", "message", "n"]
        return {rng.choice(keys): value(depth + 1) for _ in range(rng.randint(0, 4))}

    def mutate(text):
        i = rng.randrange(len(text) + 1)
        r = rng.random()
        digits = [k for k, ch in enumerate(text) if ch.isdigit()]
        if r < 0.15 and digits:
            k = rng.choice(digits) + 1
            return text[:k] + rng.choice([".0", ".5", "e1", "E+0", "e-3", "0", "00000000000000000"]) + text[k:]
        if r < 0.25:
            return text[:i] + rng.choice(["9007199254740992", "-9007199254740991", "1.0", "-0", "1e2"]) + text[i:]
        if r < 0.4:
            return text[:i] + rng.choice(["\\ud800", "\\udc00", "\\ud83e\\uddec", "\\u00e9", "é", "\\u0000",
                                          '\\"', "\ud800", "\udc00"]) + text[i:]
        if r < 0.55 and text:
            k = rng.randrange(len(text))
            return text[:k] + text[k + 1:]
        if r < 0.7 and text:
            k = rng.randrange(len(text))
            return text[:k] + text[k] + text[k:]
        if r < 0.85:
            return text[:i] + rng.choice([",", "]", "}", ":", '"', " ", "\t", "\n", "\x00"]) + text[i:]
        return text[:i] + rng.choice(["true", "null", "NaN", "Infinity", "[]", "{}", '"k":1', "-"]) + text[i:]

    texts = list(FIXED_META)
    for _ in range(50):
        text = json.dumps(value(0), ensure_ascii=rng.random() < 0.5, sort_keys=rng.random() < 0.3,
                          separators=rng.choice([(",", ":"), (", ", ": "), (" ,", " : ")]),
                          indent=rng.choice([None, None, 1]))
        texts.append(text)
        texts += [mutate(text) for _ in range(3)]
    return texts


def hx(b):
    return "0x" + bytes(b).hex()


def mutants(rng, obj, length_fields):
    out = [obj]
    for _ in range(10):
        b = bytearray(obj)
        r = rng.random()
        if r < 0.3 and b:
            i = rng.randrange(len(b))
            b[i] ^= 1 << rng.randrange(8)
        elif r < 0.5 and b:
            b[rng.randrange(len(b))] = rng.randrange(256)
        elif r < 0.6 and b:
            del b[len(b) - rng.randint(1, min(3, len(b))):]
        elif r < 0.7:
            b += bytes(rng.randrange(256) for _ in range(rng.randint(1, 3)))
        elif r < 0.9 and length_fields:
            off, size = rng.choice(length_fields)
            v = int.from_bytes(b[off:off + size], "big") + rng.choice([-1, 1])
            if 0 <= v < 1 << (8 * size):
                b[off:off + size] = v.to_bytes(size, "big")
        elif b:
            b[0] = rng.choice([0x00, 0x01, 0x02, 0x03, 0x04, 0x10, 0xFF])
        out.append(bytes(b))
    return out


def verdict(fn):
    try:
        return {"ok": True, "out": fn()}
    except Exception as e:                     # any exception is a rejection; the type is recorded
        return {"ok": False, "error": type(e).__name__}


def nuc_codes(rng, n):
    return bytes(rng.choice([1, 2, 4, 8, 1, 2, 4, 8, 15, 0, 5, 10]) for _ in range(n))


def main():
    rng = random.Random(SEED)
    cases = []

    def add(kind, obj, fn, **extra):
        cases.append(dict({"kind": kind, "bytes": hx(obj)}, **extra, **verdict(fn)))

    # leaves of every tag (N2R and N4 both occur), with the L and R fields as length fields
    for _ in range(70):
        fam = rng.choice(["nuc", "nuc", "aa", "byte"])
        n = rng.randint(0, 40)
        if fam == "nuc":
            codes = nuc_codes(rng, n) if rng.random() < 0.5 else bytes(rng.choice([1, 2, 4, 8]) for _ in range(n)) + b"\x0f" * rng.randint(0, 3)
        elif fam == "aa":
            codes = bytes(rng.randrange(28) for _ in range(n))
        else:
            codes = bytes(rng.randrange(0x21, 0x7F) for _ in range(n))
        leaf = LC.encode_leaf(fam, codes)
        fields = [(1, 4), (5, 2)] if leaf[0] == LC.TAG_N2R else [(1, 4)]
        for m in mutants(rng, leaf, fields):
            add("leaf", m, lambda m=m: (lambda d: [d[0], hx(d[1])])(LC.decode_leaf(m)))
    # internal nodes, with m as a length field
    for _ in range(25):
        kids = [(rng.randbytes(32), rng.randint(1, 1 << 40)) for _ in range(rng.randint(1, 5))]
        node = T.encode_node(rng.randint(1, 4), kids)
        for m in mutants(rng, node, [(2, 1), (3, 8)]):
            add("node", m, lambda m=m: (lambda d: [d[0], [[ln, hx(h)] for h, ln in d[1]]])(T.decode_node(m)))
    # record pages, with the count and the first record length as length fields
    for _ in range(25):
        recs = [rng.randbytes(rng.randint(0, 12)) for _ in range(rng.randint(0, 5))]
        page = RC.encode_page(recs)
        for m in mutants(rng, page, [(1, 2), (3, 2)]):
            add("page", m, lambda m=m: [hx(r) for r in RC.decode_page(m)])
    # soft-mask records of both forms, parsed against their leaf length and without one
    for _ in range(40):
        L = rng.randint(1, 64)
        runs, pos = [], 0
        while pos < L and rng.random() < 0.8:
            a = pos + rng.randint(0, 3)
            if a >= L:
                break
            ln = rng.randint(1, min(4, L - a))
            runs.append((a, ln))
            pos = a + ln + 1
        rec = RC.mask_record(runs, L)
        for m in mutants(rng, rec, [(0, 2), (2, 2)] if rec[:1] != b"\xff" else []):
            leaf_len = rng.choice([L, L, None, L + rng.choice([-1, 1, 8])])
            add("mask", m, lambda m=m, ll=leaf_len: [list(r) for r in RC.parse_mask_record(m, ll)], leaf_len=leaf_len)
    # delta records (raw and inline-leaf insertions), decoded for the nuc family
    for _ in range(40):
        n_ins = rng.choice([0, 1, 2, 5, 128, 131])
        ins = nuc_codes(rng, n_ins)
        tag, payload = (n_ins, ins) if n_ins <= 127 else (128, LC.encode_leaf("nuc", ins))
        rec = DL.encode_record(rng.randint(0, 1 << 40) - 1 if rng.random() < 0.2 else rng.randint(0, 5000),
                               rng.choice([0, 1, 3, 200, 70000]), rng.choice([0, -1, 5, -300, 10 ** 6]), tag, payload)
        for m in mutants(rng, rec, [(0, 5)]):
            add("delta", m, lambda m=m: (lambda d: [d[0], d[1], d[2], hx(d[3])])(DL.decode_record(m, "nuc")))
    # varints: random short byte strings and near-boundary values
    for _ in range(150):
        b = rng.randbytes(rng.randint(1, 11))
        if rng.random() < 0.5:
            b = bytes([0xFF] * rng.randint(0, 9)) + bytes([rng.randrange(256)])
        add("varint", b, lambda b=b: (lambda v: [str(v[0]), v[1]])(DL.read_uvarint(b, 0)))
    # metadata JSON texts: canonical JSON of what the reference's reader reads, or refused
    texts = meta_texts(random.Random(SEED + 1))
    for t in texts:
        cases.append(dict({"kind": "meta", "text": t}, **verdict(lambda t=t: RP.canonical_json(RP.parse_metadata_json(t)).decode("ascii"))))
    # the same as UTF-8 bytes, with byte-level damage: invalid, overlong, surrogate and truncated
    # sequences, code points past U+10FFFF, Latin-1 bytes, byte-order marks
    rng = random.Random(SEED + 2)
    damage = [b"\xff", b"\xfe", b"\x80", b"\xc0\xaf", b"\xe0\x80\xaf", b"\xed\xa0\x80", b"\xed\xbf\xbf",
              b"\xf4\x90\x80\x80", b"\xf8\x88\x80\x80\x80", b"\xe2\x82", b"\xe9", b"\xc3", b"\xef\xbb\xbf",
              "\u00e9".encode(), "\U0001f600".encode(), "\uffff".encode(), "\U0010fffd".encode()]
    for t in texts:
        if any(0xD800 <= ord(ch) <= 0xDFFF for ch in t) or rng.random() < 0.5:
            continue                                   # a lone surrogate has no UTF-8 form
        b = t.encode("utf-8")
        for _ in range(2):
            r = rng.random()
            if r < 0.15:
                m = b"\xef\xbb\xbf" + b
            elif r < 0.35:
                m = b
            else:
                i = rng.randrange(len(b) + 1)
                m = b[:i] + rng.choice(damage) + b[i:]
            cases.append(dict({"kind": "meta_bytes", "bytes": hx(m)},
                              **verdict(lambda m=m: RP.canonical_json(RP.parse_metadata_json(m)).decode("ascii"))))
    out = {"note": "decoder fuzz cases with the Python reference's verdicts; see make_fuzz.py", "seed": SEED,
           "cases": cases}
    path = os.path.join(HERE, "fuzz_expected.json")
    if "--check" in sys.argv:
        with open(path) as f:
            if json.load(f) != json.loads(json.dumps(out)):
                print("MISMATCH: fuzz_expected.json differs from the Python reference")
                return 1
        print("fuzz fixture matches the Python reference")
        return 0
    with open(path, "w") as f:
        json.dump(out, f, separators=(",", ":"))
        f.write("\n")
    acc = sum(1 for c in cases if c["ok"])
    print("wrote", path, os.path.getsize(path), "bytes,", len(cases), "cases,", acc, "accepted")
    return 0


if __name__ == "__main__":
    sys.exit(main())
