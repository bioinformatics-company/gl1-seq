"""Splice-certificate, certified-receipt and binary-form fuzz fixture for the JavaScript port (SPEC 3.1).

The verification procedure of SPEC §9.1 and the strict binary decoders of §6.1 are where
implementations must agree exactly: a certificate one accepts and another refuses would let a
splice verify in one language and fail in another. The conformance vectors list a few refusals;
this script derives many more cases from tests/vectors/splice_vectors.json without copying it.
Each case names a vector object and lists edits to apply to it, and stores the Python reference's
verdict:

* "cert": JSON edits to an accepted certificate, verified with verify_certificate (and sometimes a
  max_symbols or max_steps bound); accepted cases also store the walk's counts (symbols compared,
  subtrees matched, objects expanded on each side, steps: loop iterations plus input nodes
  expanded for the frontier, SPEC §9.1), which an implementation of the procedure reproduces;
* "receipt": JSON edits to an accepted certified receipt, verified with verify_receipt_bundle
  (accepted cases store the ids it assumes canonical);
* "encode": JSON edits to an accepted certificate, then binary.encode_certificate: refused (the
  encoder refuses what the JSON verifier refuses, SPEC §6.1) or the keccak-256 of the encoding;
* "binary": byte edits to the binary form of an accepted certificate or of a vector proof, decoded
  with binary.decode: refused, or accepted with the keccak-256 of its canonical JSON and whether the
  decoded object then verifies;
* "gen": random piece tables over the smaller vector inputs (edit scripts with seams at random
  points and at leaf boundaries, short and long literals, runs of N, slices and mixtures of several
  inputs, empty ranges), with the id of the reference's splice and the keccak-256 of the canonical
  JSON of the certificate certify writes for it, and of its compact binary form (kind 0x03, SPEC
  3.2). Long literals are recipes (SPEC §13); a few fixed tables after the random ones put letters
  longer than Lmax in protein, text and DNA (packed in chunks of 8,192 or 16,384 codes);
* "cencode": JSON edits to an accepted certificate, then binary.encode_certificate_compact: refused
  (what the verifier's parser refuses) or the keccak-256 of the encoding and what binary.decode
  makes of it ("same": the certificate back; "other": its decoded form, ids recomputed; or the
  refusal). Some cases replace the whole certificate with one made to reach the encoder's corners
  (pieces that end before they start, an output leaf and no pieces, node lengths that overstate
  their leaves or put a leaf before the output's start: written without derivations) and decision
  boundaries (a derivation exactly as long as its leaf, a tie between two input nodes);
* "chain": certified chain files, the text the reference's service writes (api.verify_certificate
  with chain=True and `names`, under its default bounds, "chain_bounds"), or its error: every
  accepted certificate with the default names, some with names of their own and in their compact
  form as 0x-hex, names the service refuses (whitespace by Python's str.isspace, a wrong count, an
  empty name, a number), tampered certificates, the certified receipts (by recomputation: none) and
  a history (none). The "gen" cases also carry the chain file of their certificate;
* "binary" cases also edit the compact forms of the accepted certificates (bases "ccert:<name>"):
  random byte edits, and edits aimed at one entry (a piece, a node or a leaf, derived ones and
  packed letters first): bits flipped, bytes set, deleted or inserted inside it, the index after its
  tag replaced, or the entry moved to the place of another of its list; byte strings made by hand
  for the decoder's edges; and, with "max_bytes", decodings under a bound on the bytes the decoder
  builds (each compact form at exactly what it builds and one byte below, and hand-made ones).

JSON edits are [op, path, ...] with paths of keys and list indices:
  ["del", p]  ["set", p, value]  ["add", p, integer]  ["insert", p, value]
  ["flip", p, byte, mask]  (a hex string's byte XOR mask)    ["trunc", p, k]  (drop k bytes of a hex string)
  ["move", p, q]  ["copy", p, q]  (list element at p taken out or copied, then inserted at q)
  ["reverse", p]  (a list)    ["split", p, k]  (a piece: a range at start + k, letters after k letters)
Byte edits: ["flip", i, mask]  ["set", i, byte]  ["del", i, k]  ["ins", i, hex]  ["trunc", k]  ["app", hex].

    python3 ports/js/fixtures/make_cert_fuzz.py           # rewrite cert_fuzz_expected.json
    python3 ports/js/fixtures/make_cert_fuzz.py --check   # compare with the stored file
"""
import copy
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, ROOT)

from gl1seq import binary as BIN           # noqa: E402
from gl1seq import certify as C            # noqa: E402
from gl1seq import proof as P              # noqa: E402
from gl1seq.hashing import K, keccak256    # noqa: E402
from gl1seq.leafcodec import leaf_hash     # noqa: E402

SEED = 3100
MAX = 10_000_000                           # the bound both sides pass when verifying decoded objects


def hx(b):
    return "0x" + bytes(b).hex()


def unhex(s):
    return bytes.fromhex(s[2:] if s.startswith("0x") else s)


# ----------------------------------------------------------------------------- the edit interpreters
def _at(obj, path):
    for k in path[:-1]:
        obj = obj[k]
    return obj, path[-1]


def apply_json(obj, ops):
    obj = copy.deepcopy(obj)
    for op in ops:
        kind = op[0]
        p, k = _at(obj, op[1])
        if kind == "del":
            del p[k]
        elif kind == "set":
            p[k] = copy.deepcopy(op[2])          # a copy: later edits must not change the recorded op
        elif kind == "add":
            p[k] = p[k] + op[2]
        elif kind == "insert":
            p.insert(k, copy.deepcopy(op[2]))
        elif kind == "flip":
            b = bytearray(unhex(p[k]))
            b[op[2]] ^= op[3]
            p[k] = hx(b)
        elif kind == "trunc":
            p[k] = hx(unhex(p[k])[:-op[2]])
        elif kind in ("move", "copy"):
            x = p.pop(k) if kind == "move" else copy.deepcopy(p[k])
            q, j = _at(obj, op[2])
            q.insert(j, x)
        elif kind == "reverse":
            p[k] = p[k][::-1]
        elif kind == "split":
            pc = p[k]
            if "letters" in pc:
                parts = [{"letters": pc["letters"][:op[2]]}, {"letters": pc["letters"][op[2]:]}]
            else:
                m = pc["start"] + op[2]
                parts = [dict(pc, end=m), dict(pc, start=m)]
            p[k:k + 1] = parts
        else:
            raise ValueError("unknown edit " + kind)
    return obj


def apply_bytes(b, ops):
    b = bytearray(b)
    for op in ops:
        kind = op[0]
        if kind == "flip":
            b[op[1]] ^= op[2]
        elif kind == "set":
            b[op[1]] = op[2]
        elif kind == "del":
            del b[op[1]:op[1] + op[2]]
        elif kind == "ins":
            b[op[1]:op[1]] = unhex(op[2])
        elif kind == "trunc":
            del b[op[1]:]
        elif kind == "app":
            b += unhex(op[1])
        else:
            raise ValueError("unknown edit " + kind)
    return bytes(b)


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def refused(e):
    return {"ok": False, "error": ("%s: %s" % (type(e).__name__, e))[:100]}


# ----------------------------------------------------------------------------- verdicts
def cert_verdict(cert, max_symbols, max_steps=None):
    try:
        s = C.verify_certificate(cert, max_symbols, max_steps)
    except Exception as e:                  # any exception is a refusal; its type and message are kept
        return refused(e)
    return {"ok": True, "summary": {k: s[k] for k in ("output", "n", "symbols_compared", "matched_subtrees",
                                                       "expanded_output", "expanded_input", "steps")}}


def receipt_verdict(bundle):
    try:
        s = C.verify_receipt_bundle(bundle)
    except Exception as e:
        return refused(e)
    return {"ok": True, "receipt": s["receipt"], "output": s["output"], "assumes_canonical": s["assumes_canonical"]}


def encode_verdict(cert):
    try:
        b = BIN.encode_certificate(cert)
    except Exception as e:
        return refused(e)
    return {"ok": True, "keccak": hx(keccak256(b))}


def cencode_verdict(cert):
    try:
        b = BIN.encode_certificate_compact(cert)
    except Exception as e:                  # BinaryError, and the ValueError or IndexError of some corners
        return refused(e)
    try:
        back = "same" if BIN.decode(b) == cert else "other"
    except Exception as e:
        back = refused(e)["error"]
    return {"ok": True, "keccak": hx(keccak256(b)), "back": back}


def chain_verdict(obj, names=None):
    """The chain file the reference's service writes (api.verify_certificate with chain=True), or its error."""
    from gl1seq.api import verify_certificate
    res = verify_certificate(obj, chain=True, names=names)
    return {"ok": True, "chain": res["chain"]} if res["valid"] else {"ok": False, "error": res["error"]}


def binary_verdict(data, max_bytes=None):
    try:
        d = BIN.decode(data, max_bytes=max_bytes)
    except Exception as e:
        return refused(e)
    try:
        if d["kind"] == "range":
            P.verify(d, MAX)
        else:
            C.verify_certificate(d, MAX)
        verified = True
    except Exception:
        verified = False
    return {"ok": True, "digest": hx(keccak256(canonical(d).encode("ascii"))), "verified": verified}


# ----------------------------------------------------------------------------- certificate edits
LETTERS = {1: "ACGTNRY-", 2: "ACGUNRY-", 3: "ACDEFGHIKLMNPQRSTVWYX*", 4: "!#%&()*+-./09:;<=>?@AZ[]^_az{|}~"}


def node_hashes(cert):
    return [K(unhex(x)) for x in cert.get("nodes", [])] + [leaf_hash(unhex(x)) for x in cert.get("leaves", [])]


def cert_edits(rng, cert, pre=()):
    """One random edit (one to three ops) of a certificate at path prefix `pre`, or None if it does not apply."""
    P_ = lambda *k: list(pre) + list(k)       # noqa: E731
    lists = [x for x in ("nodes", "leaves") if cert.get(x)]
    pieces = cert["pieces"]
    refs = [k for k, pc in enumerate(pieces) if "input" in pc]
    lits = [k for k, pc in enumerate(pieces) if "letters" in pc]
    r = rng.randrange(25)
    if r == 0 and lists:
        x = rng.choice(lists)
        return [["del", P_(x, rng.randrange(len(cert[x])))]]
    if r == 1 and lists:
        x = rng.choice(lists)
        y = "leaves" if x == "nodes" else "nodes"
        return [["move", P_(x, rng.randrange(len(cert[x]))), P_(y, rng.randrange(len(cert.get(y, [])) + 1))]]
    if r in (2, 3) and lists:
        x = rng.choice(lists)
        k = rng.randrange(len(cert[x]))
        size = len(unhex(cert[x][k]))
        i = rng.randrange(min(size, 12)) if rng.random() < 0.5 else rng.randrange(size)
        return [["flip", P_(x, k), i, 1 << rng.randrange(8)]]
    if r == 4 and lists:
        x = rng.choice(lists)
        return [["trunc", P_(x, rng.randrange(len(cert[x]))), rng.choice([1, 2, 5])]]
    if r == 5 and lists:
        x = rng.choice(lists)
        y = rng.choice(["nodes", "leaves"])
        return [["copy", P_(x, rng.randrange(len(cert[x]))), P_(y, rng.randrange(len(cert.get(y, [])) + 1))]]
    if r == 6 and lists:
        return [["reverse", P_(rng.choice(lists))]]
    if r in (7, 8) and refs:
        k = rng.choice(refs)
        return [["add", P_("pieces", k, rng.choice(["start", "end"])), rng.choice([-16384, -1000, -7, -1, 1, 7, 1000, 16384])]]
    if r == 9 and refs:
        return [["set", P_("pieces", rng.choice(refs), "input"), rng.choice([0, 1, 2, len(cert["inputs"])])]]
    if r in (10, 11) and lits:
        k = rng.choice(lits)
        s = pieces[k]["letters"]
        alpha = LETTERS[cert["profile"]]
        i = rng.randrange(len(s) + 1)
        how = rng.randrange(6)
        if how == 0 and s:
            i = min(i, len(s) - 1)
            t = s[:i] + rng.choice([c for c in alpha if c != s[i]] or alpha) + s[i + 1:]
        elif how == 1 and s:
            i = min(i, len(s) - 1)
            t = s[:i] + s[i + 1:]
        elif how == 2:
            t = s[:i] + rng.choice(alpha) + s[i:]
        elif how == 3:
            t = s[:i] + rng.choice([" ", "\n", "\t", "@", "1", "é", "U", "T"]) + s[i:]
        elif how == 4:
            t = s.lower() if rng.random() < 0.5 else s[:i] + s[i:i + 1].lower() + s[i + 1:]
        else:
            t = ""
        return [["set", P_("pieces", k, "letters"), t]]
    if r == 12 and pieces:
        return [["del", P_("pieces", rng.randrange(len(pieces)))]]
    if r == 13 and pieces:
        k = rng.randrange(len(pieces))
        return [["copy", P_("pieces", k), P_("pieces", k)]]
    if r == 14 and pieces:
        k = rng.randrange(len(pieces))
        pc = pieces[k]
        size = len(pc["letters"]) if "letters" in pc else pc["end"] - pc["start"]
        if size >= 2:
            return [["split", P_("pieces", k), rng.randrange(1, size)]]
    if r == 15 and len(pieces) >= 2:
        k, j = rng.sample(range(len(pieces)), 2)
        return [["move", P_("pieces", k), P_("pieces", j)]]
    if r == 16:
        return [["add", P_("output", "n"), rng.choice([-1, 1, -100, 3000])], ["del", P_("output", "id")]]
    if r == 17:
        hs = node_hashes(cert) + [unhex(t["top"]) for t in cert["inputs"]] + [bytes(rng.randrange(256) for _ in range(32))]
        return [["set", P_("output", "top"), hx(rng.choice(hs))], ["del", P_("output", "id")]]
    if r == 18 and cert["inputs"]:
        k = rng.randrange(len(cert["inputs"]))
        if rng.random() < 0.5:
            return [["add", P_("inputs", k, "n"), rng.choice([-1, 1, 5000])], ["del", P_("inputs", k, "id")]]
        hs = node_hashes(cert) + [unhex(cert["output"]["top"])]
        return [["set", P_("inputs", k, "top"), hx(rng.choice(hs))], ["del", P_("inputs", k, "id")]]
    if r == 19:
        return [["del", P_("output", "id")]] + [["del", P_("inputs", k, "id")] for k in range(len(cert["inputs"]))]
    if r == 20:
        to = rng.choice([1, 2, 3, 4])
        return [["set", P_("profile"), to], ["del", P_("output", "id")]] + [["del", P_("inputs", k, "id")] for k in range(len(cert["inputs"]))]
    if r == 21:
        return [rng.choice([["set", P_("gsq"), 2], ["set", P_("kind"), "range"], ["del", P_("output")], ["set", P_("profile"), 9],
                            ["flip", P_("output", "id"), 31, 1], ["set", P_("pieces"), []], ["del", P_("nodes")]])]
    if r == 22:
        return [["insert", P_("pieces", rng.randrange(len(pieces) + 1)), {"letters": ""}]]
    if r == 23 and cert["inputs"]:
        k = rng.randrange(len(cert["inputs"]))
        at = rng.choice([0, 5, cert["inputs"][k]["n"], cert["inputs"][k]["n"] + 1])
        return [["insert", P_("pieces", rng.randrange(len(pieces) + 1)), {"input": k, "start": at, "end": at}]]
    if r == 24 and refs:
        k = rng.choice(refs)                  # a seam moved: the end of one piece and the start of the next
        if k + 1 < len(pieces) and "input" in pieces[k + 1]:
            d = rng.choice([-1, 1, 64])
            return [["add", P_("pieces", k, "end"), d], ["add", P_("pieces", k + 1, "start"), d]]
    return None


def receipt_edits(rng, b):
    r = rng.randrange(12)
    if r == 0:
        return [["set", ["op"], rng.choice(["slice", "concat", "revcomp", "translate", "apply", "convert", "SLICE", "merge"])]]
    if r == 1 and len(b["params"]) > 2:
        return [["flip", ["params"], rng.randrange((len(b["params"]) - 2) // 2), 1 << rng.randrange(8)]]
    if r == 2:
        return [["flip", ["receipt"], rng.randrange(32), 1]]
    if r == 3:
        return [rng.choice([["reverse", ["inputs"]], ["del", ["inputs", 0]], ["copy", ["inputs", 0], ["inputs", 0]]])]
    if r == 4 and b.get("delta_records"):
        n = len(b["delta_records"])
        k = rng.randrange(n)
        return [rng.choice([["del", ["delta_records", k]], ["move", ["delta_records", k], ["delta_records", rng.randrange(n)]],
                            ["copy", ["delta_records", k], ["delta_records", k]],
                            ["flip", ["delta_records", k], rng.randrange(len(unhex(b["delta_records"][k]))), 1 << rng.randrange(8)]])]
    if r in (5, 6, 7) and "certificate" in b:
        return cert_edits(rng, b["certificate"], ("certificate",))
    if r == 8 and "recompute" in b:
        p = b["recompute"]["proofs"][0]
        return [rng.choice([["add", ["recompute", "proofs", 0, "start"], 1], ["del", ["recompute", "proofs", 0, "leaves", 0]],
                            ["flip", ["recompute", "proofs", 0, "leaves", 0], rng.randrange(len(unhex(p["leaves"][0]))), 4],
                            ["flip", ["recompute", "output", "id"], 0, 1], ["set", ["op"], "revcomp"],
                            ["set", ["params"], "0x000b01"], ["set", ["params"], "0x030101"], ["del", ["recompute", "proofs", 0]]])]
    if r == 9:
        return [["del", ["certificate" if "certificate" in b else "recompute"]]]
    if r == 10:
        return [["set", ["gsq"], 2]] if rng.random() < 0.5 else [["set", ["kind"], "splice"]]
    if r == 11 and "certificate" in b:
        return cert_edits(rng, b["certificate"], ("certificate",)) or [["del", ["certificate", "pieces", 0]]]
    return None


def byte_edits(rng, data):
    ops = []
    b = bytearray(data)
    for _ in range(rng.choice([1, 1, 1, 2])):
        n = len(b)
        i = rng.randrange(min(n, 160)) if rng.random() < 0.6 else rng.randrange(n)
        r = rng.randrange(7)
        if r <= 1:
            op = ["flip", i, 1 << rng.randrange(8)]
        elif r == 2:
            op = ["set", i, rng.choice([0x00, 0x01, 0x02, 0x7F, 0x80, 0xFF, rng.randrange(256)])]
        elif r == 3:
            op = ["del", i, rng.choice([1, 1, 2, 8, 33])]
        elif r == 4:
            op = ["ins", i, hx(bytes([rng.choice([0x00, 0x01, 0x80, 0xFF, rng.randrange(256)]) for _ in range(rng.choice([1, 1, 2, 9]))]))]
        elif r == 5:
            op = ["trunc", rng.randrange(n)]
        else:
            op = ["app", hx(bytes([rng.randrange(256) for _ in range(rng.choice([1, 2]))]))]
        ops.append(op)
        b = bytearray(apply_bytes(bytes(b), [op]))
        if not b:
            break
    return ops


def compact_spans(cert):
    """(list, index, offset, entry bytes) of every piece, node and leaf entry of the compact form."""
    head, pcs, tail, nds, lvs = BIN._compact_parts(cert)
    spans, at = [], len(head) + len(BIN._uv(len(pcs)))
    for i, e in enumerate(pcs):
        spans.append(("piece", i, at, e))
        at += len(e)
    at += len(tail) + len(BIN._uv(len(nds)))
    for i, e in enumerate(nds):
        spans.append(("node", i, at, e))
        at += len(e)
    at += len(BIN._uv(len(lvs)))
    for i, e in enumerate(lvs):
        spans.append(("leaf", i, at, e))
        at += len(e)
    return spans


def compact_edits(rng, spans):
    """One byte edit aimed at one entry of a compact form, derived objects and packed letters first."""
    aimed = [s for s in spans if s[3][0] != 0] or spans
    what, i, at, e = rng.choice(aimed)
    r = rng.randrange(6)
    if r == 0:
        return [["flip", at + rng.randrange(len(e)), 1 << rng.randrange(8)]]
    if r == 1:
        return [["set", at + rng.randrange(min(len(e), 12)), rng.choice([0, 1, 2, 3, 0x40, 0x7F, 0x80, 0xFF, rng.randrange(256)])]]
    if r == 2:                                # the index after the tag: base, #segs, input, letter count
        return [["set", at + 1, rng.randrange(18)]]
    if r == 3:
        return [["del", at + rng.randrange(len(e)), rng.choice([1, 2, 3])]]
    if r == 4:
        return [["ins", at + rng.randrange(len(e) + 1), hx(bytes([rng.choice([0x00, 0x01, 0x80, 0xFF, rng.randrange(256)])]))]]
    others = [s for s in spans if s[0] == what and s[1] != i]
    if not others:
        return [["flip", at, 1]]
    _, _, at2, _ = rng.choice(others)         # the entry taken out, and put back where another one starts
    return [["del", at, len(e)], ["ins", at2 if at2 < at else at2 - len(e), hx(e)]]


def corner_certificates():
    """Certificates the parser accepts that reach the compact encoder's corners and decision boundaries."""
    from gl1seq.alphabet import normalize
    from gl1seq.leafcodec import encode_leaf
    from gl1seq.tree import encode_node

    def nuc(s):
        return normalize(s, 1)[0]
    a_codes, b_codes = nuc("ACGTTGCAAC"), nuc("GGATCCTTAA")
    A, B = encode_leaf("nuc", a_codes), encode_leaf("nuc", b_codes)
    X = encode_leaf("nuc", a_codes + b_codes[:5])
    n_in = encode_node(1, [(leaf_hash(A), 15), (leaf_hash(B), 10)])     # A holds 10 codes, B 10
    n_out = encode_node(1, [(leaf_hash(X), 20)])                        # X holds 15
    n_neg = encode_node(1, [(leaf_hash(X), 30), (leaf_hash(A), 10)])    # 40 under a top of 20
    Y = encode_leaf("nuc", a_codes[:2] + nuc("ACGT"))                  # N4, 8 bytes: an entry of 10, as long as 2 segments
    assert len(Y) == 8
    p_node = encode_node(1, [(leaf_hash(A), 10), (leaf_hash(B), 10)])
    q_node = encode_node(1, [(leaf_hash(X), 15), (leaf_hash(Y), 6)])
    t_node = encode_node(2, [(K(p_node), 20), (K(q_node), 21)])
    o_node = encode_node(1, [(leaf_hash(B), 10), (leaf_hash(X), 15)])  # one child of p_node, one of q_node
    n_under = encode_node(1, [(leaf_hash(A), 6), (leaf_hash(B), 10)])  # A holds 10 codes, not 6
    X2 = encode_leaf("nuc", a_codes[:6] + b_codes[:4])                 # what segments of A and B under those claims give
    return [
        ("a node that understates a leaf (segments of it would rebuild the output leaf; it is not used)",
         [{"n": 16, "top": hx(K(n_under))}], [{"input": 0, "start": 0, "end": 10}], {"n": 10, "top": hx(leaf_hash(X2))},
         [n_under], [A, B, X2]),
        ("a derivation exactly as long as the leaf (a valid edit: kept as is)", [{"n": 10, "top": hx(leaf_hash(A))}],
         [{"input": 0, "start": 0, "end": 2}, {"letters": "ACGT"}], {"n": 6, "top": hx(leaf_hash(Y))}, [], [A, Y]),
        ("an output node sharing one child with each of two input nodes (the first is the base)",
         [{"n": 41, "top": hx(K(t_node))}], [{"input": 0, "start": 10, "end": 35}], {"n": 25, "top": hx(K(o_node))},
         [t_node, p_node, q_node, o_node], [A, B, X, Y]),
        ("a piece that ends before it starts", [{"n": 10, "top": hx(leaf_hash(A))}], [{"input": 0, "start": 7, "end": 3}],
         {"n": 10, "top": hx(leaf_hash(A))}, [], [A]),
        ("an output leaf and no pieces", [], [], {"n": 10, "top": hx(leaf_hash(A))}, [], [A]),
        ("node lengths that overstate their leaves", [{"n": 25, "top": hx(K(n_in))}], [{"input": 0, "start": 0, "end": 20}],
         {"n": 20, "top": hx(K(n_out))}, [n_in, n_out], [A, B, X]),
        ("a leaf before the output's start", [], [{"letters": "ACGT"}, {"letters": "ACGTTGCAACGGATC" * 3}],
         {"n": 20, "top": hx(K(n_neg))}, [n_neg], [X, A]),
    ]


def crafted_compact():
    """Compact byte strings made by hand for the decoder's edges: (what they test, bytes)."""
    from gl1seq.alphabet import normalize
    from gl1seq.leafcodec import encode_leaf
    from gl1seq.tree import encode_node
    U = BIN._uv

    def cert(pieces=(), nodes=(), leaves=(), inputs=(), n=0, profile=1, tail=b""):
        b = BIN.MAGIC + bytes([BIN.KIND_SPLICE_COMPACT, profile]) + U(len(inputs))
        b += b"".join(ni.to_bytes(8, "big") + ti for ni, ti in inputs)
        b += U(len(pieces)) + b"".join(pieces) + n.to_bytes(8, "big") + bytes(32)
        return b + U(len(nodes)) + b"".join(nodes) + U(len(leaves)) + b"".join(leaves) + tail

    def lit(x):
        return b"\x00" + U(len(x)) + x

    def dnode(base, level, ops, count=None):
        return b"\x01" + U(base) + bytes([level]) + U(len(ops) if count is None else count) + b"".join(ops)

    def dleaf(segs, count=None):
        return b"\x01" + U(len(segs) if count is None else count) + b"".join(segs)

    def copy(i, j):
        return b"\x00" + U(i) + U(j)

    def new(h, ln):
        return b"\x01" + h + U(ln)

    def seg(kind, src, a, z):
        return bytes([kind]) + U(src) + U(a) + U(z)

    def plain(codes):
        return b"\x01" + U(len(codes)) + codes

    def packed(codes, lm=16384):
        return b"\x02" + U(len(codes)) + b"".join(U(len(x)) + x for x in (encode_leaf("nuc", codes[i:i + lm]) for i in range(0, len(codes), lm)))

    def ref(k, s, e):
        return b"\x00" + U(k) + U(s) + U(e)

    kids64 = encode_node(1, [(bytes([i]) * 32, 1) for i in range(64)])
    wide = encode_node(1, [(bytes(32), 1 << 60), (bytes([1]) * 32, 5)])           # a child of 2^60 symbols
    acgt = normalize("ACGTTGCAAC" * 3, 1)[0]
    L1 = encode_leaf("nuc", acgt)
    rnd = normalize(recipe([["rnd", 35, "ACGT", 16384 + 7]]), 1)[0]
    n2r_for_n4 = b"\x01" + (2).to_bytes(4, "big") + b"\x00\x00\x10"            # AC as N2R, where N4 is canonical
    big, top64 = 1 << 60, (1 << 64) - 1
    lmax_codes = normalize(recipe([["rnd", 9, "ACGT", 16384]]), 1)[0]
    many = cert(pieces=[packed(lmax_codes)], leaves=[dleaf([seg(1, 0, 0, 16384)])] * 300)     # about 1.2 MB decoded
    bounded = [                                # (what, bytes, max_bytes)
        ("300 derived leaves of a packed piece of Lmax letters, no bound", many, None),
        ("300 derived leaves of a packed piece of Lmax letters, under a bound of 1,000,000 bytes", many, 1000000),
        ("letters past the bound, then a trailing byte: the bound first", cert(pieces=[plain(acgt * 70)], tail=b"\x00"), 1000),
        ("a literal node past the bound, then a leaf of a missing piece: the bound first",
         cert(nodes=[lit(kids64)], leaves=[dleaf([seg(1, 5, 0, 1)])]), 2000),
    ]
    return bounded + [(why, data, None) for why, data in [
        ("1,000 copy ops of 64 children each", cert(nodes=[lit(kids64), dnode(0, 1, [copy(0, 64)] * 1000)])),
        ("128 children copied, then a range outside the base", cert(nodes=[lit(kids64), dnode(0, 1, [copy(0, 64), copy(0, 64), copy(0, 65)])])),
        ("64 children in two ranges and a new one: 65", cert(nodes=[lit(kids64), dnode(0, 1, [copy(0, 32), copy(32, 64), new(bytes(32), 1)])])),
        ("exactly 64 children from two ranges, at level 255", cert(nodes=[lit(kids64), dnode(0, 255, [copy(32, 64), copy(0, 32)])])),
        ("a new child of 2^64 - 1 symbols", cert(nodes=[lit(kids64), dnode(0, 3, [new(bytes([9]) * 32, top64)])])),
        ("children of 2^60 symbols copied from the base", cert(nodes=[lit(wide), dnode(0, 2, [copy(0, 2), copy(0, 1)])])),
        ("a derived node naming itself", cert(nodes=[lit(kids64), dnode(1, 1, [copy(0, 1)])])),
        ("a base that is not a node", cert(nodes=[lit(b"\x02" + bytes(40)), dnode(0, 1, [copy(0, 1)])])),
        ("more ops than bytes left (3 a piece)", cert(nodes=[lit(kids64), dnode(0, 1, [copy(0, 1)], count=2)])),
        ("empty letters packed: tag 0x02 and no chunk", cert(pieces=[b"\x02\x00"])),
        ("letters written plain where the encoder packs them", cert(pieces=[plain(rnd[:300])])),
        ("16,391 letters in chunks of 16,384 and 7", cert(pieces=[packed(rnd)])),
        ("letters counted far past the end", cert(pieces=[b"\x02" + U(10 ** 6)])),
        ("a leaf of a plain piece's letters and of two literal leaves, one after it", cert(
            pieces=[plain(acgt), ref(0, 0, 3)], leaves=[lit(L1), dleaf([seg(1, 0, 5, 9), seg(0, 0, 0, 30), seg(0, 2, 1, 4)]), lit(L1)])),
        ("a leaf of exactly Lmax codes", cert(pieces=[packed(rnd)], leaves=[dleaf([seg(1, 0, 0, 16384)])])),
        ("a leaf of Lmax + 1 codes", cert(pieces=[packed(rnd)], leaves=[dleaf([seg(1, 0, 0, 16384), seg(1, 0, 3, 4)])])),
        ("a leaf of Lmax codes, then a segment past its source's end: the range first",
         cert(pieces=[packed(rnd)], leaves=[dleaf([seg(1, 0, 0, 16384), seg(1, 0, 16000, 16392)])])),
        ("a leaf of Lmax codes, then a segment of a missing piece: the source first",
         cert(pieces=[packed(rnd)], leaves=[dleaf([seg(1, 0, 0, 16384), seg(1, 7, 0, 1)])])),
        ("a leaf of the letters of a ref piece", cert(inputs=[(30, bytes(32))], pieces=[ref(0, 0, 30)], leaves=[dleaf([seg(1, 0, 0, 1)])])),
        ("a source leaf of another family", cert(leaves=[lit(encode_leaf("aa", bytes([1, 2, 3]))), dleaf([seg(0, 0, 0, 2)])])),
        ("a source leaf that is not canonical", cert(leaves=[lit(n2r_for_n4), dleaf([seg(0, 0, 0, 1)])])),
        ("more segments than bytes left (4 a piece)", cert(leaves=[lit(L1), dleaf([seg(0, 0, 0, 1)], count=3)])),
        ("headers, pieces and lengths of 2^53 and more", cert(inputs=[(big, bytes([7]) * 32)], pieces=[ref(big, 1 << 63, top64)], n=top64)),
    ]]


def chain_cases(vec, certs, bundles):
    """Certified chain files of the vector certificates and receipts, as the reference's service writes them."""
    cases = []
    for name, cert in certs.items():          # default names: input0, ..., output
        cases.append(dict({"kind": "chain", "base": name, "ops": []}, **chain_verdict(cert)))
    for name, names, how in (("duplication", ["grch37", "grch38"], None), ("translocation", ["chr1_v1", "chr1_v2"], None),
                             ("concat_three", ["left", "right", "joined"], None), ("duplication", ["grch37", "grch38"], "compact"),
                             ("concat_three", None, "compact"), ("snv", [], None), ("snv", ["old", "new" + chr(0xFEFF)], None),
                             ("snv", ["old chr", "new"], None), ("snv", ["only"], None), ("snv", ["old", "new", "extra"], None),
                             ("snv", ["a\x85b", "new"], None), ("snv", ["a\x1cb", "new"], None), ("snv", ["", "new"], None),
                             ("snv", [5, "new"], None), ("snv", ["old", "new\t"], None)):
        obj = "0x" + BIN.encode_certificate_compact(certs[name]).hex() if how == "compact" else certs[name]
        case = {"kind": "chain", "base": name, "ops": [], "names": names}
        if how:
            case["as"] = how
        cases.append(dict(case, **chain_verdict(obj, names)))
    for name, ops in (("snv", [["flip", ["leaves", 0], 20, 1]]), ("snv", [["add", ["pieces", 2, "start"], 1]]),
                      ("snv", [["set", ["kind"], "range"]]),
                      ("snv", [["split", ["pieces", 0], 30000]])):               # a seam whose objects it does not carry
        cases.append(dict({"kind": "chain", "base": name, "ops": ops}, **chain_verdict(apply_json(certs[name], ops))))
    for name, b in bundles.items():           # receipts: through their certificate, or none by recomputation
        cases.append(dict({"kind": "chain", "base": name, "of": "receipt", "ops": []}, **chain_verdict(b)))
    cases.append(dict({"kind": "chain", "base": "0", "of": "history", "ops": []}, **chain_verdict(vec["histories"]["accept"][0]["bundle"])))
    return cases


def built_bytes(cert):
    """What a decoder builds for a certificate: the codes of its letters and the bytes of its objects."""
    return (sum(len(p["letters"]) for p in cert["pieces"] if "letters" in p)
            + sum(len(unhex(x)) for x in cert["nodes"]) + sum(len(unhex(x)) for x in cert["leaves"]))


def compact_cases(rng, certs):
    """The compact form (kind 0x03): its encoder on edited and corner certificates, its decoder on edited bytes."""
    cases, bases = [], {}
    for name, cert in certs.items():
        made = 0
        while made < 6:
            ops = cert_edits(rng, cert)
            if ops is None:
                continue
            made += 1
            cases.append(dict({"kind": "cencode", "base": name, "ops": ops}, **cencode_verdict(apply_json(cert, ops))))
    base = "snv"                              # a DNA certificate, replaced field by field
    for why, inputs, pieces, output, nodes, leaves in corner_certificates():
        ops = [["set", ["inputs"], inputs], ["set", ["pieces"], pieces], ["set", ["output"], output],
               ["set", ["nodes"], [hx(x) for x in nodes]], ["set", ["leaves"], [hx(x) for x in leaves]]]
        cases.append(dict({"kind": "cencode", "base": base, "ops": ops, "why": why}, **cencode_verdict(apply_json(certs[base], ops))))
    for name, cert in certs.items():
        data = BIN.encode_certificate_compact(cert)
        bases["ccert:" + name] = data
        spans = compact_spans(cert)
        for k in range(24):
            ops = byte_edits(rng, data) if k < 8 or not spans else compact_edits(rng, spans)
            cases.append(dict({"kind": "binary", "base": "ccert:" + name, "ops": ops}, **binary_verdict(apply_bytes(data, ops))))
    for name, cert in certs.items():          # the bound on decoded bytes, at its edge
        built = built_bytes(cert)
        for bound in sorted({built, max(0, built - 1)}):
            cases.append(dict({"kind": "binary", "base": "ccert:" + name, "ops": [], "max_bytes": bound},
                              **binary_verdict(bases["ccert:" + name], bound)))
    for why, data, bound in crafted_compact():    # whole byte strings, as edits of the empty certificate's
        ops = [["trunc", 0], ["app", hx(data)]]
        assert apply_bytes(bases["ccert:empty"], ops) == data
        case = {"kind": "binary", "base": "ccert:empty", "ops": ops, "why": why}
        if bound is not None:
            case["max_bytes"] = bound
        cases.append(dict(case, **binary_verdict(data, bound)))
    return cases, bases


# ----------------------------------------------------------------------------- the generator
def recipe(parts):
    """The letters of a recipe (SPEC §13)."""
    out = []
    for p in parts:
        if p[0] == "rnd":
            stream, j = bytearray(), 0
            while len(stream) < p[3]:
                stream += keccak256(b"gl1-seq vectors" + p[1].to_bytes(8, "big") + j.to_bytes(8, "big"))
                j += 1
            out.append("".join(p[2][b % len(p[2])] for b in stream[:p[3]]))
        elif p[0] == "lit":
            out.append(p[1])
        else:
            out.append(p[1] * p[2])
    return "".join(out)


def gen_cases(rng, vec):
    from gl1seq import build, normalize
    from gl1seq import splice as S
    names = {1: ["dna_small", "dna_runs", "dna_insert", "cds"], 3: ["protein"], 4: ["text"]}
    alpha = {1: "ACGT", 3: "ACDEFGHIKLMNPQRSTVWY", 4: "".join(chr(c) for c in range(0x21, 0x7F))}
    store, trees, leaf_starts = {}, {}, {}
    for prof, nms in names.items():
        for nm in nms:
            c, _ = normalize(recipe(vec["inputs"][nm]["recipe"]), prof)
            t = build(c, prof)
            store.update(t.objects)
            trees[nm], leaf_starts[nm] = S.Tree.of(t), [0] + list(t.cuts[:-1])

    def literal(prof):
        r = rng.random()
        if r < 0.55:
            spec = [["rnd", rng.randrange(1 << 30), alpha[prof], rng.randint(1, 6)]]
        elif r < 0.65 and prof == 1:
            spec = [["rep", "N", rng.choice([3, 2000, 20000])]]
        elif r < 0.9:
            spec = [["rnd", rng.randrange(1 << 30), alpha[prof], rng.randint(100, 5000)]]
        else:
            spec = [["rnd", rng.randrange(1 << 30), alpha[prof], rng.randint(16000, 40000)]]
        return {"recipe": spec}, S.Lit(normalize(recipe(spec), prof)[0])

    def edited(prof, nm):
        n = trees[nm].n
        pts = set()
        for _ in range(rng.randint(1, 4)):                 # seams at random points and at leaf boundaries
            pts.add(rng.choice(leaf_starts[nm]) if rng.random() < 0.3 else rng.randrange(n))
        out, last = [], 0
        for p in sorted(pts):
            if p < last:
                continue
            d = min(rng.choice([0, 0, 1, 1, 2, 17, 2000, 20000]), n - p)
            ins = literal(prof) if d == 0 or rng.random() < 0.6 else None
            if p > last:
                out.append(({"input": nm, "start": last, "end": p}, S.Ref(trees[nm], last, p)))
            if ins:
                out.append(ins)
            last = p + d
        if last < n:
            out.append(({"input": nm, "start": last, "end": n}, S.Ref(trees[nm], last, n)))
        return out

    def mixed(prof):
        out = []
        for _ in range(rng.randint(1, 4)):
            if rng.random() < 0.2:
                out.append(literal(prof))
                continue
            nm = rng.choice(names[prof])
            n = trees[nm].n
            if rng.random() < 0.3:
                a, b = 0, n
            else:
                a = rng.randrange(n)
                b = min(n, a + rng.choice([1, 100, 5000, 50000, 200000]))
            out.append(({"input": nm, "start": a, "end": b}, S.Ref(trees[nm], a, b)))
        if rng.random() < 0.15:
            nm = rng.choice(names[prof])
            out.insert(rng.randrange(len(out) + 1), ({"input": nm, "start": 5, "end": 5}, S.Ref(trees[nm], 5, 5)))
        return out

    def fixed(prof, nm, at, spec):
        """Codes [0, at) of input nm, the letters of a recipe, then the rest of nm."""
        lit = S.Lit(normalize(recipe(spec), prof)[0])
        n = trees[nm].n
        return [({"input": nm, "start": 0, "end": at}, S.Ref(trees[nm], 0, at)), ({"recipe": spec}, lit),
                ({"input": nm, "start": at, "end": n}, S.Ref(trees[nm], at, n))]

    def case(prof, table):
        pieces = [pc for _, pc in table]
        r = S.splice(store.get, pieces, prof)
        cert = C.certify(store.get, pieces, r.tree, r.objects)
        C.verify_certificate(cert)
        raw = BIN.encode_certificate_compact(cert)
        assert BIN.decode(raw) == cert
        return {"kind": "gen", "profile": prof, "pieces": [d for d, _ in table], "output": hx(r.tree.id),
                "digest": hx(keccak256(canonical(cert).encode("ascii"))),
                "objects": [len(cert["nodes"]), len(cert["leaves"])], "compact": hx(keccak256(raw)),
                "chain": chain_verdict(cert)["chain"]}

    cases = []
    for k in range(40):
        prof = 1 if k < 26 else 3 if k < 33 else 4
        table = edited(prof, rng.choice(names[prof])) if rng.random() < 0.6 else mixed(prof)
        cases.append(case(prof, table))
    # letters longer than Lmax: packed in chunks of 8,192 (protein) or 16,384 codes (text, DNA)
    cases.append(case(3, fixed(3, "protein", 1000, [["rnd", 31, alpha[3], 2 * 8192 + 3]])))
    cases.append(case(4, fixed(4, "text", 500, [["rnd", 32, alpha[4], 16384 + 1]])))
    cases.append(case(1, fixed(1, "dna_small", 70000, [["rep", "N", 3 * 16384]])))
    cases.append(case(1, fixed(1, "dna_runs", 12345, [["rnd", 33, "ACGTRYN", 16384], ["rep", "A", 5], ["rnd", 34, "ACGT", 16383]])))

    def ref(nm, a, b):
        return {"input": nm, "start": a, "end": b}, S.Ref(trees[nm], a, b)
    # for chain files: pieces adjacent on both sides (one block), and two inputs interleaved, moved and repeated
    lit30 = [["rnd", 35, "ACGT", 30]]
    cases.append(case(1, [ref("dna_small", 0, 70000), ref("dna_small", 70000, 100000),
                          ({"recipe": lit30}, S.Lit(normalize(recipe(lit30), 1)[0])), ref("dna_small", 100000, 150000)]))
    cases.append(case(1, [ref("dna_runs", 5000, 9000), ref("dna_small", 0, 1000), ref("dna_runs", 0, 5000),
                          ref("dna_small", 1000, 2000), ref("dna_runs", 9000, 9500), ref("dna_small", 500, 700)]))
    return cases


# ----------------------------------------------------------------------------- the fixture
def main():
    with open(os.path.join(ROOT, "tests", "vectors", "splice_vectors.json")) as f:
        vec = json.load(f)
    rng = random.Random(SEED)
    certs = {c["name"]: c["certificate"] for c in vec["certificates"]["accept"]}
    bundles = {c["name"]: c["bundle"] for c in vec["receipts"]["accept"]}
    cases = []
    for name, cert in certs.items():
        made = 0
        while made < 16:
            ops = cert_edits(rng, cert)
            if ops is None:
                continue
            made += 1
            cases.append(dict({"kind": "cert", "base": name, "ops": ops}, **cert_verdict(apply_json(cert, ops), None)))
        s = C.verify_certificate(cert)
        for bound in sorted({0, s["symbols_compared"], max(0, s["symbols_compared"] - 1), s["symbols_compared"] // 2}):
            cases.append(dict({"kind": "cert", "base": name, "ops": [], "max_symbols": bound}, **cert_verdict(cert, bound)))
        for bound in sorted({0, s["steps"], max(0, s["steps"] - 1), s["steps"] // 2}):
            cases.append(dict({"kind": "cert", "base": name, "ops": [], "max_steps": bound},
                              **cert_verdict(cert, None, bound)))
        made = 0
        while made < 6:
            ops = cert_edits(rng, cert)
            if ops is None:
                continue
            made += 1
            cases.append(dict({"kind": "encode", "base": name, "ops": ops}, **encode_verdict(apply_json(cert, ops))))
        for path, value in ((["pieces", 0, "start"], 0.0), (["profile"], True), (["output", "n"], " 1"),
                            (["output", "id"], hx(bytes(32))), (["gsq"], 2)):
            if path[0] == "pieces" and (not cert["pieces"] or "start" not in cert["pieces"][0]):
                continue
            ops = [["set", path, value]]
            cases.append(dict({"kind": "encode", "base": name, "ops": ops}, **encode_verdict(apply_json(cert, ops))))
    for name, b in bundles.items():
        made = 0
        while made < 18:
            ops = receipt_edits(rng, b)
            if ops is None:
                continue
            made += 1
            cases.append(dict({"kind": "receipt", "base": name, "ops": ops}, **receipt_verdict(apply_json(b, ops))))
    binaries = {"cert:" + k: BIN.encode_certificate(c) for k, c in certs.items()}
    binaries.update({"proof:%d" % k: BIN.encode_proof(d["json"]) for k, d in enumerate(vec["binary"]["proofs"])})
    for name, data in binaries.items():
        for _ in range(20 if name.startswith("cert:") else 40):
            ops = byte_edits(rng, data)
            cases.append(dict({"kind": "binary", "base": name, "ops": ops}, **binary_verdict(apply_bytes(data, ops))))
    cases += gen_cases(random.Random(SEED + 1), vec)
    ccases, cbases = compact_cases(random.Random(SEED + 2), certs)
    cases += ccases
    binaries.update(cbases)
    cases += chain_cases(vec, certs, bundles)
    from gl1seq.api import MAX_CERT_STEPS, MAX_CERT_SYMBOLS
    out = {"note": "certificate, receipt and binary fuzz cases with the Python reference's verdicts; see make_cert_fuzz.py",
           "seed": SEED, "max": MAX, "chain_bounds": {"max_symbols": MAX_CERT_SYMBOLS, "max_steps": MAX_CERT_STEPS},
           "binary_bases": {k: hx(keccak256(b)) for k, b in binaries.items()}, "cases": cases}
    path = os.path.join(HERE, "cert_fuzz_expected.json")
    if "--check" in sys.argv:
        with open(path) as f:
            if json.load(f) != json.loads(json.dumps(out)):
                print("MISMATCH: cert_fuzz_expected.json differs from the Python reference")
                return 1
        print("certificate fuzz fixture matches the Python reference")
        return 0
    with open(path, "w") as f:
        json.dump(out, f, separators=(",", ":"))
        f.write("\n")
    by_kind = {}
    for c in cases:
        k = by_kind.setdefault(c["kind"], [0, 0])
        k[0] += 1
        k[1] += c.get("ok", True)
    print("wrote", path, os.path.getsize(path), "bytes;", ", ".join("%s %d (%d accepted)" % (k, v[0], v[1]) for k, v in by_kind.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
