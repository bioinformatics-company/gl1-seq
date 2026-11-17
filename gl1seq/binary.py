"""Binary encodings of range proofs and splice certificates (SPEC §6.1).

The JSON forms (`proof.prove`, `certify.certify`) carry every object as a hexadecimal string, so
they are about twice the size of the objects themselves. The binary forms carry the same content
with nothing but lengths around the objects; ids are recomputed by the verifier from the header,
not transmitted. Both forms verify identically: `decode_*` returns the JSON form.

    envelope    = "GSQ" | 0x03 | kind:u8 | body          (exactly; no trailing bytes)
    kind 0x01   range proof:  profile:u8 | n:u64 | top:32 | start:u64 | end:u64 | objects
    kind 0x02   splice certificate:
                profile:u8 | uvarint(#inputs) | #inputs x (n:u64 | top:32)
                | uvarint(#pieces) | pieces | n:u64 | top:32 | objects
    piece       = 0x00 | uvarint(input) | uvarint(start) | uvarint(end)
                | 0x01 | uvarint(len) | len codes (one byte each)
    objects     = uvarint(#nodes) | #nodes x (uvarint(len) | node) | uvarint(#leaves) | #leaves x (uvarint(len) | leaf)

    kind 0x03   compact splice certificate: the same JSON certificate as kind 0x02, with literal
                letters packed by the leaf codec and every output object that the certificate's
                own input objects and letters determine written as a derivation instead of bytes:
                profile:u8 | uvarint(#inputs) | #inputs x (n:u64 | top:32)
                | uvarint(#pieces) | cpieces | n:u64 | top:32 | cobjects
    cpiece      = 0x00 | uvarint(input) | uvarint(start) | uvarint(end)
                | 0x01 | uvarint(len) | len codes (one byte each; shorter for a few letters)
                | 0x02 | uvarint(len) | ceil(len / Lmax) x (uvarint(b) | b leaf bytes)
                  (chunk j is the canonical leaf encoding of codes [j Lmax, min((j + 1) Lmax, len)))
    cobjects    = uvarint(#nodes) | #nodes x cnode | uvarint(#leaves) | #leaves x cleaf
    cnode       = 0x00 | uvarint(len) | node                                  a node as is
                | 0x01 | uvarint(base) | level:u8 | uvarint(#ops) | ops       encode_node(level, children)
    op          = 0x00 | uvarint(i) | uvarint(j)          children [i, j) of node `base`, i < j
                | 0x01 | hash:32 | uvarint(len)          one more child (len >= 1)
    cleaf       = 0x00 | uvarint(len) | leaf                                  a leaf as is
                | 0x01 | uvarint(#segs) | segs                               encode_leaf(family, codes)
    seg         = 0x00 | uvarint(leaf) | uvarint(a) | uvarint(b)    codes [a, b) of leaf `leaf`, a < b
                | 0x01 | uvarint(piece) | uvarint(a) | uvarint(b)   codes [a, b) of a letters piece
    `base` and `leaf` index entries of the same list that are written as is (never a derivation);
    a derived node has 1-64 children, a derived leaf 1-Lmax codes. Decoding yields the JSON
    certificate with every object's bytes in its list position, so verification is unchanged
    (THEORY Proposition 6.4): the encoding saves bytes, never checks. Decoders take a bound on the
    bytes they build from their caller (a derivation of a few bytes can stand for a 16-kB leaf).

uvarints are minimal LEB128 (SPEC §1). A decoder MUST refuse anything else: a wrong magic, version
or kind, a non-minimal or overlong varint, a count or length running past the end, an object over
the largest object size (node 2,563 bytes, leaf 16,389), trailing bytes, and in kind 0x03 an empty
object written as is, a reference to a missing or derived entry, a base that does not decode as a
node, a source leaf that does not decode strictly in the profile's family, a range outside its
source, a chunk that is not the canonical leaf of its codes, letters of another family, and (when
the caller gives a bound) more bytes built than the bound.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from .alphabet import get_profile, render
from .tree import seq_id

MAGIC = b"GSQ\x03"
KIND_RANGE, KIND_SPLICE, KIND_SPLICE_COMPACT = 0x01, 0x02, 0x03
MAX_NODE, MAX_LEAF = 3 + 40 * 64, 5 + 16384
_CODES = {"nuc": (0, 15), "aa": (0, 27), "byte": (0x21, 0x7E)}


class BinaryError(ValueError):
    pass


def _uv(x: int) -> bytes:
    if x < 0 or x >= 1 << 64:
        raise BinaryError("varint out of range")
    out = bytearray()
    while True:
        b = x & 0x7F
        x >>= 7
        if x:
            out.append(b | 0x80)
        else:
            out.append(b)
            return bytes(out)


class _Reader:
    def __init__(self, b: bytes):
        self.b, self.i = b, 0

    def take(self, k: int) -> bytes:
        if k < 0 or self.i + k > len(self.b):
            raise BinaryError("truncated")
        x = self.b[self.i:self.i + k]
        self.i += k
        return x

    def u8(self) -> int:
        return self.take(1)[0]

    def u64(self) -> int:
        return int.from_bytes(self.take(8), "big")

    def uv(self) -> int:
        x = shift = 0
        for j in range(10):
            c = self.u8()
            x |= (c & 0x7F) << shift
            if not c & 0x80:
                if j and c == 0:
                    raise BinaryError("non-minimal varint")
                if x >= 1 << 64:
                    raise BinaryError("varint out of range")
                return x
            shift += 7
        raise BinaryError("overlong varint")

    def count(self, unit: int) -> int:
        k = self.uv()
        if k * unit > len(self.b) - self.i:
            raise BinaryError("count runs past the end")
        return k

    def end(self) -> None:
        if self.i != len(self.b):
            raise BinaryError("trailing bytes")


def _hx(s: str) -> bytes:
    t = s[2:] if isinstance(s, str) and s.startswith("0x") else s
    if not isinstance(t, str) or len(t) % 2 or any(c not in "0123456789abcdefABCDEF" for c in t):
        raise BinaryError("malformed hex string")
    return bytes.fromhex(t)


def _profile(profile: int):
    try:
        return get_profile(profile)
    except (KeyError, ValueError, TypeError):
        raise BinaryError("unknown profile %r" % (profile,)) from None


def _u64(v, what: str) -> int:
    """The JSON verifier's integer rule (certify._uint): an encoder must not turn a refused document
    into an accepted binary by coercing a float, a boolean or a padded string."""
    from .certify import CertError, _uint
    try:
        return _uint(v, what)
    except CertError as e:
        raise BinaryError(str(e)) from None


def _top(v) -> bytes:
    b = _hx(v)
    if len(b) != 32:
        raise BinaryError("a top hash has 32 bytes")
    return b


def _objects(nodes: List[str], leaves: List[str]) -> bytes:
    """Objects as the decoder reads them back: none empty, none larger than the largest valid node
    or leaf (an encoder must never write what its decoder refuses)."""
    out = bytearray()
    for lst, cap in ((nodes, MAX_NODE), (leaves, MAX_LEAF)):
        out += _uv(len(lst))
        for x in lst:
            b = _hx(x)
            if not b:
                raise BinaryError("objects are never empty")
            if len(b) > cap:
                raise BinaryError("object larger than any valid object")
            out += _uv(len(b)) + b
    return bytes(out)


def _read_objects(r: _Reader) -> Tuple[List[str], List[str]]:
    res = []
    for cap in (MAX_NODE, MAX_LEAF):
        k = r.count(2)
        lst = []
        for _ in range(k):
            ln = r.uv()
            if ln > cap:
                raise BinaryError("object larger than any valid object")
            lst.append("0x" + r.take(ln).hex())
        res.append(lst)
    return res[0], res[1]


# ----------------------------------------------------------------------------- range proofs
def encode_proof(p: dict) -> bytes:
    """The binary form of a JSON range proof. The header is checked as the JSON verifier checks it
    (gsq 3, strict integers, a 32-byte top, an `id`, if given, that hashes from the header), since
    the binary form drops the id and the decoder recomputes it."""
    if not isinstance(p, dict) or type(p.get("gsq")) is not int or p.get("gsq") != 3 or p.get("kind") != "range":
        raise BinaryError("not a gl1-seq range proof")
    try:
        profile = _u64(p["profile"], "profile")
        _profile(profile)
        n, top = _u64(p["n"], "n"), _top(p["top"])
        start, end = _u64(p["start"], "start"), _u64(p["end"], "end")
        if "id" in p and _hx(p["id"]) != seq_id(profile, n, top):
            raise BinaryError("the header does not hash to the id")
        nodes, leaves = p.get("nodes", []), p.get("leaves", [])
        if not isinstance(nodes, list) or not isinstance(leaves, list):
            raise BinaryError("nodes and leaves are lists")
    except KeyError as e:
        raise BinaryError("missing field %s" % e) from None
    return (MAGIC + bytes([KIND_RANGE, profile]) + n.to_bytes(8, "big") + top
            + start.to_bytes(8, "big") + end.to_bytes(8, "big") + _objects(nodes, leaves))


def decode_proof(b: bytes) -> dict:
    r = _Reader(bytes(b))
    if r.take(4) != MAGIC or r.u8() != KIND_RANGE:
        raise BinaryError("not a gl1-seq binary range proof")
    profile = r.u8()
    _profile(profile)
    n, top, start, end = r.u64(), r.take(32), r.u64(), r.u64()
    nodes, leaves = _read_objects(r)
    r.end()
    return {"gsq": 3, "kind": "range", "id": "0x" + seq_id(profile, n, top).hex(), "profile": profile, "n": n,
            "top": "0x" + top.hex(), "start": start, "end": end, "nodes": nodes, "leaves": leaves}


# ----------------------------------------------------------------------------- splice certificates
def encode_certificate(c: dict) -> bytes:
    """The binary form of a JSON splice certificate. Every field is read through the JSON
    verifier's own parser (certify._parse: strict integers and hex, letters of the profile in
    uppercase without whitespace, ids that hash from their headers, pieces inside their inputs'
    numbering), so encoding never turns a refused certificate into an accepted one."""
    from .certify import CertError, Lit, _parse
    try:
        profile, inputs, pieces, out_tree, nodes, leaves = _parse(c)
    except CertError as e:
        raise BinaryError(str(e)) from None
    _profile(profile)
    out = bytearray(MAGIC + bytes([KIND_SPLICE, profile]))
    out += _uv(len(inputs))
    for t in inputs:
        out += t.n.to_bytes(8, "big") + t.top
    out += _uv(len(pieces))
    for pc, d in zip(pieces, c.get("pieces", [])):
        if isinstance(pc, Lit):
            out += b"\x01" + _uv(len(pc.codes)) + bytes(pc.codes)
        else:
            out += b"\x00" + _uv(_u64(d["input"], "piece input")) + _uv(pc.start) + _uv(pc.end)
    out += out_tree.n.to_bytes(8, "big") + out_tree.top
    out += _objects(["0x" + x.hex() for x in nodes], ["0x" + x.hex() for x in leaves])
    return bytes(out)


def decode_certificate(b: bytes) -> dict:
    r = _Reader(bytes(b))
    if r.take(4) != MAGIC or r.u8() != KIND_SPLICE:
        raise BinaryError("not a gl1-seq binary splice certificate")
    profile = r.u8()
    prof = _profile(profile)
    inputs = []
    for _ in range(r.count(40)):
        n, top = r.u64(), r.take(32)
        inputs.append({"id": "0x" + seq_id(profile, n, top).hex(), "n": n, "top": "0x" + top.hex()})
    pieces = []
    for _ in range(r.count(2)):
        tag = r.u8()
        if tag == 0:
            k, s, e = r.uv(), r.uv(), r.uv()
            pieces.append({"input": k, "start": s, "end": e})
        elif tag == 1:
            codes = r.take(r.uv())
            lo, hi = _CODES[prof.family]
            if codes and (min(codes) < lo or max(codes) > hi):
                raise BinaryError("literal code outside the profile's alphabet")
            pieces.append({"letters": render(codes, profile)})
        else:
            raise BinaryError("unknown piece tag")
    n, top = r.u64(), r.take(32)
    nodes, leaves = _read_objects(r)
    r.end()
    return {"gsq": 3, "kind": "splice", "profile": prof.id, "inputs": inputs, "pieces": pieces,
            "output": {"id": "0x" + seq_id(profile, n, top).hex(), "n": n, "top": "0x" + top.hex()},
            "nodes": nodes, "leaves": leaves}


# ----------------------------------------------------------------------------- compact certificates
def _lmax(profile: int) -> int:
    from .segment import SEG
    return SEG[_profile(profile).family].lmax


def _pack_letters(codes: bytes, profile: int) -> bytes:
    """Letters as canonical leaf encodings of consecutive chunks of Lmax codes (the last shorter)."""
    from .leafcodec import encode_leaf
    fam, lm = _profile(profile).family, _lmax(profile)
    out = bytearray(_uv(len(codes)))
    for i in range(0, len(codes), lm):
        leaf = encode_leaf(fam, codes[i:i + lm])
        out += _uv(len(leaf)) + leaf
    return bytes(out)


def _read_letters(r: "_Reader", profile: int) -> bytes:
    from .leafcodec import LeafError, decode_leaf, encode_leaf
    fam, lm = _profile(profile).family, _lmax(profile)
    total = r.uv()
    if total > len(r.b) * 8:                 # a chunk of b bytes holds fewer than 8 b codes
        raise BinaryError("letters run past the end")
    codes = bytearray()
    while len(codes) < total:
        ln = r.uv()
        if ln > MAX_LEAF:
            raise BinaryError("letters chunk larger than any leaf")
        raw = r.take(ln)
        try:
            f, c = decode_leaf(raw)
        except LeafError as e:
            raise BinaryError("letters chunk: %s" % e) from None
        if f != fam:
            raise BinaryError("letters of another family")
        if len(c) != min(lm, total - len(codes)) or encode_leaf(fam, c) != raw:
            raise BinaryError("letters chunk of the wrong length")
        codes += c
    return bytes(codes)


def _positions(top: bytes, n: int, node_kids: Dict[bytes, list], leaf_ix: Dict[bytes, int],
               leaf_pos: Dict[int, Tuple[int, int]], node_seen: set) -> None:
    """First positions of the certificate's leaves under `top` (each node expanded once: the
    identical subtrees of a run of repeated symbols would otherwise be visited exponentially often)."""
    stack = [(top, 0, n)]
    while stack:
        h, start, span = stack.pop()
        kids = node_kids.get(h)
        if kids is not None:
            if h in node_seen:
                continue
            node_seen.add(h)
            s = start + span
            for ch, ln in reversed(kids):
                s -= ln
                stack.append((ch, s, ln))
        elif h in leaf_ix:
            leaf_pos.setdefault(leaf_ix[h], (start, start + span))


def _seg_bytes(segs) -> int:
    return len(_uv(len(segs))) + sum(1 + len(_uv(a)) + len(_uv(b)) + len(_uv(c)) for _, a, b, c in segs)


def encode_certificate_compact(c: dict) -> bytes:
    """The compact binary form (kind 0x03) of a JSON splice certificate. Fields are read through
    the verifier's parser, as for kind 0x02. Every input-side object is written as is; an output
    leaf is written as the codes of the input leaves and letters it consists of, and an output
    node as children copied from an input node plus new children, whenever that is shorter and
    rebuilds exactly the same bytes. decode(encode_certificate_compact(c)) is the JSON form of c."""
    head, pieces, tail, nodes, leaves = _compact_parts(c)
    return bytes(head + _uv(len(pieces)) + b"".join(pieces) + tail
                 + _uv(len(nodes)) + b"".join(nodes) + _uv(len(leaves)) + b"".join(leaves))


def _compact_parts(c: dict):
    """(header, piece entries, output header, node entries, leaf entries) of the compact form."""
    from .certify import CertError, Lit, _parse
    from .hashing import K
    from .leafcodec import LeafError, decode_leaf, encode_leaf, leaf_hash
    from .tree import decode_node, encode_node
    try:
        profile, inputs, pieces, out_tree, nodes, leaves = _parse(c)
    except CertError as e:
        raise BinaryError(str(e)) from None
    prof = _profile(profile)
    fam = prof.family
    head = bytearray(MAGIC + bytes([KIND_SPLICE_COMPACT, profile]))
    head += _uv(len(inputs))
    for t in inputs:
        head += t.n.to_bytes(8, "big") + t.top
    piece_entries = []
    for pc, d in zip(pieces, c.get("pieces", [])):
        if isinstance(pc, Lit):
            packed = b"\x02" + _pack_letters(bytes(pc.codes), profile)
            plain = b"\x01" + _uv(len(pc.codes)) + bytes(pc.codes)     # shorter for a few letters
            piece_entries.append(packed if len(packed) < len(plain) else plain)
        else:
            piece_entries.append(b"\x00" + _uv(_u64(d["input"], "piece input")) + _uv(pc.start) + _uv(pc.end))
    tail = out_tree.n.to_bytes(8, "big") + out_tree.top
    for lst, cap in ((nodes, MAX_NODE), (leaves, MAX_LEAF)):
        for x in lst:
            if not x or len(x) > cap:
                raise BinaryError("object larger than any valid object" if x else "objects are never empty")

    # decoded objects (an undecodable one is written as is: the verifier will refuse it)
    node_kids: Dict[bytes, list] = {}
    node_dec: Dict[int, Tuple[int, list]] = {}
    for i, x in enumerate(nodes):
        try:
            lv, kids = decode_node(x)
        except ValueError:
            continue
        node_dec[i] = (lv, kids)
        node_kids.setdefault(K(x), kids)
    leaf_ix: Dict[bytes, int] = {}
    leaf_codes: Dict[int, bytes] = {}
    for i, x in enumerate(leaves):
        try:
            f, codes = decode_leaf(x)
        except LeafError:
            continue
        if f == fam:
            leaf_codes[i] = codes
            leaf_ix.setdefault(leaf_hash(x), i)
    node_ix = {K(x): i for i, x in reversed(list(enumerate(nodes)))}

    # which objects belong to the inputs (written as is) and where the inputs' leaves lie
    in_nodes: set = set()
    in_leaf_pos: List[Dict[int, Tuple[int, int]]] = []
    for t in inputs:
        pos: Dict[int, Tuple[int, int]] = {}
        seen: set = set()
        _positions(t.top, t.n, node_kids, leaf_ix, pos, seen)
        in_nodes |= {node_ix[h] for h in seen}
        in_leaf_pos.append(pos)
    in_leaves = {i for pos in in_leaf_pos for i in pos}
    out_leaf_pos: Dict[int, Tuple[int, int]] = {}
    _positions(out_tree.top, out_tree.n, node_kids, leaf_ix, out_leaf_pos, set())

    # output offsets of the pieces, and each input's leaves sorted by start. Positions come from the
    # lengths that nodes claim, which a malformed certificate may misstate (the walk refuses it), so
    # a leaf is derived only from leaves whose claimed span is their real length, and only when the
    # pieces are well formed and add up to the output's length: an encoder must write nothing its
    # decoder refuses (Proposition 6.4a), and a certificate it cannot derive is written as is.
    plens = [len(pc.codes) if isinstance(pc, Lit) else pc.end - pc.start for pc in pieces]
    derive_leaves = all(ln >= 0 for ln in plens) and sum(plens) == out_tree.n
    starts, x = [], 0
    for ln in plens:
        starts.append(x)
        x += max(ln, 0)
    total = x
    by_start = [sorted((s, e, i) for i, (s, e) in pos.items() if 0 <= s and e - s == len(leaf_codes[i]))
                for pos in in_leaf_pos]
    tree_index = {}
    for k, t in enumerate(inputs):
        tree_index.setdefault(t, k)

    def cover(k: int, u: int, v: int, segs: list) -> bool:
        """Codes [u, v) of input k as segments of its literal leaves."""
        import bisect
        lst = by_start[k]
        while u < v:
            j = bisect.bisect_right(lst, (u, float("inf"), 0)) - 1
            if j < 0 or not lst[j][0] <= u < lst[j][1]:
                return False
            s, e, i = lst[j]
            b = min(v, e)
            segs.append((0, i, u - s, b - s))
            u = b
        return True

    def leaf_from_pieces(s: int, e: int) -> Optional[list]:
        import bisect
        if not 0 <= s < e <= total:
            return None
        segs: list = []
        j = bisect.bisect_right(starts, s) - 1
        if j < 0:
            return None
        while s < e and j < len(pieces):
            pc, p0 = pieces[j], starts[j]
            a, b = s - p0, min(e, p0 + plens[j]) - p0
            if b > a:
                if isinstance(pc, Lit):
                    segs.append((1, j, a, b))
                else:
                    k = tree_index[pc.tree]
                    if not cover(k, pc.start + a, pc.start + b, segs):
                        return None
                s = p0 + b
            j += 1
        return segs if s == e and segs else None

    def rebuilt(segs) -> Optional[bytes]:
        """The leaf the decoder builds from `segs`, under the decoder's own rules, or None."""
        codes = bytearray()
        for kind, src, a, b in segs:
            c = leaf_codes[src] if kind == 0 else pieces[src].codes
            if not 0 <= a < b <= len(c) or len(codes) + b - a > lm:
                return None
            codes += c[a:b]
        return encode_leaf(fam, bytes(codes)) if codes else None

    lm = _lmax(profile)
    entries_l: List[bytes] = []
    for i, x in enumerate(leaves):
        lit = b"\x00" + _uv(len(x)) + x
        best = lit
        if derive_leaves and i not in in_leaves and i in out_leaf_pos and i in leaf_codes:
            try:
                segs = leaf_from_pieces(*out_leaf_pos[i])
                if segs is not None and _seg_bytes(segs) + 1 < len(lit) and rebuilt(segs) == x:
                    best = b"\x01" + _uv(len(segs)) + b"".join(
                        bytes([kind]) + _uv(src) + _uv(a) + _uv(b) for kind, src, a, b in segs)
            except (BinaryError, ValueError, IndexError, KeyError):
                best = lit                 # an inconsistency the walk will refuse: no derivation
        entries_l.append(best)

    # output nodes: children copied from the input node that shares most of them
    holders: Dict[Tuple[bytes, int], List[int]] = {}
    for i in sorted(in_nodes):
        if i in node_dec:
            for it in node_dec[i][1]:
                holders.setdefault((bytes(it[0]), it[1]), []).append(i)
    entries_n: List[bytes] = []
    for i, x in enumerate(nodes):
        lit = b"\x00" + _uv(len(x)) + x
        best = lit
        if i not in in_nodes and i in node_dec:
            lv, kids = node_dec[i]
            score: Dict[int, int] = {}
            for it in kids:
                for j in holders.get((bytes(it[0]), it[1]), ()):
                    score[j] = score.get(j, 0) + 1
            if score:
                base = min(score, key=lambda j: (-score[j], j))
                bk = [(bytes(h), ln) for h, ln in node_dec[base][1]]
                where: Dict[Tuple[bytes, int], int] = {}
                for p, it in enumerate(bk):
                    where.setdefault(it, p)
                ops = bytearray()
                nops, q = 0, 0
                kk = [(bytes(h), ln) for h, ln in kids]
                while q < len(kk):
                    p = where.get(kk[q])
                    if p is None:
                        ops += b"\x01" + kk[q][0] + _uv(kk[q][1])
                        q += 1
                    else:
                        r = 1
                        while q + r < len(kk) and p + r < len(bk) and kk[q + r] == bk[p + r]:
                            r += 1
                        ops += b"\x00" + _uv(p) + _uv(p + r)
                        q += r
                    nops += 1
                der = b"\x01" + _uv(base) + bytes([lv]) + _uv(nops) + bytes(ops)
                if len(der) < len(lit) and encode_node(lv, kk) == x:
                    best = der
        entries_n.append(best)
    return bytes(head), piece_entries, tail, entries_n, entries_l


def decode_certificate_compact(b: bytes, max_bytes: Optional[int] = None) -> dict:
    """The JSON form of a compact certificate (kind 0x03); raises BinaryError on anything else.

    Derivations make the decoded certificate larger than its encoding (a derived leaf of a few
    bytes stands for up to Lmax codes), and decoding happens before the walk's work bounds apply,
    so a caller that decodes untrusted bytes passes `max_bytes`, a bound on the bytes of objects and
    letters the decoder builds (the reference service uses its symbol budget). A derived node's
    children are counted, and a derived leaf's codes, before anything is copied."""
    from .leafcodec import LeafError, decode_leaf, encode_leaf
    from .tree import decode_node, encode_node
    built = 0

    def grow(k: int) -> None:
        nonlocal built
        built += k
        if max_bytes is not None and built > max_bytes:
            raise BinaryError("decoded certificate larger than the bound of %d bytes" % max_bytes)
    r = _Reader(bytes(b))
    if r.take(4) != MAGIC or r.u8() != KIND_SPLICE_COMPACT:
        raise BinaryError("not a gl1-seq compact splice certificate")
    profile = r.u8()
    prof = _profile(profile)
    fam, lm = prof.family, _lmax(profile)
    inputs = []
    for _ in range(r.count(40)):
        n, top = r.u64(), r.take(32)
        inputs.append({"id": "0x" + seq_id(profile, n, top).hex(), "n": n, "top": "0x" + top.hex()})
    pieces, letters = [], {}
    for _ in range(r.count(2)):
        tag = r.u8()
        if tag == 0:
            k, s, e = r.uv(), r.uv(), r.uv()
            pieces.append({"input": k, "start": s, "end": e})
        elif tag in (1, 2):
            if tag == 2:
                codes = _read_letters(r, profile)
            else:
                codes = r.take(r.uv())
                lo, hi = _CODES[fam]
                if codes and (min(codes) < lo or max(codes) > hi):
                    raise BinaryError("literal code outside the profile's alphabet")
            grow(len(codes))
            letters[len(pieces)] = codes
            pieces.append({"letters": render(codes, profile)})
        else:
            raise BinaryError("unknown piece tag")
    n, top = r.u64(), r.take(32)

    def entries(cap: int, derived) -> list:
        lst = []
        for _ in range(r.count(2)):
            tag = r.u8()
            if tag == 0:
                ln = r.uv()
                if ln == 0 or ln > cap:
                    raise BinaryError("object larger than any valid object" if ln else "objects are never empty")
                lst.append(r.take(ln))
            elif tag == 1:
                lst.append(derived())
            else:
                raise BinaryError("unknown object tag")
        return lst

    def node_desc():
        base, level = r.uv(), r.u8()
        ops = []
        for _ in range(r.count(3)):
            op = r.u8()
            if op == 0:
                i, j = r.uv(), r.uv()
                if not i < j:
                    raise BinaryError("empty or reversed child range")
                ops.append((0, i, j))
            elif op == 1:
                h, ln = r.take(32), r.uv()
                if ln < 1:
                    raise BinaryError("a node child spans at least one symbol")
                ops.append((1, h, ln))
            else:
                raise BinaryError("unknown node op")
        if not ops:
            raise BinaryError("a derived node has children")
        return ("node", base, level, ops)

    def leaf_desc():
        segs = []
        for _ in range(r.count(4)):
            kind, src, a, z = r.u8(), r.uv(), r.uv(), r.uv()
            if kind not in (0, 1) or not a < z:
                raise BinaryError("bad leaf segment")
            segs.append((kind, src, a, z))
        if not segs:
            raise BinaryError("a derived leaf has segments")
        return ("leaf", segs)

    raw_nodes = entries(MAX_NODE, node_desc)
    raw_leaves = entries(MAX_LEAF, leaf_desc)
    r.end()

    kids_cache: Dict[int, list] = {}

    def literal_kids(j: int) -> list:
        if not 0 <= j < len(raw_nodes) or not isinstance(raw_nodes[j], bytes):
            raise BinaryError("a derived node names a missing or derived base")
        if j not in kids_cache:
            try:
                kids_cache[j] = decode_node(raw_nodes[j])[1]
            except ValueError as e:
                raise BinaryError("base node: %s" % e) from None
        return kids_cache[j]

    nodes = []
    for x in raw_nodes:
        if isinstance(x, bytes):
            grow(len(x))
            nodes.append(x)
            continue
        _, base, level, ops = x
        bk = literal_kids(base)
        count = 0
        for op in ops:                      # ranges first, then the count: nothing is copied yet
            if op[0] == 0:
                if op[2] > len(bk):
                    raise BinaryError("child range outside the base node")
                count += op[2] - op[1]
            else:
                count += 1
        if count > 64:
            raise BinaryError("derived node: bad node shape")
        kids = []
        for op in ops:
            if op[0] == 0:
                kids.extend(bk[op[1]:op[2]])
            else:
                kids.append((op[1], op[2]))
        try:
            nodes.append(encode_node(level, kids))
        except ValueError as e:
            raise BinaryError("derived node: %s" % e) from None
        grow(len(nodes[-1]))

    codes_cache: Dict[int, bytes] = {}

    def literal_codes(j: int) -> bytes:
        if not 0 <= j < len(raw_leaves) or not isinstance(raw_leaves[j], bytes):
            raise BinaryError("a derived leaf names a missing or derived leaf")
        if j not in codes_cache:
            try:
                f, c = decode_leaf(raw_leaves[j])
            except LeafError as e:
                raise BinaryError("source leaf: %s" % e) from None
            if f != fam:
                raise BinaryError("source leaf of another family")
            codes_cache[j] = c
        return codes_cache[j]

    leaves = []
    for x in raw_leaves:
        if isinstance(x, bytes):
            grow(len(x))
            leaves.append(x)
            continue
        acc = bytearray()
        for kind, src, a, z in x[1]:
            if kind == 0:
                c = literal_codes(src)
            else:
                if src not in letters:
                    raise BinaryError("a derived leaf names a missing letters piece")
                c = letters[src]
            if z > len(c):
                raise BinaryError("leaf segment outside its source")
            if len(acc) + z - a > lm:        # counted before the copy
                raise BinaryError("derived leaf longer than Lmax")
            acc += c[a:z]
        leaves.append(encode_leaf(fam, bytes(acc)))
        grow(len(leaves[-1]))
    return {"gsq": 3, "kind": "splice", "profile": prof.id, "inputs": inputs, "pieces": pieces,
            "output": {"id": "0x" + seq_id(profile, n, top).hex(), "n": n, "top": "0x" + top.hex()},
            "nodes": ["0x" + x.hex() for x in nodes], "leaves": ["0x" + x.hex() for x in leaves]}


def encode(obj: dict, compact: bool = True) -> bytes:
    """The binary form of a range proof or splice certificate (certificates compact by default)."""
    if obj.get("kind") == "range":
        return encode_proof(obj)
    return encode_certificate_compact(obj) if compact else encode_certificate(obj)


def decode(b: bytes, max_bytes: Optional[int] = None) -> dict:
    """The JSON form of any binary object. `max_bytes` bounds what a compact certificate may
    decode to (the other kinds decode to no more than their own size)."""
    if len(b) < 5 or bytes(b[:4]) != MAGIC:
        raise BinaryError("not a gl1-seq binary object")
    if b[4] == KIND_RANGE:
        return decode_proof(b)
    if b[4] == KIND_SPLICE_COMPACT:
        return decode_certificate_compact(b, max_bytes)
    return decode_certificate(b)
