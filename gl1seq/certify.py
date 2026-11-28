"""Splice certificates: non-interactive proofs that a canonical tree is a piece table of others.

A certificate states that the sequence with id `output` is the concatenation of `pieces` — ranges
of input sequences given by id, and literal letters — and carries the node and leaf preimages a
verifier needs to check it (SPEC §9.1):

    {"gsq": 3, "kind": "splice", "profile": 1,
     "inputs": [{"id": "0x..", "n": 46709983, "top": "0x.."}],
     "pieces": [{"input": 0, "start": 0, "end": 1000}, {"letters": "ACGT"},
                {"input": 0, "start": 1001, "end": 46709983}],
     "output": {"id": "0x..", "n": 46709986, "top": "0x.."},
     "nodes": ["0x01.."], "leaves": ["0x02.."]}

Verification walks the output tree and the inputs' range frontiers side by side from the left.
Equal items (same hash, level and length) stand for equal content (Keccak-256 binding) and are
skipped whole; unequal ones are expanded; unequal leaves are decoded and compared symbol by
symbol. Every output object the walk expands is checked against the local validity rules of
SPEC §4-§5 at its position (last or not). A whole output subtree may be taken from an input only
if, in that input, it was not the rightmost item of its level, or it is the rightmost item of the
output too: a subtree's validity as an inner item does not depend on its neighbours (Lmin >= k,
item-local flags), but the rightmost subtree of an input was only ever checked as last.

If the inputs are canonical trees (registered on chain, or verified once), an accepted
certificate proves `output = F(P, concat(pieces))`: the content by the walk, the canonicality by
Theorem 2 of THEORY.md applied to every output object, expanded or inherited. The certificate
holds the objects near the seams only: O(#pieces x (Lmax + depth x G_MAX)) bytes where anchors
have their usual density, whatever the length of the sequences. No challenger, challenge window
or re-execution of the cut rule outside the re-cut leaves is involved.
"""
from __future__ import annotations

from collections import deque
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .alphabet import get_profile, normalize, render
from .hashing import K, u64
from .leafcodec import LeafError, decode_leaf, encode_leaf, leaf_hash
from .segment import leaf_is_valid, node_is_valid
from .splice import Lit, Piece, Ref, SpliceResult, Tree, splice
from .tree import decode_node, seq_id

CERT_KIND = "splice"
MAX_NODE_BYTES, MAX_LEAF_BYTES = 3 + 40 * 64, 5 + 16384      # the largest valid node and leaf (SPEC §6.1)


class CertError(ValueError):
    pass


_HEX = frozenset("0123456789abcdefABCDEF")


def _hx(s) -> bytes:
    """Bytes of a hex string (optional 0x prefix, even length, hex digits only)."""
    if isinstance(s, (bytes, bytearray)):
        return bytes(s)
    if not isinstance(s, str):
        raise CertError("expected a hex string")
    t = s[2:] if s.startswith("0x") else s
    if len(t) % 2 or not _HEX.issuperset(t):
        raise CertError("malformed hex string")
    return bytes.fromhex(t)


def _uint(v, what: str) -> int:
    """A u64 given as a JSON integer or a string of decimal digits (not a float or a boolean, which
    int() would silently accept). Every integer of a certificate, receipt or history is a u64."""
    if isinstance(v, bool):
        raise CertError("%s must be an integer" % what)
    if isinstance(v, int):
        x = v
    elif isinstance(v, str) and v.isascii() and v.isdigit() and len(v) <= 20:
        x = int(v)
    else:
        raise CertError("%s must be an integer below 2^64" % what)
    if x < 0:
        raise CertError("%s must not be negative" % what)
    if x >= 1 << 64:
        raise CertError("%s must be below 2^64" % what)
    return x


def loads(text):
    """A gl1-seq JSON document (certificate, receipt, history, proof) from text, refusing what a
    plain json.loads would resolve silently: a repeated key (two readers could keep different
    values), NaN and infinities, and numbers with a fraction or an exponent (SPEC §10.1)."""
    import json
    if isinstance(text, (bytes, bytearray)):
        if bytes(text[:3]) == b"\xef\xbb\xbf":
            raise CertError("JSON text must not start with a byte-order mark")
        try:
            text = bytes(text).decode("utf-8")
        except UnicodeDecodeError as e:
            raise CertError("JSON text must be UTF-8: %s" % e) from None

    def pairs(kv):
        d = {}
        for k, v in kv:
            if k in d:
                raise CertError("repeated key %r" % k)
            d[k] = v
        return d

    def no_float(x):
        raise CertError("numbers are integers, not %s" % x)

    def no_constant(x):
        raise CertError("%s is not JSON" % x)
    try:
        return json.loads(text, object_pairs_hook=pairs, parse_float=no_float, parse_constant=no_constant)
    except CertError:
        raise
    except (ValueError, RecursionError) as e:
        raise CertError("not JSON: %s" % e) from None


def _x(b: bytes) -> str:
    return "0x" + b.hex()


def _is_gsq3(doc: dict) -> bool:
    """`"gsq": 3` exactly: a JSON integer (3.0 or true would pass a plain == test)."""
    v = doc.get("gsq")
    return type(v) is int and v == 3


# ----------------------------------------------------------------------------- object sources
class _CertSource:
    """Objects of a certificate, by hash."""

    def __init__(self, nodes: Sequence[bytes], leaves: Sequence[bytes]):
        self.nodes = {K(x): x for x in nodes if x[:1] == b"\x01"}
        self.leaves = {leaf_hash(x): x for x in leaves}

    def node(self, h: bytes) -> Optional[bytes]:
        return self.nodes.get(h)

    def leaf(self, h: bytes) -> Optional[bytes]:
        return self.leaves.get(h)


class _StoreSource:
    """Objects of a store (plus new objects), recording which ones the walk needed."""

    def __init__(self, get: Callable[[bytes], Optional[bytes]], extra: Optional[Dict[bytes, bytes]] = None):
        self.get, self.extra = get, extra or {}
        self.used_nodes: Dict[bytes, bytes] = {}
        self.used_leaves: Dict[bytes, bytes] = {}

    def _raw(self, h: bytes) -> Optional[bytes]:
        x = self.extra.get(h)
        if x is None:
            x = self.get(h)
        return None if x is None else bytes(x)

    def node(self, h: bytes) -> Optional[bytes]:
        x = self._raw(h)
        if x is None or x[:1] != b"\x01" or K(x) != h:
            return None
        self.used_nodes.setdefault(h, x)
        return x

    def leaf(self, h: bytes) -> Optional[bytes]:
        x = self._raw(h)
        if x is None or leaf_hash(x) != h:
            return None
        self.used_leaves.setdefault(h, x)
        return x


# ----------------------------------------------------------------------------- the walk
class _Walk:
    """Checks that the output tree's content equals the pieces, and that every output object is
    locally valid at its position, reading objects from `src` (THEORY, Theorem 6)."""

    def __init__(self, src, profile: int, max_symbols: Optional[int] = None, max_steps: Optional[int] = None):
        self.src = src
        self.prof = get_profile(profile)
        self.fam = self.prof.family
        self.max_symbols = max_symbols
        self.max_steps = max_steps
        self.compared = 0          # symbols decoded and compared
        self.steps = 0             # iterations of the walk, plus input nodes opened for the frontier
        self.expanded_out = 0
        self.expanded_in = 0
        self.matched = 0
        self._valid: Dict[Tuple[bytes, bool], bytes] = {}   # output leaves already checked, by role
        self._codes: Dict[bytes, bytes] = {}               # decoded leaves (identical leaves recur in runs)

    # -- objects
    def _node(self, h: bytes, what: str) -> Tuple[int, List[Tuple[bytes, int]]]:
        x = self.src.node(h)
        if x is None:
            raise CertError("missing %s node 0x%s" % (what, h.hex()))
        try:
            return decode_node(x)
        except ValueError as e:
            raise CertError("%s node: %s" % (what, e))

    def _leaf(self, h: bytes, what: str) -> bytes:
        c = self._codes.get(h)
        if c is not None:
            return c
        c = self._leaf_uncached(h, what)
        if len(self._codes) > 256:
            self._codes.clear()
        self._codes[h] = c
        return c

    def _leaf_uncached(self, h: bytes, what: str) -> bytes:
        x = self.src.leaf(h)
        if x is None:
            raise CertError("missing %s leaf 0x%s" % (what, h.hex()))
        try:
            fam, codes = decode_leaf(x)
        except LeafError as e:
            raise CertError("%s leaf: %s" % (what, e))
        if fam != self.fam:
            raise CertError("%s leaf of another family" % what)
        return codes

    def top_level(self, top: bytes, n: int, what: str) -> int:
        if n == 0:
            return 0
        x = self.src.node(top)
        if x is not None:
            return self._node(top, what)[0]
        if self.src.leaf(top) is not None:
            return 0
        raise CertError("missing %s top 0x%s" % (what, top.hex()))

    def _count(self, k: int) -> None:
        self.compared += k
        if self.max_symbols is not None and self.compared > self.max_symbols:
            raise CertError("certificate needs more than %d symbols compared" % self.max_symbols)

    def _step(self) -> None:
        # Work is not bounded by the certificate's size: in a run of identical items two
        # segmentations that are out of step never meet again, and the walk matches the run item
        # by item (THEORY, Proposition 8.1), so a small certificate can stand for an astronomical
        # number of matches. The caller's budget bounds it (SPEC §9.1).
        self.steps += 1
        if self.max_steps is not None and self.steps > self.max_steps:
            raise CertError("certificate needs more than %d walk steps" % self.max_steps)

    # -- the input side: the frontier of t restricted to [a, b)
    def frontier(self, t: Tree, a: int, b: int, out: deque) -> None:
        tl = self.top_level(t.top, t.n, "input")
        if tl == 0:
            if a == 0 and b == t.n:
                out.append(("i", t.top, t.n, 0, True))
            else:
                codes = self._leaf(t.top, "input")
                if len(codes) != t.n:
                    raise CertError("input leaf length")
                self._count(b - a)
                out.append(("c", codes[a:b]))
            return
        self._range(t, t.top, tl, 0, t.n, a, b, out)

    def _range(self, t: Tree, h: bytes, level: int, start: int, span: int, a: int, b: int, out: deque) -> None:
        end = start + span
        if end <= a or start >= b:
            return
        if a <= start and end <= b:
            out.append(("i", h, span, level, end == t.n))
            return
        if level == 0:
            codes = self._leaf(h, "input")
            if len(codes) != span:
                raise CertError("input leaf length")
            lo, hi = max(a, start) - start, min(b, end) - start
            self._count(hi - lo)
            out.append(("c", codes[lo:hi]))
            return
        self._step()
        lv, kids = self._node(h, "input")
        if lv != level or sum(ln for _, ln in kids) != span:
            raise CertError("input node does not fit its parent")
        self.expanded_in += 1
        s = start
        for ch, ln in kids:
            self._range(t, ch, level - 1, s, ln, a, b, out)
            s += ln

    def _expand_in(self, inp: deque) -> None:
        _, h, span, level, at_end = inp.popleft()
        lv, kids = self._node(h, "input")
        if lv != level or sum(ln for _, ln in kids) != span:
            raise CertError("input node does not fit its parent")
        self.expanded_in += 1
        last = len(kids) - 1
        for j in range(last, -1, -1):
            ch, ln = kids[j]
            inp.appendleft(("i", ch, ln, level - 1, at_end and j == last))

    # -- the output side
    def _expand_out(self, out: deque, n: int) -> None:
        _, h, span, level, end = out.popleft()
        lv, kids = self._node(h, "output")
        if lv != level:
            raise CertError("output node at the wrong level")
        if sum(ln for _, ln in kids) != span:
            raise CertError("output node lengths do not add up")
        if not node_is_valid([c for c, _ in kids], end == n):
            raise CertError("output node breaks the grouping rule")
        self.expanded_out += 1
        e = end
        for j in range(len(kids) - 1, -1, -1):
            ch, ln = kids[j]
            out.appendleft(("o", ch, ln, level - 1, e))
            e -= ln

    def _open_out_leaf(self, out: deque, n: int) -> None:
        _, h, span, level, end = out.popleft()
        key = (h, end == n)
        codes = self._valid.get(key)
        if codes is None:
            codes = self._leaf(h, "output")
            if not leaf_is_valid(codes, self.fam, end == n):
                raise CertError("output leaf breaks the cut rule")
            self._valid[key] = codes
        if len(codes) != span:
            raise CertError("output leaf length")
        self.expanded_out += 1
        self._count(span)
        out.appendleft(("c", codes))

    # -- the walk
    def run(self, out_tree: Tree, inp: deque) -> None:
        n = out_tree.n
        if n == 0:
            if out_tree.top != leaf_hash(encode_leaf(self.fam, b"")):
                raise CertError("an empty output must be the empty leaf")
            if any(tok[2] if tok[0] == "i" else len(tok[1]) for tok in inp):
                raise CertError("output is shorter than the pieces")
            return
        tl = self.top_level(out_tree.top, n, "output")
        out: deque = deque()
        if tl == 0:
            out.append(("o", out_tree.top, n, 0, n))
        else:
            lv, kids = self._node(out_tree.top, "output")
            if len(kids) < 2:
                raise CertError("output top has fewer than two children")
            out.append(("o", out_tree.top, n, lv, n))
            self._expand_out(out, n)
        while out:
            if not inp:
                raise CertError("output is longer than the pieces")
            self._step()
            o, i = out[0], inp[0]
            if o[0] == "o":
                if i[0] == "i" and i[1] == o[1] and i[2] == o[2] and i[3] == o[3] and (not i[4] or o[4] == n):
                    out.popleft()
                    inp.popleft()
                    self.matched += 1
                elif i[0] == "i" and i[3] > o[3]:
                    self._expand_in(inp)
                elif o[3] > 0:
                    self._expand_out(out, n)
                else:
                    self._open_out_leaf(out, n)
                continue
            # the output head is decoded content
            if i[0] == "i":
                if i[3] > 0:
                    self._expand_in(inp)
                else:
                    _, h, span, _, _ = inp.popleft()
                    codes = self._leaf(h, "input")
                    if len(codes) != span:
                        raise CertError("input leaf length")
                    self._count(span)
                    inp.appendleft(("c", codes))
                continue
            oc, ic = o[1], i[1]
            k = min(len(oc), len(ic))
            if oc[:k] != ic[:k]:
                raise CertError("output content differs from the pieces")
            out.popleft()
            inp.popleft()
            if len(oc) > k:
                out.appendleft(("c", oc[k:]))
            if len(ic) > k:
                inp.appendleft(("c", ic[k:]))
        if any(tok[2] if tok[0] == "i" else len(tok[1]) for tok in inp):
            raise CertError("output is shorter than the pieces")


def _input_deque(walk: _Walk, pieces: Sequence[Piece]) -> deque:
    inp: deque = deque()
    for pc in pieces:
        if isinstance(pc, Lit):
            if pc.codes:
                inp.append(("c", bytes(pc.codes)))
        else:
            if not 0 <= pc.start <= pc.end <= pc.tree.n:
                raise CertError("piece outside its input")
            if pc.end > pc.start:
                walk.frontier(pc.tree, pc.start, pc.end, inp)
    return inp


# ----------------------------------------------------------------------------- make and check
def certify(get: Callable[[bytes], Optional[bytes]], pieces: Sequence[Piece], output: Tree,
            new_objects: Optional[Dict[bytes, bytes]] = None, inputs: Optional[Sequence[Tree]] = None) -> dict:
    """The certificate that `output` is the concatenation of `pieces`. `get` reads stored objects
    (inputs and, unless given in `new_objects`, the output). `inputs` lists inputs first, in this
    order, even if no piece uses them (a receipt's inputs, say, when a delta replaces the whole base);
    trees the pieces use are added after them. Raises CertError if the statement is false or an
    object is missing."""
    src = _StoreSource(get, new_objects)
    walk = _Walk(src, output.profile)
    pieces = list(pieces)
    listed: List[Tree] = []
    index: Dict[Tree, int] = {}
    for t in inputs or ():
        if t not in index:
            if t.profile != output.profile:
                raise CertError("inputs of another profile")
            index[t] = len(listed)
            listed.append(t)
    inputs = listed
    carried = set()
    for pc in pieces:
        if not isinstance(pc, Ref):
            continue
        if pc.tree not in index:
            if pc.tree.profile != output.profile:
                raise CertError("pieces of another profile")
            index[pc.tree] = len(inputs)
            inputs.append(pc.tree)
        if pc.tree not in carried:                            # every used input top is carried, once, at
            carried.add(pc.tree)                              # its first piece (3.3: a set, where 3.2
            walk.top_level(pc.tree.top, pc.tree.n, "input")   # rescanned the pieces: quadratic)
    walk.run(output, _input_deque(walk, pieces))
    return {
        "gsq": 3, "kind": CERT_KIND, "profile": output.profile,
        "inputs": [{"id": _x(t.id), "n": t.n, "top": _x(t.top)} for t in inputs],
        "pieces": [{"input": index[pc.tree], "start": pc.start, "end": pc.end} if isinstance(pc, Ref)
                   else {"letters": render(pc.codes, output.profile)} for pc in pieces],
        "output": {"id": _x(output.id), "n": output.n, "top": _x(output.top)},
        "nodes": [_x(x) for x in src.used_nodes.values()],
        "leaves": [_x(x) for x in src.used_leaves.values()],
    }


def splice_certified(get: Callable[[bytes], Optional[bytes]], pieces: Sequence[Piece], profile=None) -> Tuple[SpliceResult, dict]:
    """Splice and certify in one call."""
    r = splice(get, pieces, profile)
    return r, certify(get, pieces, r.tree, r.objects)


def _parse(cert: dict) -> Tuple[int, List[Tree], List[Piece], Tree, List[bytes], List[bytes]]:
    if not isinstance(cert, dict) or not _is_gsq3(cert) or cert.get("kind") != CERT_KIND:
        raise CertError("not a gl1-seq splice certificate")
    try:
        return _parse_fields(cert)
    except CertError:
        raise
    except (KeyError, TypeError, AttributeError, ValueError) as e:
        raise CertError("malformed certificate: %s %s" % (type(e).__name__, e)) from None


def _parse_fields(cert: dict) -> Tuple[int, List[Tree], List[Piece], Tree, List[bytes], List[bytes]]:
    try:
        profile = _uint(cert["profile"], "profile")
        prof = get_profile(profile)
    except (KeyError, ValueError, TypeError) as e:
        raise CertError("bad profile: %s" % e)
    inputs: List[Tree] = []
    for name in ("inputs", "pieces", "nodes", "leaves"):
        if not isinstance(cert.get(name, []), list):
            raise CertError("%s must be a list" % name)
    for d in cert.get("inputs", []):
        t = Tree(profile, _uint(d["n"], "input length"), _hx(d["top"]))
        if not 0 <= t.n < 1 << 64 or len(t.top) != 32:
            raise CertError("bad input header")
        if "id" in d and _hx(d["id"]) != t.id:
            raise CertError("input header does not hash to its id")
        if t.n == 0 and t.top != leaf_hash(encode_leaf(prof.family, b"")):
            # the canonical tree of the empty sequence is the empty leaf: any other top is a
            # second id for it (SPEC §4)
            raise CertError("an empty input's top must be the empty leaf")
        inputs.append(t)
    pieces: List[Piece] = []
    for d in cert.get("pieces", []):
        if "letters" in d:
            text = d["letters"]
            if not isinstance(text, str) or any(c.isspace() for c in text) or \
                    (prof.family != "byte" and any(c.islower() for c in text)):
                raise CertError("letters must be symbols of the profile, uppercase, without whitespace")
            try:
                codes, _ = normalize(text, profile)
            except ValueError as e:
                raise CertError("letters: %s" % e)
            if render(codes, profile) != text:
                # one spelling per literal (U only in RNA, T only in DNA), so that the JSON form is
                # canonical and decoding its binary form gives it back
                raise CertError("letters must be the profile's spelling of their codes")
            pieces.append(Lit(codes))
        else:
            k = _uint(d["input"], "piece input")
            if not 0 <= k < len(inputs):
                raise CertError("piece names a missing input")
            pieces.append(Ref(inputs[k], _uint(d["start"], "piece start"), _uint(d["end"], "piece end")))
    o = cert["output"]
    out = Tree(profile, _uint(o["n"], "output length"), _hx(o["top"]))
    if len(out.top) != 32 or not 0 <= out.n < 1 << 64:
        raise CertError("bad output header")
    if "id" in o and _hx(o["id"]) != out.id:
        raise CertError("output header does not hash to its id")
    nodes = [_hx(x) for x in cert.get("nodes", [])]
    leaves = [_hx(x) for x in cert.get("leaves", [])]
    if any(not x for x in nodes) or any(not x for x in leaves):
        raise CertError("objects are never empty")     # and the binary form could not carry one
    if any(len(x) > MAX_NODE_BYTES for x in nodes) or any(len(x) > MAX_LEAF_BYTES for x in leaves):
        raise CertError("object larger than any valid object")    # as the binary decoder refuses it
    return profile, inputs, pieces, out, nodes, leaves


def _verify(cert: dict, max_symbols: Optional[int], max_steps: Optional[int] = None) -> Tuple[dict, List[Piece]]:
    profile, inputs, pieces, out, nodes, leaves = _parse(cert)
    walk = _Walk(_CertSource(nodes, leaves), profile, max_symbols, max_steps)
    walk.run(out, _input_deque(walk, pieces))
    return {
        "output": _x(out.id), "n": out.n, "inputs": [_x(t.id) for t in inputs],
        "pieces": len(pieces), "nodes": len(nodes), "leaves": len(leaves),
        "bytes": sum(len(x) for x in nodes) + sum(len(x) for x in leaves),
        "symbols_compared": walk.compared, "matched_subtrees": walk.matched,
        "expanded_output": walk.expanded_out, "expanded_input": walk.expanded_in, "steps": walk.steps,
    }, pieces


def verify_certificate(cert: dict, max_symbols: Optional[int] = None, max_steps: Optional[int] = None) -> dict:
    """Check a splice certificate. Returns a summary with the output id; raises CertError.

    What an accepted certificate proves: the output's content is the concatenation of the pieces,
    and every output object is locally valid at its position or inherited whole from an input
    position where it was checked for that role. So if the inputs are canonical (registered), the
    output is the canonical tree of that concatenation. `max_symbols` bounds the symbols decoded
    and compared, `max_steps` the steps of the walk; a verifier exposed to untrusted certificates
    sets both (SPEC §9.1)."""
    return _verify(cert, max_symbols, max_steps)[0]


# ----------------------------------------------------------------------------- coordinate maps
#
# An accepted certificate proves more than the output id: every piece that copies an input states
# that output[o, o + len) equals input[start, end) symbol for symbol, and the verifier has checked
# it. That list is a coordinate map between canonical sequences that carries a proof, so lifting an
# interval through it (an annotation from one assembly or version to the next) is as trustworthy as
# the two ids: no alignment, chain file or service has to be trusted. What it proves is identity of
# the symbols under the stated correspondence, not homology: a block copied from one copy of a
# repeat into the position of another is reported as what the piece table says.

Segment = Tuple[int, int, Optional[int], int]      # (output start, output end, input or None, input start)


def _segments(cert: dict, pieces: Sequence[Piece]) -> List[Segment]:
    segs: List[Segment] = []
    o = 0
    for d, p in zip(cert.get("pieces", []), pieces):
        ln = len(p)
        if ln:
            segs.append((o, o + ln, _uint(d["input"], "piece input"), p.start) if isinstance(p, Ref)
                        else (o, o + ln, None, 0))
        o += ln
    return segs


def coordinate_map(cert: dict, max_symbols: Optional[int] = None,
                   max_steps: Optional[int] = None) -> Tuple[dict, List[Segment]]:
    """Verify a splice certificate and return (summary, segments): for every piece, the output
    interval it fills and, for a copied piece, the input and the input position it starts at
    (literal pieces have input None). Raises CertError if the certificate is not valid.

    Only the positive statements are proven: a copied piece proves that its output interval holds
    the input's symbols. A literal piece, or an input range no piece copies, is a statement about
    this piece table, not about the sequences: the same symbols may occur elsewhere in the output,
    or be restated as letters (THEORY, Corollary 6.2)."""
    summary, pieces = _verify(cert, max_symbols, max_steps)
    return summary, _segments(cert, pieces)


def materialize(cert: dict, inputs: Sequence[bytes], max_symbols: Optional[int] = None,
                max_steps: Optional[int] = None, input_ids: Optional[Sequence[bytes]] = None) -> Tuple[dict, bytes]:
    """Verify a splice certificate and build its output from the recipient's own copies of the
    inputs (symbol codes, one per input): a correction or an update travels as a certificate, not
    as a new FASTA. Each input is first identified (its canonical tree is built, O(n), unless the
    caller passes the ids it already holds in `input_ids`) and must have the id the certificate
    names; the output is then the concatenation of the pieces, literal ones from the certificate.
    Returns (summary, codes). Raises CertError if the certificate is not valid or an input is not
    the sequence it names.

    No output tree is rebuilt: an accepted certificate proves that the sequence with the output id
    is that concatenation of those inputs (THEORY, Theorem 6), so the symbols built here are the
    output's whenever the inputs are the named sequences."""
    summary, pieces = _verify(cert, max_symbols, max_steps)
    names = summary["inputs"]
    if len(inputs) != len(names):
        raise CertError("the certificate has %d inputs; %d sequences given" % (len(names), len(inputs)))
    profile = _uint(cert["profile"], "profile")
    if input_ids is None:
        from .tree import build
        input_ids = [build(bytes(c), profile).id for c in inputs]
    if len(input_ids) != len(names):
        raise CertError("one id per input")
    for k, (h, name) in enumerate(zip(input_ids, names)):
        if _x(h) != name:
            raise CertError("input %d is not the sequence the certificate names (%s, given %s)" % (k, name, _x(h)))
    parts = []
    for d, p in zip(cert.get("pieces", []), pieces):
        if isinstance(p, Ref):
            src = inputs[_uint(d["input"], "piece input")]
            if p.end > len(src):
                raise CertError("a piece ends past its input")
            parts.append(bytes(src[p.start:p.end]))
        else:
            parts.append(p.codes)
    codes = b"".join(parts)
    if len(codes) != summary["n"]:
        raise CertError("the pieces do not add up to the output length")
    return summary, codes


def _check_intervals(intervals) -> List[Tuple[int, int]]:
    out = []
    for iv in intervals:
        if not isinstance(iv, (list, tuple)) or len(iv) != 2:
            raise CertError("intervals are [start, end) pairs")
        a, b = _uint(iv[0], "interval start"), _uint(iv[1], "interval end")
        if a > b:
            raise CertError("intervals are [start, end) with start <= end")
        out.append((a, b))
    return out


def lift(segments: Sequence[Segment], intervals, input: int = 0, strict: bool = True) -> List[List[Tuple[int, int]]]:
    """Images in the output of intervals [a, b) of input `input`, one list per interval (several
    images when the input range was copied more than once, none when no piece copies it). Strict:
    only whole images, an interval inside one copied piece; loose: every copied part, clipped.
    Images are listed in output order. An image is proven; no image is not a proof of absence (the
    symbols may still occur in the output, in a literal piece say)."""
    import bisect
    import itertools
    own = sorted((s, s + (o1 - o0), o0) for o0, o1, k, s in segments if k == input)
    starts = [x[0] for x in own]
    reach = list(itertools.accumulate((x[1] for x in own), max))     # furthest input end so far
    res = []
    for a, b in _check_intervals(intervals):
        imgs = []
        # candidates start at or before a (strict) or before b (loose); walk back while they can reach a
        j = bisect.bisect_right(starts, a if strict else max(a, b - 1)) - 1
        while j >= 0 and reach[j] > a - (1 if a == b else 0):
            s, e, o0 = own[j]
            if strict:
                if s <= a and b <= e and (a < b or s < e):
                    imgs.append((o0 + a - s, o0 + b - s))
            else:
                x, y = max(a, s), min(b, e)
                if x < y:
                    imgs.append((o0 + x - s, o0 + y - s))
            j -= 1
        imgs.sort()
        res.append(imgs)
    return res


def origin(segments: Sequence[Segment], intervals) -> List[List[Tuple[int, int, Optional[int], int]]]:
    """Where the output symbols of each interval [a, b) come from: (output start, output end,
    input, input start) for copied parts, input None for literal ones, in output order."""
    import bisect
    starts = [s[0] for s in segments]
    res = []
    for a, b in _check_intervals(intervals):
        parts = []
        j = max(0, bisect.bisect_right(starts, a) - 1)
        while j < len(segments) and segments[j][0] < b:
            o0, o1, k, s = segments[j]
            x, y = max(a, o0), min(b, o1)
            if x < y:
                parts.append((x, y, k, (s + x - o0) if k is not None else 0))
            j += 1
        res.append(parts)
    return res


def chain_file(segments: Sequence[Segment], input_sizes: Sequence[int], output_size: int,
               input_names: Optional[Sequence[str]] = None, output_name: str = "output",
               comments: Sequence[str] = ()) -> str:
    """The coordinate map of a verified certificate as a UCSC chain file, so that liftOver, CrossMap
    and other chain consumers lift through it unchanged (target = an input, the assembly lifted
    from; query = the output). Every block is a copied piece, which the certificate proves holds
    the same symbols; a chain is a maximal run of one input's pieces that advances on both sides, so
    a duplicated or moved range gives a chain of its own. Literal pieces and input ranges that no
    piece copies are gaps, statements about the piece table and not about the sequences."""
    names = list(input_names) if input_names is not None else ["input%d" % k for k in range(len(input_sizes))]
    if len(names) != len(input_sizes):
        raise CertError("one name per input")
    for nm in names + [output_name]:
        if not isinstance(nm, str) or not nm or any(c.isspace() for c in nm):
            raise CertError("chain names are non-empty and contain no whitespace")
    out = ["#" + c for c in comments]
    cid = 0
    for k, tsize in enumerate(input_sizes):
        blocks: List[List[int]] = []                  # [input start, output start, length]
        for o0, o1, kk, s in segments:
            if kk == k and o1 > o0:
                if blocks and blocks[-1][0] + blocks[-1][2] == s and blocks[-1][1] + blocks[-1][2] == o0:
                    blocks[-1][2] += o1 - o0          # adjacent on both sides: one block
                else:
                    blocks.append([s, o0, o1 - o0])
        run: List[List[int]] = []
        for blk in blocks + [None]:
            if blk is not None and run and blk[0] >= run[-1][0] + run[-1][2] and blk[1] >= run[-1][1] + run[-1][2]:
                run.append(blk)
                continue
            if run:
                cid += 1
                t0, q0 = run[0][0], run[0][1]
                t1, q1 = run[-1][0] + run[-1][2], run[-1][1] + run[-1][2]
                out.append("chain %d %s %d + %d %d %s %d + %d %d %d" % (
                    sum(b[2] for b in run), names[k], tsize, t0, t1, output_name, output_size, q0, q1, cid))
                for a, b in zip(run, run[1:]):
                    out.append("%d\t%d\t%d" % (a[2], b[0] - a[0] - a[2], b[1] - a[1] - a[2]))
                out.append("%d" % run[-1][2])
                out.append("")
            run = [blk] if blk is not None else []
    return "\n".join(out) + ("\n" if out and out[-1] != "" else "")


def certificate_bytes(cert: dict) -> int:
    """Bytes of objects a certificate carries (the binary payload without framing)."""
    return sum((len(x) - 2) // 2 for x in cert.get("nodes", [])) + sum((len(x) - 2) // 2 for x in cert.get("leaves", []))


# ----------------------------------------------------------------------------- certified receipts
#
# A receipt K(0x05 | op | inputs | K(params) | output) names a derivation; a certified receipt adds
# what a verifier needs to check it without the inputs' data and without a dispute game:
#   SLICE, CONCAT, APPLY   a splice certificate whose piece table is the op's (for APPLY, read from
#                          the delta's records, which the bundle carries and which hash to the
#                          delta id in params); work and size follow the seams, not the length;
#   REVCOMP, TRANSLATE, CONVERT (or any op)  range proofs of the whole inputs and the output's
#                          objects: the verifier recomputes the op (work and size follow the length,
#                          meant for gene- and protein-sized derivations).

def _delta_pieces(base: Tree, records: Sequence[bytes], refs: Dict[bytes, Tree]) -> List[Piece]:
    from .delta import DeltaError, RAW_MAX, TAG_LEAF, TAG_REF, decode_record, read_uvarint, unzigzag
    fam = get_profile(base.profile).family
    out: List[Piece] = []
    last, shift, prev_end = 0, 0, -1
    for r in records:
        r = bytes(r)
        if len(r) < 8:
            raise CertError("short delta record")
        try:
            dl, i = read_uvarint(r, 5)
            z, i = read_uvarint(r, i)
        except (DeltaError, IndexError) as e:
            raise CertError("delta record: %s" % e)
        pos, sb = int.from_bytes(r[:5], "big"), unzigzag(z)
        tag = r[i] if i < len(r) else None
        if tag == TAG_REF:
            body = r[i + 1:]
            t = refs.get(body) if len(body) == 32 else None
            if t is None:
                raise CertError("by-reference insertion of a sequence the bundle does not carry")
            if t.profile != base.profile or t.n <= 4000:
                raise CertError("by-reference insertion of another profile or too short")
            ins: Piece = Ref(t, 0, t.n)
            n_ins = t.n
        else:
            try:
                pos, dl, sb, codes = decode_record(r, fam)
            except DeltaError as e:
                raise CertError("delta record: %s" % e)
            ins = Lit(codes)
            n_ins = len(codes)
        if sb != shift:
            raise CertError("delta records: inconsistent shift_before")
        if pos <= prev_end or (not dl and not n_ins) or pos + dl > base.n:
            raise CertError("delta records are not a canonical script of the base")
        if pos > last:
            out.append(Ref(base, last, pos))
        if n_ins:
            out.append(ins)
        last = prev_end = pos + dl
        shift += n_ins - dl
    if last < base.n:
        out.append(Ref(base, last, base.n))
    return out


def receipt_pieces(op: int, inputs: Sequence[Tree], params: bytes,
                   delta_records: Optional[Sequence[bytes]] = None,
                   refs: Optional[Dict[bytes, Tree]] = None) -> List[Piece]:
    """The piece table of a SLICE, CONCAT or APPLY derivation (SPEC §9)."""
    from .derive import OP_APPLY, OP_CONCAT, OP_SLICE
    params = bytes(params)
    if op == OP_SLICE:
        if len(params) != 16 or len(inputs) != 1:
            raise CertError("slice takes one input and 16 parameter bytes")
        s, e = int.from_bytes(params[:8], "big"), int.from_bytes(params[8:], "big")
        if not 0 <= s <= e <= inputs[0].n:
            raise CertError("slice out of range")
        return [Ref(inputs[0], s, e)]
    if op == OP_CONCAT:
        if params or not inputs or len({t.profile for t in inputs}) != 1:
            raise CertError("concat takes one or more inputs of one profile and no parameters")
        return [Ref(t, 0, t.n) for t in inputs]
    if op == OP_APPLY:
        if len(params) != 32 or len(inputs) != 1:
            raise CertError("apply takes one input and a delta id")
        from .records import KIND_DELTA, build_rtree
        if delta_records is None or build_rtree(KIND_DELTA, list(delta_records)).id != params:
            raise CertError("the delta records do not hash to the delta id")
        return _delta_pieces(inputs[0], delta_records, refs or {})
    raise CertError("only slice, concat and apply have piece tables")


def certify_receipt(get: Callable[[bytes], Optional[bytes]], op: int, inputs: Sequence[Tree], params: bytes,
                    delta_records: Optional[Sequence[bytes]] = None, refs: Optional[Dict[bytes, Tree]] = None,
                    output: Optional[Tree] = None, new_objects: Optional[Dict[bytes, bytes]] = None,
                    input_certificates: bool = True) -> dict:
    """A certified receipt for a SLICE, CONCAT or APPLY derivation (computing the output by a splice
    when `output` is not given). A sequence that an APPLY delta inserts by reference is an input of
    the certificate but not of the receipt; with `input_certificates` the bundle carries, for each,
    a certificate that builds it from its letters, so that the receipt's own inputs are the only
    sequences a verifier must take as canonical (SPEC §9.2)."""
    from .derive import OP_NAMES, receipt_id
    pieces = receipt_pieces(op, inputs, params, delta_records, refs)
    if output is None:
        r = splice(get, pieces, inputs[0].profile)
        output, new_objects = r.tree, r.objects
    cert = certify(get, pieces, output, new_objects, inputs=list(inputs))
    bundle = {"gsq": 3, "kind": "certified_receipt", "op": OP_NAMES[op], "inputs": [_x(t.id) for t in inputs],
              "params": _x(bytes(params)), "receipt": _x(receipt_id(op, [t.id for t in inputs], bytes(params), output.id)),
              "certificate": cert}
    if delta_records is not None:
        bundle["delta_records"] = [_x(bytes(r)) for r in delta_records]
    if input_certificates:
        from .proof import verify as verify_range
        extra = {}
        for pc in pieces:
            if isinstance(pc, Ref) and pc.tree not in inputs and _x(pc.tree.id) not in extra:
                codes, _ = verify_range(_whole_proof(get, pc.tree))
                extra[_x(pc.tree.id)] = certify(get, [Lit(codes)], pc.tree)
        if extra:
            bundle["input_certificates"] = extra
    return bundle


def certify_recompute(get: Callable[[bytes], Optional[bytes]], op: int, inputs: Sequence[Tree], params: bytes,
                      max_symbols: int = 10_000_000) -> dict:
    """A certified receipt by recomputation (any op; size and verification work follow the inputs'
    length): whole-range proofs of the inputs, and the output's objects."""
    from .derive import OP_APPLY, OP_NAMES, receipt_id, run
    from .tree import build
    from .proof import verify as verify_range
    if op == OP_APPLY:
        raise CertError("APPLY is certified by its piece table (certify_receipt), not by recomputation")
    proofs, ins = [], []
    for t in inputs:
        if t.n > max_symbols:
            raise CertError("input too long to certify by recomputation")
        p = _whole_proof(get, t)
        codes, _ = verify_range(p)
        proofs.append(p)
        ins.append((t.profile, codes))
    prof, out = run(op, ins, bytes(params))
    tree = build(out, prof)
    objs = list(tree.objects.items())
    return {"gsq": 3, "kind": "certified_receipt", "op": OP_NAMES[op], "inputs": [_x(t.id) for t in inputs],
            "params": _x(bytes(params)), "receipt": _x(receipt_id(op, [t.id for t in inputs], bytes(params), tree.id)),
            "recompute": {"proofs": proofs, "output": {"id": _x(tree.id), "profile": prof, "n": tree.n}}}


def _whole_proof(get, t: Tree) -> dict:
    """A range proof of [0, n) read from a store."""
    nodes, leaves, seen = [], [], set()
    src = _StoreSource(get)
    walk = _Walk(src, t.profile)
    tl = walk.top_level(t.top, t.n, "input")

    def rec(h, level):
        if h in seen:
            return
        seen.add(h)
        if level == 0:
            x = src.leaf(h)
            if x is None:
                raise CertError("missing leaf")
            leaves.append(_x(x))
            return
        x = src.node(h)
        if x is None:
            raise CertError("missing node")
        nodes.append(_x(x))
        for ch, _ in decode_node(x)[1]:
            rec(ch, level - 1)

    if t.n:
        rec(t.top, tl)
    return {"gsq": 3, "kind": "range", "id": _x(t.id), "profile": t.profile, "n": t.n, "top": _x(t.top),
            "start": 0, "end": t.n, "nodes": nodes, "leaves": leaves}


def verify_receipt_bundle(bundle: dict, max_symbols: Optional[int] = None, max_steps: Optional[int] = None) -> dict:
    """Check a certified receipt; returns {receipt, op, output, assumes_canonical, ...}. Raises
    CertError.

    Accepted means: the receipt id is K(op, inputs, params, output), and output is the canonical
    tree of op(inputs) whenever every sequence listed in `assumes_canonical` is a canonical tree:
    the receipt's inputs, and any sequence an APPLY delta inserts by reference for which the
    bundle carries no certificate from letters (`input_certificates`). On chain both are
    registered sequences (SPEC §8.1); off chain the list says exactly what is assumed."""
    if not isinstance(bundle, dict) or not _is_gsq3(bundle) or bundle.get("kind") != "certified_receipt":
        raise CertError("not a certified receipt")
    try:
        return _verify_receipt(bundle, max_symbols, max_steps)
    except CertError:
        raise
    except (KeyError, TypeError, AttributeError, ValueError) as e:
        raise CertError("malformed certified receipt: %s %s" % (type(e).__name__, e)) from None


def _verify_receipt(bundle: dict, max_symbols: Optional[int], max_steps: Optional[int]) -> dict:
    from .derive import OP_NAMES, receipt_id, run
    names = {v: k for k, v in OP_NAMES.items()}
    if bundle.get("op") not in names:
        raise CertError("unknown op")
    op = names[bundle["op"]]
    if not isinstance(bundle.get("inputs", []), list):
        raise CertError("inputs must be a list")
    in_ids = [_hx(x) for x in bundle.get("inputs", [])]
    params = _hx(bundle.get("params", "0x"))
    assumed = [_x(i) for i in dict.fromkeys(in_ids)]
    certified_inputs: List[str] = []
    if "certificate" in bundle:
        cert = bundle["certificate"]
        profile, cinputs, pieces, out, nodes, leaves = _parse(cert)
        by_id = {t.id: t for t in cinputs}
        try:
            inputs = [by_id[i] for i in in_ids]
        except KeyError:
            raise CertError("the certificate does not cover the receipt's inputs")
        recs = [_hx(x) for x in bundle["delta_records"]] if "delta_records" in bundle else None
        want = receipt_pieces(op, inputs, params, recs, by_id)
        if _norm(want) != _norm(pieces):
            raise CertError("the certificate's pieces are not the op's")
        # every input of the certificate is a receipt input or a sequence the delta inserts by reference
        by_ref = {pc.tree.id for pc in want if isinstance(pc, Ref)} - set(in_ids)
        if set(by_id) != set(in_ids) | by_ref:
            raise CertError("the certificate has inputs the derivation does not use")
        ic = bundle.get("input_certificates", {})
        if not isinstance(ic, dict):
            raise CertError("input_certificates must map sequence ids to certificates")
        known = {_hx(k): v for k, v in ic.items()}
        if set(known) - by_ref:
            raise CertError("input_certificates for a sequence the delta does not insert by reference")
        for rid in sorted(by_ref):
            if rid in known:
                si = verify_certificate(known[rid], max_symbols, max_steps)
                if _hx(si["output"]) != rid or si["inputs"]:
                    raise CertError("an input certificate must build its sequence from letters alone")
                certified_inputs.append(_x(rid))
            else:
                assumed.append(_x(rid))
        summary = verify_certificate(cert, max_symbols, max_steps)
        out_id = out.id
    elif "recompute" in bundle:
        from .derive import OP_APPLY
        from .proof import verify as verify_range
        from .tree import build
        if op == OP_APPLY:
            raise CertError("APPLY is certified by its piece table, not by recomputation")
        ins = []
        proofs = bundle["recompute"]["proofs"]
        if [_hx(p["id"]) for p in proofs] != in_ids:
            raise CertError("the proofs do not cover the receipt's inputs")
        budget = max_symbols                                  # one budget for all the inputs together
        for p in proofs:
            if _uint(p["start"], "proof start") != 0 or _uint(p["end"], "proof end") != _uint(p["n"], "proof length"):
                raise CertError("recomputation needs whole-sequence proofs")
            codes, _ = verify_range(p, budget)
            if budget is not None:
                budget -= len(codes)
            ins.append((_uint(p["profile"], "proof profile"), codes))
        try:
            prof, codes = run(op, ins, params)
        except ValueError as e:
            raise CertError("derivation: %s" % e)
        tree = build(codes, prof)
        o = bundle["recompute"]["output"]
        if _hx(o["id"]) != tree.id:
            raise CertError("recomputed output differs")
        out_id = tree.id
        summary = {"output": _x(tree.id), "n": tree.n, "recomputed_symbols": sum(len(c) for _, c in ins)}
    else:
        raise CertError("nothing to verify")
    if receipt_id(op, in_ids, params, out_id) != _hx(bundle["receipt"]):
        raise CertError("receipt id does not match")
    summary.update({"receipt": bundle["receipt"], "op": bundle["op"], "assumes_canonical": assumed,
                    "certified_inputs": certified_inputs})
    return summary


def _norm(pieces: Sequence[Piece]) -> list:
    """Pieces with empty ones dropped and adjacent literals joined (one canonical form)."""
    out: list = []
    for pc in pieces:
        if not len(pc):
            continue
        if isinstance(pc, Lit) and out and isinstance(out[-1], Lit):
            out[-1] = Lit(out[-1].codes + pc.codes)
        else:
            out.append(pc)
    return out
