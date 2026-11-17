"""Range proofs: verifiable random access to any [start, end) of a committed sequence.

A proof is the sequence header (profile, n, top) plus the set of node and leaf preimages on
the paths from the top to the leaves covering the range. Verification needs only Keccak-256
and the decoding rules; it is order-independent and deduplicated, so one proof can serve many
ranges. JSON form (agent friendly):

  {"gsq": 3, "kind": "range", "id": "0x..", "profile": 1, "n": 46709983, "top": "0x..",
   "start": 1000, "end": 1100, "nodes": ["0x01..", ...], "leaves": ["0x01..", ...]}
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from .alphabet import get_profile, render
from .hashing import D_NODE, K
from .leafcodec import decode_leaf, encode_leaf, leaf_hash
from .tree import SeqTree, decode_node, seq_id


class ProofError(ValueError):
    pass


def prove(tree: SeqTree, start: int, end: int) -> dict:
    if not 0 <= start <= end <= tree.n:
        raise ValueError("range out of bounds")
    nodes: List[bytes] = []
    leaves: List[bytes] = []
    seen = set()

    def walk(h: bytes, level: int, off: int):
        # identical subtrees can occur at several offsets (e.g. N runs): include each object
        # once, but always descend so every covering leaf is reached
        if level == 0:
            if h not in seen:
                seen.add(h)
                leaves.append(tree.objects[h])
            return
        node = tree.objects[h]
        if h not in seen:
            seen.add(h)
            nodes.append(node)
        _, kids = decode_node(node)
        o = off
        for ch, ln in kids:
            if o < end and o + ln > start:
                walk(ch, level - 1, o)
            o += ln

    if start < end:
        walk(tree.top, tree.depth, 0)
    return {
        "gsq": 3, "kind": "range", "id": "0x" + tree.id.hex(), "profile": tree.profile,
        "n": tree.n, "top": "0x" + tree.top.hex(), "start": start, "end": end,
        "nodes": ["0x" + x.hex() for x in nodes], "leaves": ["0x" + x.hex() for x in leaves],
    }


_HEX = frozenset("0123456789abcdefABCDEF")


def _hx(s: str) -> bytes:
    """Bytes of a hex string: an optional 0x, then an even number of hex digits (no spaces, which
    bytes.fromhex would skip)."""
    if not isinstance(s, str):
        raise ProofError("expected a hex string")
    t = s[2:] if s.startswith("0x") else s
    if len(t) % 2 or not _HEX.issuperset(t):
        raise ProofError("malformed hex string")
    return bytes.fromhex(t)


def _u64(v, what: str) -> int:
    """A u64 written as a JSON integer or a string of at most 20 decimal digits (no float, boolean
    or padded string, which int() would accept)."""
    if isinstance(v, bool) or not (isinstance(v, int) or (isinstance(v, str) and v.isascii() and v.isdigit()
                                                          and len(v) <= 20)):
        raise ProofError("%s must be an integer below 2^64" % what)
    x = int(v)
    if not 0 <= x < 1 << 64:
        raise ProofError("%s must be an integer below 2^64" % what)
    return x


def verify(proof: dict, max_range: Optional[int] = None) -> Tuple[bytes, str]:
    """Verify a range proof. Returns (codes, rendered_text) for [start, end). Pure stdlib.

    `max_range` refuses a claim longer than the caller is prepared to rebuild (SPEC §6): a small
    proof over repeated leaves, or over a forged id, can claim up to 2^64 symbols."""
    try:
        profile = _u64(proof["profile"], "profile")
        n = _u64(proof["n"], "n")
        top = _hx(proof["top"])
        start, end = _u64(proof["start"], "start"), _u64(proof["end"], "end")
        try:
            get_profile(profile)
        except (KeyError, ValueError):
            raise ProofError("unknown profile %d" % profile) from None
        if len(top) != 32:
            raise ProofError("a top hash has 32 bytes")
        if not isinstance(proof.get("nodes", []), list) or not isinstance(proof.get("leaves", []), list):
            raise ProofError("nodes and leaves are lists")
    except KeyError as e:
        raise ProofError("missing field %s" % e) from None
    except (TypeError, AttributeError) as e:
        raise ProofError("malformed proof: %s" % e) from None
    except ProofError:
        raise
    except ValueError as e:                       # an unknown profile
        raise ProofError(str(e)) from None
    if seq_id(profile, n, top) != _hx(proof["id"]):
        raise ProofError("header does not hash to id")
    if not 0 <= start <= end <= n:
        raise ProofError("range out of bounds")
    if n == 0 and top != leaf_hash(encode_leaf(get_profile(profile).family, b"")):
        raise ProofError("an empty sequence's top must be the empty leaf")
    if max_range is not None and end - start > max_range:
        raise ProofError(f"the proof claims {end - start:,} symbols, more than the {max_range:,} allowed")
    fam = get_profile(profile).family
    node_map: Dict[bytes, bytes] = {}
    for x in proof.get("nodes", []):
        b = _hx(x)
        if not b:
            raise ProofError("objects are never empty")
        if len(b) > 3 + 40 * 64:
            raise ProofError("object larger than any valid object")
        if b[:1] == bytes([D_NODE]):
            node_map[K(b)] = b
    leaf_list = [_hx(x) for x in proof.get("leaves", [])]
    if any(not b for b in leaf_list):
        raise ProofError("objects are never empty")
    if any(len(b) > 5 + 16384 for b in leaf_list):
        raise ProofError("object larger than any valid object")
    leaf_map: Dict[bytes, bytes] = {leaf_hash(b): b for b in leaf_list}
    out = bytearray()

    def walk(h: bytes, span: int, off: int, want_level):
        if want_level != 0 and h in node_map:
            lvl, kids = decode_node(node_map[h])
            if want_level is not None and lvl != want_level:
                raise ProofError("level mismatch")
            if sum(ln for _, ln in kids) != span:
                raise ProofError("length mismatch")
            o = off
            for ch, ln in kids:
                if o < end and o + ln > start:
                    walk(ch, ln, o, lvl - 1)
                o += ln
            return
        if want_level not in (None, 0) or h not in leaf_map:
            raise ProofError("missing object for hash 0x" + h.hex())
        lfam, codes = decode_leaf(leaf_map[h])
        if lfam != fam or len(codes) != span:
            raise ProofError("leaf family/length mismatch")
        a, b = max(start, off) - off, min(end, off + span) - off
        out.extend(codes[a:b])

    if start < end:
        walk(top, n, 0, None)
    codes = bytes(out)
    if len(codes) != end - start:
        raise ProofError("incomplete proof")
    return codes, render(codes, profile)


def proof_size(proof: dict) -> int:
    return sum((len(x) - 2) // 2 for x in proof["nodes"]) + sum((len(x) - 2) // 2 for x in proof["leaves"])


def path_proof(tree: SeqTree, pos: int) -> Tuple[List[bytes], bytes, int]:
    """Ordered top-down node preimages and the leaf containing `pos` (EVM-friendly form).
    Returns (nodes, leaf, leaf_offset)."""
    nodes: List[bytes] = []
    h = tree.top
    level = tree.depth
    off = 0
    while level > 0:
        node = tree.objects[h]
        nodes.append(node)
        _, kids = decode_node(node)
        for ch, ln in kids:
            if pos < off + ln:
                h = ch
                break
            off += ln
        level -= 1
    return nodes, tree.objects[h], off


def verify_path(sid: bytes, profile: int, n: int, top: bytes, nodes: List[bytes], leaf: bytes, pos: int) -> int:
    """Check a path proof (the form `path_proof` returns, and `GsqCodec.verify_symbol` takes): the
    nodes lead from `top` to `leaf`, which holds position `pos` of sequence `sid`. Returns the
    symbol code at `pos`; raises ProofError on any mismatch."""
    if seq_id(profile, n, top) != sid:
        raise ProofError("header does not hash to id")
    if not 0 <= pos < n:
        raise ProofError("position out of range")
    h, span, off = top, n, 0
    for d, node in enumerate(nodes):
        if K(node) != h:
            raise ProofError("node hash")
        try:
            level, kids = decode_node(node)
        except ValueError as e:
            raise ProofError(str(e)) from None
        if level != len(nodes) - d:
            raise ProofError("node level")
        if sum(ln for _, ln in kids) != span:
            raise ProofError("child lengths")
        for ch, ln in kids:
            if pos < off + ln:
                h, span = ch, ln
                break
            off += ln
    if leaf_hash(leaf) != h:
        raise ProofError("leaf hash")
    try:
        fam, codes = decode_leaf(leaf)
    except ValueError as e:
        raise ProofError(str(e)) from None
    if fam != get_profile(profile).family or len(codes) != span:
        raise ProofError("leaf family/length mismatch")
    return codes[pos - off]
