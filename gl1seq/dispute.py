"""Optimistic derivation receipts and the one-path fraud-proof game (reference model).

A *claim* says: the sequence with tree top `top` and length `n` (profile `profile`) equals
op(inputs, params). Nobody has to store or even see the output to accept it; anyone who disagrees
can challenge, and the dispute walks ONE root-to-leaf path of the claimed tree:

  1. the claimant reveals the object at the current position (top first);
  2. a node is checked locally (hash, grouping rule given whether it ends the level, level, length
     sum; the top must have >= 2 children); the challenger then picks a child;
  3. a leaf is checked locally (canonical encoding, segmentation rule, family, length);
  4. the challenger names symbols [i, i + w) of that leaf as wrong, and only they are compared
     with op(inputs), computed from on-chain inputs on exactly their range. Naming none concedes.

The claimant wins a dispute iff every revealed object passes and the named symbols are right.
Theorems 6-7 (THEORY.md): if the claim is true, every object passes and every symbol is right; if
it is false, the challenger strategy "descend into the leftmost child that differs from the
canonical tree, then name the first wrong symbol" reaches a failing check within D(n) + 1 reveals
and one pointer, where D(n) (max_depth) bounds the depth of any canonical tree of n symbols and
caps the level the top may claim. Every child spans at least one symbol, so "ends the level" is
exactly "offset + span = n". On chain, any number of challengers each play their own dispute, and
a claim becomes valid only after its window closes with every dispute won by the claimant; `play`
models one dispute. The on-chain work per step is O(1) objects; the last step evaluates op on the
named symbols only (one symbol of an APPLY output: a binary search over the delta's records and
one base read), so no step's gas depends on how the delta scatters its edits.

This module is the executable specification: `range_codes` mirrors contracts/GsqOps.vy and
`play` mirrors contracts/GsqDerive.vy.
"""
from __future__ import annotations

import bisect
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import alphabet as A
from . import delta as DL
from . import derive as DV
from . import tree as T
from .hashing import K
from .leafcodec import LeafError, decode_leaf, leaf_hash
from .segment import leaf_is_valid, node_is_valid


class ClaimError(ValueError):
    pass


# ----------------------------------------------------------------------------- range semantics
def range_codes(op: int, inputs: Sequence[Tuple[int, bytes]], params: bytes, off: int, L: int,
                delta_records: Optional[Sequence[bytes]] = None,
                resolve: Optional[Callable[[bytes], bytes]] = None) -> bytes:
    """op(inputs)[off:off+L], computed the way the contract does: from the inputs' symbols on
    exactly the source ranges this output range depends on (and, for APPLY, the few delta
    records around it). Raises ClaimError when the inputs make the op undefined."""
    if op == DV.OP_SLICE:
        (_, x), = inputs
        s = int.from_bytes(params[:8], "big")
        return x[s + off:s + off + L]
    if op == DV.OP_CONCAT:
        out, base = [], 0
        for _, x in inputs:
            lo, hi = max(off, base), min(off + L, base + len(x))
            if lo < hi:
                out.append(x[lo - base:hi - base])
            base += len(x)
        return b"".join(out)
    if op == DV.OP_REVCOMP:
        (_, x), = inputs
        n = len(x)
        return DV.revcomp(x[n - off - L:n - off])
    if op == DV.OP_TRANSLATE:
        (_, x), = inputs
        frame, table, to_stop = params[0], params[1], params[2]
        seg = x[frame + 3 * off:frame + 3 * (off + L)]
        aa = DV.translate(seg, 0, table, False)
        if to_stop and DV._AA_CODE["*"] in aa:
            raise ClaimError("stop codon inside a to_stop translation")
        return aa
    if op == DV.OP_CONVERT:
        (_, x), = inputs
        return x[off:off + L]
    if op == DV.OP_APPLY:
        (prof, base), = inputs
        return _apply_range(base, delta_records, off, L, resolve, A.get_profile(prof).family)
    raise ClaimError("unknown op")


def _parse_delta_record(r: bytes, resolve, family: Optional[str] = None) -> Tuple[int, int, int, bytes]:
    try:
        return DL.decode_record(r, family, resolve)
    except DL.DeltaError as e:
        raise ClaimError(str(e))


def _apply_range(base: bytes, records: Sequence[bytes], off: int, L: int, resolve, family=None) -> bytes:
    """The contract's walk: binary search for the last record starting (in result coordinates)
    at or before `off`, then alternate base segments and insertions, checking each adjacent pair
    of records it steps over."""
    recs = list(records)
    ys = []
    parsed: Dict[int, Tuple[int, int, int, bytes]] = {}

    def rec(k):
        if k not in parsed:
            parsed[k] = _parse_delta_record(recs[k], resolve, family)
        return parsed[k]

    # binary search on y_k = pos_k + shift_k (strictly increasing for canonical deltas)
    lo, hi = 0, len(recs)
    while lo < hi:
        mid = (lo + hi) // 2
        p, _, s, _ = rec(mid)
        if p + s <= off:
            lo = mid + 1
        else:
            hi = mid
    k = lo - 1
    if k < 0 and recs and rec(0)[2] != 0:
        raise ClaimError("first delta record must have shift 0")
    out = bytearray()
    cur, end = off, off + L
    while cur < end:
        if k >= 0:
            p, dl, s, ins = rec(k)
            y = p + s
            if cur < y + len(ins):
                take = min(end, y + len(ins)) - cur
                out += ins[cur - y:cur - y + take]
                cur += take
                continue
            s_after = s + len(ins) - dl
            base_from = p + dl
        else:
            s_after, base_from = 0, 0
        if k + 1 < len(recs):
            p2, dl2, s2, ins2 = rec(k + 1)
            if s2 != s_after or p2 < base_from or (k >= 0 and p2 == base_from) or (dl2 == 0 and not ins2):
                raise ClaimError(f"delta records {k} and {k + 1} are not canonical")
            next_y = p2 + s2
        else:
            next_y = None
        stop = end if next_y is None else min(end, next_y)
        take = stop - cur
        x = cur - s_after
        if x < 0 or x + take > len(base):
            raise ClaimError("delta out of base range")
        out += base[x:x + take]
        cur += take
        if next_y is not None and cur == next_y:
            k += 1
    return bytes(out)


def claimed_length(op: int, inputs: Sequence[Tuple[int, bytes]], params: bytes,
                   delta_records=None, resolve=None) -> int:
    """The output length the contract checks at claim time (O(1) on chain)."""
    if op == DV.OP_SLICE:
        s, e = int.from_bytes(params[:8], "big"), int.from_bytes(params[8:16], "big")
        if not 0 <= s <= e <= len(inputs[0][1]):
            raise ClaimError("slice out of range")
        return e - s
    if op == DV.OP_CONCAT:
        return sum(len(x) for _, x in inputs)
    if op in (DV.OP_REVCOMP, DV.OP_CONVERT):
        return len(inputs[0][1])
    if op == DV.OP_TRANSLATE:
        x = inputs[0][1]
        frame, table, to_stop = params[0], params[1], params[2]
        if len(params) != 3 or frame > 2 or table not in (1, 11) or to_stop > 1:
            raise ClaimError("translate takes frame 0..2, table 1 or 11 and to_stop 0 or 1")
        full = max(0, (len(x) - frame) // 3)
        if not to_stop:
            return full
        return len(DV.translate(x, frame, table, True))
    if op == DV.OP_APPLY:
        recs = list(delta_records)
        if not recs:
            return len(inputs[0][1])
        p, dl, s, ins = _parse_delta_record(recs[-1], resolve, A.get_profile(inputs[0][0]).family)
        if p + dl > len(inputs[0][1]):
            raise ClaimError("the last delta record reaches past the end of the base")
        return len(inputs[0][1]) + s + len(ins) - dl
    raise ClaimError("unknown op")


# ----------------------------------------------------------------------------- the game
@dataclass
class Claim:
    op: int
    inputs: List[Tuple[int, bytes]]          # (profile, codes) of each input (ids known on chain)
    params: bytes
    profile: int
    n: int
    top: bytes
    objects: Dict[bytes, bytes]              # what the claimant can reveal: hash -> preimage
    delta_records: Optional[List[bytes]] = None
    resolve: Optional[Callable[[bytes], bytes]] = None


@dataclass
class Outcome:
    claimant_wins: bool
    reason: str
    path: List[Tuple[int, int, int]] = field(default_factory=list)   # (level, offset, span) visited


def max_depth(n: int, profile: int) -> int:
    """Deepest canonical tree of n symbols (THEORY.md, Theorem 4): every leaf but the last holds
    at least L_min symbols and every group but the last at least G_MIN items."""
    if n <= 1:
        return 0
    lmin = 2048 if profile == A.PROTEIN else 1024
    m, d = (n - 1) // lmin + 1, 0
    while m > 1:
        m, d = (m - 1) // 4 + 1, d + 1
    return d


def _check_revealed_node(node: bytes, h: bytes, off: int, span: int, n: int, want_level, is_top,
                         profile: int = A.DNA) -> Tuple[bool, str, int, list]:
    if K(node) != h or node[:1] != b"\x01":
        return False, "node does not hash to the challenged item", 0, []
    try:
        lvl, kids = T.decode_node(node)        # rejects empty children
    except ValueError as e:
        return False, f"malformed node: {e}", 0, []
    if want_level is not None and lvl != want_level:
        return False, "node at the wrong level", lvl, kids
    if sum(ln for _, ln in kids) != span:
        return False, "children lengths do not add up", lvl, kids
    if is_top and (len(kids) < 2 or lvl > max_depth(n, profile)):
        return False, "top: one child, or deeper than any tree", lvl, kids
    if not node_is_valid([c for c, _ in kids], off + span == n):
        return False, "grouping rule violated", lvl, kids
    return True, "", lvl, kids


def first_wrong(claim: Claim, off: int, codes: bytes) -> Optional[int]:
    """The honest pointer: the first symbol of a leaf at `off` that differs from op(inputs) (or
    where op is undefined), None if the leaf is right."""
    try:
        want = range_codes(claim.op, claim.inputs, claim.params, off, len(codes), claim.delta_records,
                           claim.resolve)
        return next((i for i in range(len(codes)) if codes[i] != want[i]), None)
    except ClaimError:
        pass
    for i in range(len(codes)):
        try:
            if range_codes(claim.op, claim.inputs, claim.params, off + i, 1, claim.delta_records,
                           claim.resolve) != codes[i:i + 1]:
                return i
        except ClaimError:
            return i
    return None


def play(claim: Claim, choose: Callable[[int, int, List[Tuple[bytes, int]]], int],
         max_rounds: int = 64,
         point: Optional[Callable[[int, bytes], Optional[Tuple[int, int]]]] = None) -> Outcome:
    """Run the dispute. `choose(level, offset, kids)` is the challenger's strategy (child index);
    `point(offset, codes)` names the window (i, w) of the revealed leaf it says is wrong, or None
    (default: the first wrong symbol). The claimant reveals from `claim.objects`; a missing object
    is a timeout (claimant loses)."""
    fam = A.get_profile(claim.profile).family
    h, off, span, want, is_top = claim.top, 0, claim.n, None, True
    path = []
    for _ in range(max_rounds):
        obj = claim.objects.get(h)
        if obj is None:
            return Outcome(False, "claimant did not reveal (timeout)", path)
        if obj[:1] == b"\x01" and K(obj) == h and want != 0:
            ok, why, lvl, kids = _check_revealed_node(obj, h, off, span, claim.n, want, is_top, claim.profile)
            path.append((lvl, off, span))
            if not ok:
                return Outcome(False, why, path)
            j = choose(lvl, off, kids)
            o = off + sum(ln for _, ln in kids[:j])
            h, off, span, want, is_top = kids[j][0], o, kids[j][1], lvl - 1, False
            continue
        # a leaf
        path.append((0, off, span))
        if leaf_hash(obj) != h:
            return Outcome(False, "leaf does not hash to the challenged item", path)
        if want not in (None, 0):
            return Outcome(False, "leaf at an internal level", path)
        try:
            lfam, codes = decode_leaf(obj)
        except LeafError as e:
            return Outcome(False, f"non-canonical leaf: {e}", path)
        if lfam != fam or len(codes) != span:
            return Outcome(False, "leaf family or length mismatch", path)
        if not leaf_is_valid(codes, fam, off + span == claim.n):
            return Outcome(False, "segmentation rule violated", path)
        if point is None:
            i = first_wrong(claim, off, codes)
            named = None if i is None else (i, 1)
        else:
            named = point(off, codes)
        if named is None:
            return Outcome(True, "every revealed object passed; no symbol named", path)
        i, w = named
        if w < 1 or i < 0 or i + w > span:
            return Outcome(True, "the named window is not inside the leaf", path)
        try:
            want_codes = range_codes(claim.op, claim.inputs, claim.params, off + i, w,
                                     claim.delta_records, claim.resolve)
        except ClaimError as e:
            return Outcome(False, f"op undefined on the named symbols: {e}", path)
        if want_codes != codes[i:i + w]:
            return Outcome(False, "leaf content differs from op(inputs)", path)
        return Outcome(True, "every revealed object passed; the named symbols are right", path)
    return Outcome(False, "too many rounds", path)


def honest_challenger(canonical: T.SeqTree) -> Callable[[int, int, List[Tuple[bytes, int]]], int]:
    """Descend into the leftmost child that is not the canonical item at (level, offset)."""
    at: Dict[Tuple[int, int], bytes] = {}
    for lvl, items in enumerate(canonical.levels):
        o = 0
        for h, ln in items:
            at[(lvl, o)] = h
            o += ln

    def choose(level: int, off: int, kids: List[Tuple[bytes, int]]) -> int:
        o = off
        for j, (h, ln) in enumerate(kids):
            if at.get((level - 1, o)) != h:
                return j
            o += ln
        return len(kids) - 1      # all children canonical: the node itself was invalid
    return choose


def output_tree(op: int, inputs, params, profile, delta_records=None, resolve=None) -> T.SeqTree:
    """The canonical output tree (what an honest claimant reveals from)."""
    full = range_codes(op, inputs, params, 0, claimed_length(op, inputs, params, delta_records, resolve),
                       delta_records, resolve)
    return T.build(full, profile)
