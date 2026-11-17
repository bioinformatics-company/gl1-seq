"""Edit scripts (deltas): canonical form, application, normalization, diff, three-way merge, liftover.

An edit replaces base[pos:pos+dellen] with `ins`. A canonical edit script is sorted, has no
overlapping or adjacent edits (adjacent ones are merged), and no no-ops. A delta is the DELTA
record tree of the script's records (SPEC section 8.1):

  record = pos:u40 | uvarint(dellen) | zvarint(shift_before) | tag:u8 | payload
           tag 0..127 raw inserted codes | 128 canonical leaf (128..4000 codes) | 129 sequence id

shift_before = sum over earlier edits of (len(ins) - dellen): it places a record in result
coordinates on its own, which keeps derivation fraud proofs local.

Only the *application* of a delta is consensus-critical (anyone can recompute the output id).
The diff below is the reference way to produce small, normalized deltas: Merkle descent to the
differing leaves -> Myers O(ND) -> k-mer anchoring for divergent regions -> unit-cost DP on
clustered hunks -> left-normalization (VCF convention).
"""
from __future__ import annotations

import bisect
import difflib
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from .alphabet import get_profile
from .leafcodec import LeafError, decode_leaf, encode_leaf
from .segment import SEG
from .records import KIND_DELTA, MAX_RECORD, RTree, build_rtree


@dataclass(frozen=True)
class Edit:
    pos: int
    dellen: int
    ins: bytes = b""

    def to_json(self, render=None) -> dict:
        d = {"pos": self.pos, "del": self.dellen}
        d["ins"] = render(self.ins) if render else self.ins.hex()
        return d


class DeltaError(ValueError):
    pass


def canonicalize(edits: Sequence[Edit], base_len: Optional[int] = None) -> List[Edit]:
    es = sorted((e for e in edits if e.dellen or e.ins), key=lambda e: (e.pos, e.dellen))
    out: List[Edit] = []
    for e in es:
        if e.pos < 0 or e.dellen < 0 or (base_len is not None and e.pos + e.dellen > base_len):
            raise DeltaError("edit out of range")
        if out and e.pos <= out[-1].pos + out[-1].dellen:
            p = out[-1]
            if e.pos < p.pos + p.dellen:
                raise DeltaError(f"overlapping edits at {p.pos} and {e.pos}")
            out[-1] = Edit(p.pos, p.dellen + e.dellen, p.ins + e.ins)   # adjacent: merge
        else:
            out.append(e)
    return out


def apply(codes: bytes, edits: Sequence[Edit]) -> bytes:
    edits = canonicalize(edits, len(codes))
    parts, last = [], 0
    for e in edits:
        parts.append(codes[last:e.pos])
        parts.append(e.ins)
        last = e.pos + e.dellen
    parts.append(codes[last:])
    return b"".join(parts)


def result_length(base_len: int, edits: Sequence[Edit]) -> int:
    return base_len + sum(len(e.ins) - e.dellen for e in edits)


# ----------------------------------------------------------------------------- normalization
def normalize_edit(base: bytes, e: Edit, lo: int = 0) -> Edit:
    """Trim the common prefix/suffix of deleted and inserted codes, then left-align pure indels
    inside repeats (the VCF convention), never moving left of `lo`."""
    ref = base[e.pos:e.pos + e.dellen]
    alt = e.ins
    pos = e.pos
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if not ref and alt:            # insertion: rotate left while the last inserted code repeats
        if alt.count(alt[0]) == len(alt):                  # a homopolymer: jump to the run's start
            if pos > lo:
                pos = _run_start(base, pos, alt[0], lo)
        else:
            while pos > lo and base[pos - 1] == alt[-1]:
                alt = base[pos - 1:pos] + alt[:-1]
                pos -= 1
    elif ref and not alt:          # deletion
        d = len(ref)
        if ref.count(ref[0]) == d:
            if pos > lo:
                pos = _run_start(base, pos, ref[0], lo)
        else:
            while pos > lo and base[pos - 1] == base[pos + d - 1]:
                pos -= 1
    return Edit(pos, len(ref), alt)


def _run_start(base, pos: int, c: int, lo: int) -> int:
    """Start of the run of code c that ends at pos (pos itself if base[pos - 1] != c), not before lo."""
    step = 4096
    while pos > lo:
        a = max(lo, pos - step)
        chunk = bytes(base[a:pos])
        k = len(chunk.rstrip(bytes([c])))
        if k:
            return a + k
        pos = a
        step *= 2
    return lo


def normalize(base: bytes, edits: Sequence[Edit]) -> List[Edit]:
    """Normalize every edit; an edit never slides into (or next to) the previous one."""
    out: List[Edit] = []
    for e in canonicalize(edits, len(base)):
        lo = out[-1].pos + out[-1].dellen + 1 if out else 0
        n = normalize_edit(base, e, min(lo, e.pos))
        if n.dellen or n.ins:
            out.append(n)
    return canonicalize(out, len(base))


# ----------------------------------------------------------------------------- base-level diff
DP_CELLS = 1 << 22          # exact unit-cost DP up to ~2000 x 2000 symbols
MYERS_MAX_D = 600           # Myers O(ND) up to this many indel operations per region
COALESCE_GAP = 8            # hunks closer than this are re-aligned together
RUN_MIN = 64                # runs at least this long split a run-dominated region into islands


def _common_prefix(a: bytes, b: bytes) -> int:
    n = min(len(a), len(b))
    i = 0
    step = 4096
    while i < n:
        s = min(step, n - i)
        if a[i:i + s] == b[i:i + s]:
            i += s
            continue
        while a[i] == b[i]:
            i += 1
        return i
    return n


def _common_suffix(a: bytes, b: bytes, limit: int) -> int:
    n = min(len(a), len(b), limit)
    i = 0
    step = 4096
    la, lb = len(a), len(b)
    while i < n:
        s = min(step, n - i)
        if a[la - i - s:la - i] == b[lb - i - s:lb - i]:
            i += s
            continue
        while a[la - 1 - i] == b[lb - 1 - i]:
            i += 1
        return i
    return n


def _dp_edits(a: bytes, b: bytes, offset: int) -> List[Edit]:
    """Exact Levenshtein alignment (substitution 1, indel 1). Backtrace prefers diagonal moves,
    then deletions, then insertions, which places gaps leftmost (deterministic)."""
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return [Edit(offset, n, b)] if (n or m) else []
    A_ = np.frombuffer(a, dtype=np.uint8)
    B_ = np.frombuffer(b, dtype=np.uint8)
    D = np.empty((n + 1, m + 1), dtype=np.int32)
    ar = np.arange(m + 1, dtype=np.int32)
    D[0] = ar
    X = np.empty(m + 1, dtype=np.int32)
    for i in range(1, n + 1):
        prev = D[i - 1]
        cost = (B_ != A_[i - 1]).astype(np.int32)
        X[0] = i
        np.minimum(prev[:-1] + cost, prev[1:] + 1, out=X[1:])
        D[i] = np.minimum.accumulate(X - ar) + ar
    i, j = n, m
    ops: List[Edit] = []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and D[i, j] == D[i - 1, j - 1] + (a[i - 1] != b[j - 1]):
            if a[i - 1] != b[j - 1]:
                ops.append(Edit(offset + i - 1, 1, b[j - 1:j]))
            i -= 1
            j -= 1
        elif i > 0 and D[i, j] == D[i - 1, j] + 1:
            ops.append(Edit(offset + i - 1, 1, b""))
            i -= 1
        else:
            ops.append(Edit(offset + i, 0, b[j - 1:j]))
            j -= 1
    ops.reverse()
    return canonicalize(ops)


def _snake(a: bytes, b: bytes, x: int, y: int, n: int, m: int) -> Tuple[int, int]:
    step = 64
    while x < n and y < m:
        s = min(step, n - x, m - y)
        if a[x:x + s] == b[y:y + s]:
            x += s
            y += s
            step = min(step * 2, 1 << 20)          # long equal runs (repeats, N) in few compares
            continue
        if step > 64:
            step = 64
            continue
        while a[x] == b[y]:
            x += 1
            y += 1
        break
    return x, y


def _myers_edits(a: bytes, b: bytes, offset: int, max_d: int) -> Optional[List[Edit]]:
    """Myers' greedy O(ND) shortest edit script (insertions/deletions); None if D > max_d."""
    n, m = len(a), len(b)
    V: Dict[int, int] = {1: 0}
    trace: List[Dict[int, int]] = []
    for d in range(max_d + 1):
        Vd: Dict[int, int] = {}
        for k in range(-d, d + 1, 2):
            if k == -d or (k != d and V.get(k - 1, -1) < V.get(k + 1, -1)):
                x = V[k + 1]
            else:
                x = V[k - 1] + 1
            y = x - k
            x, y = _snake(a, b, x, y, n, m)
            Vd[k] = x
            if x >= n and y >= m:
                trace.append(Vd)
                return _myers_backtrack(a, b, trace, offset)
        trace.append(Vd)
        V = Vd
    return None


def _myers_backtrack(a: bytes, b: bytes, trace: List[Dict[int, int]], offset: int) -> List[Edit]:
    x, y = len(a), len(b)
    ops: List[Edit] = []
    for d in range(len(trace) - 1, 0, -1):
        V = trace[d - 1]
        k = x - y
        if k == -d or (k != d and V.get(k - 1, -1) < V.get(k + 1, -1)):
            pk = k + 1
            px = V[pk]
            py = px - pk
            ops.append(Edit(offset + px, 0, b[py:py + 1]))     # insertion of b[py] before a[px]
        else:
            pk = k - 1
            px = V[pk]
            py = px - pk
            ops.append(Edit(offset + px, 1, b""))              # deletion of a[px]
        x, y = px, py
    ops.reverse()
    return canonicalize(ops)


def _kmer_values(codes: bytes, k: int) -> np.ndarray:
    """Rolling k-mer values over 8-bit symbols folded to 64 bits (exact for k <= 8 bytes is not
    needed: values are only compared, collisions merely lose an anchor)."""
    c = np.frombuffer(codes, dtype=np.uint8).astype(np.uint64)
    if len(c) < k:
        return np.zeros(0, dtype=np.uint64)
    v = np.zeros(len(c) - k + 1, dtype=np.uint64)
    with np.errstate(over="ignore"):
        for t in range(k):
            v = v * np.uint64(0x100000001B3) ^ c[t:len(c) - k + 1 + t]
    return v


def _anchors(a: bytes, b: bytes, k: int = 24) -> List[Tuple[int, int, int]]:
    """Unique k-mers shared by a and b, chained colinearly (longest increasing subsequence) and
    extended to maximal exact matches. Returns sorted (pos_a, pos_b, length)."""
    va, vb = _kmer_values(a, k), _kmer_values(b, k)
    if len(va) == 0 or len(vb) == 0:
        return []
    ua, ia, ca = np.unique(va, return_index=True, return_counts=True)
    ub, ib, cb = np.unique(vb, return_index=True, return_counts=True)
    ua, ia = ua[ca == 1], ia[ca == 1]
    ub, ib = ub[cb == 1], ib[cb == 1]
    common, xa, xb = np.intersect1d(ua, ub, assume_unique=True, return_indices=True)
    if len(common) == 0:
        return []
    pa, pb = ia[xa], ib[xb]
    order = np.argsort(pa, kind="stable")
    pa, pb = pa[order].tolist(), pb[order].tolist()
    # LIS on pb (patience sorting with back-pointers)
    tails: List[int] = []
    tails_idx: List[int] = []
    back = [-1] * len(pb)
    for i, v in enumerate(pb):
        j = bisect.bisect_left(tails, v)
        if j == len(tails):
            tails.append(v)
            tails_idx.append(i)
        else:
            tails[j] = v
            tails_idx[j] = i
        back[i] = tails_idx[j - 1] if j > 0 else -1
    chain = []
    i = tails_idx[-1] if tails_idx else -1
    while i >= 0:
        chain.append((pa[i], pb[i]))
        i = back[i]
    chain.reverse()
    out: List[Tuple[int, int, int]] = []
    last_a = last_b = 0
    for x, y in chain:
        if x < last_a or y < last_b or a[x:x + k] != b[y:y + k]:
            continue
        while x > last_a and y > last_b and a[x - 1] == b[y - 1]:      # extend left
            x -= 1
            y -= 1
        ln = _common_prefix(a[x:], b[y:])
        out.append((x, y, ln))
        last_a, last_b = x + ln, y + ln
    return out


def _long_runs(x: np.ndarray, rmin: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Maximal runs of one symbol at least `rmin` long: (starts, ends, symbols)."""
    if len(x) == 0:
        z = np.zeros(0, dtype=np.int64)
        return z, z, np.zeros(0, dtype=np.uint8)
    change = np.flatnonzero(x[1:] != x[:-1]) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [len(x)]))
    keep = ends - starts >= rmin
    return starts[keep], ends[keep], x[starts[keep]]


def _run_islands(a: bytes, b: bytes, off: int, depth: int) -> Optional[List[Edit]]:
    """Diff of two stretches made mostly of long runs of one symbol c (runs of N, long homopolymers)
    with islands of other material between the runs; None if the stretches are not like that.

    Inside runs there are no unique k-mers to anchor on, and Myers needs time quadratic in the
    number of indels, so a few large insertions into a run of N used to come back as one
    replacement of everything between them. Here islands that occur once on each side anchor the
    alignment; between anchors the two sides are walked in order: runs are matched c for c, an
    island of b is inserted at its place counted in c's (written over surplus c's of a, if a has
    more), an island of a is deleted (or overwritten by surplus c's of b), and two islands that
    meet are diffed with each other. The script is exact by construction (and checked)."""
    xa, xb = np.frombuffer(a, dtype=np.uint8), np.frombuffer(b, dtype=np.uint8)
    runs = (_long_runs(xa, RUN_MIN), _long_runs(xb, RUN_MIN))
    cover: Dict[int, int] = {}
    for st, en, sy in runs:
        for k, v in zip(sy.tolist(), (en - st).tolist()):
            cover[k] = cover.get(k, 0) + v
    if not cover:
        return None
    c, cov = max(cover.items(), key=lambda kv: (kv[1], -kv[0]))
    if 2 * cov < len(a) + len(b):
        return None
    toks = []                     # per side: island, run, island, ..., run, island as (start, end)
    for (st, en, sy), n in zip(runs, (len(a), len(b))):
        rs = [(int(x), int(y)) for x, y, k in zip(st.tolist(), en.tolist(), sy.tolist()) if k == c]
        if not rs:
            return None
        t, prev = [], 0
        for x, y in rs:
            t += [(prev, x), (x, y)]
            prev = y
        t.append((prev, n))
        toks.append(t)
    ta, tb = toks
    # anchors: non-empty islands whose content occurs exactly once on each side
    ia = {}
    for i in range(0, len(ta), 2):
        if ta[i][1] > ta[i][0]:
            ia.setdefault(a[ta[i][0]:ta[i][1]], []).append(i)
    ib = {}
    for j in range(0, len(tb), 2):
        if tb[j][1] > tb[j][0]:
            ib.setdefault(b[tb[j][0]:tb[j][1]], []).append(j)
    pairs = sorted((v[0], ib[k][0]) for k, v in ia.items() if len(v) == 1 and len(ib.get(k, ())) == 1)
    chain = [(-1, -1)] + _lis(pairs) + [(len(ta), len(tb))]
    out: List[Edit] = []
    for (sa, sb), (ea, eb) in zip(chain, chain[1:]):
        out.extend(_walk_runs(a, b, ta[sa + 1:ea], tb[sb + 1:eb], c, off, depth))
    out = canonicalize([e for e in out if e.dellen or e.ins])
    if apply(a, [Edit(e.pos - off, e.dellen, e.ins) for e in out]) != b:
        return None
    if sum(e.dellen + len(e.ins) for e in out) >= len(a) + len(b):
        return None
    return out


def _walk_runs(a: bytes, b: bytes, ta, tb, c: int, off: int, depth: int) -> List[Edit]:
    """One stretch of _run_islands: token lists of (start, end), runs of c and islands, in order."""
    def is_run(x, t):
        return t[1] > t[0] and x[t[0]] == c and x[t[1] - 1] == c and x.count(c, t[0], t[1]) == t[1] - t[0]

    ka = [is_run(a, t) for t in ta]
    kb = [is_run(b, t) for t in tb]
    sa = sum(t[1] - t[0] for t, r in zip(ta, ka) if r)
    sb = sum(t[1] - t[0] for t, r in zip(tb, kb) if r)
    ra, rb = max(0, sa - sb), max(0, sb - sa)      # surplus c's of each side
    out: List[Edit] = []
    i = j = 0
    pa = ta[0][0] if ta else None                  # position reached in a
    pb = tb[0][0] if tb else None
    cc = bytes([c])
    while i < len(ta) and j < len(tb):
        (a0, a1), (b0, b1) = ta[i], tb[j]
        pa, pb = max(pa, a0), max(pb, b0)
        if a1 == a0 or b1 == b0:                       # an empty island (a stretch end): skip it
            i, j = (i + 1, j) if a1 == a0 else (i, j + 1)
            continue
        if ka[i] and kb[j]:
            m = min(a1 - pa, b1 - pb)
            pa, pb = pa + m, pb + m
        elif ka[i]:                                    # a's run goes on where b has an island
            rem = a1 - pa
            if rem <= ra and i + 1 < len(ta):          # surplus c's end the run: pair the islands
                out.append(Edit(off + pa, rem, b""))
                ra -= rem
                pa = a1
            else:                                      # b's island sits inside a's run
                k = min(b1 - b0, ra, rem)
                out.append(Edit(off + pa, k, b[b0:b1]))
                ra -= k
                pa, pb = pa + k, b1
        elif kb[j]:                                    # b's run goes on where a has an island
            rem = b1 - pb
            if rem <= rb and j + 1 < len(tb):
                out.append(Edit(off + pa, 0, cc * rem))
                rb -= rem
                pb = b1
            else:                                      # a's island goes (overwritten by surplus c's)
                k = min(a1 - a0, rb, rem)
                out.append(Edit(off + a0, a1 - a0, cc * k))
                rb -= k
                pa, pb = a1, pb + k
        else:                                          # two islands meet
            out.extend(_diff_region(a[a0:a1], b[b0:b1], off + a0, depth + 1))
            pa, pb = a1, b1
        if pa >= a1:
            i += 1
        if pb >= b1:
            j += 1
    if i < len(ta):                                    # what is left of a goes
        out.append(Edit(off + pa, ta[-1][1] - pa, b""))
    elif j < len(tb):                                  # what is left of b comes in at a's end
        end = ta[-1][1] if ta else (pa if pa is not None else 0)
        out.append(Edit(off + end, 0, b[pb:tb[-1][1]]))
    return out


def _diff_region(a: bytes, b: bytes, offset: int, depth: int = 0) -> List[Edit]:
    if a == b:
        return []
    p = _common_prefix(a, b)
    s = _common_suffix(a, b, min(len(a), len(b)) - p)
    a2, b2, off2 = a[p:len(a) - s], b[p:len(b) - s], offset + p
    if not a2 or not b2:
        return [Edit(off2, len(a2), b2)]
    if len(a2) * len(b2) <= DP_CELLS:
        return _unrelated_or(_dp_edits(a2, b2, off2), a2, b2, off2)
    r = _run_islands(a2, b2, off2, depth) if depth < 8 else None
    if r is not None:
        return r
    md = min(MYERS_MAX_D, max(64, (len(a2) + len(b2)) // 64))
    r = _myers_edits(a2, b2, off2, md)
    if r is not None:
        return _unrelated_or(r, a2, b2, off2)
    if depth < 4:
        anchors = _anchors(a2, b2)
        if anchors:
            out: List[Edit] = []
            la = lb = 0
            for x, y, ln in anchors:
                out.extend(_diff_region(a2[la:x], b2[lb:y], off2 + la, depth + 1))
                la, lb = x + ln, y + ln
            out.extend(_diff_region(a2[la:], b2[lb:], off2 + la, depth + 1))
            return canonicalize(out)
    # More than MYERS_MAX_D indels and no shared unique k-mer: the two stretches are unrelated at
    # this scale (an inversion, a novel insertion replacing a segment), and one replacement says so
    # (a longest-block matcher would spend seconds pairing chance matches into thousands of edits).
    return [Edit(off2, len(a2), b2)]


CHANCE_MATCH = 12          # matched stretches shorter than this are what unrelated DNA shares by chance


def _unrelated_or(edits: List[Edit], a: bytes, b: bytes, off: int) -> List[Edit]:
    """A long region whose optimal alignment keeps no stretch of CHANCE_MATCH or more unchanged
    symbols is unrelated sequence (an inversion, a replaced segment): report it as one replacement
    rather than as hundreds of edits pairing chance matches."""
    if max(len(a), len(b)) < 256 or len(edits) < 8:
        return edits
    for x, y in zip(edits, edits[1:]):
        if y.pos - (x.pos + x.dellen) >= CHANCE_MATCH:
            return edits
    return [Edit(off, len(a), b)]


def _refine(a: bytes, edits: List[Edit], offset: int = 0) -> List[Edit]:
    """Re-align clusters of nearby hunks with the exact unit-cost DP (substitutions cost 1, so an
    LCS-style delete+insert pair becomes one substitution)."""
    if len(edits) < 2:
        return edits
    out: List[Edit] = []
    i = 0
    while i < len(edits):
        j = i
        while j + 1 < len(edits) and edits[j + 1].pos - (edits[j].pos + edits[j].dellen) < COALESCE_GAP:
            j += 1
        if j == i:
            out.append(edits[i])
        else:
            s = edits[i].pos
            e = edits[j].pos + edits[j].dellen
            seg = a[s - offset:e - offset]
            new = apply(seg, [Edit(x.pos - s, x.dellen, x.ins) for x in edits[i:j + 1]])
            if len(seg) * len(new) <= DP_CELLS:
                out.extend(_unrelated_or(_dp_edits(seg, new, s), seg, new, s))
            else:
                out.extend(edits[i:j + 1])
        i = j + 1
    return canonicalize(out)


def diff_codes(a: bytes, b: bytes, offset: int = 0) -> List[Edit]:
    """Normalized base-level edit script from a to b."""
    if a == b:
        return []
    ed = _refine(a, _diff_region(a, b, 0))
    ed = normalize(a, ed)
    return [Edit(e.pos + offset, e.dellen, e.ins) for e in ed]


def _lis(pairs: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Longest chain of pairs increasing in both coordinates (pairs sorted by the first)."""
    tails: List[int] = []
    tail_idx: List[int] = []
    prev = [-1] * len(pairs)
    for k, (_, j) in enumerate(pairs):
        t = bisect.bisect_left(tails, j)
        if t == len(tails):
            tails.append(j)
            tail_idx.append(k)
        else:
            tails[t] = j
            tail_idx[t] = k
        prev[k] = tail_idx[t - 1] if t else -1
    out, k = [], tail_idx[-1] if tail_idx else -1
    while k >= 0:
        out.append(pairs[k])
        k = prev[k]
    return out[::-1]


def _unequal(xs: Sequence[Tuple[bytes, int]], ys: Sequence[Tuple[bytes, int]]) -> List[Tuple[int, int, int, int]]:
    """Unmatched ranges between two lists of (hash, length) items.

    Trim the common prefix and suffix, then anchor on items that must correspond: equal hashes
    at the same offset from the start of the range or from its end (unchanged material before
    and after a change), and hashes that occur once on each side; keep the longest chain of
    anchors increasing on both sides and recurse into the gaps. Repeated items (runs of identical
    all-N leaves, and the identical nodes above them) are thus matched in place. A longest-block
    matcher can pair such a run with a copy of itself shifted by one item, and then report
    megabases of spurious change."""
    out: List[Tuple[int, int, int, int]] = []
    stack = [(0, len(xs), 0, len(ys))]
    while stack:
        a0, a1, b0, b1 = stack.pop()
        while a0 < a1 and b0 < b1 and xs[a0][0] == ys[b0][0]:
            a0, b0 = a0 + 1, b0 + 1
        while a0 < a1 and b0 < b1 and xs[a1 - 1][0] == ys[b1 - 1][0]:
            a1, b1 = a1 - 1, b1 - 1
        if a0 == a1 or b0 == b1:
            if a0 < a1 or b0 < b1:
                out.append((a0, a1, b0, b1))
            continue
        start_b: Dict[Tuple[bytes, int], int] = {}
        o = 0
        for j in range(b0, b1):
            start_b[(ys[j][0], o)] = j
            o += ys[j][1]
        end_b: Dict[Tuple[bytes, int], int] = {}
        o = 0
        for j in range(b1 - 1, b0 - 1, -1):
            o += ys[j][1]
            end_b[(ys[j][0], o)] = j
        cnt_a: Dict[bytes, int] = {}
        for i in range(a0, a1):
            cnt_a[xs[i][0]] = cnt_a.get(xs[i][0], 0) + 1
        cnt_b: Dict[bytes, int] = {}
        for j in range(b0, b1):
            cnt_b[ys[j][0]] = cnt_b.get(ys[j][0], 0) + 1
        once_b = {ys[j][0]: j for j in range(b0, b1) if cnt_b[ys[j][0]] == 1}
        total_a = sum(x[1] for x in xs[a0:a1])
        pairs = set()
        o = 0
        for i in range(a0, a1):
            h, ln = xs[i]
            for j in (start_b.get((h, o)), end_b.get((h, total_a - o)),
                      once_b.get(h) if cnt_a[h] == 1 else None):
                if j is not None:
                    pairs.add((i, j))
            o += ln
        chain = _lis(sorted(pairs, key=lambda p: (p[0], -p[1])))
        if chain:
            pa, pb = a0, b0
            for i, j in chain:
                stack.append((pa, i, pb, j))
                pa, pb = i + 1, j + 1
            stack.append((pa, a1, pb, b1))
            continue
        if (a1 - a0) * (b1 - b0) <= 1 << 16:
            sm = difflib.SequenceMatcher(None, [x[0] for x in xs[a0:a1]], [y[0] for y in ys[b0:b1]],
                                         autojunk=False)
            out.extend((a0 + i1, a0 + i2, b0 + j1, b0 + j2)
                       for tag, i1, i2, j1, j2 in sm.get_opcodes() if tag != "equal")
        else:
            out.append((a0, a1, b0, b1))
    out.sort()
    return out


def align_leaves(ta, tb) -> List[Tuple[int, int, int, int]]:
    """Leaf ranges (a0, a1, b0, b1) where two trees differ, found top-down: hash lists are aligned
    at the highest common level and only unmatched subtrees are expanded, so equal subtrees are
    never visited (Merkle descent). Equal hashes are equal content, so the result is exact."""
    from .tree import level_ends
    L = min(ta.depth, tb.depth)
    regions = [(0, len(ta.levels[L]), 0, len(tb.levels[L]))]
    for lvl in range(L, 0, -1):
        ea, eb = level_ends(ta.levels, ta.objects, lvl), level_ends(tb.levels, tb.objects, lvl)
        ha, hb = ta.levels[lvl], tb.levels[lvl]
        nxt = []
        for a0, a1, b0, b1 in regions:
            for x0, x1, y0, y1 in _unequal(ha[a0:a1], hb[b0:b1]):
                x0, x1, y0, y1 = a0 + x0, a0 + x1, b0 + y0, b0 + y1
                nxt.append((ea[x0 - 1] if x0 else 0, ea[x1 - 1] if x1 else 0,
                            eb[y0 - 1] if y0 else 0, eb[y1 - 1] if y1 else 0))
        regions = nxt
    out = []
    la, lb = ta.levels[0], tb.levels[0]
    for a0, a1, b0, b1 in regions:
        for x0, x1, y0, y1 in _unequal(la[a0:a1], lb[b0:b1]):
            out.append((a0 + x0, a0 + x1, b0 + y0, b0 + y1))
    return out


def diff_trees(ta, codes_a, tb, codes_b) -> List[Edit]:
    """Chromosome-scale diff: find the leaves where the trees differ (align_leaves), then diff only
    those regions at symbol level. codes_a / codes_b may be lazy (tree.LazyCodes): leaves shared by
    both versions are never decoded."""
    sa = [0] + ta.cuts
    sb = [0] + tb.cuts
    raw: List[Edit] = []
    lmax = SEG[get_profile(ta.profile).family].lmax
    for i1, i2, j1, j2 in _join_repeats(align_leaves(ta, tb), ta.levels[0], lmax):
        raw.extend(_diff_region(codes_a[sa[i1]:sa[i2]], codes_b[sb[j1]:sb[j2]], sa[i1]))
    raw = _cancel_shifts(codes_a, canonicalize(raw, len(codes_a)))
    return normalize(codes_a, _refine(codes_a, raw))


def _join_repeats(regions: List[Tuple[int, int, int, int]], leaves_a, lmax: int) -> List[Tuple[int, int, int, int]]:
    """Join consecutive unmatched leaf ranges that are separated only by copies of one Lmax leaf.

    Inside an anchor-free run (a run of N, say) leaves are cut every Lmax from the run's start, so
    the leaves of two versions are paired in place and an indel in the run shows up twice: at the
    edited leaf and at the run's last leaf. Diffing the two ranges apart would report the shift as
    an extra deletion and insertion of run material; diffing them together finds the one edit.
    Ordinary leaves end at anchors and are shorter than Lmax, so ranges between them stay apart."""
    out: List[Tuple[int, int, int, int]] = []
    for r in regions:
        if out:
            p = out[-1]
            gap = leaves_a[p[1]:r[0]]
            if gap and all(h == gap[0][0] and ln == lmax for h, ln in gap):
                out[-1] = (p[0], r[1], p[2], r[3])
                continue
        out.append(r)
    return out


def _cancel_shifts(a, edits: List[Edit]) -> List[Edit]:
    """Drop pairs of consecutive pure indels that only move material inside a repeat.

    Leaves inside an anchor-free run are cut every Lmax from the run's start, so after an indel
    in such a run the leaves are paired in place and the shift shows up at the run's end: the
    region-wise diff then reports, for example, "insert AC; delete NN at the end of this leaf;
    insert NN at the end of the run". Deleting u at x and inserting u at y >= x + |u| is the
    identity when a[x:y] is unchanged by moving its first |u| codes to its end; inserting u at x
    and deleting a[y:y+|u|] likewise when u + a[x:y] == a[x:y+|u|]."""
    out: List[Edit] = []
    i = 0
    while i < len(edits):
        e = edits[i]
        if i + 1 < len(edits):
            f = edits[i + 1]
            d = e.dellen or len(e.ins)
            if e.dellen and not e.ins and f.ins and not f.dellen and len(f.ins) == d:
                seg = a[e.pos:f.pos]
                if f.ins == seg[:d] and seg[d:] + f.ins == seg:
                    i += 2
                    continue
            if e.ins and not e.dellen and f.dellen and not f.ins and f.dellen == d:
                seg = a[e.pos:f.pos + d]
                if e.ins + seg[:-d] == seg:
                    i += 2
                    continue
        out.append(e)
        i += 1
    return out


# ----------------------------------------------------------------------------- three-way merge
def interacts(x: Edit, y: Edit) -> bool:
    """Whether two edits from different sides must be resolved together.

    They do when they rewrite common base material (overlapping replaced spans, or an insertion
    strictly inside a replaced span), and also when their spans only touch (share an end point,
    an insertion included) while both insert something. A canonical edit does not say where its
    inserted letters sit inside its span (canonicalization fuses an insertion with an adjacent
    substitution), so two edits that both insert at a common point have no defined order, like
    two insertions at one point. Touching edits where one side only deletes are independent."""
    xs, xe, ys, ye = x.pos, x.pos + x.dellen, y.pos, y.pos + y.dellen
    if x.dellen and y.dellen and xs < ye and ys < xe:
        return True                                   # overlapping replaced spans
    if not x.dellen and ys < xs < ye or not y.dellen and xs < ys < xe:
        return True                                   # an insertion inside the other span
    return bool(x.ins) and bool(y.ins) and max(xs, ys) <= min(xe, ye)   # touching, both insert


def merge3(base: bytes, ours: Sequence[Edit], theirs: Sequence[Edit],
           prefer: Optional[str] = None) -> Tuple[Optional[List[Edit]], List[dict]]:
    """diff3-style merge at symbol resolution.

    Edits from the two sides are grouped into clusters of interacting edits. A cluster touched by
    one side only is taken as is. Otherwise the cluster's base region [S, E) is rewritten by each
    side; identical rewrites merge; equal-length rewrites merge position by position (a position
    conflicts only when base, ours and theirs all differ); anything else is a conflict, unless
    `prefer` ('ours' or 'theirs') resolves it, like git's -X ours / -X theirs."""
    items = [(e, 0) for e in canonicalize(ours, len(base))] + [(e, 1) for e in canonicalize(theirs, len(base))]
    items.sort(key=lambda t: (t[0].pos, t[0].pos + t[0].dellen, t[1]))
    parent = list(range(len(items)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, (ei, si) in enumerate(items):
        end_i = ei.pos + ei.dellen
        j = i + 1
        while j < len(items) and items[j][0].pos <= end_i:
            ej, sj = items[j]
            if sj != si and interacts(ei, ej):
                parent[find(j)] = find(i)
            j += 1
    clusters: Dict[int, List[Tuple[Edit, int]]] = {}
    for i, it in enumerate(items):
        clusters.setdefault(find(i), []).append(it)
    result: List[Edit] = []
    conflicts: List[dict] = []
    for members in sorted(clusters.values(), key=lambda ms: (ms[0][0].pos, ms[0][0].dellen)):
        sides = {s for _, s in members}
        if len(sides) == 1:
            result.extend(e for e, _ in members)
            continue
        S = min(e.pos for e, _ in members)
        E = max(e.pos + e.dellen for e, _ in members)
        base_r = base[S:E]
        mine = [e for e, s in members if s == 0]
        other = [e for e, s in members if s == 1]
        o_r = apply(base_r, [Edit(e.pos - S, e.dellen, e.ins) for e in mine])
        t_r = apply(base_r, [Edit(e.pos - S, e.dellen, e.ins) for e in other])
        if o_r == t_r:
            result.extend(mine)
            continue
        if len(base_r) == len(o_r) == len(t_r):
            merged = bytearray(base_r)
            bad = []
            for k in range(len(base_r)):
                b_, o_, t_ = base_r[k], o_r[k], t_r[k]
                if o_ == t_ or t_ == b_:
                    merged[k] = o_
                elif o_ == b_:
                    merged[k] = t_
                else:
                    bad.append(k)
                    merged[k] = o_ if prefer != "theirs" else t_
            if bad and prefer is None:
                conflicts.append({"start": S, "end": E, "base": base_r, "ours": o_r, "theirs": t_r,
                                  "positions": [S + k for k in bad]})
                continue
            result.extend(Edit(S + k, 1, bytes([merged[k]])) for k in range(len(base_r)) if merged[k] != base_r[k])
            continue
        if prefer == "ours":
            result.extend(mine)
        elif prefer == "theirs":
            result.extend(other)
        else:
            conflicts.append({"start": S, "end": E, "base": base_r, "ours": o_r, "theirs": t_r})
    if conflicts:
        return None, conflicts
    return canonicalize(result, len(base)), []


# ----------------------------------------------------------------------------- liftover
class Lifter:
    """Coordinate mapping through a canonical edit script (a verifiable chain file)."""

    def __init__(self, edits: Sequence[Edit]):
        self.edits = canonicalize(edits)
        self.starts = [e.pos for e in self.edits]
        self.shift = [0]
        for e in self.edits:
            self.shift.append(self.shift[-1] + len(e.ins) - e.dellen)

    def point(self, x: int) -> Optional[int]:
        """New coordinate of base symbol x, or None if x was deleted or replaced."""
        k = bisect.bisect_right(self.starts, x)       # edits with pos <= x
        if k and x < self.edits[k - 1].pos + self.edits[k - 1].dellen:
            return None
        return x + self.shift[k]

    def touching(self, start: int, end: int) -> List[int]:
        """Indices of edits that change the interior of [start, end) (insertions exactly at a
        boundary do not)."""
        lo = bisect.bisect_left(self.starts, start)
        hi = bisect.bisect_left(self.starts, end)
        out = []
        if lo > 0 and self.edits[lo - 1].pos + self.edits[lo - 1].dellen > start:
            out.append(lo - 1)
        for i in range(lo, hi):
            e = self.edits[i]
            if not (e.pos == start and e.dellen == 0):
                out.append(i)
        return out

    def _left(self, x: int) -> int:
        k = bisect.bisect_right(self.starts, x)
        if k and self.edits[k - 1].pos < x < self.edits[k - 1].pos + self.edits[k - 1].dellen:
            return self.edits[k - 1].pos + self.shift[k - 1]          # inside an edit: include it
        kk = bisect.bisect_left(self.starts, x)
        y = x + self.shift[kk]
        if kk < len(self.edits) and self.edits[kk].pos == x and self.edits[kk].dellen == 0:
            y += len(self.edits[kk].ins)                              # boundary insertion: exclude
        return y

    def _right(self, x: int) -> int:
        k = bisect.bisect_right(self.starts, x)
        if k and self.edits[k - 1].pos < x < self.edits[k - 1].pos + self.edits[k - 1].dellen:
            e = self.edits[k - 1]
            return e.pos + self.shift[k - 1] + len(e.ins)
        return x + self.shift[bisect.bisect_left(self.starts, x)]

    def interval(self, start: int, end: int, strict: bool = True) -> Optional[Tuple[int, int]]:
        """New coordinates of base interval [start, end). strict: None if any edit changes the
        interior. Loose: the image of the interval, edited material inside it included."""
        if end <= start or (strict and self.touching(start, end)):
            return None
        ns, ne = self._left(start), self._right(end)
        return (ns, ne) if ne > ns else None


# ----------------------------------------------------------------------------- records
# record = pos:u40 | uvarint(dellen) | zvarint(shift_before) | tag:u8 | payload
#   tag 0..127  that many inserted codes follow, one byte each (0 = a pure deletion)
#   tag 128     a canonical leaf of the inserted codes follows (128..4000 codes)
#   tag 129     the 32-byte id of a registered sequence follows, inserted whole (> 4000 codes)
# uvarint = minimal unsigned LEB128; zvarint = uvarint of the zigzag map (s << 1) ^ (s >> 63).
# pos leads, big-endian, so the record sort key orders records by position. shift_before (the
# running sum of len(ins) - dellen of earlier records) lets any record be placed in result
# coordinates on its own, which keeps derivation fraud proofs local.
RAW_MAX = 127
LEAF_MAX = 4000
POS_MAX = 1 << 40
TAG_LEAF, TAG_REF = 128, 129
CODE_LIMITS = {"nuc": (0, 15), "aa": (0, 27), "byte": (33, 126)}


def uvarint(x: int) -> bytes:
    if x < 0 or x >= 1 << 64:
        raise DeltaError("varint out of range")
    out = bytearray()
    while True:
        b = x & 0x7F
        x >>= 7
        if x:
            out.append(b | 0x80)
        else:
            out.append(b)
            return bytes(out)


def read_uvarint(b: bytes, i: int) -> Tuple[int, int]:
    v = 0
    for k in range(10):
        if i + k >= len(b):
            raise DeltaError("truncated varint")
        c = b[i + k]
        v |= (c & 0x7F) << (7 * k)
        if c < 0x80:
            if k > 0 and c == 0:
                raise DeltaError("non-minimal varint")
            if v >= 1 << 64:
                raise DeltaError("varint out of range")
            return v, i + k + 1
    raise DeltaError("varint too long")


def zigzag(s: int) -> int:
    return (s << 1) if s >= 0 else ((-s) << 1) - 1


def unzigzag(v: int) -> int:
    return (v >> 1) if not v & 1 else -((v + 1) >> 1)


def encode_record(pos: int, dellen: int, shift: int, tag: int, payload: bytes) -> bytes:
    if not 0 <= pos < POS_MAX:
        raise DeltaError("position out of range")
    return pos.to_bytes(5, "big") + uvarint(dellen) + uvarint(zigzag(shift)) + bytes([tag]) + payload


def decode_record(r: bytes, family: Optional[str] = None,
                  resolve: Optional[Callable[[bytes], bytes]] = None) -> Tuple[int, int, int, bytes]:
    """Strictly parse one delta record: (pos, dellen, shift_before, inserted codes)."""
    if len(r) < 8:
        raise DeltaError("short delta record")
    pos = int.from_bytes(r[:5], "big")
    dl, i = read_uvarint(r, 5)
    z, i = read_uvarint(r, i)
    sh = unzigzag(z)
    if i >= len(r):
        raise DeltaError("missing tag")
    tag = r[i]
    body = r[i + 1:]
    if tag <= RAW_MAX:
        if len(body) != tag:
            raise DeltaError("raw insertion length")
        ins = bytes(body)
        if family is not None:
            lo, hi = CODE_LIMITS[family]
            if any(c < lo or c > hi for c in ins):
                raise DeltaError("inserted code outside the alphabet")
    elif tag == TAG_LEAF:
        try:
            fam, ins = decode_leaf(bytes(body))
        except LeafError as e:
            raise DeltaError(f"non-canonical insertion leaf: {e}")
        if not RAW_MAX < len(ins) <= LEAF_MAX or (family is not None and fam != family):
            raise DeltaError("insertion leaf length or family")
    elif tag == TAG_REF:
        if len(body) != 32:
            raise DeltaError("bad by-reference record")
        if resolve is None:
            raise DeltaError("by-reference insertion needs a resolver")
        got = resolve(bytes(body))           # codes, or (family, codes)
        if isinstance(got, tuple):
            rfam, ins = got
            if family is not None and rfam != family:
                raise DeltaError("by-reference insertion of another family")
        else:
            ins = got
        if len(ins) <= LEAF_MAX:
            raise DeltaError("by-reference insertion must be longer than 4000 codes")
    else:
        raise DeltaError("unknown insertion tag")
    return pos, dl, sh, ins


def record_ref(r: bytes) -> Optional[bytes]:
    """The id a by-reference record inserts, or None for any other record."""
    try:
        _, i = read_uvarint(r, 5)
        _, i = read_uvarint(r, i)
    except (DeltaError, IndexError):
        return None
    return bytes(r[i + 1:]) if i < len(r) and r[i] == TAG_REF and len(r) - i - 1 == 32 else None


def to_records(edits: Sequence[Edit], family: str,
               by_ref: Optional[Callable[[bytes], bytes]] = None) -> List[bytes]:
    recs, shift = [], 0
    for e in canonicalize(edits):
        n = len(e.ins)
        if n <= RAW_MAX:
            tag, payload = n, e.ins
        elif n <= LEAF_MAX:
            tag, payload = TAG_LEAF, encode_leaf(family, e.ins)
        else:
            if by_ref is None:
                raise DeltaError("insertion longer than 4000 codes: register it and pass by_ref")
            tag, payload = TAG_REF, by_ref(e.ins)
        recs.append(encode_record(e.pos, e.dellen, shift, tag, payload))
        shift += n - e.dellen
    return recs


def from_records(records: Sequence[bytes], resolve: Optional[Callable[[bytes], bytes]] = None,
                 family: Optional[str] = None) -> List[Edit]:
    out, shift = [], 0
    for r in records:
        pos, dl, sb, ins = decode_record(r, family, resolve)
        if sb != shift:
            raise DeltaError("inconsistent shift_before")
        out.append(Edit(pos, dl, ins))
        shift += len(ins) - dl
    if canonicalize(out) != out:
        raise DeltaError("delta records are not canonical")
    return out


def build_delta(edits: Sequence[Edit], family: str, by_ref=None, cache=None) -> RTree:
    return build_rtree(KIND_DELTA, to_records(edits, family, by_ref), cache=cache)


def map_position(edits: Sequence[Edit], y: int) -> Tuple[str, object]:
    """Map a result coordinate to ('base', x) or ('ins', (edit_index, offset))."""
    shift = 0
    for k, e in enumerate(edits):
        start_b = e.pos + shift
        if y < start_b:
            return "base", y - shift
        if y < start_b + len(e.ins):
            return "ins", (k, y - start_b)
        shift += len(e.ins) - e.dellen
    return "base", y - shift
