"""Anchored content-defined segmentation (normative).

Anchor:  position p (index of the last symbol of a k-mer) is an anchor iff
             mix64(kmer(p) XOR sigma) < tau
         where kmer(p) = sum_i code[p-k+1+i] << (b*(k-1-i))  (b*k <= 64).
Cut:     from segment start s, the segment ends after the first anchor p with
             p >= s + Lmin - 1,
         or at s + Lmax, or at the end of the sequence, whichever comes first.

Because Lmin >= k, every k-mer that can trigger a cut lies inside its own segment, so the
validity of a leaf depends only on the leaf itself (and whether it is the last one).
This "self-certifying leaf" property is what lets an EVM contract verify trees on write.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List

try:
    import numpy as _np
except Exception:  # pragma: no cover
    _np = None

from .alphabet import FAMILY_AA, FAMILY_BYTE, FAMILY_NUC
from .hashing import M64, be64, mix64, seed


@dataclass(frozen=True)
class SegParams:
    family: str
    bits: int
    k: int
    lmin: int
    lmax: int
    tau: int
    sigma: int

    @property
    def mean_hint(self) -> float:
        return self.lmin + (1 << 64) / self.tau


SEG = {
    FAMILY_NUC: SegParams(FAMILY_NUC, 4, 16, 1024, 16384, (1 << 64) // 3072, seed("anchor/nuc")),
    FAMILY_AA: SegParams(FAMILY_AA, 5, 12, 2048, 8192, (1 << 64) // 2048, seed("anchor/aa")),
    FAMILY_BYTE: SegParams(FAMILY_BYTE, 8, 8, 1024, 16384, (1 << 64) // 3072, seed("anchor/byte")),
}

# Internal levels (sequences and record trees alike).
G_MIN, G_MAX = 4, 64
G_TAU = 1 << 60            # flag probability 1/16
G_SIGMA = seed("group")


def is_anchor_kmer(kmer: int, p: SegParams) -> bool:
    return mix64((kmer ^ p.sigma) & M64) < p.tau


def anchors_py(codes: bytes, p: SegParams) -> List[int]:
    """All anchor positions (pure Python reference)."""
    out: List[int] = []
    km = 0
    mask = M64 if p.bits * p.k == 64 else (1 << (p.bits * p.k)) - 1
    for i, c in enumerate(codes):
        km = ((km << p.bits) | c) & mask
        if i >= p.k - 1 and mix64(km ^ p.sigma) < p.tau:
            out.append(i)
    return out


def _mix64_np(z):
    z = (z ^ (z >> _np.uint64(30))) * _np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> _np.uint64(27))) * _np.uint64(0x94D049BB133111EB)
    return z ^ (z >> _np.uint64(31))


def anchors_np(codes: bytes, p: SegParams, block: int = 1 << 23):
    """Anchor positions as a sorted numpy int64 array (vectorized, blocked)."""
    a = _np.frombuffer(codes, dtype=_np.uint8)
    n = len(a)
    res = []
    sig = _np.uint64(p.sigma)
    tau = _np.uint64(p.tau)
    width = p.bits * p.k
    with _np.errstate(over="ignore"):
        for start in range(p.k - 1, n, block):
            end = min(n, start + block)          # anchor positions handled: [start, end)
            lo = start - (p.k - 1)
            seg = a[lo:end].astype(_np.uint64)
            m = end - start
            km = _np.zeros(m, dtype=_np.uint64)
            for i in range(p.k):
                km |= seg[i:i + m] << _np.uint64(p.bits * (p.k - 1 - i))
            if width < 64:
                km &= _np.uint64((1 << width) - 1)
            hit = _np.flatnonzero(_mix64_np(km ^ sig) < tau)
            if len(hit):
                res.append(hit.astype(_np.int64) + start)
    if not res:
        return _np.zeros(0, dtype=_np.int64)
    return _np.concatenate(res)


def anchors(codes: bytes, p: SegParams):
    if _np is not None and len(codes) > 4096:
        return anchors_np(codes, p)
    return anchors_py(codes, p)


def cuts_from_anchors(n: int, anchor_pos, p: SegParams, start: int = 0) -> List[int]:
    """Greedy cut positions (exclusive segment ends) for a sequence of length n."""
    cuts: List[int] = []
    if n == 0:
        return [0]
    b = start
    if _np is not None and not isinstance(anchor_pos, list):
        A = anchor_pos
        while b < n:
            lo = b + p.lmin - 1
            cap = min(b + p.lmax, n)
            j = int(_np.searchsorted(A, lo))
            c = int(A[j]) + 1 if j < len(A) and A[j] < cap else cap
            cuts.append(c)
            b = c
        return cuts
    import bisect
    A = anchor_pos
    while b < n:
        lo = b + p.lmin - 1
        cap = min(b + p.lmax, n)
        j = bisect.bisect_left(A, lo)
        c = A[j] + 1 if j < len(A) and A[j] < cap else cap
        cuts.append(c)
        b = c
    return cuts


def segment(codes: bytes, family: str) -> List[int]:
    p = SEG[family]
    return cuts_from_anchors(len(codes), anchors(codes, p), p)


def leaf_is_valid(codes: bytes, family: str, is_last: bool) -> bool:
    """Local validity of one leaf's boundaries (see module docstring)."""
    p = SEG[family]
    L = len(codes)
    if L == 0:
        return is_last
    if L > p.lmax:
        return False
    if _np is not None and L > 512:
        # the same predicate, with the anchors of the whole leaf computed at once
        a = anchors_np(bytes(codes), p)
        a = a[a >= p.lmin - 1]
        if len(a) and int(a[0]) < L - 1:
            return False                  # an earlier cut was mandatory
        if is_last:
            return True
        return (L >= p.lmin and len(a) > 0 and int(a[0]) == L - 1) or L == p.lmax
    km = 0
    mask = M64 if p.bits * p.k == 64 else (1 << (p.bits * p.k)) - 1
    end_anchor = False
    for i, c in enumerate(codes):
        km = ((km << p.bits) | c) & mask
        if i >= p.lmin - 1:
            a = mix64(km ^ p.sigma) < p.tau
            if a and i < L - 1:
                return False      # an earlier cut was mandatory
            if i == L - 1:
                end_anchor = a
    if is_last:
        return True
    return (L >= p.lmin and end_anchor) or L == p.lmax


# ----------------------------------------------------------------------------- grouping
def group_flag(h: bytes) -> bool:
    return mix64(be64(h) ^ G_SIGMA) < G_TAU


def group_ends(hashes: List[bytes], start: int = 0) -> List[int]:
    """Greedy group ends (exclusive) over item hashes, the same rule at every level."""
    ends: List[int] = []
    n = len(hashes)
    s = start
    while s < n:
        cap = min(s + G_MAX, n)
        e = cap
        for j in range(s + G_MIN - 1, cap):
            if group_flag(hashes[j]):
                e = j + 1
                break
        ends.append(e)
        s = e
    return ends


def node_is_valid(child_hashes: List[bytes], is_last: bool) -> bool:
    m = len(child_hashes)
    if m == 0 or m > G_MAX:
        return False
    for j in range(G_MIN - 1, m - 1):
        if group_flag(child_hashes[j]):
            return False
    if is_last:
        return True
    return (m >= G_MIN and group_flag(child_hashes[m - 1])) or m == G_MAX
