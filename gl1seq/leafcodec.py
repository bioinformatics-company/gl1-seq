"""Canonical leaf codecs (normative).

A leaf holds one segment of symbol codes. Its bytes are the only thing that is hashed, so
the encoding must be a bijection between segments and *valid* byte strings: every segment
has exactly one encoding, and the strict decoder rejects every other byte string.

  N2R  0x01 | L:u32 | R:u16 | track[ceil(L/4)] | R x (off:u16 | len:u16 | code:u8)
       2-bit track A=00 C=01 G=10 T=11, first base in the high bits; non-ACGT positions
       hold 00 and are listed in maximal, sorted runs of one IUPAC/gap code.
  N4   0x02 | L:u32 | nibbles[ceil(L/2)]   NCBI4na codes, high nibble first.
       NUC leaves use N2R iff 7 + ceil(L/4) + 5R <= 5 + ceil(L/2), else N4.
  P5   0x03 | L:u32 | 5-bit codes, MSB first, ceil(5L/8) bytes.
  B8   0x04 | L:u32 | L bytes, each 0x21..0x7E.
All padding bits are zero. Leaf hash = keccak256(0x00 || leaf).
"""
from __future__ import annotations

from typing import List, Tuple

try:
    import numpy as _np
except Exception:  # pragma: no cover
    _np = None

from .alphabet import FAMILY_AA, FAMILY_BYTE, FAMILY_NUC
from .hashing import D_LEAF, K

TAG_N2R, TAG_N4, TAG_P5, TAG_B8 = 0x01, 0x02, 0x03, 0x04
TAG_PAGE = 0x10  # record pages (see records.py)
TAG_FAMILY = {TAG_N2R: FAMILY_NUC, TAG_N4: FAMILY_NUC, TAG_P5: FAMILY_AA, TAG_B8: FAMILY_BYTE}

_TO2 = bytes([0, 0, 1, 0, 2, 0, 0, 0, 3] + [0] * 247)   # NUC code -> 2-bit value (non-ACGT -> 0)
_FROM2 = bytes([1, 2, 4, 8])                             # 2-bit value -> NUC code
_IS_ACGT = bytes([1 if c in (1, 2, 4, 8) else 0 for c in range(256)])


class LeafError(ValueError):
    pass


# ----------------------------------------------------------------------------- helpers
def _ceil_div(a: int, b: int) -> int:
    return -(-a // b)


def _run_arrays(codes: bytes):
    """Maximal runs of identical non-ACGT codes as numpy arrays (offsets, lengths, codes), or None
    without numpy or for short segments. Counting runs this way costs no Python loop, which matters
    for segments with thousands of runs: those are N4 leaves, whose runs are never listed."""
    if _np is None or len(codes) <= 256:
        return None
    a = _np.frombuffer(codes, dtype=_np.uint8)
    non = ~_np.isin(a, (1, 2, 4, 8))
    idx = _np.flatnonzero(non)
    if not len(idx):
        e = _np.zeros(0, _np.int64)
        return e, e, e
    # a run breaks where positions are not consecutive or the code changes
    brk = _np.flatnonzero((_np.diff(idx) != 1) | (_np.diff(a[idx].astype(_np.int16)) != 0)) + 1
    starts = _np.concatenate(([0], brk))
    ends = _np.concatenate((brk, [len(idx)]))
    offs = idx[starts]
    return offs, idx[ends - 1] - offs + 1, a[offs].astype(_np.int64)


def nuc_run_count(codes: bytes) -> int:
    """The number of maximal runs of identical non-ACGT codes."""
    arr = _run_arrays(codes)
    return len(arr[0]) if arr is not None else len(nuc_runs(codes))


def nuc_runs(codes: bytes) -> List[Tuple[int, int, int]]:
    """Maximal runs (off, len, code) of identical non-ACGT codes."""
    runs: List[Tuple[int, int, int]] = []
    arr = _run_arrays(codes)
    if arr is not None:
        offs, lens, cs = arr
        return list(zip(offs.tolist(), lens.tolist(), cs.tolist()))
    i, n = 0, len(codes)
    while i < n:
        c = codes[i]
        if _IS_ACGT[c]:
            i += 1
            continue
        j = i + 1
        while j < n and codes[j] == c:
            j += 1
        runs.append((i, j - i, c))
        i = j
    return runs


def _pack2(codes: bytes) -> bytes:
    L = len(codes)
    if _np is not None and L > 64:
        v = _np.frombuffer(codes.translate(_TO2), dtype=_np.uint8)
        pad = (-L) % 4
        if pad:
            v = _np.concatenate((v, _np.zeros(pad, _np.uint8)))
        v = v.reshape(-1, 4)
        return ((v[:, 0] << 6) | (v[:, 1] << 4) | (v[:, 2] << 2) | v[:, 3]).astype(_np.uint8).tobytes()
    t = codes.translate(_TO2)
    out = bytearray(_ceil_div(L, 4))
    for j, x in enumerate(t):
        out[j >> 2] |= x << (6 - 2 * (j & 3))
    return bytes(out)


def _unpack2(track: bytes, L: int) -> bytes:
    if _np is not None and L > 64:
        b = _np.frombuffer(track, dtype=_np.uint8)
        v = _np.stack(((b >> 6) & 3, (b >> 4) & 3, (b >> 2) & 3, b & 3), axis=1).reshape(-1)[:L]
        return _np.frombuffer(_FROM2, dtype=_np.uint8)[v].tobytes()
    out = bytearray(L)
    for j in range(L):
        out[j] = _FROM2[(track[j >> 2] >> (6 - 2 * (j & 3))) & 3]
    return bytes(out)


def _pack4(codes: bytes) -> bytes:
    L = len(codes)
    if _np is not None and L > 64:
        v = _np.frombuffer(codes, dtype=_np.uint8)
        if L % 2:
            v = _np.concatenate((v, _np.zeros(1, _np.uint8)))
        v = v.reshape(-1, 2)
        return ((v[:, 0] << 4) | v[:, 1]).astype(_np.uint8).tobytes()
    out = bytearray(_ceil_div(L, 2))
    for j, c in enumerate(codes):
        out[j >> 1] |= c << (4 if j % 2 == 0 else 0)
    return bytes(out)


def _unpack4(data: bytes, L: int) -> bytes:
    if _np is not None and L > 64:
        b = _np.frombuffer(data, dtype=_np.uint8)
        return _np.stack((b >> 4, b & 15), axis=1).reshape(-1)[:L].astype(_np.uint8).tobytes()
    out = bytearray(L)
    for j in range(L):
        out[j] = (data[j >> 1] >> (4 if j % 2 == 0 else 0)) & 15
    return bytes(out)


def _pack5(codes: bytes) -> bytes:
    L = len(codes)
    if _np is not None and L > 64:
        v = _np.frombuffer(codes, dtype=_np.uint8).astype(_np.uint64)
        pad = (-L) % 8
        if pad:
            v = _np.concatenate((v, _np.zeros(pad, _np.uint64)))
        v = v.reshape(-1, 8)
        w = _np.zeros(v.shape[0], dtype=_np.uint64)
        for i in range(8):
            w |= v[:, i] << _np.uint64(35 - 5 * i)
        out = _np.stack([(w >> _np.uint64(32 - 8 * i)) & _np.uint64(255) for i in range(5)], axis=1)
        return out.astype(_np.uint8).reshape(-1).tobytes()[:_ceil_div(5 * L, 8)]
    acc, bits, out = 0, 0, bytearray()
    for c in codes:
        acc = (acc << 5) | c
        bits += 5
        while bits >= 8:
            bits -= 8
            out.append((acc >> bits) & 255)
        acc &= (1 << bits) - 1
    if bits:
        out.append((acc << (8 - bits)) & 255)
    return bytes(out)


def _unpack5(data: bytes, L: int) -> bytes:
    if _np is not None and L > 64:
        b = _np.frombuffer(data, dtype=_np.uint8)
        pad = (-len(b)) % 5
        if pad:
            b = _np.concatenate((b, _np.zeros(pad, _np.uint8)))
        b = b.reshape(-1, 5).astype(_np.uint64)
        w = _np.zeros(b.shape[0], dtype=_np.uint64)
        for i in range(5):
            w |= b[:, i] << _np.uint64(32 - 8 * i)
        out = _np.stack([(w >> _np.uint64(35 - 5 * i)) & _np.uint64(31) for i in range(8)], axis=1)
        return out.astype(_np.uint8).reshape(-1)[:L].tobytes()
    out = bytearray(L)
    acc, bits, j, k = 0, 0, 0, 0
    while k < L:
        while bits < 5:
            acc = (acc << 8) | data[j]
            j += 1
            bits += 8
        bits -= 5
        out[k] = (acc >> bits) & 31
        acc &= (1 << bits) - 1
        k += 1
    return bytes(out)


# ----------------------------------------------------------------------------- encode
def encode_leaf(family: str, codes: bytes) -> bytes:
    L = len(codes)
    if family == FAMILY_NUC:
        arr = _run_arrays(codes)
        R = len(arr[0]) if arr is not None else None
        runs = nuc_runs(codes) if arr is None else None
        if R is None:
            R = len(runs)
        size2 = 7 + _ceil_div(L, 4) + 5 * R
        size4 = 5 + _ceil_div(L, 2)
        if size2 <= size4:
            if arr is not None:
                rec = _np.zeros(R, dtype=[("off", ">u2"), ("len", ">u2"), ("code", "u1")])
                rec["off"], rec["len"], rec["code"] = arr
                body = rec.tobytes()
            else:
                body = b"".join(off.to_bytes(2, "big") + ln.to_bytes(2, "big") + bytes([c]) for off, ln, c in runs)
            return bytes([TAG_N2R]) + L.to_bytes(4, "big") + R.to_bytes(2, "big") + _pack2(codes) + body
        return bytes([TAG_N4]) + L.to_bytes(4, "big") + _pack4(codes)
    if family == FAMILY_AA:
        return bytes([TAG_P5]) + L.to_bytes(4, "big") + _pack5(codes)
    if family == FAMILY_BYTE:
        return bytes([TAG_B8]) + L.to_bytes(4, "big") + bytes(codes)
    raise ValueError(family)


def leaf_hash(leaf: bytes) -> bytes:
    return K(bytes([D_LEAF]) + leaf)


# ----------------------------------------------------------------------------- decode (strict)
_LMAX = {TAG_N2R: 16384, TAG_N4: 16384, TAG_P5: 8192, TAG_B8: 16384}     # Lmax of each tag's family (§4)


def leaf_length(leaf: bytes) -> int:
    return int.from_bytes(leaf[1:5], "big")


def decode_leaf(leaf: bytes) -> Tuple[str, bytes]:
    """Strictly decode a canonical leaf. Returns (family, codes); raises LeafError otherwise."""
    if len(leaf) < 5:
        raise LeafError("leaf too short")
    tag = leaf[0]
    L = int.from_bytes(leaf[1:5], "big")
    if L > _LMAX.get(tag, L):
        raise LeafError("leaf longer than its family's Lmax")       # no tree can hold it (SPEC §3)
    if tag == TAG_N2R:
        if len(leaf) < 7:
            raise LeafError("N2R header truncated")
        R = int.from_bytes(leaf[5:7], "big")
        tl = _ceil_div(L, 4)
        if len(leaf) != 7 + tl + 5 * R:
            raise LeafError("N2R length mismatch")
        track = leaf[7:7 + tl]
        if L % 4 and track[-1] & ((1 << (2 * (4 - L % 4))) - 1):
            raise LeafError("N2R padding bits not zero")
        codes = bytearray(_unpack2(track, L))
        prev_end, prev_code = -1, -1
        p = 7 + tl
        for _ in range(R):
            off = int.from_bytes(leaf[p:p + 2], "big")
            ln = int.from_bytes(leaf[p + 2:p + 4], "big")
            c = leaf[p + 4]
            p += 5
            if ln == 0 or off + ln > L or c > 15 or _IS_ACGT[c]:
                raise LeafError("N2R invalid run")
            if off < prev_end or (off == prev_end and c == prev_code):
                raise LeafError("N2R runs not sorted, disjoint and maximal")
            seg = codes[off:off + ln]
            if seg != b"\x01" * ln:  # placeholder bits must be 00 -> decoded as 'A' (code 1)
                raise LeafError("N2R placeholder bits not zero")
            codes[off:off + ln] = bytes([c]) * ln
            prev_end, prev_code = off + ln, c
        if 7 + tl + 5 * R > 5 + _ceil_div(L, 2):
            raise LeafError("non-canonical: N4 is required for this segment")
        return FAMILY_NUC, bytes(codes)
    if tag == TAG_N4:
        if len(leaf) != 5 + _ceil_div(L, 2):
            raise LeafError("N4 length mismatch")
        data = leaf[5:]
        if L % 2 and data[-1] & 0x0F:
            raise LeafError("N4 padding nibble not zero")
        codes = _unpack4(data, L)
        R = nuc_run_count(codes)
        if 7 + _ceil_div(L, 4) + 5 * R <= 5 + _ceil_div(L, 2):
            raise LeafError("non-canonical: N2R is required for this segment")
        return FAMILY_NUC, codes
    if tag == TAG_P5:
        n = _ceil_div(5 * L, 8)
        if len(leaf) != 5 + n:
            raise LeafError("P5 length mismatch")
        data = leaf[5:]
        rem = (5 * L) % 8
        if rem and data[-1] & ((1 << (8 - rem)) - 1):
            raise LeafError("P5 padding bits not zero")
        codes = _unpack5(data, L)
        if codes and max(codes) > 27:
            raise LeafError("P5 code out of range")
        return FAMILY_AA, codes
    if tag == TAG_B8:
        if len(leaf) != 5 + L:
            raise LeafError("B8 length mismatch")
        data = leaf[5:]
        if data and (min(data) < 0x21 or max(data) > 0x7E):
            raise LeafError("B8 byte out of range")
        return FAMILY_BYTE, bytes(data)
    raise LeafError(f"unknown leaf tag 0x{tag:02x}")


def leaf_symbol(leaf: bytes, i: int) -> int:
    """Random access to one symbol code without decoding the whole leaf (leaf assumed valid)."""
    tag = leaf[0]
    L = int.from_bytes(leaf[1:5], "big")
    if not 0 <= i < L:
        raise IndexError(i)
    if tag == TAG_N2R:
        R = int.from_bytes(leaf[5:7], "big")
        base = 7 + _ceil_div(L, 4)
        lo, hi = 0, R  # binary search the sorted runs
        while lo < hi:
            mid = (lo + hi) // 2
            p = base + 5 * mid
            off = int.from_bytes(leaf[p:p + 2], "big")
            if off <= i:
                lo = mid + 1
            else:
                hi = mid
        if lo:
            p = base + 5 * (lo - 1)
            off = int.from_bytes(leaf[p:p + 2], "big")
            ln = int.from_bytes(leaf[p + 2:p + 4], "big")
            if i < off + ln:
                return leaf[p + 4]
        return _FROM2[(leaf[7 + (i >> 2)] >> (6 - 2 * (i & 3))) & 3]
    if tag == TAG_N4:
        return (leaf[5 + (i >> 1)] >> (4 if i % 2 == 0 else 0)) & 15
    if tag == TAG_P5:
        bit = 5 * i
        w = int.from_bytes(leaf[5 + (bit >> 3):5 + (bit >> 3) + 2].ljust(2, b"\0"), "big")
        return (w >> (11 - (bit & 7))) & 31
    if tag == TAG_B8:
        return leaf[5 + i]
    raise LeafError("unknown tag")
