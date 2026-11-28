"""Record trees: canonical Merkle trees over ordered records (normative).

Collections (assemblies, protein databases, releases), annotation layers (soft masks) and
edit scripts (deltas) are all lists of records. They use the same internal nodes as sequences;
only the leaf is different: a *page* of records whose boundaries are content-defined.

Annotation layers are *leaf-aligned*: record j describes leaf j of the annotated sequence, with
positions relative to that leaf. Because an edit re-segments O(1) leaves (THEORY.md, Theorem 3),
it rewrites O(1) layer records too, and no coordinate after an indel has to shift.

  page      = 0x10 | count:u16 | count x (len:u16 | record)          leaf hash = K(0x00 || page)
  (the hashed preimage of a page is 0x00 | 0x10 | ...; a leaf's is 0x00 | its codec tag 0x01-0x04 | ...)
  MASK record of a leaf of L symbols = (offset:u16 | length:u16)*  or  0xFF | ceil(L/8)-byte bitmap,
  the bitmap exactly when it is shorter (see parse_mask_record)
  rtree id  = K(0x03 | kind:u8 | version:u8 | count:u64 | top:32)

Page cut rule (records r_0..r_{m-1}, i = index inside the page):
  cut after r_i  iff  (i >= R_MIN-1 and flag(r_i))  or  i+1 == R_MAX  or  sum(len(r_0..r_i)) >= B_CAP
  flag(r) = mix64(be64(K(0x07 || r)) ^ sigma_page) < 2^60
Like sequence leaves, every page certifies its own boundaries.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .hashing import D_LEAF, D_RECFLAG, D_RTREE, K, SPEC_VERSION, be64, mix64, seed, u16, u64
from .leafcodec import TAG_PAGE
from .tree import ObjectView, build_levels, decode_node, encode_node, regroup, resegment, splice

R_MIN, R_MAX, B_CAP = 4, 64, 8192
MAX_RECORD = 4096
P_TAU = 1 << 60
P_SIGMA = seed("page")

KIND_ASSEMBLY, KIND_MAP, KIND_SET, KIND_MASK, KIND_DELTA, KIND_LIST = 1, 2, 3, 4, 5, 6
KIND_NAMES = {KIND_ASSEMBLY: "assembly", KIND_MAP: "map", KIND_SET: "set", KIND_MASK: "mask",
              KIND_DELTA: "delta", KIND_LIST: "list"}
SORTED_KINDS = (KIND_MAP, KIND_SET, KIND_DELTA)
LEAF_ALIGNED_KINDS = (KIND_MASK,)


class RecordError(ValueError):
    pass


def record_flag(rec: bytes) -> bool:
    return mix64(be64(K(bytes([D_RECFLAG]) + rec)) ^ P_SIGMA) < P_TAU


def page_next_end(records: Sequence[bytes], s: int) -> int:
    """End (exclusive) of the page that starts at record s."""
    n = len(records)
    tot = 0
    for i in range(s, n):
        tot += len(records[i])
        j = i - s
        if (j >= R_MIN - 1 and record_flag(records[i])) or j + 1 == R_MAX or tot >= B_CAP:
            return i + 1
    return n


def page_ends(records: Sequence[bytes]) -> List[int]:
    ends: List[int] = []
    n = len(records)
    s = 0
    while s < n:
        s = page_next_end(records, s)
        ends.append(s)
    return ends


def page_is_valid(records: Sequence[bytes], is_last: bool) -> bool:
    m = len(records)
    if m == 0:
        return is_last
    tot = 0
    for j, r in enumerate(records):
        if len(r) > MAX_RECORD:
            return False
        tot += len(r)
        cut = (j >= R_MIN - 1 and record_flag(r)) or j + 1 == R_MAX or tot >= B_CAP
        if cut and j < m - 1:
            return False
        if j == m - 1:
            return True if is_last else cut
    return True


def encode_page(records: Sequence[bytes]) -> bytes:
    for r in records:
        if len(r) > MAX_RECORD:
            raise RecordError("record too large")
    return bytes([TAG_PAGE]) + u16(len(records)) + b"".join(u16(len(r)) + r for r in records)


def decode_page(page: bytes) -> List[bytes]:
    if len(page) < 3 or page[0] != TAG_PAGE:
        raise RecordError("not a page")
    m = int.from_bytes(page[1:3], "big")
    if m > R_MAX:
        raise RecordError("a page holds at most R_MAX records")     # no tree can hold it (SPEC §7)
    out, p = [], 3
    for _ in range(m):
        ln = int.from_bytes(page[p:p + 2], "big")
        out.append(page[p + 2:p + 2 + ln])
        p += 2 + ln
        if ln > MAX_RECORD or p > len(page):
            raise RecordError("bad page")
    if p != len(page):
        raise RecordError("trailing bytes in page")
    return out


def rtree_id(kind: int, count: int, top: bytes) -> bytes:
    return K(bytes([D_RTREE, kind, SPEC_VERSION]) + u64(count) + top)


def sort_key(rec: bytes) -> bytes:
    """Order of sorted kinds: the first 32 bytes, right-padded with zeros (EVM: a uint256)."""
    return rec[:32].ljust(32, b"\0")


def check_records(kind: int, records: Sequence[bytes], lo: int = 0, hi: Optional[int] = None) -> None:
    """Kind rules for records[lo:hi] (and, for sorted kinds, their order against the neighbours)."""
    hi = len(records) if hi is None else hi
    if kind in SORTED_KINDS:
        for i in range(max(lo, 1), min(hi + 1, len(records))):
            if not sort_key(records[i - 1]) < sort_key(records[i]):
                raise RecordError("records of a sorted kind must be strictly ascending")
    if kind == KIND_MASK:
        for i in range(lo, hi):
            parse_mask_record(records[i])
    if kind == KIND_SET:
        if any(len(records[i]) != 32 for i in range(lo, hi)):
            raise RecordError("set records are 32-byte ids")
    if kind == KIND_ASSEMBLY and hi > lo:
        # member names are unique: a name must resolve to one record (SPEC §7.1)
        names = [parse_assembly_record(r)[0] for r in records]
        if len(set(names)) != len(names):
            dup = next(nm for nm in names if names.count(nm) > 1)
            raise RecordError("assembly member names must be unique (%r repeats)" % dup)


@dataclass
class RTree:
    kind: int
    count: int
    page_ends: List[int]
    levels: List[List[Tuple[bytes, int]]]
    objects: Dict[bytes, bytes] = field(repr=False)
    records: List[bytes] = field(repr=False, default_factory=list)

    @property
    def top(self) -> bytes:
        return self.levels[-1][0][0]

    @property
    def id(self) -> bytes:
        return rtree_id(self.kind, self.count, self.top)

    @property
    def depth(self) -> int:
        return len(self.levels) - 1


def build_rtree(kind: int, records: Sequence[bytes], check: bool = True,
                cache: Optional[Dict[bytes, bytes]] = None) -> RTree:
    records = list(records)
    if check:
        check_records(kind, records)
    ends = page_ends(records) if records else [0]
    objects: Dict[bytes, bytes] = {}
    pages: List[Tuple[bytes, int]] = []
    s = 0
    for e in ends:
        page = encode_page(records[s:e])
        h = K(bytes([D_LEAF]) + page)
        objects[h] = page
        pages.append((h, e - s))
        s = e
    levels = build_levels(pages, objects, cache)
    return RTree(kind, len(records), ends, levels, objects, records)


def edit_rtree(rt: RTree, changes: Sequence[Tuple[int, int, Sequence[bytes]]], check: bool = True,
               cache: Optional[Dict[bytes, bytes]] = None) -> RTree:
    """Replace records [i0, i1) by new records for each change (sorted, disjoint, non-touching),
    rebuilding only the pages and groups near the changes. Equal to build_rtree of the new list."""
    changes = [(i0, i1, list(new)) for i0, i1, new in changes if list(new) != rt.records[i0:i1]]
    if not changes:
        return rt
    records = splice(rt.records, changes)
    if check:
        shift = 0
        for i0, i1, new in changes:                      # only the new records and their seams
            check_records(rt.kind, records, i0 + shift, i0 + shift + len(new))
            shift += len(new) - (i1 - i0)
    if rt.count == 0 or not records:
        return build_rtree(rt.kind, records, False, cache)
    new_objects: Dict[bytes, bytes] = {}
    page_changes = []
    for g0, g1, segs in resegment(rt.page_ends, changes, records, page_next_end):
        items = []
        for s, e in segs:
            page = encode_page(records[s:e])
            h = K(bytes([D_LEAF]) + page)
            new_objects[h] = page
            items.append((h, e - s))
        page_changes.append((g0, g1, items))
    levels = regroup(rt.levels, rt.objects, page_changes, new_objects, cache)
    ends = list(itertools.accumulate(ln for _, ln in levels[0]))
    return RTree(rt.kind, len(records), ends, levels, ObjectView(rt.objects.get, new_objects), records)


# ----------------------------------------------------------------------------- proofs by index
def prove_index(t: RTree, i: int) -> dict:
    """Inclusion proof of record i (top-down node preimages + its page)."""
    nodes: List[bytes] = []
    h, level, off = t.top, t.depth, 0
    while level > 0:
        node = t.objects[h]
        nodes.append(node)
        _, kids = decode_node(node)
        for ch, ln in kids:
            if i < off + ln:
                h = ch
                break
            off += ln
        level -= 1
    return {"gsq": 3, "kind": "record", "rtree": "0x" + t.id.hex(), "rkind": t.kind, "count": t.count,
            "top": "0x" + t.top.hex(), "index": i, "nodes": ["0x" + x.hex() for x in nodes],
            "page": "0x" + t.objects[h].hex(), "page_offset": off}


def _strict_hex(s) -> bytes:
    if not isinstance(s, str) or not s.startswith("0x") or len(s) % 2 or \
            any(c not in "0123456789abcdefABCDEF" for c in s[2:]):
        raise RecordError("malformed hex string")
    return bytes.fromhex(s[2:])


def verify_index(proof: dict) -> bytes:
    """Verify an inclusion proof; returns the record bytes."""
    hx = _strict_hex
    top = hx(proof["top"])
    kind, count = proof["rkind"], proof["count"]
    if type(kind) is not int or not 0 < kind < 256 or type(count) is not int or not 0 <= count < 1 << 64:
        raise RecordError("rkind and count are integers (u8, u64)")
    if len(top) != 32:
        raise RecordError("a top hash has 32 bytes")
    if rtree_id(kind, count, top) != hx(proof["rtree"]):
        raise RecordError("header does not hash to rtree id")
    i, h, span, off = proof["index"], top, proof["count"], 0
    if type(i) is not int or not 0 <= i < span:
        raise RecordError("index out of range")
    nodes = [hx(x) for x in proof["nodes"]]
    for d, node in enumerate(nodes):
        if K(node) != h:
            raise RecordError("node hash")
        lvl, kids = decode_node(node)
        if lvl != len(nodes) - d or sum(ln for _, ln in kids) != span:
            raise RecordError("node level/length")
        for ch, ln in kids:
            if i < off + ln:
                h, span = ch, ln
                break
            off += ln
    page = hx(proof["page"])
    if K(bytes([D_LEAF]) + page) != h:
        raise RecordError("page hash")
    recs = decode_page(page)
    if len(recs) != span:
        raise RecordError("page length")
    return recs[i - off]


def lookup(t: RTree, key: bytes) -> dict:
    """Sorted kinds: inclusion proof of the record with sort_key == key, or a non-inclusion proof
    made of the two adjacent records that bracket it (either may be absent at the ends)."""
    k = key.ljust(32, b"\0")[:32]
    lo, hi = 0, t.count
    while lo < hi:
        mid = (lo + hi) // 2
        if sort_key(t.records[mid]) < k:
            lo = mid + 1
        else:
            hi = mid
    if lo < t.count and sort_key(t.records[lo]) == k:
        return {"found": True, "proof": prove_index(t, lo)}
    left = prove_index(t, lo - 1) if lo > 0 else None
    right = prove_index(t, lo) if lo < t.count else None
    return {"found": False, "left": left, "right": right, "key": "0x" + k.hex()}


def verify_lookup(res: dict, key: bytes) -> Optional[bytes]:
    """Verify a lookup result. Returns the record if present, None if provably absent."""
    k = key.ljust(32, b"\0")[:32]
    if res["found"]:
        rec = verify_index(res["proof"])
        if sort_key(rec) != k:
            raise RecordError("wrong record")
        return rec
    left, right = res.get("left"), res.get("right")
    if left is None and right is None:
        raise RecordError("absence needs at least one bracketing record")
    if left is not None and not sort_key(verify_index(left)) < k:
        raise RecordError("left bracket is not below the key")
    if right is not None and not k < sort_key(verify_index(right)):
        raise RecordError("right bracket is not above the key")
    if left is not None and right is not None:
        if left["rtree"] != right["rtree"] or right["index"] != left["index"] + 1:
            raise RecordError("brackets are not adjacent records of one tree")
    elif left is not None:
        if left["index"] != left["count"] - 1:
            raise RecordError("left bracket must be the last record")
    else:
        if right["index"] != 0:
            raise RecordError("right bracket must be the first record")
    return None


# ----------------------------------------------------------------------------- record formats
def assembly_record(name: str, sid: bytes, length: int, mask: Optional[bytes] = None) -> bytes:
    """name_len:u8 | name | seq id:32 | n:u64 [| soft-mask rtree id:32]"""
    nb = name.encode("ascii")
    if not 1 <= len(nb) <= 255 or any(b < 0x21 or b > 0x7E for b in nb):
        raise RecordError("assembly names are 1..255 printable ASCII bytes")
    if len(sid) != 32 or (mask is not None and len(mask) != 32):
        raise RecordError("ids are 32 bytes")
    return bytes([len(nb)]) + nb + sid + u64(length) + (mask or b"")


def parse_assembly_record(rec: bytes) -> Tuple[str, bytes, int, Optional[bytes]]:
    n = rec[0] if rec else 0
    if n == 0 or len(rec) not in (41 + n, 73 + n) or any(b < 0x21 or b > 0x7E for b in rec[1:1 + n]):
        raise RecordError("bad assembly record")
    mask = rec[41 + n:73 + n] if len(rec) == 73 + n else None
    return rec[1:1 + n].decode("ascii"), rec[1 + n:33 + n], int.from_bytes(rec[33 + n:41 + n], "big"), mask


MASK_BITMAP = 0xFF          # first byte of a bitmap mask record (a run list starts below 0x40)


def _bitmap_bytes(leaf_len: int) -> int:
    return (leaf_len + 7) // 8


def parse_mask_record(rec: bytes, leaf_len: Optional[int] = None) -> List[Tuple[int, int]]:
    """Runs (offset, length) of one leaf-aligned soft-mask record.

    A record is a run list, (offset:u16 | length:u16)* ascending, disjoint, non-adjacent, lengths
    >= 1, or a bitmap, 0xFF | one bit per symbol of the leaf (most significant bit first, padding
    bits zero). The bitmap is used exactly when it is shorter, 1 + ceil(L/8) < 4 x runs, so every
    record fits the 4,096-byte limit (a leaf of 16,384 alternating masked and unmasked symbols has
    8,192 runs: 32 kB as runs, 2 kB as a bitmap) and each set of runs has one encoding. With
    `leaf_len`, offsets are checked against the leaf and the choice of form against its size."""
    if rec[:1] == bytes([MASK_BITMAP]):
        bits = rec[1:]
        if leaf_len is None:
            if not bits:
                raise RecordError("empty mask bitmap")
            leaf_len = 8 * len(bits)
        elif len(bits) != _bitmap_bytes(leaf_len):
            raise RecordError("a mask bitmap has one bit per symbol of its leaf")
        b = np.unpackbits(np.frombuffer(bits, dtype=np.uint8))
        if b[leaf_len:].any():
            raise RecordError("mask bitmap padding bits must be zero")
        d = np.diff(np.concatenate(([0], b[:leaf_len].astype(np.int8), [0])))
        starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        out = [(int(a), int(e - a)) for a, e in zip(starts, ends)]
        if 4 * len(out) <= 1 + len(bits):
            raise RecordError("non-canonical mask record: a run list is required here")
        return out
    if len(rec) % 4:
        raise RecordError("mask records are (offset:u16 | length:u16) pairs or a 0xFF bitmap")
    out = []
    end = -1
    for i in range(0, len(rec), 4):
        off, ln = int.from_bytes(rec[i:i + 2], "big"), int.from_bytes(rec[i + 2:i + 4], "big")
        if ln == 0 or off <= end:
            raise RecordError("mask runs must be ascending, disjoint, non-adjacent and non-empty")
        out.append((off, ln))
        end = off + ln
    if leaf_len is not None:
        if out and end > leaf_len:
            raise RecordError("mask run beyond its leaf")
        if len(rec) > 1 + _bitmap_bytes(leaf_len):
            raise RecordError("non-canonical mask record: a bitmap is required here")
    return out


def mask_record(runs: Sequence[Tuple[int, int]], leaf_len: int) -> bytes:
    """The canonical record of a leaf's runs (leaf-relative, sorted, merged)."""
    if 4 * len(runs) <= 1 + _bitmap_bytes(leaf_len):
        return b"".join(u16(a) + u16(ln) for a, ln in runs)
    b = np.zeros(_bitmap_bytes(leaf_len) * 8, dtype=np.uint8)
    for a, ln in runs:
        b[a:a + ln] = 1
    return bytes([MASK_BITMAP]) + np.packbits(b).tobytes()


def map_record(key: bytes, value: bytes) -> bytes:
    if not 1 <= len(key) <= 32 or any(b < 0x21 or b > 0x7E for b in key):
        raise RecordError("map keys are 1..32 printable ASCII bytes")
    return key.ljust(32, b"\0") + value


def mask_track(cuts: Sequence[int], runs: Sequence[Tuple[int, int]], start: int = 0) -> List[bytes]:
    """Leaf-aligned soft-mask records for leaves ending at `cuts` (the first starting at `start`):
    record j lists the parts of the (sorted, merged) runs that fall inside leaf j, relative to it."""
    out: List[bytes] = []
    ri, s = 0, start
    for c in cuts:
        while ri < len(runs) and runs[ri][0] + runs[ri][1] <= s:
            ri += 1
        inside = []
        k = ri
        while k < len(runs) and runs[k][0] < c:
            a, b = max(runs[k][0], s), min(runs[k][0] + runs[k][1], c)
            if a < b:
                inside.append((a - s, b - a))
            k += 1
        out.append(mask_record(inside, c - s))
        s = c
    return out


def mask_track_runs(cuts: Sequence[int], records: Sequence[bytes], start: int = 0) -> List[Tuple[int, int]]:
    """Absolute (start, length) runs of a leaf-aligned soft mask; runs split at leaf boundaries
    are joined again."""
    if len(cuts) != len(records):
        raise RecordError("a leaf-aligned layer has one record per leaf")
    runs: List[Tuple[int, int]] = []
    s = start
    for c, rec in zip(cuts, records):
        for off, ln in parse_mask_record(rec, c - s):
            a = s + off
            if runs and runs[-1][0] + runs[-1][1] == a:
                runs[-1] = (runs[-1][0], runs[-1][1] + ln)
            else:
                runs.append((a, ln))
        s = c
    return runs
