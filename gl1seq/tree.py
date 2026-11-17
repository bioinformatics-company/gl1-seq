"""Anchored Merkle Sequence Trees (AMST) — build, identify, validate, edit.

  node bytes  = 0x01 | level:u8 | m:u8 | m x (len:u64 | child_hash:32)     hash = K(node)
  sequence id = K(0x02 | profile:u8 | version:u8 | n:u64 | top:32)

Level 0 holds the leaves (hash = K(0x00 || leaf)); level j >= 1 groups level j-1 items with
the content-defined rule in segment.group_ends until a single item, the top, remains.
The tree is a pure function of (profile, sequence): history independent and canonical.
"""
from __future__ import annotations

import bisect
import itertools
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

from .alphabet import get_profile
from .hashing import D_NODE, D_SEQ, K, SPEC_VERSION, u64
from .leafcodec import decode_leaf, encode_leaf, leaf_hash, LeafError
from .segment import (G_MAX, G_MIN, SEG, anchors, anchors_py, cuts_from_anchors, group_ends,
                      group_flag, leaf_is_valid, node_is_valid)

Item = Tuple[bytes, int]  # (hash, length)


def encode_node(level: int, children: Sequence[Item]) -> bytes:
    if not 1 <= level <= 255 or not 1 <= len(children) <= G_MAX:
        raise ValueError("bad node shape")
    if any(ln < 1 for _, ln in children):
        raise ValueError("a node child must span at least one symbol or record")
    return bytes([D_NODE, level, len(children)]) + b"".join(u64(ln) + h for h, ln in children)


def decode_node(node: bytes) -> Tuple[int, List[Item]]:
    if len(node) < 3 or node[0] != D_NODE:
        raise ValueError("not a node")
    level, m = node[1], node[2]
    if level < 1 or m < 1 or m > G_MAX or len(node) != 3 + 40 * m:
        raise ValueError("bad node encoding")
    kids = []
    for i in range(m):
        p = 3 + 40 * i
        ln = int.from_bytes(node[p:p + 8], "big")
        if ln < 1:
            raise ValueError("bad node encoding: empty child")
        kids.append((node[p + 8:p + 40], ln))
    return level, kids


def seq_id(profile: int, n: int, top: bytes) -> bytes:
    return K(bytes([D_SEQ, profile, SPEC_VERSION]) + u64(n) + top)


def build_levels(leaves: List[Item], objects: Dict[bytes, bytes],
                 cache: Optional[Dict[bytes, bytes]] = None, base: int = 0) -> List[List[Item]]:
    """Group items (at level `base`) level by level until one remains; returns the list of levels
    starting with the given items. Memoizes node hashes in `cache`."""
    levels = [leaves]
    while len(levels[-1]) > 1:
        items = levels[-1]
        lvl = base + len(levels)
        ends = group_ends([h for h, _ in items])
        nxt: List[Item] = []
        s = 0
        for e in ends:
            kids = items[s:e]
            node = encode_node(lvl, kids)
            h = cache.get(node) if cache is not None else None
            if h is None:
                h = K(node)
                if cache is not None:
                    cache[node] = h
            objects[h] = node
            nxt.append((h, sum(ln for _, ln in kids)))
            s = e
        levels.append(nxt)
    return levels


@dataclass
class SeqTree:
    profile: int
    n: int
    cuts: List[int]                      # exclusive leaf ends; cuts[-1] == n
    levels: List[List[Item]]
    objects: Dict[bytes, bytes] = field(repr=False)   # hash -> leaf bytes | node bytes

    @property
    def top(self) -> bytes:
        return self.levels[-1][0][0]

    @property
    def id(self) -> bytes:
        return seq_id(self.profile, self.n, self.top)

    @property
    def depth(self) -> int:
        return len(self.levels) - 1

    @property
    def leaves(self) -> List[Item]:
        return self.levels[0]

    def leaf_starts(self) -> List[int]:
        return [0] + self.cuts[:-1]

    def stats(self) -> dict:
        leaf_bytes = sum(len(self.objects[h]) for h, _ in self.leaves)
        node_bytes = sum(len(self.objects[h]) for lvl in self.levels[1:] for h, _ in lvl)
        uniq_leaf = {h for h, _ in self.leaves}
        uniq_node = {h for lvl in self.levels[1:] for h, _ in lvl}
        return {
            "n": self.n, "leaves": len(self.leaves), "depth": self.depth,
            "nodes": sum(len(l) for l in self.levels[1:]),
            "mean_leaf": self.n / max(1, len(self.leaves)),
            "leaf_bytes": leaf_bytes, "node_bytes": node_bytes,          # per occurrence
            "unique_leaf_bytes": sum(len(self.objects[h]) for h in uniq_leaf),
            "unique_node_bytes": sum(len(self.objects[h]) for h in uniq_node),   # what a store keeps
        }


def build(codes: bytes, profile, cache: Optional[Dict[bytes, bytes]] = None) -> SeqTree:
    prof = get_profile(profile)
    fam = prof.family
    cuts = cuts_from_anchors(len(codes), anchors(codes, SEG[fam]), SEG[fam])
    objects: Dict[bytes, bytes] = {}
    leaves: List[Item] = []
    s = 0
    for c in cuts:
        leaf = encode_leaf(fam, codes[s:c])
        h = leaf_hash(leaf)
        objects[h] = leaf
        leaves.append((h, c - s))
        s = c
    levels = build_levels(leaves, objects, cache)
    return SeqTree(prof.id, len(codes), cuts, levels, objects)


# ----------------------------------------------------------------------------- validation
class TreeError(ValueError):
    pass


def check_tree(profile, n: int, top: bytes, get) -> int:
    """Verify that (profile, n, top) is the canonical tree of *some* sequence, using only
    local checks (what an EVM verifier does on write). `get(hash, kind)` returns stored bytes.
    Returns the number of objects checked. Raises TreeError on any violation."""
    fam = get_profile(profile).family
    count = 0

    def walk(h: bytes, level: Optional[int], span: int, is_last: bool, want_level: Optional[int]):
        nonlocal count
        count += 1
        node = get(h, "node") if want_level != 0 else None
        if node is not None and K(node) == h and node[0] == D_NODE:
            try:
                lvl, kids = decode_node(node)
            except ValueError as e:
                raise TreeError(str(e))
            if want_level is not None and lvl != want_level:
                raise TreeError("level mismatch")
            if sum(ln for _, ln in kids) != span:
                raise TreeError("length mismatch")
            if not node_is_valid([c for c, _ in kids], is_last):
                raise TreeError("grouping rule violated")
            for i, (ch, ln) in enumerate(kids):
                walk(ch, None, ln, is_last and i == len(kids) - 1, lvl - 1)
            return lvl
        leaf = get(h, "leaf")
        if leaf is None or leaf_hash(leaf) != h:
            raise TreeError("missing or mismatched object")
        if want_level not in (None, 0):
            raise TreeError("leaf at internal level")
        try:
            lfam, codes = decode_leaf(leaf)
        except LeafError as e:
            raise TreeError(f"non-canonical leaf: {e}")
        if lfam != fam or len(codes) != span:
            raise TreeError("leaf family/length mismatch")
        if not leaf_is_valid(codes, fam, is_last):
            raise TreeError("segmentation rule violated")
        return 0

    node = get(top, "node")
    if node is not None and K(node) == top and node[0] == D_NODE:
        try:
            _, kids = decode_node(node)
        except ValueError as e:
            raise TreeError(str(e))
        if len(kids) < 2:
            raise TreeError("top node must have at least two children")
    walk(top, None, n, True, None)
    return count


# ----------------------------------------------------------------------------- incremental edits
#
# Every segmentation in an AMST is content-defined and "local": where a segment that starts at
# position s ends depends only on the items from s on (k-mer anchors for leaves, hash flags for
# groups and pages). After an edit, segments are therefore recomputed from the segment that holds
# the edit only until a recomputed boundary coincides with an old one past the edit; from there on
# the old segmentation is reused verbatim (shifted). The same holds one level up, so an edit costs
# O(leaf + depth x G_MAX) work instead of a rebuild (THEORY.md, Theorem 3).

class ObjectView(dict):
    """Objects created in memory; every other object is read through `fallback` (for example a
    repository). Iteration yields only the in-memory objects, which is exactly what a writer must
    store after an incremental edit."""

    def __init__(self, fallback, new: Optional[Dict[bytes, bytes]] = None):
        super().__init__(new or {})
        self.fallback = fallback

    def __missing__(self, h: bytes) -> bytes:
        v = self.fallback(h)
        if v is None:
            raise KeyError(h.hex())
        return v

    def get(self, h, default=None):
        v = dict.get(self, h)
        if v is None:
            v = self.fallback(h)
        return default if v is None else v

    def __contains__(self, h) -> bool:
        return dict.__contains__(self, h) or self.fallback(h) is not None


class ChangeMap:
    """Positions in a list edited by sorted, disjoint, non-touching changes (i0, i1, new_len):
    old items [i0, i1) are replaced by new_len new items."""

    def __init__(self, changes: Sequence[Tuple[int, int, int]]):
        self.i0: List[int] = []
        self.ns: List[int] = []      # new start of each change
        self.ne: List[int] = []      # new end of each change (strictly increasing)
        self.S: List[int] = []       # shift (new - old) before each change
        S = 0
        for i0, i1, ln in changes:
            self.i0.append(i0)
            self.S.append(S)
            self.ns.append(i0 + S)
            self.ne.append(i0 + S + ln)
            S += ln - (i1 - i0)
        self.total = S

    def shift_before(self, k: int) -> int:
        return self.S[k] if k < len(self.S) else self.total

    def locate(self, x: int) -> Tuple[int, Optional[int], Optional[int]]:
        """New position x -> (k, offset into change k's new items or None, old position or None),
        where k counts the changes whose new items all lie before x."""
        k = bisect.bisect_right(self.ne, x)
        if k < len(self.ns) and self.ns[k] <= x:
            return k, x - self.ns[k], None
        return k, None, x - self.shift_before(k)


def splice(old: Sequence, changes: Sequence[Tuple[int, int, Sequence]]) -> list:
    out: list = []
    last = 0
    for i0, i1, new in changes:
        out.extend(old[last:i0])
        out.extend(new)
        last = i1
    out.extend(old[last:])
    return out


def resegment(old_ends: Sequence[int], changes: Sequence[Tuple[int, int, Sequence]], new_list: Sequence,
              next_end: Callable[[Sequence, int], int]) -> List[Tuple[int, int, List[Tuple[int, int]]]]:
    """Recompute a content-defined segmentation of an edited list near the changes only.

    old_ends: old segment ends (exclusive); changes: (i0, i1, new_items) on the old list, sorted,
    disjoint and non-touching; new_list: the edited list; next_end(lst, s): the segmentation rule,
    which may look only at lst[s:]. Returns segment changes (g0, g1, [(s, e), ...]): old segments
    [g0, g1) are replaced by the segments new_list[s:e]."""
    cm = ChangeMap([(i0, i1, len(new)) for i0, i1, new in changes])
    N = len(new_list)
    out: List[Tuple[int, int, List[Tuple[int, int]]]] = []
    k = g_done = 0
    while k < len(changes):
        g0 = min(bisect.bisect_right(old_ends, changes[k][0]), len(old_ends) - 1)
        if g0 < g_done:
            raise AssertionError("resegment: unordered changes")
        s = (old_ends[g0 - 1] if g0 else 0) + cm.shift_before(k)
        segs: List[Tuple[int, int]] = []
        while True:
            if s >= N:                             # the list now ends at a segment boundary
                g1, k = len(old_ends), len(changes)
                break
            e = next_end(new_list, s)
            segs.append((s, e))
            if e >= N:
                g1, k = len(old_ends), len(changes)
                break
            kk, off, o = cm.locate(e)
            if off is None:                       # an unchanged item starts the next segment...
                r = bisect.bisect_left(old_ends, o)
                if r < len(old_ends) and old_ends[r] == o:   # ...and it started an old one: resync
                    g1, k = r + 1, kk
                    break
            s = e
        if out and out[-1][1] == g0:
            out[-1] = (out[-1][0], g1, out[-1][2] + segs)
        else:
            out.append((g0, g1, segs))
        g_done = g1
    return out


def group_next_end(items: Sequence[Item], s: int) -> int:
    cap = min(s + G_MAX, len(items))
    for j in range(s + G_MIN - 1, cap):
        if group_flag(items[j][0]):
            return j + 1
    return cap


def level_ends(levels: List[List[Item]], objects, lvl: int) -> List[int]:
    """Group ends at level lvl over level lvl-1, from the child counts of the level-lvl nodes."""
    ends, acc = [], 0
    for h, _ in levels[lvl]:
        acc += objects[h][2]
        ends.append(acc)
    return ends


def _node_item(level: int, kids: List[Item], objects: Dict[bytes, bytes],
               cache: Optional[Dict[bytes, bytes]]) -> Item:
    node = encode_node(level, kids)
    h = cache.get(node) if cache is not None else None
    if h is None:
        h = K(node)
        if cache is not None:
            cache[node] = h
    objects[h] = node
    return h, sum(ln for _, ln in kids)


def regroup(old_levels: List[List[Item]], old_objects, changes: Sequence[Tuple[int, int, List[Item]]],
            new_objects: Dict[bytes, bytes], cache: Optional[Dict[bytes, bytes]] = None) -> List[List[Item]]:
    """Internal levels of a tree (sequence or record tree) whose level 0 changed by `changes`
    (i0, i1, new_items), recomputing only the groups near the changes."""
    levels: List[List[Item]] = []
    lvl = 1
    child_old = old_levels[0]
    while True:
        child_new = splice(child_old, changes)
        if len(child_new) == 1:
            levels.append(child_new)
            return levels
        if lvl >= len(old_levels):
            levels.extend(build_levels(child_new, new_objects, cache, base=lvl - 1))
            return levels
        levels.append(child_new)
        if all(list(new) == child_old[i0:i1] for i0, i1, new in changes):
            levels.extend(old_levels[lvl:])          # nothing above changes
            return levels
        seg = resegment(level_ends(old_levels, old_objects, lvl), changes, child_new, group_next_end)
        changes = [(g0, g1, [_node_item(lvl, child_new[s:e], new_objects, cache) for s, e in segs])
                   for g0, g1, segs in seg]
        child_old = old_levels[lvl]
        lvl += 1


def _next_cut_at(get, s: int, n: int, p) -> int:
    """End of the leaf that starts at s (the greedy rule of segment.cuts_from_anchors)."""
    lo = s + p.lmin - 1
    cap = min(s + p.lmax, n)
    if lo >= cap:
        return cap
    w0 = lo - (p.k - 1)
    a = anchors(get(w0, cap), p)
    return w0 + int(a[0]) + 1 if len(a) else cap


class _NewCodes:
    """Codes of the edited sequence, produced on demand from the old codes and the edit script."""

    def __init__(self, old_range, edits: Sequence[Tuple[int, int, bytes]], n_old: int):
        self.old_range, self.edits, self.n_old = old_range, edits, n_old
        self.cm = ChangeMap([(p, p + d, len(i)) for p, d, i in edits])
        self.n = n_old + self.cm.total

    def get(self, s: int, e: int) -> bytes:
        out = bytearray()
        x = s
        cm = self.cm
        while x < e:
            k, off, o = cm.locate(x)
            if off is not None:
                ins = self.edits[k][2]
                take = min(e - x, len(ins) - off)
                out += ins[off:off + take]
            else:
                nxt = cm.i0[k] if k < len(cm.i0) else self.n_old
                take = min(e - x, nxt - o)
                out += self.old_range(o, o + take)
            x += take
        return bytes(out)


def _leaf_pass(tree: SeqTree, old_range, edits, new_objects: Dict[bytes, bytes]):
    fam = get_profile(tree.profile).family
    p = SEG[fam]
    cuts = tree.cuts
    nc = _NewCodes(old_range, edits, tree.n)
    cm, N = nc.cm, nc.n
    out: List[Tuple[int, int, List[Item]]] = []
    k = j_done = 0
    while k < len(edits):
        j0 = min(bisect.bisect_right(cuts, edits[k][0]), len(cuts) - 1)
        if j0 < j_done:
            raise AssertionError("edit pass: unordered edits")
        s = (cuts[j0 - 1] if j0 else 0) + cm.shift_before(k)
        items: List[Item] = []
        while True:
            if s >= N:                             # the sequence now ends at a leaf boundary
                j1, k = len(cuts), len(edits)
                break
            c = _next_cut_at(nc.get, s, N, p)
            leaf = encode_leaf(fam, nc.get(s, c))
            h = leaf_hash(leaf)
            new_objects[h] = leaf
            items.append((h, c - s))
            if c >= N:
                j1, k = len(cuts), len(edits)
                break
            kk, off, o = cm.locate(c)
            if off is None:
                r = bisect.bisect_left(cuts, o)
                if r < len(cuts) and cuts[r] == o:
                    j1, k = r + 1, kk
                    break
            s = c
        if out and out[-1][1] == j0:
            out[-1] = (out[-1][0], j1, out[-1][2] + items)
        else:
            out.append((j0, j1, items))
        j_done = j1
    return out


def check_script(edits: Sequence[Tuple[int, int, bytes]], n: int) -> None:
    last = -1
    for p, d, i in edits:
        if p < 0 or d < 0 or p + d > n:
            raise ValueError("edit out of range")
        if not d and not i:
            raise ValueError("no-op edit in script")
        if p <= last:
            raise ValueError("edit script must be sorted, disjoint and non-touching")
        last = p + d


def edit_many(tree: SeqTree, old_range, edits: Sequence[Tuple[int, int, bytes]],
              cache: Optional[Dict[bytes, bytes]] = None) -> Tuple[SeqTree, List[Tuple[int, int, List[Item]]]]:
    """Apply a canonical edit script of (pos, dellen, ins) triples incrementally.

    `old_range(a, b)` returns the old codes [a, b) (so only touched leaves need decoding). Returns
    (new_tree, leaf_changes); leaf_changes are (j0, j1, new_leaf_items) on the old leaf list. The new
    tree's `objects` hold the new objects and read everything else through the old tree."""
    edits = [(int(p), int(d), bytes(i)) for p, d, i in edits]
    check_script(edits, tree.n)
    if not edits:
        return tree, []
    n_new = tree.n + sum(len(i) - d for _, d, i in edits)
    if n_new == 0:
        t = build(b"", tree.profile, cache)
        return t, [(0, len(tree.cuts), list(t.leaves))]
    new_objects: Dict[bytes, bytes] = {}
    changes = _leaf_pass(tree, old_range, edits, new_objects)
    levels = regroup(tree.levels, tree.objects, changes, new_objects, cache)
    cuts = list(itertools.accumulate(ln for _, ln in levels[0]))
    return SeqTree(tree.profile, n_new, cuts, levels, ObjectView(tree.objects.get, new_objects)), changes


def range_reader(tree: SeqTree, leaf_codes: Callable[[int], bytes], max_leaves: int = 4096):
    """old_range(a, b) for edit_many over a tree whose leaf j decodes to leaf_codes(j)."""
    return LazyCodes(tree, leaf_codes, max_leaves).range


class LazyCodes:
    """Read-only bytes-like view of a tree's codes (len, index, slice) that decodes leaves on demand
    and keeps the most recent ones."""

    def __init__(self, tree: SeqTree, leaf_codes: Callable[[int], bytes], max_leaves: int = 4096):
        self.n, self.cuts = tree.n, tree.cuts
        self._leaf, self._max = leaf_codes, max_leaves
        self._memo: Dict[int, bytes] = {}

    def _get(self, j: int) -> bytes:
        c = self._memo.get(j)
        if c is None:
            if len(self._memo) >= self._max:
                self._memo.pop(next(iter(self._memo)))
            c = self._memo[j] = self._leaf(j)
        return c

    def __len__(self) -> int:
        return self.n

    def range(self, a: int, b: int) -> bytes:
        out = bytearray()
        cuts = self.cuts
        j = bisect.bisect_right(cuts, a)
        while a < b:
            c = self._get(j)
            s = cuts[j - 1] if j else 0
            take = min(b, cuts[j]) - a
            out += c[a - s:a - s + take]
            a += take
            j += 1
        return bytes(out)

    def __getitem__(self, i):
        if isinstance(i, slice):
            a, b, st = i.indices(self.n)
            if st != 1:
                raise ValueError("LazyCodes supports contiguous slices only")
            return self.range(a, b) if a < b else b""
        if i < 0:
            i += self.n
        if not 0 <= i < self.n:
            raise IndexError(i)
        j = bisect.bisect_right(self.cuts, i)
        return self._get(j)[i - (self.cuts[j - 1] if j else 0)]

    def __bytes__(self) -> bytes:
        return self.range(0, self.n)


def edit(tree: SeqTree, codes: bytes, pos: int, dellen: int, ins: bytes,
         cache: Optional[Dict[bytes, bytes]] = None) -> Tuple[SeqTree, bytes]:
    """Replace codes[pos:pos+dellen] by `ins` in an in-memory tree. Returns (new_tree, new_codes);
    the new tree holds exactly its live objects."""
    n_old = len(codes)
    if not (0 <= pos <= n_old and 0 <= dellen <= n_old - pos):
        raise ValueError("edit out of range")
    new = codes[:pos] + ins + codes[pos + dellen:]
    if not dellen and not ins:
        return tree, new
    t2, _ = edit_many(tree, lambda a, b: codes[a:b], [(pos, dellen, ins)], cache)
    live = {h for lvl in t2.levels for h, _ in lvl}
    objects = {h: t2.objects[h] for h in live}
    return SeqTree(t2.profile, t2.n, t2.cuts, t2.levels, objects), new
