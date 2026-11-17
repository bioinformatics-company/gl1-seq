"""Canonical splices: the canonical tree of a piece table, built from the seams.

A *piece table* describes a sequence as a concatenation of pieces, each either a range `[a, b)`
of a stored canonical tree (`Ref`) or literal codes (`Lit`). An edit script, a slice, a
concatenation and a rearrangement (inversions aside) are all piece tables:

    APPLY  x with (p, d, ins)...   Ref(x, 0, p1) Lit(ins1) Ref(x, p1 + d1, p2) ... Ref(x, ., n)
    SLICE  x[a:b]                  Ref(x, a, b)
    CONCAT x y                     Ref(x, 0, |x|) Ref(y, 0, |y|)
    move   x[c:d] before a         Ref(x, 0, a) Ref(x, c, d) Ref(x, a, c) Ref(x, d, n)

`splice` returns the canonical tree F(P, s) of the concatenation `s` (SPEC §4-§5), exactly the
tree `tree.build` would produce, but it never visits the parts of the input trees that the
result shares with them. Every cut and grouping rule of an AMST decides where a segment ends from
the items at and after its start only, and a leaf never looks outside itself (Lmin >= k), so a
run of input leaves or nodes reappears unchanged in the result as soon as the result's
segmentation starts a segment where the input's does (THEORY §5). The engine therefore keeps
each level of the result as a list of *segments* — explicit new items, or a contiguous run of an
input tree's items named by two boundaries — re-cuts only around the seams, and jumps over the
rest. It reads the root-to-leaf paths at the seams, the leaves it re-cuts and the few nodes it
regroups, and writes only new objects: O(Lmax + depth x G_MAX) work per seam where anchors have
their usual density, against O(n) for a rebuild and O(n / Lmax) list copying for the editor of
tree.py. Inside an anchor-free stretch the re-cut runs to the stretch's end (THEORY §6).

The objects the engine reads are a *witness* of the splice; `gl1seq.certify` turns a splice into a
certificate that a verifier checks without the inputs or the result (SPEC §9.1).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, Iterator, List, Optional, Sequence, Tuple, Union

from .alphabet import get_profile
from .hashing import K
from .leafcodec import LeafError, decode_leaf, encode_leaf, leaf_hash
from .segment import G_MAX, G_MIN, SEG, anchors_py, group_flag
from .tree import decode_node, encode_node, seq_id

try:
    import numpy as _np
    from .segment import anchors_np as _anchors_np
except Exception:  # pragma: no cover
    _np = None
    _anchors_np = None

Item = Tuple[bytes, int]

_CODE_RANGE = {"nuc": (0, 15), "aa": (0, 27), "byte": (0x21, 0x7E)}


class SpliceError(ValueError):
    pass


# ----------------------------------------------------------------------------- inputs
@dataclass(frozen=True)
class Tree:
    """A stored canonical tree: (profile, length, top hash)."""
    profile: int
    n: int
    top: bytes

    @property
    def id(self) -> bytes:
        return seq_id(self.profile, self.n, self.top)

    @classmethod
    def of(cls, t) -> "Tree":
        """From a tree.SeqTree (or anything with profile, n and top)."""
        return cls(int(t.profile), int(t.n), bytes(t.top))


@dataclass(frozen=True)
class Ref:
    """Codes [start, end) of a stored canonical tree."""
    tree: Tree
    start: int
    end: int

    def __len__(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class Lit:
    """Literal codes."""
    codes: bytes

    def __len__(self) -> int:
        return len(self.codes)


Piece = Union[Ref, Lit]


def edit_pieces(t: Tree, edits: Sequence[Tuple[int, int, bytes]]) -> List[Piece]:
    """The piece table of a canonical edit script (sorted, disjoint, non-touching (pos, del, ins))."""
    out: List[Piece] = []
    last = 0
    for p, d, ins in edits:
        if p < last or d < 0 or p + d > t.n:
            raise SpliceError("edit script must be sorted, disjoint and inside the sequence")
        if p > last:
            out.append(Ref(t, last, p))
        if ins:
            out.append(Lit(bytes(ins)))
        last = p + d
    if last < t.n:
        out.append(Ref(t, last, t.n))
    return out


# ----------------------------------------------------------------------------- reading
class Reader:
    """Reads stored objects through `get(hash) -> bytes | None`, checks each one against its hash,
    caches decoded nodes, and, with `record`, keeps every object it read (the splice's witness)."""

    def __init__(self, get: Callable[[bytes], Optional[bytes]], record: bool = False):
        self._get = get
        self.read: Optional[Dict[bytes, bytes]] = {} if record else None
        self._nodes: Dict[bytes, Tuple[int, List[Item]]] = {}
        self._leaf: Dict[bytes, bytes] = {}
        self._levels: Dict[bytes, int] = {}
        self.objects_read = 0

    def raw(self, h: bytes) -> bytes:
        x = self._get(h)
        if x is None:
            raise SpliceError("missing object 0x" + h.hex())
        x = bytes(x)
        self.objects_read += 1
        if self.read is not None and h not in self.read:
            self.read[h] = x
        return x

    def node(self, h: bytes) -> Tuple[int, List[Item]]:
        c = self._nodes.get(h)
        if c is None:
            x = self.raw(h)
            if not x or x[0] != 0x01 or K(x) != h:
                raise SpliceError("object 0x" + h.hex() + " is not a node")
            try:
                c = decode_node(x)
            except ValueError as e:
                raise SpliceError(str(e))
            self._nodes[h] = c
        return c

    def leaf_codes(self, h: bytes, family: str) -> bytes:
        c = self._leaf.get(h)
        if c is None:
            x = self.raw(h)
            if leaf_hash(x) != h:
                raise SpliceError("object 0x" + h.hex() + " is not a leaf")
            try:
                fam, c = decode_leaf(x)
            except LeafError as e:
                raise SpliceError("non-canonical leaf: %s" % e)
            if fam != family:
                raise SpliceError("leaf of another family")
            if len(self._leaf) > 64:
                self._leaf.clear()
            self._leaf[h] = c
        return c

    def top_level(self, t: Tree) -> int:
        """Level of a tree's top: 0 for a leaf, else the node's level byte."""
        lv = self._levels.get(t.top)
        if lv is None:
            if t.n == 0:
                lv = 0
            else:
                x = self.raw(t.top)
                if x and x[0] == 0x01 and K(x) == t.top:
                    lv = self.node(t.top)[0]
                elif leaf_hash(x) == t.top:
                    lv = 0
                else:
                    raise SpliceError("top 0x" + t.top.hex() + " matches no object")
            self._levels[t.top] = lv
        return lv


def iter_level(rd: Reader, t: Tree, tl: int, lvl: int, pos: int) -> Iterator[Tuple[bytes, int, int, bool]]:
    """Items (hash, span, start, first) of level `lvl` of tree `t` (top level `tl`), left to right,
    from `pos`, which must be a boundary of that level; `first` tells whether the item is the first
    child of its parent, i.e. whether its start is also a boundary of level lvl + 1."""
    if lvl == tl:
        if pos == 0:
            yield t.top, t.n, 0, True
        elif pos != t.n:
            raise SpliceError("not a boundary of the top level")
        return
    yield from _iter_under(rd, t.top, tl, 0, lvl, pos)


def _iter_under(rd: Reader, h: bytes, level: int, start: int, lvl: int, pos: int):
    lv, kids = rd.node(h)
    if lv != level:
        raise SpliceError("level mismatch in a stored tree")
    s = start
    for i, (ch, ln) in enumerate(kids):
        if s + ln <= pos:
            s += ln
            continue
        if level - 1 == lvl:
            if s < pos:
                raise SpliceError("position is not a boundary of the level")
            yield ch, ln, s, i == 0
        else:
            yield from _iter_under(rd, ch, level - 1, s, lvl, pos)
        s += ln


def item_at(rd: Reader, t: Tree, tl: int, lvl: int, pos: int) -> Tuple[bytes, int, int]:
    """(hash, start, end) of the level-`lvl` item of `t` that holds position pos (0 <= pos < n)."""
    if not 0 <= pos < t.n:
        raise SpliceError("position outside the tree")
    h, level, start, end = t.top, tl, 0, t.n
    while level > lvl:
        lv, kids = rd.node(h)
        if lv != level:
            raise SpliceError("level mismatch in a stored tree")
        s = start
        for ch, ln in kids:
            if pos < s + ln:
                h, start, end = ch, s, s + ln
                break
            s += ln
        else:
            raise SpliceError("child lengths do not cover the node")
        level -= 1
    return h, start, end


def jump_target(rd: Reader, t: Tree, tl: int, lvl: int, v: int, final: bool) -> int:
    """The largest boundary w <= v of level `lvl` of t such that every level-`lvl` item of t that
    ends at or before w (and after the current position) can be reused as it is: every item but
    the last of its level ends at a cut its own content decides; the last one (ending at n) only
    where the result also ends there (`final`, with v = n)."""
    if v == t.n and final:
        return v
    if lvl > tl:
        return 0
    _, s, e = item_at(rd, t, tl, lvl, v - 1)
    if e == v and e < t.n:
        return v
    return s


class _Peek:
    __slots__ = ("it", "buf")

    def __init__(self, it):
        self.it, self.buf = it, None

    def peek(self):
        if self.buf is None:
            self.buf = next(self.it, None)
        return self.buf

    def next(self):
        x = self.peek()
        self.buf = None
        return x


# ----------------------------------------------------------------------------- segments
@dataclass
class Run:
    """Items [u, v) of level `level` of stored tree `tree` (u and v are boundaries of that level)."""
    tree: Tree
    level: int
    u: int
    v: int


Segment = Union[List[Item], Run]


def _append_items(segs: List[Segment], items: List[Item]) -> None:
    if not items:
        return
    if segs and isinstance(segs[-1], list):
        segs[-1].extend(items)
    else:
        segs.append(list(items))


# ----------------------------------------------------------------------------- level 0
class _LeafChain:
    """The greedy cut rule of SPEC §4 run over a stream of codes, emitting canonical leaves."""

    def __init__(self, family: str, objects: Dict[bytes, bytes]):
        self.fam, self.p, self.objects = family, SEG[family], objects
        self.buf = bytearray()
        self.off = 0            # start of the unfinished leaf in buf
        self.tested = 0         # relative positions [lmin - 1, tested) hold no anchor
        self.out: List[Item] = []
        self.hashed = 0         # codes encoded into new leaves (work counter)
        self.leaves = 0         # leaves emitted

    @property
    def pending(self) -> int:
        return len(self.buf) - self.off

    def _first_anchor(self, lo: int, hi: int) -> int:
        """First anchor at relative positions [lo, hi) of the unfinished leaf, or -1."""
        p = self.p
        a0 = self.off + lo - (p.k - 1)
        chunk = bytes(self.buf[a0:self.off + hi])
        if _anchors_np is not None and hi - lo > 64:
            a = _anchors_np(chunk, p)
        else:
            a = anchors_py(chunk, p)
        return int(a[0]) - (p.k - 1) + lo if len(a) else -1

    def _emit(self, L: int) -> None:
        codes = bytes(self.buf[self.off:self.off + L])
        leaf = encode_leaf(self.fam, codes)
        h = leaf_hash(leaf)
        self.objects[h] = leaf
        self.out.append((h, L))
        self.hashed += L
        self.leaves += 1
        self.off += L
        self.tested = 0
        if self.off > 1 << 16:
            del self.buf[:self.off]
            self.off = 0

    def feed(self, codes: bytes) -> None:
        self.buf += codes
        p = self.p
        while True:
            lo = max(self.tested, p.lmin - 1)
            hi = min(self.pending, p.lmax)
            if lo < hi:
                q = self._first_anchor(lo, hi)
                if q >= 0:
                    self._emit(q + 1)
                    continue
                self.tested = hi
            if self.pending >= p.lmax:
                self._emit(p.lmax)
                continue
            return

    def finish(self) -> None:
        if self.pending:
            self._emit(self.pending)

    def take(self) -> List[Item]:
        out, self.out = self.out, []
        return out


def _leaf_pass(rd: Reader, pieces: Sequence[Piece], family: str, objects: Dict[bytes, bytes],
               stats: dict) -> List[Segment]:
    chain = _LeafChain(family, objects)
    segs: List[Segment] = []
    for idx, pc in enumerate(pieces):
        final = idx == len(pieces) - 1
        if isinstance(pc, Lit):
            codes = pc.codes
            for i in range(0, len(codes), 1 << 16):
                chain.feed(codes[i:i + (1 << 16)])
            continue
        t, a, b = pc.tree, pc.start, pc.end
        tl = rd.top_level(t)
        if tl == 0:                        # a one-leaf tree: nothing to reuse but the leaf itself
            if a == 0 and b == t.n and final and chain.pending == 0:
                _append_items(segs, chain.take())
                _append_items(segs, [(t.top, t.n)])
            else:
                chain.feed(rd.leaf_codes(t.top, family)[a:b])
            continue
        _, s0, _ = item_at(rd, t, tl, 0, a)
        it = _Peek(iter_level(rd, t, tl, 0, s0))
        x = a
        checked = -1
        while x < b:
            nxt = it.peek()
            if nxt is None:
                raise SpliceError("stored tree shorter than its length")
            if chain.pending == 0 and nxt[2] == x and checked != x:
                checked = x                    # the result starts a leaf where t does: in step
                w = jump_target(rd, t, tl, 0, b, final)
                if w > x:
                    _append_items(segs, chain.take())
                    segs.append(Run(t, 0, x, w))
                    stats["reused_leaves_jumps"] = stats.get("reused_leaves_jumps", 0) + 1
                    x = checked = w
                    if x < b:
                        it = _Peek(iter_level(rd, t, tl, 0, x))
                    continue
            h, ln, s, _ = it.next()
            e = min(s + ln, b)
            chain.feed(rd.leaf_codes(h, family)[x - s:e - s])
            x = e
    chain.finish()
    _append_items(segs, chain.take())
    stats["recut_symbols"] = chain.hashed
    stats["recut_leaves"] = chain.leaves
    return segs


# ----------------------------------------------------------------------------- levels >= 1
def _group_pass(rd: Reader, segs: List[Segment], level: int, objects: Dict[bytes, bytes],
                stats: dict) -> List[Segment]:
    """Level level + 1 of the result from its level `level` (the grouping rule of SPEC §5)."""
    out: List[Segment] = []
    done: List[Item] = []
    group: List[Item] = []

    def close() -> None:
        node = encode_node(level + 1, group)
        h = K(node)
        objects[h] = node
        done.append((h, sum(ln for _, ln in group)))
        group.clear()
        stats["new_nodes"] = stats.get("new_nodes", 0) + 1

    def push(item: Item) -> None:
        group.append(item)
        if (len(group) >= G_MIN and group_flag(item[0])) or len(group) == G_MAX:
            close()

    for idx, sg in enumerate(segs):
        final = idx == len(segs) - 1
        if isinstance(sg, list):
            for item in sg:
                push(item)
            continue
        t, u, v = sg.tree, sg.u, sg.v
        tl = rd.top_level(t)
        if tl == level:                    # the run is t's top itself
            push((t.top, t.n))
            continue
        it = _Peek(iter_level(rd, t, tl, level, u))
        x = u
        checked = -1
        while x < v:
            nxt = it.peek()
            if nxt is None:
                raise SpliceError("stored tree shorter than its length")
            h, ln, s, first = nxt
            if not group and first and checked != x:
                checked = x                    # a group starts where one of t's does: in step
                w = jump_target(rd, t, tl, level + 1, v, final)
                if w > x:
                    _append_items(out, done)
                    done = []
                    out.append(Run(t, level + 1, x, w))
                    x = checked = w
                    if x < v:
                        it = _Peek(iter_level(rd, t, tl, level, x))
                    continue
            it.next()
            push((h, ln))
            x += ln
    if group:
        close()
    _append_items(out, done)
    return out


def _single(rd: Reader, segs: List[Segment], level: int) -> Optional[bytes]:
    """The hash of the only item of a level, or None if the level has several."""
    count = sum(len(s) if isinstance(s, list) else 1 for s in segs)
    if count != 1:
        return None
    sg = segs[0]
    if isinstance(sg, list):
        return sg[0][0]
    t = sg.tree
    tl = rd.top_level(t)
    h, s, e = item_at(rd, t, tl, level, sg.u)
    return h if (s, e) == (sg.u, sg.v) else None


# ----------------------------------------------------------------------------- the splice
@dataclass
class SpliceResult:
    tree: Tree
    objects: Dict[bytes, bytes]                  # objects written (new, or re-created)
    depth: int
    stats: dict = field(default_factory=dict)
    witness: Optional[Dict[bytes, bytes]] = None  # stored objects read, when recorded
    levels: Optional[List[List[Segment]]] = None  # each level as new items and runs of the inputs' items

    @property
    def id(self) -> bytes:
        return self.tree.id


def splice(get: Callable[[bytes], Optional[bytes]], pieces: Sequence[Piece], profile=None,
           record: bool = False, levels: bool = False) -> SpliceResult:
    """The canonical tree of the concatenation of `pieces`, built from the seams.

    `get(hash)` returns a stored object (leaf or node bytes) or None. Every `Ref` must name a
    canonical tree whose objects `get` returns (a registered tree, or one built by this library);
    the result is then exactly `tree.build(concatenation)` (THEORY, Theorem 5). `profile` is
    required when there is no `Ref`. With `record`, the stored objects read are returned as the
    witness; with `levels`, every level of the result as segments (new items, and runs of input
    items named by their boundaries), from which a caller that keeps the inputs' item lists in
    memory derives the result's lists by slicing."""
    pieces = [pc for pc in pieces if len(pc)]
    profs = {pc.tree.profile for pc in pieces if isinstance(pc, Ref)}
    if profile is not None:
        profs.add(get_profile(profile).id)
    if len(profs) != 1:
        raise SpliceError("pieces must share one profile" if profs else "profile required")
    prof = get_profile(profs.pop())
    fam = prof.family
    lo, hi = _CODE_RANGE[fam]
    for pc in pieces:
        if isinstance(pc, Ref) and not 0 <= pc.start <= pc.end <= pc.tree.n:
            raise SpliceError("piece range outside its tree")
        if isinstance(pc, Lit) and (min(pc.codes) < lo or max(pc.codes) > hi):
            raise SpliceError("literal code outside the profile's alphabet")
    rd = Reader(get, record)
    objects: Dict[bytes, bytes] = {}
    stats: dict = {}
    n = sum(len(pc) for pc in pieces)
    if n == 0:
        leaf = encode_leaf(fam, b"")
        h = leaf_hash(leaf)
        objects[h] = leaf
        return SpliceResult(Tree(prof.id, 0, h), objects, 0, stats, rd.read, [[[(h, 0)]]] if levels else None)
    segs = _leaf_pass(rd, pieces, fam, objects, stats)
    kept: Optional[List[List[Segment]]] = [segs] if levels else None
    level = 0
    while True:
        top = _single(rd, segs, level)
        if top is not None:
            break
        segs = _group_pass(rd, segs, level, objects, stats)
        level += 1
        if kept is not None:
            kept.append(segs)
    stats["objects_read"] = rd.objects_read
    return SpliceResult(Tree(prof.id, n, top), objects, level, stats, rd.read, kept)


def apply_edits(get, t: Tree, edits: Sequence[Tuple[int, int, bytes]], record: bool = False) -> SpliceResult:
    """APPLY: the canonical tree of t with a canonical edit script applied."""
    return splice(get, edit_pieces(t, edits), t.profile, record)


def slice_tree(get, t: Tree, start: int, end: int, record: bool = False) -> SpliceResult:
    """SLICE: the canonical tree of t[start:end]."""
    if not 0 <= start <= end <= t.n:
        raise SpliceError("slice outside the sequence")
    return splice(get, [Ref(t, start, end)], t.profile, record)


def concat_trees(get, trees: Sequence[Tree], record: bool = False) -> SpliceResult:
    """CONCAT: the canonical tree of the trees' sequences joined."""
    if not trees:
        raise SpliceError("nothing to concatenate")
    return splice(get, [Ref(t, 0, t.n) for t in trees], trees[0].profile, record)


def reachable(get, t: Tree) -> Dict[bytes, bytes]:
    """All objects of a stored tree (for tests and small trees)."""
    rd = Reader(get)
    out: Dict[bytes, bytes] = {}
    tl = rd.top_level(t)

    def walk(h: bytes, level: int) -> None:
        if h in out:
            return
        out[h] = rd.raw(h)
        if level:
            for ch, _ in rd.node(h)[1]:
                walk(ch, level - 1)

    walk(t.top, tl)
    return out
