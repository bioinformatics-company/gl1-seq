"""Conventional canonical sequence trees with authenticated execution of their updates (B17).

Authenticated execution in the sense of Miller, Hicks, Katz and Shi, "Authenticated data structures,
generically" (POPL 2014): the prover runs an update over the stored tree and records every object
it reads; the verifier, holding only the input's root, reruns the same deterministic update over
that record, checking each object against the hash it was reached by, and compares the root it
computes with the claimed output root. The proof is the record (the shallow projections of the
nodes read, here the nodes themselves, plus the leaves read), so its size is the update's read
set, which the shape of the tree decides.

Trees here are canonical (a pure function of the sequence) and use gl1-seq's leaf codec and
Keccak-256, so that differences come from structure alone:

* leaves: fixed chunks of B symbols (B = 4,096, about the AMST's mean leaf; or B = 262,144, IPFS's
  default chunk), or content-defined leaves with the AMST's own cut rule (the same leaves);
* internal levels: balanced by index, F children per node (F = 2: a binary Merkle tree; F = 32;
  F = 174: IPFS UnixFS's balanced layout), nodes encoded like AMST nodes (level, count, then
  (length, hash) per child), so a node costs 3 + 40 F bytes.

An input is identified by (root, n, number of leaves): the leaf count fixes the shape of an
index-balanced tree, and giving it to the verifier for free only favours these baselines. Updates
are piece tables over one input (edits, slices, moves) with literal letters, as in gl1-seq, and
the update reuses whatever the structure allows: old leaves whose content and alignment are
unchanged, and old subtrees whose leaves keep their positions modulo F^level.
"""
from __future__ import annotations

import struct
from typing import Dict, List, Optional, Sequence, Tuple

from gl1seq.hashing import K
from gl1seq.leafcodec import decode_leaf, encode_leaf, leaf_hash
from gl1seq.segment import SEG
from gl1seq.splice import Lit, Ref, _LeafChain

Item = Tuple[bytes, int]
NUC = "nuc"


class ProofError(ValueError):
    pass


# ----------------------------------------------------------------------------- objects
def enc_node(level: int, kids: Sequence[Item]) -> bytes:
    if not 1 <= len(kids) <= 255:
        raise ValueError("node size")
    return bytes([1, level, len(kids)]) + b"".join(ln.to_bytes(8, "big") + h for h, ln in kids)


def dec_node(x: bytes) -> Tuple[int, List[Item]]:
    m = x[2]
    return x[1], [(x[3 + 40 * i + 8:3 + 40 * i + 40], int.from_bytes(x[3 + 40 * i:3 + 40 * i + 8], "big"))
                  for i in range(m)]


def enc_leaf(codes: bytes) -> bytes:
    """gl1-seq's leaf codec where it applies (up to Lmax); beyond it the same 2-bit track with
    32-bit run fields (IPFS-sized chunks)."""
    if len(codes) <= SEG[NUC].lmax:
        return encode_leaf(NUC, codes)
    runs, i, L = [], 0, len(codes)
    to2 = {1: 0, 2: 1, 4: 2, 8: 3}
    track = bytearray((L + 3) // 4)
    while i < L:
        c = codes[i]
        if c in to2:
            track[i >> 2] |= to2[c] << (6 - 2 * (i & 3))
            i += 1
            continue
        j = i
        while j < L and codes[j] == c:
            j += 1
        runs.append((i, j - i, c))
        i = j
    return b"\xF1" + struct.pack(">II", L, len(runs)) + bytes(track) + b"".join(struct.pack(">IIB", *r) for r in runs)


def dec_leaf(x: bytes) -> bytes:
    if x[0] != 0xF1:
        return decode_leaf(x)[1]
    L, R = struct.unpack(">II", x[1:9])
    tl = (L + 3) // 4
    track = x[9:9 + tl]
    out = bytearray(L)
    fr = (1, 2, 4, 8)
    for i in range(L):
        out[i] = fr[(track[i >> 2] >> (6 - 2 * (i & 3))) & 3]
    p = 9 + tl
    for _ in range(R):
        o, ln, c = struct.unpack(">IIB", x[p:p + 9])
        out[o:o + ln] = bytes([c]) * ln
        p += 9
    return bytes(out)


# ----------------------------------------------------------------------------- chunkers
class FixedChunker:
    def __init__(self, B: int):
        self.B = B
        self.buf = bytearray()
        self.out: List[bytes] = []          # codes of emitted leaves

    @property
    def pending(self) -> int:
        return len(self.buf)

    def feed(self, codes: bytes) -> None:
        self.buf += codes
        while len(self.buf) >= self.B:
            self.out.append(bytes(self.buf[:self.B]))
            del self.buf[:self.B]

    def finish(self) -> None:
        if self.buf:
            self.out.append(bytes(self.buf))
            self.buf = bytearray()

    def take(self) -> List[bytes]:
        o, self.out = self.out, []
        return o


class CDCChunker:
    """The AMST cut rule (SPEC §4), through the splice engine's own leaf chain."""

    def __init__(self):
        self.objects: Dict[bytes, bytes] = {}
        self.chain = _LeafChain(NUC, self.objects)

    @property
    def pending(self) -> int:
        return self.chain.pending

    def feed(self, codes: bytes) -> None:
        self.chain.feed(codes)

    def finish(self) -> None:
        self.chain.finish()

    def take(self) -> List[bytes]:
        return [decode_leaf(self.objects[h])[1] for h, _ in self.chain.take()]


def cuts_fixed(n: int, B: int) -> List[int]:
    return list(range(B, n, B)) + [n] if n else [0]


def cuts_cdc(codes: bytes) -> List[int]:
    from gl1seq.segment import anchors, cuts_from_anchors
    return cuts_from_anchors(len(codes), anchors(codes, SEG[NUC]), SEG[NUC])


# ----------------------------------------------------------------------------- building
class Built:
    def __init__(self, root: bytes, n: int, m0: int, store: Dict[bytes, bytes], depth: int):
        self.root, self.n, self.m0, self.store, self.depth = root, n, m0, store, depth


def build(codes: bytes, F: int, B: Optional[int]) -> Built:
    """The canonical tree: leaves (fixed B, or content-defined when B is None), levels by index."""
    store: Dict[bytes, bytes] = {}
    cuts = cuts_fixed(len(codes), B) if B else cuts_cdc(codes)
    items: List[Item] = []
    s = 0
    for c in cuts:
        x = enc_leaf(codes[s:c])
        h = leaf_hash(x)
        store[h] = x
        items.append((h, c - s))
        s = c
    m0, level = len(items), 0
    while len(items) > 1:
        level += 1
        nxt = []
        for g in range(0, len(items), F):
            x = enc_node(level, items[g:g + F])
            h = K(x)
            store[h] = x
            nxt.append((h, sum(ln for _, ln in items[g:g + F])))
        items = nxt
    return Built(items[0][0], len(codes), m0, store, level)


def level_counts(m0: int, F: int) -> List[int]:
    c = [m0]
    while c[-1] > 1:
        c.append(-(-c[-1] // F))
    return c


# ----------------------------------------------------------------------------- authenticated reads
class Auth:
    """Objects through `src` (the store, or a proof), each checked against the hash it is reached by;
    with `record`, every object read is kept: that record is the proof."""

    def __init__(self, src, record: bool = False):
        self.src = src
        self.read: Optional[Dict[bytes, bytes]] = {} if record else None

    def _get(self, h: bytes) -> bytes:
        x = self.src.get(h)
        if x is None:
            raise ProofError("the proof lacks object 0x" + h.hex()[:16])
        if self.read is not None:
            self.read.setdefault(h, x)
        return x

    def node(self, h: bytes) -> List[Item]:
        x = self._get(h)
        if not x or x[0] != 1 or K(x) != h:
            raise ProofError("not the node its hash names")
        return dec_node(x)[1]

    def leaf(self, h: bytes) -> bytes:
        x = self._get(h)
        if leaf_hash(x) != h:
            raise ProofError("not the leaf its hash names")
        return dec_leaf(x)


class Old:
    """The input tree as the update reads it: by position (descending with lengths) or by index
    (the shape follows from the leaf count)."""

    def __init__(self, auth: Auth, root: bytes, n: int, m0: int, F: int):
        self.a, self.root, self.n, self.m0, self.F = auth, root, n, m0, F
        self.counts = level_counts(m0, F)
        self.L = len(self.counts) - 1
        self._kids: Dict[Tuple[int, int], List[Item]] = {}

    def kids(self, level: int, g: int) -> List[Item]:
        """Children of the node at (level, g), read through its ancestors."""
        key = (level, g)
        k = self._kids.get(key)
        if k is None:
            if level == self.L:
                k = self.a.node(self.root)
            else:
                pk = self.kids(level + 1, g // self.F)
                k = self.a.node(pk[g % self.F][0])
            self._kids[key] = k
        return k

    def item(self, level: int, idx: int) -> Item:
        """(hash, length) of item idx of a level (the root at the top)."""
        if level == self.L:
            return self.root, self.n
        return self.kids(level + 1, idx // self.F)[idx % self.F]

    def locate(self, x: int) -> Tuple[int, int, int, bytes]:
        """(leaf index, start, end, hash) of the leaf holding position x."""
        if self.L == 0:
            return 0, 0, self.n, self.root
        level, g, start = self.L, 0, 0
        while True:
            kids = self.kids(level, g)
            for j, (h, ln) in enumerate(kids):
                if x < start + ln or j == len(kids) - 1:
                    break
                start += ln
            idx = g * self.F + j
            if level == 1:
                return idx, start, start + ln, h
            level, g = level - 1, idx


# ----------------------------------------------------------------------------- the update
def update(src, root: bytes, n: int, m0: int, F: int, B: Optional[int], pieces: Sequence, record: bool = False):
    """Run the canonical update of the input (root, n, m0) to the concatenation of `pieces` (Ref
    ranges of the input, literals). Returns (root, n, m0, objects written, record).

    Like gl1-seq's splice engine, the update keeps every level as segments, explicit items and runs
    of old items, and never reads what it reuses whole: a run of old leaves is found from the two
    leaves at its ends, and a run of old items at one level becomes a run of old nodes at the next
    when its new and old positions agree modulo F (the grouping is by index); items at the edges of
    a run, and every item of a run whose position moved by a non-multiple of F, are read from
    their parent nodes. What it reads is what an index-balanced tree forces it to read."""
    auth = Auth(src, record)
    old = Old(auth, root, n, m0, F)
    ch = FixedChunker(B) if B else CDCChunker()
    segs: List[tuple] = []              # ("run", level, i, j, length) | ("item", hash, length)
    written: Dict[bytes, bytes] = {}
    out_pos = 0
    total = sum(len(p) for p in pieces)

    def flush():
        for codes in ch.take():
            x = enc_leaf(codes)
            h = leaf_hash(x)
            written[h] = x
            segs.append(("item", h, len(codes)))

    for k, pc in enumerate(pieces):
        final = k == len(pieces) - 1
        if isinstance(pc, Lit):
            ch.feed(pc.codes)
            flush()
            out_pos += len(pc.codes)
            continue
        x, b = pc.start, pc.end
        while x < b:
            if ch.pending == 0:
                # where leaves start: by arithmetic for fixed chunks, at 0, or read along a path
                if x == 0:
                    i, s = 0, 0
                elif B:
                    i, s = x // B, (x // B) * B
                else:
                    i, s, _, _ = old.locate(x)
                if s == x and (B is None or (out_pos + (x - pc.start)) % B == 0):
                    # whole old leaves inside the piece are reused: a content-defined leaf is cut by
                    # its own content (Lmin >= k), a fixed one by its offset; the input's last leaf
                    # was cut by the input's end, so it is reused only as the result's last leaf
                    if b == n:
                        jl, sl, el = m0 - 1, None, n
                    elif B:
                        jl = (b - 1) // B
                        sl, el = jl * B, min(jl * B + B, n)
                    else:
                        jl, sl, el, _ = old.locate(b - 1)
                    if el <= b:
                        last, end = jl, el
                    else:
                        last, end = jl - 1, sl
                    if last == m0 - 1 and not (final and b == n and out_pos + (b - pc.start) == total):
                        last, end = last - 1, ((m0 - 1) * B if B else old.locate(n - 1)[1])
                    if last >= i and end > x:
                        segs.append(("run", 0, i, last + 1, end - x))
                        x = end
                        continue
            i, s, e, h = old.locate(x)
            codes = auth.leaf(h)
            stop = min(b, e)
            ch.feed(codes[x - s:stop - s])
            flush()
            x = stop
        out_pos += len(pc)
    ch.finish()
    flush()
    if not segs:
        x = enc_leaf(b"")
        return leaf_hash(x), 0, 1, {leaf_hash(x): x}, auth.read
    m_new = sum(1 if g[0] == "item" else g[3] - g[2] for g in segs)
    counts_old = old.counts

    def materialize(level: int, i: int, j: int) -> List[Item]:
        return [old.item(level, t) for t in range(i, j)]

    level = 0
    while True:
        count = sum(1 if g[0] == "item" else g[3] - g[2] for g in segs)
        if count == 1:
            g = segs[0]
            top = g[1] if g[0] == "item" else old.item(g[1], g[2])[0]
            return top, total, m_new, written, auth.read
        nxt: List[tuple] = []
        group: List[Item] = []
        pos = 0                         # new index of the next item at this level

        def push(it: Item):
            nonlocal pos
            group.append(it)
            pos += 1
            if len(group) == F:
                close()

        def close():
            x = enc_node(level + 1, group)
            h = K(x)
            written[h] = x
            nxt.append(("item", h, sum(ln for _, ln in group)))
            group.clear()

        for g in segs:
            if g[0] == "item":
                push((g[1], g[2]))
                continue
            _, lv, i, j, length = g
            # fill the open group from the run's head
            if pos % F:
                take = min(F - pos % F, j - i)
                for it in materialize(lv, i, i + take):
                    push(it)
                    length -= it[1]
                i += take
                if i == j:
                    continue
            if i % F == 0 and lv < len(counts_old):
                q = (j - i) // F                     # whole old groups, all full
                full_end = i + q * F
                last_old = counts_old[lv]
                tail_is_old_last = j == last_old and last_old % F and full_end < j
                if tail_is_old_last and g is segs[-1]:
                    full_end, q = j, q + 1          # the old last (partial) group, still last
                if q:
                    span = length
                    tail = materialize(lv, full_end, j) if full_end < j else []
                    span -= sum(ln for _, ln in tail)
                    nxt.append(("run", lv + 1, i // F, i // F + q, span))
                    pos += full_end - i
                    for it in tail:
                        push(it)
                    continue
            for it in materialize(lv, i, j):
                push(it)
        if group:
            close()
        segs = nxt
        level += 1


def range_proof(src, root: bytes, n: int, m0: int, F: int, a: int, b: int) -> Dict[bytes, bytes]:
    """Objects that authenticate symbols [a, b): the paths to the leaves holding them, and the leaves."""
    auth = Auth(src, True)
    old = Old(auth, root, n, m0, F)
    x = a
    while x < b:
        i, s, e, h = old.locate(x)
        auth.leaf(h)
        x = e
    return auth.read
