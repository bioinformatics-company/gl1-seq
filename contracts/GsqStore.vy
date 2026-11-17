# pragma version ~=0.4.3
"""
@title  gl1-seq v3 verified content-addressed store and registry
@notice Objects (sequence leaves, record pages, internal nodes) are accepted only if they are
        canonical and can belong to a canonical tree; validity propagates bottom-up, so
        `register` / `register_rtree` need O(1) work and every registered id is guaranteed to be
        the canonical commitment of its content. Bytes live in data contracts (code = preimage
        behind a 12-byte loader), the cheapest immutable storage the EVM offers (200 gas/byte).
        No precompiles are used. Version control (commits, refs) lives in GsqHistory.
"""

interface Codec:
    def check_leaf(leaf: Bytes[16389]) -> (uint256, uint256, bool, bool): view
    def check_node(node: Bytes[2563]) -> (uint256, uint256, uint256, bool, bool): view
    def check_page(page: Bytes[12418]) -> (uint256, uint256, bool, bool): view
    def page_record(page: Bytes[12418], j: uint256) -> Bytes[12418]: view
    def leaf_symbol(leaf: Bytes[16389], i: uint256) -> uint256: view
    def leaf_codes(leaf: Bytes[16389], start: uint256, count: uint256) -> DynArray[uint256, 512]: view
    def seq_id(profile: uint256, n: uint256, top: bytes32) -> bytes32: view
    def rtree_id(kind: uint256, count: uint256, top: bytes32) -> bytes32: view

MAXLEAF: constant(uint256) = 16389
MAXNODE: constant(uint256) = 2563
MAXPAGE: constant(uint256) = 12418
MAXDEPTH: constant(uint256) = 24
MAXBATCH: constant(uint256) = 64           # leaves or pages per call (memory is sized for the max)
MAXNODES: constant(uint256) = 256
MAXWORDS: constant(uint256) = 512
G_MAX: constant(uint256) = 64
FAM_REC: constant(uint8) = 16

struct Obj:
    addr: address       # data contract holding the preimage
    length: uint64      # symbols (sequence trees) or records (record trees)
    level: uint8        # 0 = leaf / page
    family: uint8       # 1 nuc, 2 aa, 3 byte, 16 records
    vlast: bool         # can end a level (rightmost position)
    vnon: bool          # can stand anywhere else

struct Keys:            # record objects only: sort-key range and strict ascending order
    first: bytes32
    last: bytes32
    sorted: bool

struct Seq:
    profile: uint8
    n: uint64
    top: bytes32
    registrant: address

struct RTree:
    kind: uint8
    count: uint64
    top: bytes32
    registrant: address

# Storage is packed by hand (Vyper gives every struct member its own slot):
#   obj word = addr (bits 0-159) | length (160-223) | level (224-231) | family (232-239)
#              | vlast (bit 240) | vnon (bit 241) | sorted (bit 242)
#   sequence / record tree = [top, registrant (0-159) | n or count (160-223) | profile or kind (224-231)]
codec: public(Codec)
obj: HashMap[bytes32, uint256]
kfirst: HashMap[bytes32, bytes32]
klast: HashMap[bytes32, bytes32]
seq_top: HashMap[bytes32, bytes32]
seq_meta: HashMap[bytes32, uint256]
rt_top: HashMap[bytes32, bytes32]
rt_meta: HashMap[bytes32, uint256]
stored_bytes: public(uint256)
object_count: public(uint256)

event Stored:
    h: indexed(bytes32)
    level: uint8
    family: uint8
    length: uint64
    size: uint256

event Registered:
    sid: indexed(bytes32)
    profile: uint8
    n: uint64
    top: bytes32
    registrant: indexed(address)

event RegisteredRTree:
    rid: indexed(bytes32)
    kind: uint8
    count: uint64
    top: bytes32
    registrant: indexed(address)


@deploy
def __init__(codec: address):
    self.codec = Codec(codec)


@internal
@view
def _o(h: bytes32) -> Obj:
    w: uint256 = self.obj[h]
    return Obj(addr=convert(convert(w & (2**160 - 1), uint160), address), length=convert((w >> 160) & (2**64 - 1), uint64),
               level=convert((w >> 224) & 255, uint8), family=convert((w >> 232) & 255, uint8),
               vlast=(w >> 240) & 1 == 1, vnon=(w >> 241) & 1 == 1)


@internal
@view
def _addr(h: bytes32) -> address:
    return convert(convert(self.obj[h] & (2**160 - 1), uint160), address)


@internal
@view
def _sorted(h: bytes32) -> bool:
    return (self.obj[h] >> 242) & 1 == 1


@external
@view
def objects(h: bytes32) -> Obj:
    return self._o(h)


@external
@view
def keys(h: bytes32) -> Keys:
    return Keys(first=self.kfirst[h], last=self.klast[h], sorted=self._sorted(h))


@internal
@view
def _seqv(sid: bytes32) -> Seq:
    w: uint256 = self.seq_meta[sid]
    return Seq(profile=convert((w >> 224) & 255, uint8), n=convert((w >> 160) & (2**64 - 1), uint64),
               top=self.seq_top[sid], registrant=convert(convert(w & (2**160 - 1), uint160), address))


@internal
@view
def _rtv(rid: bytes32) -> RTree:
    w: uint256 = self.rt_meta[rid]
    return RTree(kind=convert((w >> 224) & 255, uint8), count=convert((w >> 160) & (2**64 - 1), uint64),
                 top=self.rt_top[rid], registrant=convert(convert(w & (2**160 - 1), uint160), address))


@external
@view
def sequences(sid: bytes32) -> Seq:
    return self._seqv(sid)


@external
@view
def rtrees(rid: bytes32) -> RTree:
    return self._rtv(rid)


@internal
def _store(data: Bytes[MAXLEAF]) -> address:
    # runtime = PUSH2 n, DUP1, PUSH1 12, PUSH1 0, CODECOPY, PUSH1 0, RETURN || data
    # (a call returns the preimage); init code returns that runtime the same way.
    n: uint256 = len(data)
    rt: Bytes[16401] = concat(x"61", slice(convert(n, bytes32), 30, 2), x"80600c6000396000f3", data)
    initcode: Bytes[16413] = concat(x"61", slice(convert(n + 12, bytes32), 30, 2), x"80600c6000396000f3", rt)
    return raw_create(initcode)


@internal
@view
def _load(a: address) -> Bytes[MAXLEAF]:
    return raw_call(a, b"", max_outsize=MAXLEAF, is_static_call=True)


@internal
@view
def _load_node(a: address) -> Bytes[MAXNODE]:
    return raw_call(a, b"", max_outsize=MAXNODE, is_static_call=True)


@internal
@view
def _load_page(a: address) -> Bytes[MAXPAGE]:
    return raw_call(a, b"", max_outsize=MAXPAGE, is_static_call=True)


@internal
def _record(h: bytes32, data_len: uint256, a: address, length: uint256, level: uint256, fam: uint8,
            vl: bool, vn: bool, srt: bool):
    w: uint256 = convert(convert(a, uint160), uint256) | (length << 160) | (level << 224) | (convert(fam, uint256) << 232)
    if vl:
        w |= 1 << 240
    if vn:
        w |= 1 << 241
    if srt:
        w |= 1 << 242
    self.obj[h] = w
    self.stored_bytes += data_len
    self.object_count += 1
    log Stored(h=h, level=convert(level, uint8), family=fam, length=convert(length, uint64), size=data_len)


@internal
def _put_leaf(leaf: Bytes[MAXLEAF]) -> bytes32:
    h: bytes32 = keccak256(concat(b"\x00", leaf))
    if self.obj[h] != 0:
        return h
    fam: uint256 = 0
    L: uint256 = 0
    vl: bool = False
    vn: bool = False
    fam, L, vl, vn = staticcall self.codec.check_leaf(leaf)
    assert vl, "leaf violates segmentation rule"
    self._record(h, len(leaf), self._store(leaf), L, 0, convert(fam, uint8), vl, vn, False)
    return h


@internal
@pure
def _key_at(p: Bytes[12450], pos: uint256, ln: uint256) -> bytes32:
    # first 32 bytes of the record at pos (length ln), right-padded with zeros
    k: uint256 = extract32(p, pos, output_type=uint256)
    if ln < 32:
        k = (k >> (256 - 8 * ln)) << (256 - 8 * ln) if ln > 0 else 0
    return convert(k, bytes32)


@internal
def _put_page(page: Bytes[MAXPAGE]) -> bytes32:
    h: bytes32 = keccak256(concat(b"\x00", page))
    if self.obj[h] != 0:
        return h
    m: uint256 = 0
    tot: uint256 = 0
    vl: bool = False
    vn: bool = False
    m, tot, vl, vn = staticcall self.codec.check_page(page)
    assert vl, "page violates cut rule"
    # sort keys (first 32 bytes of each record, right-padded) for sorted record kinds
    p: Bytes[12450] = concat(page, empty(bytes32))
    pos: uint256 = 3
    first: bytes32 = empty(bytes32)
    prev: bytes32 = empty(bytes32)
    srt: bool = True
    for j: uint256 in range(64):
        if j >= m:
            break
        ln: uint256 = extract32(p, pos, output_type=uint256) >> 240
        k: bytes32 = self._key_at(p, pos + 2, ln)
        if j == 0:
            first = k
        elif convert(k, uint256) <= convert(prev, uint256):
            srt = False
        prev = k
        pos = pos + 2 + ln
    self.kfirst[h] = first
    self.klast[h] = prev
    self._record(h, len(page), self._store(page), m, 0, FAM_REC, vl, vn, srt and m > 0)
    return h


@internal
def _put_node(node: Bytes[MAXNODE]) -> bytes32:
    h: bytes32 = keccak256(node)
    if self.obj[h] != 0:
        return h
    level: uint256 = 0
    m: uint256 = 0
    total: uint256 = 0
    gl: bool = False
    gn: bool = False
    level, m, total, gl, gn = staticcall self.codec.check_node(node)
    fam: uint8 = 0
    inner_ok: bool = True
    last_ok: bool = False
    srt: bool = True
    first: bytes32 = empty(bytes32)
    prev: bytes32 = empty(bytes32)
    for j: uint256 in range(G_MAX):
        if j >= m:
            break
        ch: bytes32 = extract32(node, 11 + 40 * j)
        ln: uint256 = extract32(node, 3 + 40 * j, output_type=uint256) >> 192
        o: Obj = self._o(ch)
        assert o.addr != empty(address), "child not stored"
        assert convert(o.level, uint256) + 1 == level, "child level"
        assert convert(o.length, uint256) == ln, "child length"
        if j == 0:
            fam = o.family
        else:
            assert o.family == fam, "mixed families"
        if j + 1 < m:
            inner_ok = inner_ok and o.vnon
        else:
            last_ok = o.vlast
        if fam == FAM_REC:
            kf: bytes32 = self.kfirst[ch]
            if j == 0:
                first = kf
            elif convert(kf, uint256) <= convert(prev, uint256):
                srt = False
            srt = srt and self._sorted(ch)
            prev = self.klast[ch]
    assert inner_ok, "inner child cannot be non-final"
    vl: bool = gl and last_ok
    vn: bool = gn and inner_ok and last_ok and self._vnon_last(node, m)
    assert vl, "node violates grouping rule"
    if fam == FAM_REC:
        self.kfirst[h] = first
        self.klast[h] = prev
    self._record(h, len(node), self._store(node), total, level, fam, vl, vn, fam == FAM_REC and srt)
    return h


@internal
@view
def _vnon_last(node: Bytes[MAXNODE], m: uint256) -> bool:
    # a node can stand in a non-final position only if its last child can too
    return (self.obj[extract32(node, 11 + 40 * (m - 1))] >> 241) & 1 == 1


@external
def put_leaf(leaf: Bytes[MAXLEAF]) -> bytes32:
    return self._put_leaf(leaf)


@external
def put_leaves(leaves: DynArray[Bytes[MAXLEAF], MAXBATCH]) -> uint256:
    for x: Bytes[MAXLEAF] in leaves:
        self._put_leaf(x)
    return len(leaves)


@external
def put_page(page: Bytes[MAXPAGE]) -> bytes32:
    return self._put_page(page)


@external
def put_pages(pages: DynArray[Bytes[MAXPAGE], MAXBATCH]) -> uint256:
    for x: Bytes[MAXPAGE] in pages:
        self._put_page(x)
    return len(pages)


@external
def put_node(node: Bytes[MAXNODE]) -> bytes32:
    return self._put_node(node)


@external
def put_nodes(nodes: DynArray[Bytes[MAXNODE], MAXNODES]) -> uint256:
    # bottom-up order: children before parents
    for x: Bytes[MAXNODE] in nodes:
        self._put_node(x)
    return len(nodes)


@internal
@pure
def _family_of(profile: uint256) -> uint8:
    if profile == 1 or profile == 2:
        return 1
    if profile == 3:
        return 2
    if profile == 4:
        return 3
    raise "unknown profile"


@internal
@view
def _top_ok(top: bytes32) -> Obj:
    o: Obj = self._o(top)
    assert o.addr != empty(address), "top not stored"
    assert o.vlast, "top cannot end a tree"
    if o.level > 0:
        assert convert(slice(o.addr.code, 14, 1), uint256) >= 2, "top node needs >= 2 children"
    return o


@external
def register(profile: uint256, top: bytes32) -> bytes32:
    """
    @notice Register the canonical sequence whose tree top is `top`. All objects must be
            stored; validity was checked on write, so this is O(1).
    """
    o: Obj = self._top_ok(top)
    assert o.family == self._family_of(profile), "profile/family mismatch"
    sid: bytes32 = staticcall self.codec.seq_id(profile, convert(o.length, uint256), top)
    if self.seq_top[sid] == empty(bytes32):
        self.seq_top[sid] = top
        self.seq_meta[sid] = convert(convert(msg.sender, uint160), uint256) | (convert(o.length, uint256) << 160) | (profile << 224)
        log Registered(sid=sid, profile=convert(profile, uint8), n=o.length, top=top, registrant=msg.sender)
    return sid


@external
def register_rtree(kind: uint256, top: bytes32) -> bytes32:
    """
    @notice Register a record tree (assembly, map, set, mask, delta, list). Sorted kinds
            (map, set, delta) must hold strictly ascending sort keys, checked on write; a
            mask is a leaf-aligned layer (record j belongs to leaf j of its sequence).
    """
    assert kind >= 1 and kind <= 6, "unknown kind"
    o: Obj = self._top_ok(top)
    assert o.family == FAM_REC, "not a record tree"
    if kind == 2 or kind == 3 or kind == 5:
        assert self._sorted(top) or o.length == 0, "records not strictly ascending"
    rid: bytes32 = staticcall self.codec.rtree_id(kind, convert(o.length, uint256), top)
    if self.rt_top[rid] == empty(bytes32):
        self.rt_top[rid] = top
        self.rt_meta[rid] = convert(convert(msg.sender, uint160), uint256) | (convert(o.length, uint256) << 160) | (kind << 224)
        log RegisteredRTree(rid=rid, kind=convert(kind, uint8), count=o.length, top=top, registrant=msg.sender)
    return rid


@external
@view
def exists(id: bytes32) -> bool:
    return self.seq_top[id] != empty(bytes32) or self.rt_top[id] != empty(bytes32)


@external
@view
def get_object(h: bytes32) -> Bytes[MAXLEAF]:
    a: address = self._addr(h)
    assert a != empty(address), "unknown object"
    return self._load(a)


@internal
@view
def _descend(top: bytes32, n: uint256, pos: uint256) -> (bytes32, uint256):
    assert pos < n, "position out of range"
    h: bytes32 = top
    off: uint256 = 0
    for d: uint256 in range(MAXDEPTH):
        w: uint256 = self.obj[h]
        if (w >> 224) & 255 == 0:
            break
        node: Bytes[MAXNODE] = self._load_node(convert(convert(w & (2**160 - 1), uint160), address))
        m: uint256 = convert(slice(node, 2, 1), uint256)
        for j: uint256 in range(G_MAX):
            if j >= m:
                break
            ln: uint256 = extract32(node, 3 + 40 * j, output_type=uint256) >> 192
            if pos < off + ln:
                h = extract32(node, 11 + 40 * j)
                break
            off += ln
    return h, off


@internal
@view
def _seq(sid: bytes32) -> Seq:
    s: Seq = self._seqv(sid)
    assert s.top != empty(bytes32), "unknown sequence"
    return s


@external
@view
def symbol_at(sid: bytes32, pos: uint256) -> uint256:
    s: Seq = self._seq(sid)
    h: bytes32 = empty(bytes32)
    off: uint256 = 0
    h, off = self._descend(s.top, convert(s.n, uint256), pos)
    return staticcall self.codec.leaf_symbol(self._load(self._addr(h)), pos - off)


@external
@view
def leaf_at(sid: bytes32, pos: uint256) -> (bytes32, uint256, Bytes[MAXLEAF]):
    """@return (leaf_hash, leaf_offset, canonical_leaf_bytes) for the leaf holding `pos`."""
    s: Seq = self._seq(sid)
    h: bytes32 = empty(bytes32)
    off: uint256 = 0
    h, off = self._descend(s.top, convert(s.n, uint256), pos)
    return h, off, self._load(self._addr(h))


@external
@view
def read(sid: bytes32, start: uint256, count: uint256) -> DynArray[uint256, MAXWORDS]:
    """
    @notice Symbol codes [start, start+count), count <= 16384, packed 32 per word (one byte per
            code, first code in the most significant byte).
    """
    s: Seq = self._seq(sid)
    n: uint256 = convert(s.n, uint256)
    assert count <= 32 * MAXWORDS and start + count <= n, "range"
    out: DynArray[uint256, MAXWORDS] = []
    acc: uint256 = 0
    k: uint256 = 0
    pos: uint256 = start
    end: uint256 = start + count
    for _l: uint256 in range(MAXDEPTH * 64):
        if pos >= end:
            break
        h: bytes32 = empty(bytes32)
        off: uint256 = 0
        h, off = self._descend(s.top, n, pos)
        o: Obj = self._o(h)
        take: uint256 = min(end, off + convert(o.length, uint256)) - pos
        words: DynArray[uint256, MAXWORDS] = staticcall self.codec.leaf_codes(self._load(o.addr), pos - off, take)
        left: uint256 = take
        for w: uint256 in words:
            c: uint256 = min(left, 32)
            if k == 0:
                acc = w
            else:
                acc = acc | (w >> (8 * k))
            if k + c >= 32:
                out.append(acc)
                spill: uint256 = k + c - 32
                acc = (w << (8 * (c - spill))) if spill > 0 else 0
                k = spill
            else:
                k = k + c
            left -= c
        pos += take
    if k > 0:
        out.append(acc)
    return out


@internal
@view
def _rtree(rid: bytes32) -> RTree:
    r: RTree = self._rtv(rid)
    assert r.top != empty(bytes32), "unknown record tree"
    return r


@external
@view
def record_at(rid: bytes32, index: uint256) -> Bytes[MAXPAGE]:
    r: RTree = self._rtree(rid)
    h: bytes32 = empty(bytes32)
    off: uint256 = 0
    h, off = self._descend(r.top, convert(r.count, uint256), index)
    return staticcall self.codec.page_record(self._load_page(self._addr(h)), index - off)


@external
@view
def page_at(rid: bytes32, index: uint256) -> (Bytes[MAXPAGE], uint256):
    """
    @notice The verified page holding record `index` of a record tree, and the index of the page's
            first record: callers that walk consecutive records read each page once.
    """
    r: RTree = self._rtree(rid)
    h: bytes32 = empty(bytes32)
    off: uint256 = 0
    h, off = self._descend(r.top, convert(r.count, uint256), index)
    return self._load_page(self._addr(h)), off


@external
@view
def lookup(rid: bytes32, key: bytes32) -> (bool, uint256):
    """
    @notice Sorted kinds: binary search by sort key. Returns (found, index); when absent, index
            is where the key would be inserted.
    """
    r: RTree = self._rtree(rid)
    assert r.kind == 2 or r.kind == 3 or r.kind == 5, "not a sorted kind"
    lo: uint256 = 0
    hi: uint256 = convert(r.count, uint256)
    for _s: uint256 in range(64):
        if lo >= hi:
            break
        mid: uint256 = (lo + hi) // 2
        h: bytes32 = empty(bytes32)
        off: uint256 = 0
        h, off = self._descend(r.top, convert(r.count, uint256), mid)
        rec: Bytes[MAXPAGE] = staticcall self.codec.page_record(self._load_page(self._addr(h)), mid - off)
        p: Bytes[12450] = concat(rec, empty(bytes32))
        k: bytes32 = self._key_at(p, 0, len(rec))
        if convert(k, uint256) < convert(key, uint256):
            lo = mid + 1
        elif k == key:
            return True, mid
        else:
            hi = mid
    return False, lo
