# pragma version ~=0.4.3
"""
@title  gl1-seq v3 derivation semantics on chain (range evaluation)
@notice For a derivation op (SLICE, CONCAT, REVCOMP, TRANSLATE, APPLY, CONVERT) over inputs held
        in GsqStore, checks that a candidate output leaf, or a window of it, equals op(inputs) on
        exactly that range, reading only the input symbols (and delta records) the range depends
        on. The window check ends a dispute of the one-path fraud-proof game (the challenger names
        the symbols that differ); the whole-leaf check is the inner loop of direct attestation.
        Mirrors gl1seq/dispute.py (range_codes, claimed_length) symbol for symbol.
"""

interface Codec:
    def leaf_codes(leaf: Bytes[16389], start: uint256, count: uint256) -> DynArray[uint256, 512]: view
    def check_leaf(leaf: Bytes[16389]) -> (uint256, uint256, bool, bool): view

interface Store:
    def sequences(arg0: bytes32) -> Seq: view
    def rtrees(arg0: bytes32) -> RTree: view
    def read(sid: bytes32, start: uint256, count: uint256) -> DynArray[uint256, 512]: view
    def record_at(rid: bytes32, index: uint256) -> Bytes[12418]: view
    def page_at(rid: bytes32, index: uint256) -> (Bytes[12418], uint256): view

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

struct DRec:            # a parsed delta record
    pos: uint256
    dl: uint256
    shift: int256
    nins: uint256
    tag: uint256        # 0..127 raw codes, 128 canonical leaf, 129 by-reference sequence
    poff: uint256       # payload offset
    ref: bytes32        # by-reference sequence id
    ok: bool

OP_SLICE: constant(uint256) = 1
OP_CONCAT: constant(uint256) = 2
OP_REVCOMP: constant(uint256) = 3
OP_TRANSLATE: constant(uint256) = 4
OP_APPLY: constant(uint256) = 5
OP_CONVERT: constant(uint256) = 6
KIND_DELTA: constant(uint8) = 5
MAXLEAF: constant(uint256) = 16389
MAXIN: constant(uint256) = 8
X_AA: constant(uint256) = 26
STOP_AA: constant(uint256) = 27
# NCBI genetic code 1 (and 11), codon index 16*i1 + 4*i2 + i3 in TCAG order, one aa code per byte
TAB0: constant(uint256) = 2270467766994762937519669637924526322149655277700073692040468649735590186767
TAB1: constant(uint256) = 3632693077511875622477557980910416130069043523177988084390432545269254325766
IDX: constant(uint256) = 792            # 2-bit TCAG index of nucleotide bit c at bits 2c..2c+1
L8: constant(uint256) = max_value(uint256) // 255
M8: constant(uint256) = (max_value(uint256) // 65535) * 255
M16: constant(uint256) = (max_value(uint256) // (2**32 - 1)) * 65535
M32: constant(uint256) = (max_value(uint256) // (2**64 - 1)) * (2**32 - 1)
M64: constant(uint256) = (max_value(uint256) // (2**128 - 1)) * (2**64 - 1)
TWO63: constant(uint256) = 2**63

codec: public(Codec)
store: public(Store)


@deploy
def __init__(codec: address, store: address):
    self.codec = Codec(codec)
    self.store = Store(store)


# ----------------------------------------------------------------------------- helpers
@internal
@view
def _seq(sid: bytes32) -> Seq:
    s: Seq = staticcall self.store.sequences(sid)
    assert s.top != empty(bytes32), "unknown input"
    return s


@internal
@pure
def _same(a: DynArray[uint256, 512], b: DynArray[uint256, 512]) -> bool:
    if len(a) != len(b):
        return False
    for i: uint256 in range(512):
        if i >= len(a):
            break
        if a[i] != b[i]:
            return False
    return True


@internal
@view
def _out(leaf: Bytes[MAXLEAF], rel: uint256, cnt: uint256) -> DynArray[uint256, 512]:
    return staticcall self.codec.leaf_codes(leaf, rel, cnt)


@internal
@pure
def _bswap(x0: uint256) -> uint256:
    x: uint256 = x0
    x = ((x & M8) << 8) | ((x >> 8) & M8)
    x = ((x & M16) << 16) | ((x >> 16) & M16)
    x = ((x & M32) << 32) | ((x >> 32) & M32)
    x = ((x & M64) << 64) | ((x >> 64) & M64)
    return (x << 128) | (x >> 128)


@internal
@pure
def _comp(w: uint256) -> uint256:
    # nucleotide complement on every byte (codes 0..15): A<->T (bit0<->bit3), C<->G (bit1<->bit2)
    return ((w & L8) << 3) | ((w & (L8 * 8)) >> 3) | ((w & (L8 * 2)) << 1) | ((w & (L8 * 4)) >> 1)


@internal
@pure
def _revcomp_words(a: DynArray[uint256, 512], L: uint256) -> DynArray[uint256, 512]:
    W: uint256 = len(a)
    pad: uint256 = 32 * W - L
    out: DynArray[uint256, 512] = []
    for q: uint256 in range(512):
        if q >= W:
            break
        w: uint256 = self._bswap(self._comp(a[W - 1 - q]))
        if pad == 0:
            out.append(w)
        else:
            nxt: uint256 = 0
            if q + 1 < W:
                nxt = self._bswap(self._comp(a[W - 2 - q]))
            out.append((w << (8 * pad)) | (nxt >> (256 - 8 * pad)))
    return out


@internal
@pure
def _codon(c1: uint256, c2: uint256, c3: uint256) -> uint256:
    """IUPAC-aware translation: the unique residue all expansions share, else X; gaps give X."""
    if c1 == 0 or c2 == 0 or c3 == 0 or c1 > 15 or c2 > 15 or c3 > 15:
        return X_AA
    if c1 & (c1 - 1) == 0 and c2 & (c2 - 1) == 0 and c3 & (c3 - 1) == 0:
        # unambiguous codon: one table lookup
        ix0: uint256 = 16 * ((IDX >> (2 * c1)) & 3) + 4 * ((IDX >> (2 * c2)) & 3) + ((IDX >> (2 * c3)) & 3)
        if ix0 < 32:
            return (TAB0 >> (248 - 8 * ix0)) & 255
        return (TAB1 >> (248 - 8 * (ix0 - 32))) & 255
    aa: uint256 = 99
    for b1: uint256 in range(4):
        if (c1 >> b1) & 1 == 0:
            continue
        for b2: uint256 in range(4):
            if (c2 >> b2) & 1 == 0:
                continue
            for b3: uint256 in range(4):
                if (c3 >> b3) & 1 == 0:
                    continue
                ix: uint256 = 16 * ((IDX >> (2 << b1)) & 3) + 4 * ((IDX >> (2 << b2)) & 3) + ((IDX >> (2 << b3)) & 3)
                a: uint256 = 0
                if ix < 32:
                    a = (TAB0 >> (248 - 8 * ix)) & 255
                else:
                    a = (TAB1 >> (248 - 8 * (ix - 32))) & 255
                if aa == 99:
                    aa = a
                elif aa != a:
                    return X_AA
    return aa


@internal
@pure
def _tag_lo(profile: uint256) -> uint256:
    """First leaf tag of a profile's family (nuc 1..2, aa 3, byte 4); 0 for an unknown profile."""
    if profile == 1 or profile == 2:
        return 1
    if profile == 3 or profile == 4:
        return profile
    return 0


@internal
@pure
def _codes_ok(rec: Bytes[12418], poff: uint256, cnt: uint256, tag_lo: uint256) -> bool:
    """Raw inserted codes belong to the family's alphabet (nuc 0..15, aa 0..27, byte 33..126)."""
    for i: uint256 in range(127):
        if i >= cnt:
            break
        c: uint256 = convert(slice(rec, poff + i, 1), uint256)
        if tag_lo == 1 and c > 15:
            return False
        if tag_lo == 3 and c > 27:
            return False
        if tag_lo == 4 and (c < 33 or c > 126):
            return False
    return True


@internal
@pure
def _byte(words: DynArray[uint256, 512], i: uint256) -> uint256:
    return (words[i // 32] >> (248 - 8 * (i % 32))) & 255


@internal
@pure
def _uvarint(p: Bytes[12450], i0: uint256, n: uint256) -> (uint256, uint256, bool):
    # minimal unsigned LEB128, at most 10 bytes and 64 bits
    v: uint256 = 0
    i: uint256 = i0
    for k: uint256 in range(10):
        if i >= n:
            return 0, i, False
        c: uint256 = extract32(p, i, output_type=uint256) >> 248
        v = v | ((c & 127) << (7 * k))
        i += 1
        if c < 128:
            if k > 0 and c == 0:
                return 0, i, False
            return v, i, v < 2**64
    return 0, i, False


@internal
@view
def _parse(rec: Bytes[12418]) -> DRec:
    """record = pos:u40 | uvarint(dellen) | zvarint(shift_before) | tag:u8 | payload"""
    p: Bytes[12450] = concat(rec, empty(bytes32))
    n: uint256 = len(rec)
    r: DRec = empty(DRec)
    if n < 8:
        return r
    r.pos = extract32(p, 0, output_type=uint256) >> 216
    good: bool = False
    i: uint256 = 5
    r.dl, i, good = self._uvarint(p, i, n)
    if not good:
        return r
    z: uint256 = 0
    z, i, good = self._uvarint(p, i, n)
    if not good or i >= n:
        return r
    if z & 1 == 0:
        r.shift = convert(z >> 1, int256)
    else:
        r.shift = -convert((z + 1) >> 1, int256)
    r.tag = extract32(p, i, output_type=uint256) >> 248
    r.poff = i + 1
    body: uint256 = n - r.poff
    if r.tag <= 127:
        r.nins = r.tag
        r.ok = body == r.tag
    elif r.tag == 128:
        if body >= 5:
            r.nins = extract32(p, r.poff + 1, output_type=uint256) >> 224
            r.ok = r.nins > 127 and r.nins <= 4000
    elif r.tag == 129 and body == 32:
        r.ref = extract32(p, r.poff)
        s: Seq = staticcall self.store.sequences(r.ref)
        r.nins = convert(s.n, uint256)
        r.ok = s.top != empty(bytes32) and r.nins > 4000
    return r


@internal
@view
def _ins_words(rec: Bytes[12418], r: DRec, a: uint256, cnt: uint256, family_tag_lo: uint256,
               family_tag_hi: uint256) -> (bool, DynArray[uint256, 512]):
    """Codes [a, a+cnt) of a record's insertion. A leaf payload must be a canonical leaf of the
    base's family (checked with the codec; a non-canonical payload makes the delta invalid)."""
    if r.tag <= 127:
        p: Bytes[12450] = concat(rec, empty(bytes32))
        out: DynArray[uint256, 512] = []
        for w: uint256 in range(4):
            if 32 * w >= cnt:
                break
            v: uint256 = extract32(p, r.poff + a + 32 * w, output_type=uint256)
            rest: uint256 = cnt - 32 * w
            if rest < 32:
                v = (v >> (256 - 8 * rest)) << (256 - 8 * rest)
            out.append(v)
        return True, out
    if r.tag == 129:
        if self._tag_lo(convert(self._seq(r.ref).profile, uint256)) != family_tag_lo:
            return False, []
        return True, staticcall self.store.read(r.ref, a, cnt)
    payload: Bytes[12418] = slice(rec, r.poff, len(rec) - r.poff)
    tag: uint256 = convert(slice(payload, 0, 1), uint256)
    if tag < family_tag_lo or tag > family_tag_hi:
        return False, []
    ok: bool = False
    res: Bytes[128] = b""
    ok, res = raw_call(self.codec.address, abi_encode(payload, method_id=method_id("check_leaf(bytes)")),
                       max_outsize=128, is_static_call=True, revert_on_failure=False)
    if not ok:
        return False, []
    return True, staticcall self.codec.leaf_codes(payload, a, cnt)


# ----------------------------------------------------------------------------- APPLY
@internal
@pure
def _u16(b: Bytes[12418], i: uint256) -> uint256:
    return convert(slice(b, i, 2), uint256)


@internal
@pure
def _skip(pg: Bytes[12418], j: uint256) -> uint256:
    """Byte offset of record j in a page (page = 0x10 | count:u16 | count x (len:u16 | record))."""
    at: uint256 = 3
    for i: uint256 in range(4096):
        if i >= j:
            break
        at += 2 + self._u16(pg, at)
    return at


@internal
@view
def _check_apply(base: bytes32, rid: bytes32, off: uint256, L: uint256, ow: DynArray[uint256, 512],
                 prof: uint256) -> bool:
    """
    Walks the range [off, off + L) of the result once, against the claimed codes `ow`: inserted
    runs come from the delta records, the gaps between them from the base. Each page of records is
    read once (records are consumed in order) and base symbols come from a buffer. When a gap
    leaves the buffer, the next read covers only that gap if the record after it deletes more than
    256 symbols (the base jumps away); otherwise it reads ahead: the rest of the range the first
    time, then twice the previous read. The cost is a few thousand gas per record, about 0.4k gas
    per base symbol read and ~0.1M gas per read: one read per 16k symbols for dense edits, one per
    record when deletions jump far. A range whose every symbol comes from a distant place of the
    base thus costs up to ~1.5B gas for 16,384 symbols, which is why disputes evaluate only the
    symbols a challenger names (check_leaf_window).
    """
    rt: RTree = staticcall self.store.rtrees(rid)
    if rt.top == empty(bytes32) or rt.kind != KIND_DELTA:
        return False
    count: uint256 = convert(rt.count, uint256)
    bn: uint256 = convert(self._seq(base).n, uint256)
    tlo: uint256 = 1
    thi: uint256 = 2
    if prof == 3:
        tlo = 3
        thi = 3
    elif prof == 4:
        tlo = 4
        thi = 4
    pg: Bytes[12418] = b""
    pfirst: uint256 = 0
    at: uint256 = 0
    ln: uint256 = 0
    # binary search: number of records whose result start y = pos + shift is <= off
    lo: uint256 = 0
    hi: uint256 = count
    for _s: uint256 in range(64):
        if lo >= hi:
            break
        mid: uint256 = (lo + hi) // 2
        pg, pfirst = staticcall self.store.page_at(rid, mid)
        at = self._skip(pg, mid - pfirst)
        rm: DRec = self._parse(slice(pg, at + 2, self._u16(pg, at)))
        if convert(rm.pos, int256) + rm.shift <= convert(off, int256):
            lo = mid + 1
        else:
            hi = mid
    have: bool = lo > 0
    k: uint256 = 0
    rec: Bytes[12418] = b""
    r: DRec = empty(DRec)
    pn: uint256 = 0             # records in the cached page `pg` (0: no page cached)
    nat: uint256 = 0            # byte offset in `pg` of the record after the current one
    if have:
        k = lo - 1
        pg, pfirst = staticcall self.store.page_at(rid, k)
        pn = self._u16(pg, 1)
        at = self._skip(pg, k - pfirst)
        ln = self._u16(pg, at)
        rec = slice(pg, at + 2, ln)
        nat = at + 2 + ln
        r = self._parse(rec)
        if not r.ok:
            return False
    bb: DynArray[uint256, 512] = []     # base codes [bx, bx + bc)
    bx: uint256 = 0
    bc: uint256 = 0
    cur: uint256 = off
    end: uint256 = off + L
    for _step: uint256 in range(32800):     # <= 2 steps per record touching the leaf, + 2
        if cur >= end:
            break
        s_after: int256 = 0
        base_from: uint256 = 0
        if have:
            y: uint256 = convert(convert(r.pos, int256) + r.shift, uint256)
            if cur < y + r.nins:
                take: uint256 = min(end, y + r.nins) - cur
                good: bool = False
                iw: DynArray[uint256, 512] = []
                good, iw = self._ins_words(rec, r, cur - y, take, tlo, thi)
                if not good or len(iw) != (take + 31) // 32:
                    return False
                # iw (aligned at 0) against the claimed codes from cur - off
                oa: uint256 = cur - off
                q0: uint256 = oa // 32
                r0: uint256 = 8 * (oa % 32)
                W: uint256 = len(iw)
                for i: uint256 in range(512):
                    if i >= W:
                        break
                    wo: uint256 = ow[q0 + i] << r0
                    if r0 > 0 and q0 + i + 1 < len(ow):
                        wo |= ow[q0 + i + 1] >> (256 - r0)
                    wi: uint256 = iw[i]
                    if i + 1 == W:
                        t: uint256 = 8 * (32 * W - take)
                        wo = (wo >> t) << t
                        wi = (wi >> t) << t
                    if wo != wi:
                        return False
                cur += take
                continue
            s_after = r.shift + convert(r.nins, int256) - convert(r.dl, int256)
            base_from = r.pos + r.dl
        nxt_y: uint256 = max_value(uint256)
        rec2: Bytes[12418] = b""
        r2: DRec = empty(DRec)
        nk: uint256 = k + 1 if have else 0
        if nk < count:
            if pn == 0 or nk >= pfirst + pn:
                pg, pfirst = staticcall self.store.page_at(rid, nk)
                pn = self._u16(pg, 1)
                nat = self._skip(pg, nk - pfirst)
            ln = self._u16(pg, nat)
            rec2 = slice(pg, nat + 2, ln)
            nat += 2 + ln
            r2 = self._parse(rec2)
            if not r2.ok or r2.shift != s_after or r2.pos < base_from or (have and r2.pos == base_from):
                return False
            if r2.dl == 0 and r2.nins == 0:
                return False
            nxt_y = convert(convert(r2.pos, int256) + r2.shift, uint256)
        stop: uint256 = min(end, nxt_y)
        take2: uint256 = stop - cur
        if take2 > 0:
            x: int256 = convert(cur, int256) - s_after
            if x < 0 or convert(x, uint256) + take2 > bn:
                return False
            xu: uint256 = convert(x, uint256)
            if xu < bx or xu + take2 > bx + bc:
                want: uint256 = take2                   # the next record deletes far: this gap only
                if nk < count and r2.dl <= 256:
                    # the base goes on right after the next record: read ahead, the rest of the range
                    # the first time, then twice the previous read (dense edits: one read per 16k)
                    want = end - cur + 64
                    if bc > 0:
                        want = 2 * bc
                bx = xu
                bc = min(bn - xu, max(take2, min(min(want, end - cur + 64), 16384)))
                bb = staticcall self.store.read(base, bx, bc)
            # base codes [xu, xu + take2) from the buffer against the claimed codes from cur - off
            oa2: uint256 = cur - off
            qo: uint256 = oa2 // 32
            ro: uint256 = 8 * (oa2 % 32)
            sa: uint256 = xu - bx
            qs: uint256 = sa // 32
            rs: uint256 = 8 * (sa % 32)
            W2: uint256 = (take2 + 31) // 32
            for i: uint256 in range(512):
                if i >= W2:
                    break
                wo: uint256 = ow[qo + i] << ro
                if ro > 0 and qo + i + 1 < len(ow):
                    wo |= ow[qo + i + 1] >> (256 - ro)
                wb: uint256 = bb[qs + i] << rs
                if rs > 0 and qs + i + 1 < len(bb):
                    wb |= bb[qs + i + 1] >> (256 - rs)
                if i + 1 == W2:
                    t2: uint256 = 8 * (32 * W2 - take2)
                    wo = (wo >> t2) << t2
                    wb = (wb >> t2) << t2
                if wo != wb:
                    return False
        cur = stop
        if cur == nxt_y:
            have = True
            k = nk
            rec = rec2
            r = r2
    return cur >= end


# ----------------------------------------------------------------------------- range checks
@internal
@view
def _check(op: uint256, inputs: DynArray[bytes32, MAXIN], params: Bytes[64], off: uint256,
           leaf: Bytes[MAXLEAF], i: uint256, w: uint256) -> bool:
    """Codes [i, i + w) of `leaf`, a leaf at offset `off` of the output, equal op(inputs, params)
    on [off + i, off + i + w)."""
    if w == 0:
        return True
    a0: uint256 = off + i                   # first output position of the window
    if op == OP_SLICE or op == OP_CONVERT:
        s: uint256 = 0
        if op == OP_SLICE:
            s = extract32(concat(params, empty(bytes32)), 0, output_type=uint256) >> 192
        return self._same(staticcall self.store.read(inputs[0], s + a0, w), self._out(leaf, i, w))
    if op == OP_CONCAT:
        acc: uint256 = 0
        for sid: bytes32 in inputs:
            ni: uint256 = convert(self._seq(sid).n, uint256)
            lo: uint256 = max(a0, acc)
            hi: uint256 = min(a0 + w, acc + ni)
            if lo < hi:
                if not self._same(staticcall self.store.read(sid, lo - acc, hi - lo), self._out(leaf, lo - off, hi - lo)):
                    return False
            acc += ni
        return True
    if op == OP_REVCOMP:
        n: uint256 = convert(self._seq(inputs[0]).n, uint256)
        a: DynArray[uint256, 512] = staticcall self.store.read(inputs[0], n - a0 - w, w)
        return self._same(self._revcomp_words(a, w), self._out(leaf, i, w))
    if op == OP_TRANSLATE:
        frame: uint256 = convert(slice(params, 0, 1), uint256)
        to_stop: bool = convert(slice(params, 2, 1), uint256) == 1      # 0 or 1 (output_length_ok)
        done: uint256 = 0
        for _c: uint256 in range(4):
            if done >= w:
                break
            c: uint256 = min(w - done, 5461)
            nt: DynArray[uint256, 512] = staticcall self.store.read(inputs[0], frame + 3 * (a0 + done), 3 * c)
            got: DynArray[uint256, 512] = self._out(leaf, i + done, c)
            for j: uint256 in range(5461):
                if j >= c:
                    break
                b0: uint256 = 3 * j
                b1: uint256 = b0 + 1
                b2: uint256 = b0 + 2
                aa: uint256 = self._codon((nt[b0 // 32] >> (248 - 8 * (b0 % 32))) & 255,
                                          (nt[b1 // 32] >> (248 - 8 * (b1 % 32))) & 255,
                                          (nt[b2 // 32] >> (248 - 8 * (b2 % 32))) & 255)
                if aa != (got[j // 32] >> (248 - 8 * (j % 32))) & 255 or (to_stop and aa == STOP_AA):
                    return False
            done += c
        return True
    if op == OP_APPLY:
        return self._check_apply(inputs[0], extract32(concat(params, empty(bytes32)), 0), a0, w,
                                 self._out(leaf, i, w), convert(self._seq(inputs[0]).profile, uint256))
    return False


# ----------------------------------------------------------------------------- public API
@external
@view
def check_leaf_content(op: uint256, inputs: DynArray[bytes32, MAXIN], params: Bytes[64], profile: uint256,
                       off: uint256, leaf: Bytes[MAXLEAF]) -> bool:
    """
    @notice True iff the codes of `leaf` equal op(inputs, params)[off : off + len(leaf)].
    """
    L: uint256 = extract32(concat(leaf, empty(bytes32)), 1, output_type=uint256) >> 224
    return self._check(op, inputs, params, off, leaf, 0, L)


@external
@view
def check_leaf_window(op: uint256, inputs: DynArray[bytes32, MAXIN], params: Bytes[64], profile: uint256,
                      off: uint256, leaf: Bytes[MAXLEAF], i: uint256, w: uint256) -> bool:
    """
    @notice True iff codes [i, i + w) of `leaf` (a leaf at offset `off` of the output) equal
            op(inputs, params)[off + i : off + i + w]. The cost depends on w, not on the leaf: one
            symbol of an APPLY output needs a binary search over the delta's records and one read.
    """
    L: uint256 = extract32(concat(leaf, empty(bytes32)), 1, output_type=uint256) >> 224
    assert w >= 1 and i + w <= L, "window"
    return self._check(op, inputs, params, off, leaf, i, w)


@external
@view
def output_length_ok(op: uint256, inputs: DynArray[bytes32, MAXIN], params: Bytes[64], profile: uint256,
                     n: uint256) -> bool:
    """
    @notice O(1)-ish checks done when a claim is made: input count and profiles, parameters, and
            the output length (for APPLY from the last delta record's running shift).
    """
    pp: Bytes[96] = concat(params, empty(bytes32))
    if len(inputs) == 0:
        return False
    s0: Seq = self._seq(inputs[0])
    n0: uint256 = convert(s0.n, uint256)
    p0: uint256 = convert(s0.profile, uint256)
    if op == OP_SLICE:
        a: uint256 = extract32(pp, 0, output_type=uint256) >> 192
        b: uint256 = extract32(pp, 8, output_type=uint256) >> 192
        return len(inputs) == 1 and len(params) == 16 and a <= b and b <= n0 and n == b - a and profile == p0
    if op == OP_CONCAT:
        tot: uint256 = 0
        for sid: bytes32 in inputs:
            si: Seq = self._seq(sid)
            if convert(si.profile, uint256) != p0:
                return False
            tot += convert(si.n, uint256)
        return len(params) == 0 and n == tot and profile == p0
    if op == OP_REVCOMP:
        return len(inputs) == 1 and len(params) == 0 and n == n0 and profile == p0 and (p0 == 1 or p0 == 2)
    if op == OP_CONVERT:
        to: uint256 = extract32(pp, 0, output_type=uint256) >> 248
        return len(inputs) == 1 and len(params) == 1 and n == n0 and profile == to and \
            ((p0 == 1 and to == 2) or (p0 == 2 and to == 1))
    if op == OP_TRANSLATE:
        frame: uint256 = extract32(pp, 0, output_type=uint256) >> 248
        table: uint256 = (extract32(pp, 1, output_type=uint256) >> 248)
        stop_b: uint256 = extract32(pp, 2, output_type=uint256) >> 248
        to_stop: bool = stop_b == 1
        if len(inputs) != 1 or len(params) != 3 or frame > 2 or (table != 1 and table != 11) or stop_b > 1 \
                or profile != 3:
            return False
        if p0 != 1 and p0 != 2:
            return False
        full: uint256 = 0
        if n0 > frame:
            full = (n0 - frame) // 3
        if not to_stop or n == full:
            return n == full
        if n > full:
            return False
        w: DynArray[uint256, 512] = staticcall self.store.read(inputs[0], frame + 3 * n, 3)
        return self._codon(self._byte(w, 0), self._byte(w, 1), self._byte(w, 2)) == STOP_AA
    if op == OP_APPLY:
        if len(inputs) != 1 or len(params) != 32 or profile != p0:
            return False
        rid: bytes32 = extract32(pp, 0)
        rt: RTree = staticcall self.store.rtrees(rid)
        if rt.top == empty(bytes32) or rt.kind != KIND_DELTA:
            return False
        if rt.count == 0:
            return n == n0
        r: DRec = self._parse(staticcall self.store.record_at(rid, convert(rt.count, uint256) - 1))
        if not r.ok or r.pos + r.dl > n0:          # every edit must lie inside the base
            return False
        total: int256 = convert(n0, int256) + r.shift + convert(r.nins, int256) - convert(r.dl, int256)
        return total >= 0 and convert(total, uint256) == n
    return False


@external
@view
def delta_record_bad(rid: bytes32, base: bytes32, k: uint256) -> bool:
    """
    @notice Fraud proof against a delta applied to `base`: record k is malformed or a no-op;
            record 0 has a non-zero shift; a raw code is outside the base's alphabet; an inline
            leaf is not a canonical leaf of the base's family; a by-reference insertion names a
            sequence of another family; records k and k+1 overlap, touch or carry an
            inconsistent running shift; or the last record reaches past the end of the base.
    """
    rt: RTree = staticcall self.store.rtrees(rid)
    assert rt.top != empty(bytes32) and rt.kind == KIND_DELTA, "not a delta"
    count: uint256 = convert(rt.count, uint256)
    assert k < count, "index"
    b: Seq = self._seq(base)
    tag_lo: uint256 = self._tag_lo(convert(b.profile, uint256))
    rec: Bytes[12418] = staticcall self.store.record_at(rid, k)
    r: DRec = self._parse(rec)
    if not r.ok or (r.dl == 0 and r.nins == 0):
        return True
    if k == 0 and r.shift != 0:
        return True
    if r.tag <= 127 and not self._codes_ok(rec, r.poff, r.nins, tag_lo):
        return True
    if r.tag == 128:
        lt: uint256 = convert(slice(rec, r.poff, 1), uint256)
        if tag_lo == 1:
            if lt != 1 and lt != 2:
                return True
        elif lt != tag_lo:
            return True
        ok: bool = False
        res: Bytes[128] = b""
        ok, res = raw_call(self.codec.address, abi_encode(slice(rec, r.poff, len(rec) - r.poff), method_id=method_id("check_leaf(bytes)")),
                           max_outsize=128, is_static_call=True, revert_on_failure=False)
        if not ok:
            return True
    if r.tag == 129 and self._tag_lo(convert(self._seq(r.ref).profile, uint256)) != tag_lo:
        return True
    if k + 1 < count:
        r2: DRec = self._parse(staticcall self.store.record_at(rid, k + 1))
        if not r2.ok:
            return True
        if r2.shift != r.shift + convert(r.nins, int256) - convert(r.dl, int256):
            return True
        if r2.pos <= r.pos + r.dl:
            return True
    elif r.pos + r.dl > convert(b.n, uint256):
        return True
    return False
