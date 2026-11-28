# pragma version ~=0.4.3
"""
@title  gl1-seq v3 splice certificates on chain: SLICE, CONCAT and APPLY receipts from the seams
@notice GsqStore registers a sequence only when its tree is canonical (verify on write, O(1)
        registration: THEORY.md Theorem 3, Corollary 3.1), and the canonical tree of a content is
        unique. So for a REGISTERED output, "output = op(inputs)" holds iff content(output) is the
        concatenation of the op's piece table (ranges of registered inputs and literal codes).
        This contract checks that relation by walking the output tree and the pieces' range
        frontiers side by side, as gl1seq.certify._Walk.run does, minus the local-validity checks
        and the rightmost-item rule (registration already makes the output canonical): equal
        subtrees (same hash) are skipped whole, unequal ones expanded, and only leaves near the
        seams are compared, from their encodings (bit strings of equal encodings, 248 bits a step;
        mixed encodings decoded 32 codes a step). Gas follows the seams, not the length; inside an
        anchor-free stretch the re-cut leaves run to the stretch's end (THEORY Prop. 8), and each
        costs its compared symbols.
        verify_pieces returns False when the content differs (or the lengths do; a literal code
        outside the alphabet never matches a registered output) and reverts on a malformed request
        (unregistered or mismatched ids, ranges outside a sequence, bounds exceeded). attest
        reverts on anything but a true statement, and records the receipt
        K(0x05 | op | n_inputs | inputs | K(params) | out_id) (SPEC section 9) as certified.
        APPLY takes deltas of at most MAXREC records (sparse deltas; dense ones stay optimistic).
        Only KECCAK256, integer opcodes and calls; no precompile.
"""

interface Codec:
    def check_leaf(leaf: Bytes[16389]) -> (uint256, uint256, bool, bool): view

interface Store:
    def objects(h: bytes32) -> Obj: view
    def sequences(sid: bytes32) -> Seq: view
    def rtrees(rid: bytes32) -> RTree: view
    def page_at(rid: bytes32, index: uint256) -> (Bytes[12418], uint256): view
    def record_at(rid: bytes32, index: uint256) -> Bytes[12418]: view

struct Obj:
    addr: address
    length: uint64
    level: uint8
    family: uint8
    vlast: bool
    vnon: bool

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

struct Piece:
    kind: uint8         # 0: codes [start, end) of the registered sequence sid; 1: literals[start:end]
    sid: bytes32
    start: uint256
    end: uint256

OP_SLICE: constant(uint256) = 1
OP_CONCAT: constant(uint256) = 2
OP_APPLY: constant(uint256) = 5
KIND_DELTA: constant(uint8) = 5
MAXIN: constant(uint256) = 8
MAXREC: constant(uint256) = 64          # delta records an APPLY certificate takes
MAXP: constant(uint256) = 129           # pieces: 2 per record + 1
MAXLIT: constant(uint256) = 4096        # literal codes of verify_pieces (one per byte)
PADLIT: constant(uint256) = 4128
MAXD: constant(uint256) = 32            # tree levels walked at once, per side
MAXW: constant(uint256) = 512           # 16,384 codes, 32 per word
MAXLEAF: constant(uint256) = 16389
PADLEAF: constant(uint256) = 16421
MAXNODE: constant(uint256) = 2563
MAXPAGE: constant(uint256) = 12418
PADPAGE: constant(uint256) = 12450
MAXRUNS: constant(uint256) = 820
MAXSTEPS: constant(uint256) = 16777216
M64: constant(uint256) = 18446744073709551615
A160: constant(uint256) = 1461501637330902918203684832716283019655932542975
FKEEP: constant(uint256) = (2**184 - 1) ^ (255 << 160)     # frame word without child index and offset
ONES: constant(uint256) = max_value(uint256)
L8: constant(uint256) = max_value(uint256) // 255      # 0x0101...01
H8: constant(uint256) = L8 * 128                       # 0x8080...80
# SWAR spreads of 32 fields of 2, 4 or 5 bits (first code highest) to one byte per code
S2A: constant(uint256) = 18446744069414584320
S2B: constant(uint256) = 1461479336585704387580543296998010371298721464320
S2C: constant(uint256) = 409769201286042520285413966459595326539255061240889761375256320
S2D: constant(uint256) = 6470387201622657967563647397246385291691678951365271192238454556590320
S2E: constant(uint256) = 21202488301637206761010937973666817643079878171781288906286579813762990092
S4A: constant(uint256) = 340282366920938463444927863358058659840
S4B: constant(uint256) = 6277101733925179126504886505003981583404519168877516554240
S4C: constant(uint256) = 26959535291011309494617955681309695723670668989160619180400863805440
S4D: constant(uint256) = 1759945318841362967177312092051016799340136674771353764288859639392567040
S4E: constant(uint256) = 424049766032744135220218759473336352861597563435625778125731596275259801840
S5A: constant(uint256) = 1461501637330902918203683623790463405026757836800
S5B: constant(uint256) = 411376139329927366119585584492277482929717523774976576769228800
S5C: constant(uint256) = 6901739764772334502984731304745083193639544484091638668092185431244800
S5D: constant(uint256) = 28241946057642577496821808159501022521175840286919135699882406448605428736
S5E: constant(uint256) = 1752739032935342425576904205823123591827936595533919882919690597937740514272

codec: public(Codec)
store: public(Store)
certified: public(HashMap[bytes32, bool])

event Certified:
    receipt: indexed(bytes32)
    output: indexed(bytes32)
    op: uint8


@deploy
def __init__(codec: address, store: address):
    self.codec = Codec(codec)
    self.store = Store(store)


# ----------------------------------------------------------------------------- helpers
# Vyper copies Bytes and DynArray arguments and results of internal functions, so the walk keeps its
# buffers to itself and loads objects with raw_call straight into them.
@internal
@pure
def _family(profile: uint256) -> uint256:
    if profile == 1 or profile == 2:
        return 1
    if profile == 3:
        return 2
    if profile == 4:
        return 3
    raise "unknown profile"


@internal
@view
def _seq(sid: bytes32) -> Seq:
    s: Seq = staticcall self.store.sequences(sid)
    assert s.top != empty(bytes32), "sequence not registered"
    return s


@internal
@view
def _obj(h: bytes32) -> Obj:
    o: Obj = staticcall self.store.objects(h)
    assert o.addr != empty(address), "object not stored"
    return o


@internal
@pure
def _uv(w: uint256, avail: uint256) -> (uint256, uint256, bool):
    """Minimal unsigned LEB128 from the top bytes of w (at most 10 bytes, below 2^64, within avail
    bytes): (value, bytes used, ok)."""
    v: uint256 = 0
    for k: uint256 in range(10):
        if k >= avail:
            return 0, 0, False
        c: uint256 = (w >> (248 - (k << 3))) & 255
        v |= (c & 127) << (7 * k)
        if c < 128:
            return v, k + 1, (k == 0 or c != 0) and v < 2**64
    return 0, 0, False


@internal
@pure
def _receipt_id(op: uint256, inputs: DynArray[bytes32, MAXIN], params: Bytes[64], out_id: bytes32) -> bytes32:
    enc: Bytes[320] = abi_encode(inputs)            # offset | length | elements
    return keccak256(concat(b"\x05", slice(convert(op, bytes32), 31, 1), slice(convert(len(inputs), bytes32), 31, 1),
                            slice(enc, 64, 32 * len(inputs)), keccak256(params), out_id))


@internal
@pure
def _width(en: uint256) -> uint256:
    """Bits per code of an encoding: N2R track 2, N4 4, P5 5, B8 and raw bytes 8."""
    if en == 1:
        return 2
    if en == 2:
        return 4
    if en == 3:
        return 5
    return 8


@internal
@pure
def _spread(x0: uint256, en: uint256, s: uint256) -> uint256:
    """32 codes, one per byte (first code in the most significant byte), from the 256-bit word x0 read
    at the byte holding code s of an N2R track (en 1), N4 (2), P5 (3) payload, or of bytes (B8 4, raw 9):
    each 2-, 4- or 5-bit field is moved to its own byte by five shift-and-mask steps; N2R values become
    one-hot nucleotide codes (runs are applied by the caller)."""
    x: uint256 = 0
    if en == 1:
        x = (x0 << ((s & 3) << 1)) >> 192
        x = (x & (ONES ^ S2A)) | ((x & S2A) << 96)
        x = (x & (ONES ^ S2B)) | ((x & S2B) << 48)
        x = (x & (ONES ^ S2C)) | ((x & S2C) << 24)
        x = (x & (ONES ^ S2D)) | ((x & S2D) << 12)
        x = (x & (ONES ^ S2E)) | ((x & S2E) << 6)
        y: uint256 = unsafe_add(L8, x & L8)             # 1 (A) or 2 (C), times 4 if the high bit is set
        x = unsafe_mul((x >> 1) & L8, 255)
        return (y & (ONES ^ x)) | ((y << 2) & x)
    if en == 2:
        x = (x0 << ((s & 1) << 2)) >> 128
        x = (x & (ONES ^ S4A)) | ((x & S4A) << 64)
        x = (x & (ONES ^ S4B)) | ((x & S4B) << 32)
        x = (x & (ONES ^ S4C)) | ((x & S4C) << 16)
        x = (x & (ONES ^ S4D)) | ((x & S4D) << 8)
        return (x & (ONES ^ S4E)) | ((x & S4E) << 4)
    if en == 3:
        x = (x0 << (unsafe_mul(s, 5) & 7)) >> 96
        x = (x & (ONES ^ S5A)) | ((x & S5A) << 48)
        x = (x & (ONES ^ S5B)) | ((x & S5B) << 24)
        x = (x & (ONES ^ S5C)) | ((x & S5C) << 12)
        x = (x & (ONES ^ S5D)) | ((x & S5D) << 6)
        return (x & (ONES ^ S5E)) | ((x & S5E) << 3)
    return x0


@internal
@pure
def _at(en: uint256, lb: uint256, s: uint256) -> uint256:
    """Byte offset of the byte holding code s of a leaf at lb (en 1-4) or of raw bytes at lb (en 9)."""
    if en == 1:
        return lb + 7 + (s >> 2)
    if en == 2:
        return lb + 5 + (s >> 1)
    if en == 3:
        return lb + 5 + (unsafe_mul(s, 5) >> 3)
    if en == 4:
        return lb + 5 + s
    return lb + s


# ----------------------------------------------------------------------------- the walk
@internal
@view
def _walk(otop: bytes32, on: uint256, pk: DynArray[uint256, MAXP], ps: DynArray[bytes32, MAXP],
          lits: Bytes[PADLIT]) -> bool:
    """
    @notice True iff the codes of the registered tree (otop, on) are the concatenation of the pieces.
            Pieces are never empty: pk[i] = kind | start << 8 | end << 72 | n << 136 | tag << 200;
            kind 0: codes [start, end) of the registered tree of length n whose top is ps[i];
            kind 1: lits[start:end] (padded);
            kind 2: a delta record's insertion: `end` codes at byte `start` of the record page ps[i],
            raw (one code per byte) or an inline leaf (tag 128, checked by _apply_pieces).
            Each side keeps a stack of frames, one per level of the tree being walked, packed as
            node data address | child index << 160 | child count << 168 | level << 176 | offset << 184
            (input frames add the range [lo, hi) of their node that the piece covers), the node of
            its top frame and a head item. Equal items (same hash, the input item whole) are skipped;
            otherwise the item of higher level (the output's on a tie) is expanded. Codes are matched
            from the leaves' encodings: two N2R tracks (and their runs), two N4, two P5 or two byte
            strings are compared as bit strings, 248 bits a step; mixed encodings are decoded 32 codes
            a step. Codes outside the alphabet never equal a registered output's, so pieces holding
            them make the walk fail.
    """
    if on == 0:
        return len(pk) == 0
    ofa: DynArray[uint256, MAXD] = []
    ifa: DynArray[uint256, MAXD] = []
    ifc: DynArray[uint256, MAXD] = []
    oroot: bool = True
    oh: bool = False
    oh_h: bytes32 = empty(bytes32)
    oh_ln: uint256 = 0
    oh_lv: uint256 = 0
    olv: uint256 = convert(self._obj(otop).level, uint256)
    iroot: bool = False
    iend: bool = False
    ih: bool = False
    ih_h: bytes32 = empty(bytes32)
    ih_ln: uint256 = 0
    ih_lv: uint256 = 0
    ih_lo: uint256 = 0
    ih_hi: uint256 = 0
    r_h: bytes32 = empty(bytes32)
    r_n: uint256 = 0
    r_lv: uint256 = 0
    r_lo: uint256 = 0
    r_hi: uint256 = 0
    pi: uint256 = 0
    lit: uint256 = 0
    lith: bytes32 = empty(bytes32)
    # decoded-code sources: the output leaf in ob8, the input leaf, page or literal in ib8; codes
    # [p, e) remain; en = encoding (leaf tag 1-4, 9 = raw bytes) at byte lb; runs (N2R): count R at
    # byte rb, cursor rc; nb = bytes in the buffer; k = hash of the object loaded
    obk: bytes32 = empty(bytes32)
    obp: uint256 = 0
    obe: uint256 = 0
    oen: uint256 = 0
    olb: uint256 = 0
    onb: uint256 = 0
    orb: uint256 = 0
    onr: uint256 = 0
    orc: uint256 = 0
    ibk: bytes32 = empty(bytes32)
    ibp: uint256 = 0
    ibe: uint256 = 0
    ien: uint256 = 0
    ilb: uint256 = 0
    inb: uint256 = 0
    irb: uint256 = 0
    inr: uint256 = 0
    irc: uint256 = 0
    f: uint256 = 0
    c: uint256 = 0
    j: uint256 = 0
    k: uint256 = 0
    t: uint256 = 0
    q: uint256 = 0
    r: uint256 = 0
    x: uint256 = 0
    y: uint256 = 0
    wa: uint256 = 0
    wb: uint256 = 0
    act: uint256 = 0
    b1: bool = False
    b2: bool = False
    oload: bool = False
    iload: bool = False
    hh: bytes32 = empty(bytes32)
    ibase: uint256 = 0
    tg: address = empty(address)
    cd: Bytes[36] = b""
    onode: Bytes[MAXNODE] = b""
    inode: Bytes[MAXNODE] = b""
    ob8: Bytes[MAXLEAF] = b""
    ib8: Bytes[MAXLEAF] = b""
    for _s: uint256 in range(MAXSTEPS):
        # -- the output head, when no output codes are pending
        if obp >= obe and not oh:
            if oroot:
                oh_h = otop
                oh_ln = on
                oh_lv = olv
                oh = True
            else:
                for _q: uint256 in range(MAXD + 1):
                    if len(ofa) == 0:
                        break
                    f = ofa[len(ofa) - 1]
                    if oload:                           # the node of the top frame (one load site)
                        onode = raw_call(convert(convert(f & A160, uint160), address), b"", max_outsize=MAXNODE,
                                         is_static_call=True)
                        f |= ((extract32(onode, 0, output_type=uint256) >> 232) & 255) << 168
                        ofa[len(ofa) - 1] = f
                        oload = False
                    j = (f >> 160) & 255
                    if j < (f >> 168) & 255:
                        oh_ln = extract32(onode, 3 + 40 * j, output_type=uint256) >> 192
                        oh_h = extract32(onode, 11 + 40 * j)
                        oh_lv = ((f >> 176) & 255) - 1
                        oh = True
                        break
                    ofa.pop()
                    oload = True
        # -- the input head, when no input codes are pending
        if ibp >= ibe and not ih and not iend and lit == 0:
            for _q: uint256 in range(MAXD * 66 + MAXP):
                if len(ifa) > 0:
                    f = ifa[len(ifa) - 1]
                    c = ifc[len(ifc) - 1]
                    if iload:
                        inode = raw_call(convert(convert(f & A160, uint160), address), b"", max_outsize=MAXNODE,
                                         is_static_call=True)
                        f |= ((extract32(inode, 0, output_type=uint256) >> 232) & 255) << 168
                        iload = False
                    j = (f >> 160) & 255
                    t = f >> 184                        # offset of child j in its node
                    q = (f >> 168) & 255
                    k = 0
                    for _k: uint256 in range(64):       # skip the children before the range
                        if j >= q:
                            break
                        k = extract32(inode, 3 + 40 * j, output_type=uint256) >> 192
                        if t + k > c & M64:
                            break
                        t += k
                        j += 1
                    if j >= q or t >= c >> 64:
                        ifa.pop()
                        ifc.pop()
                        iload = True
                        continue
                    ifa[len(ifa) - 1] = (f & FKEEP) | (j << 160) | (t << 184)
                    ih_h = extract32(inode, 11 + 40 * j)
                    ih_ln = k
                    ih_lv = ((f >> 176) & 255) - 1
                    ih_lo = max(c & M64, t) - t
                    ih_hi = min(c >> 64, t + k) - t
                    ih = True
                    break
                if iroot:
                    ih_h = r_h
                    ih_ln = r_n
                    ih_lv = r_lv
                    ih_lo = r_lo
                    ih_hi = r_hi
                    ih = True
                    break
                if pi >= len(pk):
                    iend = True
                    break
                c = pk[pi]
                pi += 1
                if c & 255 == 0:
                    r_h = ps[pi - 1]
                    r_lo = (c >> 8) & M64
                    r_hi = (c >> 72) & M64
                    r_n = (c >> 136) & M64
                    r_lv = convert(self._obj(r_h).level, uint256)
                    iroot = True
                    continue
                if c & 255 == 2:
                    lit = c                             # loaded below
                    lith = ps[pi - 1]
                    break
                t = (c >> 8) & M64                      # literal codes lits[t:t + ibe], padded
                ibe = ((c >> 72) & M64) - t
                ib8 = slice(lits, t, ibe + 32)
                ibk = empty(bytes32)
                ibp = 0
                ien = 9
                ilb = 0
                inb = ibe + 32
                inr = 0
                break
        # -- choose one action
        act = 0
        if lit != 0:
            act = 7                                     # load a delta record's insertion
        elif obp < obe:
            if ibp < ibe:
                act = 1                                 # compare codes
            elif not ih:
                return False                            # the pieces end inside the output
            elif ih_lv > 0:
                act = 2                                 # expand the input item
            else:
                act = 6                                 # load the input leaf
        elif not oh:
            return iend and ibp >= ibe and not ih       # the output ended: so must the pieces
        elif ibp < ibe:
            act = 3 if oh_lv > 0 else 5                 # expand / load the output item
        elif not ih:
            return False                                # the pieces end before the output
        elif ih_h == oh_h and ih_lo == 0 and ih_hi == ih_ln and ih_ln == oh_ln:
            act = 4                                     # equal subtrees: equal content
        elif ih_lv > oh_lv:
            act = 2
        elif oh_lv > 0:
            act = 3
        elif ih_lv > 0:
            act = 2
        else:
            act = 5
        if act == 1:
            k = min(obe - obp, ibe - ibp)
            x = self._width(oen)
            if x == self._width(ien):
                # same encoding: compare bit strings, 248 bits a step
                q = ((olb + (7 if oen == 1 else 5)) << 3) + obp * x
                r = ((ilb + (7 if ien == 1 else (0 if ien == 9 else 5))) << 3) + ibp * x
                y = k * x
                for _w: uint256 in range(560):
                    if y == 0:
                        break
                    t = q >> 3
                    j = min(t, onb - 32)
                    wa = extract32(ob8, j, output_type=uint256) << (((t - j) << 3) + (q & 7))
                    t = r >> 3
                    j = min(t, inb - 32)
                    wb = extract32(ib8, j, output_type=uint256) << (((t - j) << 3) + (r & 7))
                    t = min(248, y)
                    if (wa ^ wb) >> (256 - t) != 0:
                        return False
                    q += t
                    r += t
                    y -= t
                if oen == 1 and (onr > 0 or inr > 0):
                    # two N2R tracks agree; so must their exception runs, clipped to the window
                    for _r: uint256 in range(4 * MAXRUNS):
                        wa = 0
                        wb = 0
                        if orc < onr:
                            t = orb + 5 * orc
                            j = min(t, onb - 32)
                            wa = (extract32(ob8, j, output_type=uint256) << ((t - j) << 3)) >> 216
                        if irc < inr:
                            t = irb + 5 * irc
                            j = min(t, inb - 32)
                            wb = (extract32(ib8, j, output_type=uint256) << ((t - j) << 3)) >> 216
                        if orc < onr and (wa >> 24) + ((wa >> 8) & 65535) <= obp:
                            orc += 1                    # a run that ends before the window
                            continue
                        if irc < inr and (wb >> 24) + ((wb >> 8) & 65535) <= ibp:
                            irc += 1
                            continue
                        b1 = orc < onr and (wa >> 24) < obp + k
                        b2 = irc < inr and (wb >> 24) < ibp + k
                        if not b1 and not b2:
                            break
                        if b1 != b2:
                            return False
                        # clipped (start, end, code) relative to each window
                        t = (wa >> 24) + ((wa >> 8) & 65535)
                        j = (wb >> 24) + ((wb >> 8) & 65535)
                        if max(wa >> 24, obp) - obp != max(wb >> 24, ibp) - ibp or \
                                min(t, obp + k) - obp != min(j, ibp + k) - ibp or wa & 255 != wb & 255:
                            return False
                        if t > obp + k or j > ibp + k:
                            if t <= obp + k:
                                orc += 1
                            if j <= ibp + k:
                                irc += 1
                            break
                        orc += 1
                        irc += 1
            else:
                # mixed encodings: decode 32 codes of each side a step
                y = 0
                for _w: uint256 in range(MAXW + 1):
                    if y >= k:
                        break
                    for side: uint256 in range(2):
                        if side == 0:
                            c = oen
                            t = obp + y
                            q = self._at(oen, olb, t)
                            j = min(q, onb - 32)
                            x = extract32(ob8, j, output_type=uint256)
                        else:
                            c = ien
                            t = ibp + y
                            q = self._at(ien, ilb, t)
                            j = min(q, inb - 32)
                            x = extract32(ib8, j, output_type=uint256)
                        x = self._spread(x << ((q - j) << 3), c, t)
                        if c == 1:
                            # N2R exception runs over codes [t, t + 32), from the side's run cursor
                            for _r: uint256 in range(4 * MAXRUNS):
                                if side == 0:
                                    if orc >= onr:
                                        break
                                    q = orb + 5 * orc
                                    j = min(q, onb - 32)
                                    r = (extract32(ob8, j, output_type=uint256) << ((q - j) << 3)) >> 216
                                else:
                                    if irc >= inr:
                                        break
                                    q = irb + 5 * irc
                                    j = min(q, inb - 32)
                                    r = (extract32(ib8, j, output_type=uint256) << ((q - j) << 3)) >> 216
                                q = (r >> 24) + ((r >> 8) & 65535)          # run end
                                if q <= t:
                                    if side == 0:
                                        orc += 1
                                    else:
                                        irc += 1
                                    continue
                                if r >> 24 >= t + 32:
                                    break
                                wa = max(r >> 24, t) - t                    # bytes [wa, wb) of x
                                wb = min(q, t + 32) - t
                                wa = (ONES >> (256 - ((wb - wa) << 3))) << ((32 - wb) << 3)
                                x = (x & (ONES ^ wa)) | (unsafe_mul(r & 255, L8) & wa)
                                if q > t + 32:
                                    break
                                if side == 0:
                                    orc += 1
                                else:
                                    irc += 1
                        if side == 0:
                            f = x
                        else:
                            wb = x
                    t = min(32, k - y) << 3
                    if (f ^ wb) >> (256 - t) != 0:
                        return False
                    y += 32
            obp += k
            ibp += k
            continue
        if act == 3 or act == 4 or act == 5:
            # consume the output head
            b1 = not oroot                              # it came from the top frame
            if oroot:
                oroot = False
            else:
                ofa[len(ofa) - 1] = ofa[len(ofa) - 1] + (1 << 160) + (oh_ln << 184)
            oh = False
        if act == 2 or act == 4 or act == 6:
            # consume the input head
            b2 = len(ifa) > 0
            if b2:
                ifa[len(ifa) - 1] = ifa[len(ifa) - 1] + (1 << 160) + (ih_ln << 184)
            else:
                iroot = False
            ih = False
        if act == 3:
            ofa.append(convert(convert(self._obj(oh_h).addr, uint160), uint256) | (oh_lv << 176))
            oload = True
            continue
        if act == 2:
            ifa.append(convert(convert(self._obj(ih_h).addr, uint160), uint256) | (ih_lv << 176))
            ifc.append(ih_lo | (ih_hi << 64))
            iload = True
            continue
        if act == 4:
            if b1 and b2:
                # equal siblings tend to follow: skip them in place, straight from the two nodes
                f = ofa[len(ofa) - 1]
                c = ifa[len(ifa) - 1]
                j = (f >> 160) & 255
                q = (c >> 160) & 255
                y = f >> 184
                t = c >> 184
                r = ifc[len(ifc) - 1] >> 64             # end of the input range in its node
                for _k: uint256 in range(64):
                    if j >= (f >> 168) & 255 or q >= (c >> 168) & 255:
                        break
                    k = extract32(onode, 3 + 40 * j, output_type=uint256) >> 192
                    if k != extract32(inode, 3 + 40 * q, output_type=uint256) >> 192 or t + k > r:
                        break
                    if extract32(onode, 11 + 40 * j) != extract32(inode, 11 + 40 * q):
                        break
                    j += 1
                    q += 1
                    y += k
                    t += k
                ofa[len(ofa) - 1] = (f & FKEEP) | (j << 160) | (y << 184)
                ifa[len(ifa) - 1] = (c & FKEEP) | (q << 160) | (t << 184)
            continue
        if act == 5:
            # the output leaf: codes [0, L)
            obp = 0
            obe = oh_ln
            orc = 0
            if oh_h != obk:
                obk = oh_h
                tg = self._obj(oh_h).addr
                cd = b""
                olb = 0
                for _l: uint256 in range(2):
                    ob8 = raw_call(tg, cd, max_outsize=MAXLEAF, is_static_call=True)
                    if len(ob8) >= 32:
                        break
                    # a tiny object: read the store's ABI-encoded, zero-padded copy (offset | length | bytes)
                    tg = self.store.address
                    cd = abi_encode(oh_h, method_id=method_id("get_object(bytes32)"))
                    olb = 64
                onb = len(ob8)
                f = extract32(ob8, olb, output_type=uint256)
                oen = f >> 248
                onr = (f >> 200) & 65535 if oen == 1 else 0
                orb = olb + 7 + ((((f >> 216) & 4294967295) + 3) >> 2)
            continue
        # act 6: codes [lo, hi) of an input leaf; act 7: a delta record's insertion (in its page)
        hh = ih_h if act == 6 else lith
        if hh != ibk:
            ibk = hh
            tg = self._obj(hh).addr
            cd = b""
            ibase = 0
            for _l: uint256 in range(2):
                ib8 = raw_call(tg, cd, max_outsize=MAXLEAF, is_static_call=True)
                if len(ib8) >= 32:
                    break
                tg = self.store.address
                cd = abi_encode(hh, method_id=method_id("get_object(bytes32)"))
                ibase = 64
            inb = len(ib8)
        irc = 0
        if act == 6:
            ilb = ibase
            ibp = ih_lo
            ibe = ih_hi
        else:
            ilb = ibase + ((lit >> 8) & M64)
            ibp = 0
            ibe = (lit >> 72) & M64
            c = (lit >> 200) & 255
            lit = 0
            if c != 128:
                ien = 9
                inr = 0
                continue
        f = extract32(ib8, ilb, output_type=uint256)
        ien = f >> 248
        inr = (f >> 200) & 65535 if ien == 1 else 0
        irb = ilb + 7 + ((((f >> 216) & 4294967295) + 3) >> 2)
    raise "walk: step bound"


# ----------------------------------------------------------------------------- piece tables
@internal
@view
def _page(top: bytes32, k: uint256) -> (bytes32, uint256):
    """The page of a registered record tree that holds record k, and the index of its first record."""
    h: bytes32 = top
    off: uint256 = 0
    for _d: uint256 in range(MAXD):
        o: Obj = self._obj(h)
        if o.level == 0:
            break
        node: Bytes[MAXNODE] = raw_call(o.addr, b"", max_outsize=MAXNODE, is_static_call=True)
        for j: uint256 in range(64):
            if j >= convert(slice(node, 2, 1), uint256):
                break
            ln: uint256 = extract32(node, 3 + 40 * j, output_type=uint256) >> 192
            if k < off + ln:
                h = extract32(node, 11 + 40 * j)
                break
            off += ln
    return h, off


@internal
@view
def _apply_pieces(base: Seq, rid: bytes32, fam: uint256) -> (DynArray[uint256, MAXP], DynArray[bytes32, MAXP], uint256):
    """
    @notice The piece table of APPLY(base, delta) (gl1seq.certify._delta_pieces): the base ranges
            between records, and each record's insertion as literal codes (raw or inline leaf, named
            by its page and byte offset) or as the whole registered sequence it names. Refuses a delta
            that is not a canonical edit script of the base (SPEC section 8.1); raw codes outside the
            alphabet are refused by the walk (they never match). Returns the pieces and the output length.
    """
    rt: RTree = staticcall self.store.rtrees(rid)
    assert rt.top != empty(bytes32) and rt.kind == KIND_DELTA, "params: not a registered delta"
    count: uint256 = convert(rt.count, uint256)
    assert count <= MAXREC, "delta: more records than a certificate takes"
    n0: uint256 = convert(base.n, uint256)
    pk: DynArray[uint256, MAXP] = []
    ps: DynArray[bytes32, MAXP] = []
    last: uint256 = 0
    run: int256 = 0                                     # running shift
    ph: bytes32 = empty(bytes32)
    pfirst: uint256 = 0
    pn: uint256 = 0
    at: uint256 = 0
    ln: uint256 = 0
    pos: uint256 = 0
    dl: uint256 = 0
    z: uint256 = 0
    u1: uint256 = 0
    u2: uint256 = 0
    ok: bool = False
    tag: uint256 = 0
    nins: uint256 = 0
    body: uint256 = 0
    fl: uint256 = 0
    vl: bool = False
    vn: bool = False
    ref: Seq = empty(Seq)
    pg: Bytes[PADPAGE] = b""
    for k: uint256 in range(MAXREC):
        if k >= count:
            break
        if pn == 0 or k >= pfirst + pn:
            ph, pfirst = self._page(rt.top, k)
            pg = concat(raw_call(self._obj(ph).addr, b"", max_outsize=MAXPAGE, is_static_call=True), empty(bytes32))
            pn = extract32(pg, 1, output_type=uint256) >> 240
            at = 3
            for _i: uint256 in range(64):
                if _i + pfirst >= k:
                    break
                at += 2 + (extract32(pg, at, output_type=uint256) >> 240)
        ln = extract32(pg, at, output_type=uint256) >> 240
        at += 2                                         # the record is pg[at : at + ln]
        assert ln >= 8, "delta record: short"
        pos = extract32(pg, at, output_type=uint256) >> 216
        dl, u1, ok = self._uv(extract32(pg, at + 5, output_type=uint256), ln - 5)
        assert ok, "delta record: varint"
        z, u2, ok = self._uv(extract32(pg, at + 5 + u1, output_type=uint256), ln - 5 - u1)
        assert ok and 5 + u1 + u2 < ln, "delta record: varint"
        u1 = 6 + u1 + u2                                # payload offset in the record
        tag = extract32(pg, at + u1 - 1, output_type=uint256) >> 248
        body = ln - u1
        if z & 1 == 0:
            assert convert(z >> 1, int256) == run, "delta records: shift_before"
        else:
            assert -convert((z + 1) >> 1, int256) == run, "delta records: shift_before"
        assert k == 0 or pos > last, "delta records: overlapping or touching"
        if tag <= 127:
            assert body == tag, "delta record: raw length"
            nins = tag
        elif tag == 128:
            assert body >= 5, "delta record: inline leaf"
            fl, nins, vl, vn = staticcall self.codec.check_leaf(slice(pg, at + u1, body))   # reverts unless canonical
            assert fl == fam and nins > 127 and nins <= 4000, "delta record: inline leaf"
        else:
            assert tag == 129 and body == 32, "delta record: tag"
            ref = self._seq(extract32(pg, at + u1))
            assert ref.profile == base.profile and ref.n > 4000, "delta record: by-reference insertion"
            nins = convert(ref.n, uint256)
        assert dl > 0 or nins > 0, "delta record: no-op"
        assert pos + dl <= n0, "delta record: past the end of the base"
        if pos > last:
            pk.append((last << 8) | (pos << 72) | (n0 << 136))
            ps.append(base.top)
        if nins > 0:
            if tag == 129:
                pk.append((nins << 72) | (nins << 136))
                ps.append(ref.top)
            else:
                pk.append(2 | ((at + u1) << 8) | (nins << 72) | (tag << 200))
                ps.append(ph)
        last = pos + dl
        run = run + convert(nins, int256) - convert(dl, int256)
        at += ln
    if last < n0:
        pk.append((last << 8) | (n0 << 72) | (n0 << 136))
        ps.append(base.top)
    return pk, ps, convert(convert(n0, int256) + run, uint256)


# ----------------------------------------------------------------------------- public API
@external
@view
def verify_pieces(profile: uint256, out_id: bytes32, pieces: DynArray[Piece, MAXP], literals: Bytes[MAXLIT]) -> bool:
    """
    @notice True iff the registered sequence out_id (of `profile`) is the concatenation of `pieces`:
            ranges [start, end) of registered sequences of `profile` (kind 0) and ranges of
            `literals` (kind 1; one code per byte). Since out_id is registered, true means
            out_id = F(profile, concatenation). Returns False when the content or the length differs
            (a literal byte that is not a code of the profile's family never matches); reverts on a
            malformed request (unregistered ids, other profiles, ranges outside their sequence).
    """
    fam: uint256 = self._family(profile)
    out: Seq = self._seq(out_id)
    assert convert(out.profile, uint256) == profile, "output of another profile"
    pk: DynArray[uint256, MAXP] = []
    ps: DynArray[bytes32, MAXP] = []
    total: uint256 = 0
    for pc: Piece in pieces:
        assert pc.start <= pc.end, "piece: start after end"
        if pc.kind == 0:
            s: Seq = self._seq(pc.sid)
            assert convert(s.profile, uint256) == profile, "piece of another profile"
            assert pc.end <= convert(s.n, uint256), "piece: range outside its sequence"
            if pc.start < pc.end:
                pk.append((pc.start << 8) | (pc.end << 72) | (convert(s.n, uint256) << 136))
                ps.append(s.top)
        else:
            assert pc.kind == 1 and pc.end <= len(literals), "piece: literal range"
            if pc.start < pc.end:
                pk.append(1 | (pc.start << 8) | (pc.end << 72))
                ps.append(empty(bytes32))
        total += pc.end - pc.start
    if total != convert(out.n, uint256):
        return False
    return self._walk(out.top, convert(out.n, uint256), pk, ps, concat(literals, empty(bytes32)))


@external
def attest(op: uint256, inputs: DynArray[bytes32, MAXIN], params: Bytes[64], out_id: bytes32) -> bytes32:
    """
    @notice Certify the receipt of SLICE (params start:u64 | end:u64), CONCAT (no params, inputs of one
            profile) or APPLY (params = id of a registered DELTA record tree of at most MAXREC
            records) for a registered output, from the seams. Reverts unless out_id = op(inputs).
    @return the receipt id K(0x05 | op | n_inputs | inputs | K(params) | out_id)
    """
    assert op == OP_SLICE or op == OP_CONCAT or op == OP_APPLY, "op has no piece table"
    rid: bytes32 = self._receipt_id(op, inputs, params, out_id)
    if self.certified[rid]:
        return rid
    out: Seq = self._seq(out_id)
    fam: uint256 = self._family(convert(out.profile, uint256))
    assert len(inputs) == 1 or (op == OP_CONCAT and len(inputs) > 1), "number of inputs"
    pk: DynArray[uint256, MAXP] = []
    ps: DynArray[bytes32, MAXP] = []
    total: uint256 = 0
    if op == OP_APPLY:
        assert len(params) == 32, "params: apply takes a delta id"
        base: Seq = self._seq(inputs[0])
        assert base.profile == out.profile, "input of another profile"
        pk, ps, total = self._apply_pieces(base, extract32(params, 0), fam)
    else:
        assert len(params) == (16 if op == OP_SLICE else 0), "params length"
        pp: Bytes[96] = concat(params, empty(bytes32))
        for sid: bytes32 in inputs:
            s: Seq = self._seq(sid)
            assert s.profile == out.profile, "input of another profile"
            n: uint256 = convert(s.n, uint256)
            a: uint256 = 0
            b: uint256 = n
            if op == OP_SLICE:
                a = extract32(pp, 0, output_type=uint256) >> 192
                b = extract32(pp, 8, output_type=uint256) >> 192
                assert a <= b and b <= n, "slice out of range"
            if a < b:
                pk.append((a << 8) | (b << 72) | (n << 136))
                ps.append(s.top)
            total += b - a
    assert total == convert(out.n, uint256), "output length differs from op(inputs)"
    assert self._walk(out.top, convert(out.n, uint256), pk, ps, b""), "output content differs from op(inputs)"
    self.certified[rid] = True
    log Certified(receipt=rid, output=out_id, op=convert(op, uint8))
    return rid


@external
@pure
def receipt_id(op: uint256, inputs: DynArray[bytes32, MAXIN], params: Bytes[64], out_id: bytes32) -> bytes32:
    return self._receipt_id(op, inputs, params, out_id)
