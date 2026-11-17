# pragma version ~=0.4.3
"""
@title  gl1-seq v3 codec verifier
@notice Pure EVM implementation of the normative leaf codecs, segmentation rule, grouping rule,
        record pages, node encoding, identifiers and inclusion proofs. Uses only KECCAK256 and
        integer opcodes: no precompiles, no chain changes. Every function is byte-for-byte
        equivalent to the Python reference (gl1seq.leafcodec / segment / tree / records / proof)
        and is tested against the conformance vectors in tests/vectors/.
"""

MAXLEAF: constant(uint256) = 16389      # B8 leaf: 5 + 16384
PADLEAF: constant(uint256) = 16421      # MAXLEAF + 32 (room for extract32 at the tail)
MAXNODE: constant(uint256) = 2563       # 3 + 64 * 40
MAXPAGE: constant(uint256) = 12418      # 3 + 64 * 2 + (8191 + 4096)
PADPAGE: constant(uint256) = 12450
MAXREC: constant(uint256) = 4096
MAXDEPTH: constant(uint256) = 24
MAXSYM: constant(uint256) = 16384       # largest leaf length (Lmax of NUC and BYTE)
MAXRUNS: constant(uint256) = 820        # max runs an N2R leaf can hold (canonical bound)
MAXWORDS: constant(uint256) = 512       # 16384 codes packed 32 per word

M64: constant(uint256) = 18446744073709551615
M60: constant(uint256) = 1152921504606846975
C1: constant(uint256) = 13787848793156543929   # 0xBF58476D1CE4E5B9
C2: constant(uint256) = 10723151780598845931   # 0x94D049BB133111EB
NEVER: constant(uint256) = max_value(uint256)
ACGT_BITS: constant(uint256) = 278             # bit c set iff code c is A, C, G or T (1, 2, 4, 8)

# segmentation constants (see gl1seq/segment.py)
NUC_LMIN: constant(uint256) = 1024
NUC_LMAX: constant(uint256) = 16384
NUC_TAU: constant(uint256) = 6004799503160661
NUC_SIG: constant(uint256) = 5635428377648801893
AA_LMIN: constant(uint256) = 2048
AA_LMAX: constant(uint256) = 8192
AA_TAU: constant(uint256) = 9007199254740992
AA_SIG: constant(uint256) = 9081733425985352686
BY_LMIN: constant(uint256) = 1024
BY_LMAX: constant(uint256) = 16384
BY_TAU: constant(uint256) = 6004799503160661
BY_SIG: constant(uint256) = 349754157881297058

G_MIN: constant(uint256) = 4
G_MAX: constant(uint256) = 64
G_TAU: constant(uint256) = 1152921504606846976
G_SIG: constant(uint256) = 16596800334882620189

R_MIN: constant(uint256) = 4
R_MAX: constant(uint256) = 64
B_CAP: constant(uint256) = 8192
P_TAU: constant(uint256) = 1152921504606846976
P_SIG: constant(uint256) = 14902993237679644231

FAM_NUC: constant(uint256) = 1
FAM_AA: constant(uint256) = 2
FAM_BYTE: constant(uint256) = 3


@internal
@pure
def _mix(z0: uint256) -> uint256:
    # SplitMix64 finalizer, all arithmetic mod 2^64 (operands < 2^64, so products fit 256 bits)
    z: uint256 = z0 & M64
    z = unsafe_mul(z ^ (z >> 30), C1) & M64
    z = unsafe_mul(z ^ (z >> 27), C2) & M64
    return z ^ (z >> 31)


@internal
@pure
def _rd(p: Bytes[PADLEAF], off: uint256, nbytes: uint256) -> uint256:
    # big-endian unsigned read of nbytes (<= 32) at off; p is padded with 32 zero bytes
    return extract32(p, off, output_type=uint256) >> (256 - 8 * nbytes)


@internal
@pure
def _check_leaf(leaf: Bytes[MAXLEAF]) -> (uint256, uint256, bool, bool):
    """
    @notice Strictly decode a canonical leaf and evaluate the segmentation rule.
    @return (family, length, valid_as_last, valid_as_non_last). Reverts if not canonical.
            An anchor before the last symbol (past Lmin) makes the leaf invalid everywhere; the
            encoding is still checked to its end, because an inline insertion of a delta must be
            canonical without being a valid segment.
    """
    nb: uint256 = len(leaf)
    assert nb >= 5, "leaf: short"
    p: Bytes[PADLEAF] = concat(leaf, empty(bytes32))
    hw: uint256 = extract32(p, 0, output_type=uint256)
    tag: uint256 = hw >> 248
    L: uint256 = (hw >> 216) & 4294967295
    last: uint256 = unsafe_sub(L, 1)
    endA: bool = False
    km: uint256 = 0
    word: uint256 = 0
    z: uint256 = 0

    if tag == 1:
        # ---------------- N2R: 2-bit track + exception runs
        assert L <= NUC_LMAX, "leaf: too long"
        assert nb >= 7, "N2R: short"
        R: uint256 = (hw >> 200) & 65535
        tl: uint256 = (L + 3) // 4
        assert nb == 7 + tl + 5 * R, "N2R: length"
        assert nb <= 5 + (L + 1) // 2, "N2R: non-canonical form"
        if L % 4 != 0:
            assert ((extract32(p, 6 + tl, output_type=uint256) >> 248) & ((1 << (2 * (4 - L % 4))) - 1)) == 0, "N2R: padding"
        rb: uint256 = 7 + tl
        prev_end: uint256 = 0
        prev_code: uint256 = 99
        for r: uint256 in range(MAXRUNS):
            if r >= R:
                break
            e1: uint256 = extract32(p, rb + 5 * r, output_type=uint256) >> 216
            off: uint256 = e1 >> 24
            ln: uint256 = (e1 >> 8) & 65535
            c: uint256 = e1 & 255
            assert ln >= 1 and off + ln <= L, "N2R: run bounds"
            assert c <= 15 and ((ACGT_BITS >> c) & 1) == 0, "N2R: run code"
            assert off >= prev_end, "N2R: runs order"
            if r > 0 and off == prev_end:
                assert c != prev_code, "N2R: runs not maximal"
            # the 2-bit placeholders under a run must be zero (checked a word at a time)
            s: uint256 = off
            t: uint256 = off + ln
            for w: uint256 in range(130):
                if s >= t:
                    break
                cs: uint256 = s - s % 128
                hi: uint256 = min(t, cs + 128)
                cnt: uint256 = hi - s
                mk: uint256 = (NEVER >> (256 - 2 * cnt)) << (256 - 2 * (s - cs) - 2 * cnt)
                assert (extract32(p, 7 + cs // 4, output_type=uint256) & mk) == 0, "N2R: placeholder bits"
                s = hi
            prev_end = off + ln
            prev_code = c
        if L >= NUC_LMIN and R == 0:
            # fast path, pure A/C/G/T: warm the k-mer on the 15 symbols before Lmin-1, then test
            # every later position (only k-mers ending at Lmin-1 or later can be anchors)
            word = extract32(p, 7 + (NUC_LMIN - 128) // 4, output_type=uint256)
            shw: uint256 = 32                      # symbol 1008 sits at shift 30 of this word
            for i: uint256 in range(15):
                shw = unsafe_sub(shw, 2)
                km = (km << 4) | (1 << ((word >> shw) & 3))
            shw = 2
            for i: uint256 in range(NUC_LMIN - 1, L, bound=MAXSYM):
                if shw == 0:
                    shw = 254
                    word = extract32(p, 7 + i // 4, output_type=uint256)
                else:
                    shw = unsafe_sub(shw, 2)
                km = ((km << 4) | (1 << ((word >> shw) & 3))) & M64
                z = km ^ NUC_SIG
                z = unsafe_mul(z ^ (z >> 30), C1) & M64
                z = unsafe_mul(z ^ (z >> 27), C2) & M64
                if (z ^ (z >> 31)) < NUC_TAU:
                    if i != last:
                        return FAM_NUC, L, False, False
                    endA = True
        elif L >= NUC_LMIN:
            # only the k-mers ending at Lmin-1 or later can be anchors: start 16 symbols before
            i0: uint256 = NUC_LMIN - 16
            ri: uint256 = R
            roff: uint256 = NEVER
            rend: uint256 = NEVER
            rcode: uint256 = 0
            for r: uint256 in range(MAXRUNS):
                if r >= R:
                    break
                e2: uint256 = extract32(p, rb + 5 * r, output_type=uint256) >> 216
                if (e2 >> 24) + ((e2 >> 8) & 65535) > i0:
                    ri = r
                    roff = e2 >> 24
                    rend = roff + ((e2 >> 8) & 65535)
                    rcode = e2 & 255
                    break
            word = extract32(p, 7 + (i0 - i0 % 128) // 4, output_type=uint256)
            sh: uint256 = 254 - 2 * (i0 % 128)
            for i: uint256 in range(i0, L, bound=MAXSYM):
                if i == rend:
                    ri = unsafe_add(ri, 1)
                    if ri < R:
                        e3: uint256 = extract32(p, rb + 5 * ri, output_type=uint256) >> 216
                        roff = e3 >> 24
                        rend = roff + ((e3 >> 8) & 65535)
                        rcode = e3 & 255
                    else:
                        roff = NEVER
                        rend = NEVER
                code: uint256 = 1 << ((word >> sh) & 3)
                if i >= roff:
                    code = rcode
                if sh == 0:
                    sh = 254
                    word = extract32(p, 7 + unsafe_add(i, 1) // 4, output_type=uint256)
                else:
                    sh = unsafe_sub(sh, 2)
                km = ((km << 4) | code) & M64
                if i >= NUC_LMIN - 1:
                    z = km ^ NUC_SIG
                    z = unsafe_mul(z ^ (z >> 30), C1) & M64
                    z = unsafe_mul(z ^ (z >> 27), C2) & M64
                    if (z ^ (z >> 31)) < NUC_TAU:
                        if i != last:
                            return FAM_NUC, L, False, False
                        endA = True
        return FAM_NUC, L, True, (endA or L == NUC_LMAX)

    elif tag == 2:
        # ---------------- N4: NCBI4na nibbles
        assert L <= NUC_LMAX, "leaf: too long"
        assert nb == 5 + (L + 1) // 2, "N4: length"
        if L % 2 == 1:
            assert ((extract32(p, nb - 1, output_type=uint256) >> 248) & 15) == 0, "N4: padding"
        runs: uint256 = 0
        prev: uint256 = 1
        sh4: uint256 = 252
        word = extract32(p, 5, output_type=uint256)
        for i: uint256 in range(0, L, bound=MAXSYM):
            code: uint256 = (word >> sh4) & 15
            if sh4 == 0:
                sh4 = 252
                word = extract32(p, 5 + unsafe_add(i, 1) // 2, output_type=uint256)
            else:
                sh4 = unsafe_sub(sh4, 4)
            if ((ACGT_BITS >> code) & 1) == 0 and code != prev:
                runs = unsafe_add(runs, 1)
            prev = code
            km = ((km << 4) | code) & M64
            if i >= NUC_LMIN - 1:
                z = km ^ NUC_SIG
                z = unsafe_mul(z ^ (z >> 30), C1) & M64
                z = unsafe_mul(z ^ (z >> 27), C2) & M64
                if (z ^ (z >> 31)) < NUC_TAU:
                    if i != last:
                        # not a valid segment, but the rest of the encoding must still be canonical
                        for j: uint256 in range(i + 1, L, bound=MAXSYM):
                            c4: uint256 = (extract32(p, 5 + j // 2, output_type=uint256) >> (252 - 4 * (j % 2))) & 15
                            if ((ACGT_BITS >> c4) & 1) == 0 and c4 != prev:
                                runs = unsafe_add(runs, 1)
                            prev = c4
                        assert 7 + (L + 3) // 4 + 5 * runs > nb, "N4: non-canonical form"
                        return FAM_NUC, L, False, False
                    endA = True
        assert 7 + (L + 3) // 4 + 5 * runs > nb, "N4: non-canonical form"
        return FAM_NUC, L, True, (endA or L == NUC_LMAX)

    elif tag == 3:
        # ---------------- P5: 5-bit protein codes
        assert L <= AA_LMAX, "leaf: too long"
        assert nb == 5 + (5 * L + 7) // 8, "P5: length"
        rem: uint256 = (5 * L) % 8
        if rem != 0:
            assert ((extract32(p, nb - 1, output_type=uint256) >> 248) & ((1 << (8 - rem)) - 1)) == 0, "P5: padding"
        rel: uint256 = 0
        word = extract32(p, 5, output_type=uint256)
        for i: uint256 in range(0, L, bound=AA_LMAX):
            if rel > 251:
                b5: uint256 = unsafe_mul(i, 5)
                rel = b5 % 8
                word = extract32(p, 5 + b5 // 8, output_type=uint256)
            code: uint256 = (word >> (251 - rel)) & 31
            rel = unsafe_add(rel, 5)
            assert code <= 27, "P5: code"
            km = ((km << 5) | code) & M60
            if i >= AA_LMIN - 1:
                z = km ^ AA_SIG
                z = unsafe_mul(z ^ (z >> 30), C1) & M64
                z = unsafe_mul(z ^ (z >> 27), C2) & M64
                if (z ^ (z >> 31)) < AA_TAU:
                    if i != last:
                        for j: uint256 in range(i + 1, L, bound=AA_LMAX):
                            b5j: uint256 = unsafe_mul(j, 5)
                            assert (extract32(p, 5 + b5j // 8, output_type=uint256) >> (251 - b5j % 8)) & 31 <= 27, "P5: code"
                        return FAM_AA, L, False, False
                    endA = True
        return FAM_AA, L, True, (endA or L == AA_LMAX)

    elif tag == 4:
        # ---------------- B8: printable ASCII bytes
        assert L <= BY_LMAX, "leaf: too long"
        assert nb == 5 + L, "B8: length"
        sh8: uint256 = 248
        word = extract32(p, 5, output_type=uint256)
        for i: uint256 in range(0, L, bound=MAXSYM):
            code: uint256 = (word >> sh8) & 255
            if sh8 == 0:
                sh8 = 248
                word = extract32(p, 5 + unsafe_add(i, 1), output_type=uint256)
            else:
                sh8 = unsafe_sub(sh8, 8)
            assert code >= 33 and code <= 126, "B8: byte"
            km = ((km << 8) | code) & M64
            if i >= BY_LMIN - 1:
                z = km ^ BY_SIG
                z = unsafe_mul(z ^ (z >> 30), C1) & M64
                z = unsafe_mul(z ^ (z >> 27), C2) & M64
                if (z ^ (z >> 31)) < BY_TAU:
                    if i != last:
                        for j: uint256 in range(i + 1, L, bound=MAXSYM):
                            c8: uint256 = extract32(p, 5 + j, output_type=uint256) >> 248
                            assert c8 >= 33 and c8 <= 126, "B8: byte"
                        return FAM_BYTE, L, False, False
                    endA = True
        return FAM_BYTE, L, True, (endA or L == BY_LMAX)

    raise "leaf: unknown tag"


@internal
@pure
def _flag(h: bytes32, sig: uint256, tau: uint256) -> bool:
    return self._mix((convert(h, uint256) >> 192) ^ sig) < tau


@internal
@pure
def _check_node(node: Bytes[MAXNODE]) -> (uint256, uint256, uint256, bool, bool):
    """
    @return (level, child_count, total_length, valid_as_last, valid_as_non_last)
    """
    nb: uint256 = len(node)
    assert nb >= 43, "node: short"
    hdr: uint256 = extract32(node, 0, output_type=uint256) >> 232
    assert hdr >> 16 == 1, "node: tag"
    level: uint256 = (hdr >> 8) & 255
    m: uint256 = hdr & 255
    assert level >= 1 and m >= 1 and m <= G_MAX, "node: shape"
    assert nb == 3 + 40 * m, "node: length"
    total: uint256 = 0
    lastf: bool = False
    early: bool = False
    for j: uint256 in range(G_MAX):
        if j >= m:
            break
        ln: uint256 = extract32(node, 3 + 40 * j, output_type=uint256) >> 192
        assert ln >= 1, "node: empty child"         # only a lone top may be empty (n = 0)
        total += ln
        if j + 1 >= G_MIN and not early:
            f: bool = self._flag(extract32(node, 11 + 40 * j), G_SIG, G_TAU)
            if j + 1 < m:
                early = f
            else:
                lastf = f
    return level, m, total, not early, (not early and ((m >= G_MIN and lastf) or m == G_MAX))


@internal
@pure
def _check_page(page: Bytes[MAXPAGE]) -> (uint256, uint256, bool, bool):
    """
    @notice Strictly parse a record page and evaluate the page cut rule.
    @return (record_count, record_bytes, valid_as_last, valid_as_non_last)
    """
    nb: uint256 = len(page)
    assert nb >= 3, "page: short"
    p: Bytes[PADPAGE] = concat(page, empty(bytes32))
    hw: uint256 = extract32(p, 0, output_type=uint256)
    assert hw >> 248 == 16, "page: tag"
    m: uint256 = (hw >> 232) & 65535
    assert m <= R_MAX, "page: too many records"
    pos: uint256 = 3
    tot: uint256 = 0
    lastcut: bool = False
    early: bool = False
    for j: uint256 in range(R_MAX):
        if j >= m:
            break
        ln: uint256 = extract32(p, pos, output_type=uint256) >> 240
        assert ln <= MAXREC and pos + 2 + ln <= nb, "page: record bounds"
        tot += ln
        cut: bool = j + 1 == R_MAX or tot >= B_CAP
        if j + 1 >= R_MIN and not cut:
            h: bytes32 = keccak256(concat(b"\x07", slice(p, pos + 2, ln)))
            cut = self._flag(h, P_SIG, P_TAU)
        if j + 1 < m:
            if cut:
                early = True
        else:
            lastcut = cut
        pos = pos + 2 + ln
    assert pos == nb, "page: trailing bytes"
    if m == 0:
        return 0, 0, True, False
    return m, tot, not early, (not early and lastcut)


@internal
@pure
def _page_record(page: Bytes[MAXPAGE], j: uint256) -> Bytes[MAXPAGE]:
    p: Bytes[PADPAGE] = concat(page, empty(bytes32))
    m: uint256 = (extract32(p, 0, output_type=uint256) >> 232) & 65535
    assert j < m and m <= R_MAX, "page: index"
    pos: uint256 = 3
    for k: uint256 in range(R_MAX):
        ln: uint256 = extract32(p, pos, output_type=uint256) >> 240
        assert ln <= MAXREC and pos + 2 + ln <= len(page), "page: record bounds"
        if k == j:
            return slice(page, pos + 2, ln)
        pos = pos + 2 + ln
    raise "page: index"


@internal
@pure
def _leaf_symbol(leaf: Bytes[MAXLEAF], i: uint256) -> uint256:
    p: Bytes[PADLEAF] = concat(leaf, empty(bytes32))
    tag: uint256 = self._rd(p, 0, 1)
    L: uint256 = self._rd(p, 1, 4)
    assert i < L, "symbol: out of range"
    if tag == 1:
        R: uint256 = self._rd(p, 5, 2)
        rb: uint256 = 7 + (L + 3) // 4
        lo: uint256 = 0
        hi: uint256 = R
        for _s: uint256 in range(12):        # binary search over <= 820 runs
            if lo >= hi:
                break
            mid: uint256 = (lo + hi) // 2
            if (self._rd(p, rb + 5 * mid, 5) >> 24) <= i:
                lo = mid + 1
            else:
                hi = mid
        if lo > 0:
            e: uint256 = self._rd(p, rb + 5 * (lo - 1), 5)
            if i < (e >> 24) + ((e >> 8) & 65535):
                return e & 255
        return 1 << ((self._rd(p, 7 + i // 4, 1) >> (6 - 2 * (i % 4))) & 3)
    if tag == 2:
        return (self._rd(p, 5 + i // 2, 1) >> (4 - 4 * (i % 2))) & 15
    if tag == 3:
        bit: uint256 = 5 * i
        return (extract32(p, 5 + bit // 8, output_type=uint256) >> (251 - bit % 8)) & 31
    if tag == 4:
        return self._rd(p, 5 + i, 1)
    raise "symbol: unknown tag"


@internal
@pure
def _leaf_codes(leaf: Bytes[MAXLEAF], start: uint256, count: uint256) -> DynArray[uint256, MAXWORDS]:
    """
    @notice Decode codes[start:start+count] of a leaf, packed 32 per word (one byte per code,
            first code in the most significant byte). The leaf is assumed valid.
    """
    p: Bytes[PADLEAF] = concat(leaf, empty(bytes32))
    hw: uint256 = extract32(p, 0, output_type=uint256)
    tag: uint256 = hw >> 248
    L: uint256 = (hw >> 216) & 4294967295
    assert start + count <= L, "codes: range"
    out: DynArray[uint256, MAXWORDS] = []
    acc: uint256 = 0
    k: uint256 = 0
    word: uint256 = 0
    end: uint256 = start + count
    if tag == 1:
        R: uint256 = (hw >> 200) & 65535
        rb: uint256 = 7 + (L + 3) // 4
        ri: uint256 = R
        roff: uint256 = NEVER
        rend: uint256 = NEVER
        rcode: uint256 = 0
        for r: uint256 in range(MAXRUNS):
            if r >= R:
                break
            e1: uint256 = extract32(p, rb + 5 * r, output_type=uint256) >> 216
            if (e1 >> 24) + ((e1 >> 8) & 65535) > start:
                ri = r
                roff = e1 >> 24
                rend = roff + ((e1 >> 8) & 65535)
                rcode = e1 & 255
                break
        word = extract32(p, 7 + (start - start % 128) // 4, output_type=uint256)
        sh: uint256 = 254 - 2 * (start % 128)
        for i: uint256 in range(start, end, bound=MAXSYM):
            if i == rend:
                ri = unsafe_add(ri, 1)
                if ri < R:
                    e2: uint256 = extract32(p, rb + 5 * ri, output_type=uint256) >> 216
                    roff = e2 >> 24
                    rend = roff + ((e2 >> 8) & 65535)
                    rcode = e2 & 255
                else:
                    roff = NEVER
                    rend = NEVER
            code: uint256 = 1 << ((word >> sh) & 3)
            if i >= roff:
                code = rcode
            if sh == 0:
                sh = 254
                word = extract32(p, 7 + unsafe_add(i, 1) // 4, output_type=uint256)
            else:
                sh = unsafe_sub(sh, 2)
            acc = acc | (code << (248 - 8 * k))
            k = unsafe_add(k, 1)
            if k == 32:
                out.append(acc)
                acc = 0
                k = 0
    elif tag == 2:
        sh4: uint256 = 252 - 4 * (start % 64)
        word = extract32(p, 5 + (start - start % 64) // 2, output_type=uint256)
        for i: uint256 in range(start, end, bound=MAXSYM):
            acc = acc | (((word >> sh4) & 15) << (248 - 8 * k))
            if sh4 == 0:
                sh4 = 252
                word = extract32(p, 5 + unsafe_add(i, 1) // 2, output_type=uint256)
            else:
                sh4 = unsafe_sub(sh4, 4)
            k = unsafe_add(k, 1)
            if k == 32:
                out.append(acc)
                acc = 0
                k = 0
    elif tag == 3:
        for i: uint256 in range(start, end, bound=AA_LMAX):
            b5: uint256 = unsafe_mul(i, 5)
            acc = acc | (((extract32(p, 5 + b5 // 8, output_type=uint256) >> (251 - b5 % 8)) & 31) << (248 - 8 * k))
            k = unsafe_add(k, 1)
            if k == 32:
                out.append(acc)
                acc = 0
                k = 0
    elif tag == 4:
        nw: uint256 = (count + 31) // 32
        for w: uint256 in range(MAXWORDS):
            if w >= nw:
                break
            v: uint256 = extract32(p, 5 + start + 32 * w, output_type=uint256)
            rest: uint256 = count - 32 * w
            if rest < 32:
                v = (v >> (256 - 8 * rest)) << (256 - 8 * rest)
            out.append(v)
        return out
    else:
        raise "codes: unknown tag"
    if k > 0:
        out.append(acc)
    return out


@internal
@pure
def _u64b(x: uint256) -> Bytes[8]:
    return slice(convert(x, bytes32), 24, 8)


@internal
@pure
def _seq_id(profile: uint256, n: uint256, top: bytes32) -> bytes32:
    return keccak256(concat(b"\x02", slice(convert(profile, bytes32), 31, 1), b"\x03", self._u64b(n), top))


@internal
@pure
def _rtree_id(kind: uint256, count: uint256, top: bytes32) -> bytes32:
    return keccak256(concat(b"\x03", slice(convert(kind, bytes32), 31, 1), b"\x03", self._u64b(count), top))


@internal
@pure
def _descend(top: bytes32, n: uint256, nodes: DynArray[Bytes[MAXNODE], MAXDEPTH],
             pos: uint256) -> (bytes32, uint256, uint256):
    """
    @notice Walk node preimages from the top towards the item holding `pos`.
    @return (item_hash, item_offset, item_span)
    """
    assert pos < n, "path: pos"
    h: bytes32 = top
    span: uint256 = n
    off: uint256 = 0
    depth: uint256 = len(nodes)
    for d: uint256 in range(MAXDEPTH):
        if d >= depth:
            break
        node: Bytes[MAXNODE] = nodes[d]
        assert keccak256(node) == h, "path: node hash"
        hdr: uint256 = extract32(node, 0, output_type=uint256) >> 232
        assert hdr >> 16 == 1 and (hdr >> 8) & 255 == depth - d, "path: node level"
        m: uint256 = hdr & 255
        assert len(node) == 3 + 40 * m and m >= 1 and m <= G_MAX, "path: node shape"
        acc: uint256 = 0
        total: uint256 = 0
        found: bool = False
        nxt: bytes32 = empty(bytes32)
        nspan: uint256 = 0
        for j: uint256 in range(G_MAX):
            if j >= m:
                break
            ln: uint256 = extract32(node, 3 + 40 * j, output_type=uint256) >> 192
            assert ln >= 1, "path: empty child"
            if not found:
                if pos < off + acc + ln:
                    nxt = extract32(node, 11 + 40 * j)
                    nspan = ln
                    found = True
                else:
                    acc += ln
            total += ln
        assert found and total == span, "path: child lengths"
        h = nxt
        span = nspan
        off += acc
    return h, off, span


@internal
@pure
def _verify_path(top: bytes32, n: uint256, nodes: DynArray[Bytes[MAXNODE], MAXDEPTH],
                 leaf: Bytes[MAXLEAF], pos: uint256) -> (uint256, uint256):
    """
    @return (symbol_code, leaf_offset)
    """
    h: bytes32 = empty(bytes32)
    off: uint256 = 0
    span: uint256 = 0
    h, off, span = self._descend(top, n, nodes, pos)
    assert keccak256(concat(b"\x00", leaf)) == h, "path: leaf hash"
    assert (extract32(concat(leaf, empty(bytes32)), 1, output_type=uint256) >> 224) == span, "path: leaf length"
    return self._leaf_symbol(leaf, pos - off), off


# ----------------------------------------------------------------------------- external API
@external
@pure
def mix(z: uint256) -> uint256:
    return self._mix(z)


@external
@pure
def leaf_hash(leaf: Bytes[MAXLEAF]) -> bytes32:
    return keccak256(concat(b"\x00", leaf))


@external
@pure
def check_leaf(leaf: Bytes[MAXLEAF]) -> (uint256, uint256, bool, bool):
    return self._check_leaf(leaf)


@external
@pure
def check_node(node: Bytes[MAXNODE]) -> (uint256, uint256, uint256, bool, bool):
    return self._check_node(node)


@external
@pure
def check_page(page: Bytes[MAXPAGE]) -> (uint256, uint256, bool, bool):
    return self._check_page(page)


@external
@pure
def page_record(page: Bytes[MAXPAGE], j: uint256) -> Bytes[MAXPAGE]:
    return self._page_record(page, j)


@external
@pure
def leaf_symbol(leaf: Bytes[MAXLEAF], i: uint256) -> uint256:
    return self._leaf_symbol(leaf, i)


@external
@pure
def leaf_codes(leaf: Bytes[MAXLEAF], start: uint256, count: uint256) -> DynArray[uint256, MAXWORDS]:
    return self._leaf_codes(leaf, start, count)


@external
@pure
def seq_id(profile: uint256, n: uint256, top: bytes32) -> bytes32:
    return self._seq_id(profile, n, top)


@external
@pure
def rtree_id(kind: uint256, count: uint256, top: bytes32) -> bytes32:
    return self._rtree_id(kind, count, top)


@external
@pure
def verify_symbol(sid: bytes32, profile: uint256, n: uint256, top: bytes32,
                  nodes: DynArray[Bytes[MAXNODE], MAXDEPTH], leaf: Bytes[MAXLEAF], pos: uint256) -> uint256:
    """
    @notice Light-client check: is `leaf` (reached through `nodes`) part of sequence `sid`, and
            what symbol code sits at `pos`? Reverts on any mismatch.
    """
    assert self._seq_id(profile, n, top) == sid, "id mismatch"
    code: uint256 = 0
    off: uint256 = 0
    code, off = self._verify_path(top, n, nodes, leaf, pos)
    return code


@external
@pure
def verify_record(rid: bytes32, kind: uint256, count: uint256, top: bytes32,
                  nodes: DynArray[Bytes[MAXNODE], MAXDEPTH], page: Bytes[MAXPAGE], index: uint256) -> Bytes[MAXPAGE]:
    """
    @notice Light-client check of a record inclusion proof: returns record `index` of record
            tree `rid`. Reverts on any mismatch.
    """
    assert self._rtree_id(kind, count, top) == rid, "id mismatch"
    h: bytes32 = empty(bytes32)
    off: uint256 = 0
    span: uint256 = 0
    h, off, span = self._descend(top, count, nodes, index)
    assert keccak256(concat(b"\x00", page)) == h, "record: page hash"
    assert (extract32(concat(page, empty(bytes32)), 1, output_type=uint256) >> 240) == span, "record: page length"
    return self._page_record(page, index - off)
