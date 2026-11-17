# pragma version ~=0.4.3
# pragma evm-version cancun
# pragma optimize gas
"""
@title SHA-512 (FIPS 180-4) and GA4GH refget sha512t24u in pure Vyper
@notice SHA-512 on the EVM without any precompile:
        - sha512(data)           one-shot digest of up to 16384 bytes
        - sha512t24u(data)       first 24 bytes of the digest (GA4GH sha512t24u)
        - refget_id(digest24)    "SQ." + base64url(digest24): the refget sequence id
        - iv / update / finalize resumable streaming for longer messages; the
          eight-word state goes back to the caller, who can keep it between
          transactions and continue later.
        For a refget id hash the sequence as uppercase ASCII:
        refget_id(sha512t24u(b"ACGT")) == "SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2".
@dev    Arithmetic. A 64-bit word lives in a uint256. Sums use unsafe_add and
        are masked to 64 bits only where the exact word is needed: carries never
        move bits downwards, so the low 64 bits of a sum are right whatever sits
        above them. Intermediates stay far below 2**256 (and unsafe_add would
        wrap modulo 2**256, a multiple of 2**64 anyway), so checked uint256 math
        and its overflow reverts are not needed in the hot path.

        Rotations. Schedule words and working variables are kept "doubled":
        xd = x * DUP = x | (x << 64) for x < 2**64. For 0 < n < 64 the low 64
        bits of (xd >> n) are exactly rotr(x, n), so each rotation is one SHR.
        Bits above 63 are tolerated wherever a value is only added or combined
        bitwise, and are masked off before a result is doubled again.

        Layout. With Vyper's default code generator every local is a memory
        slot and every variable array index costs a bounds check. _compress
        therefore keeps W in a rolling window of 16 named locals, unrolls 16
        rounds so the working variables are renamed instead of shuffled, and
        takes K from packed literals. That is about 2.2x cheaper than an
        80-iteration loop over arrays (measured: ~31.7k vs ~69.6k gas per block).
        Build with the default code generator: --experimental-codegen (Venom)
        runs out of stack slots on the unrolled rounds.

        Gas (execution, Cancun, measured with revm): ~31.7k per 128-byte block
        (~254k per KiB); sha512 of 0 bytes ~35k, 1 KiB ~289k, 16 KiB ~4.10M;
        update() of 64 KiB ~16.3M. update() also pays ~16k per call for the
        memory behind its 64 KiB argument, so stream in large chunks.
"""

# 2**64 - 1: keeps the low 64 bits of a word.
MASK64: constant(uint256) = 2**64 - 1
# 2**64 + 1: x * DUP == x | (x << 64) for x < 2**64 (the doubled form, see @dev).
DUP: constant(uint256) = 2**64 + 1

# Input limits. update() takes whole 128-byte blocks: 65536 bytes = 512 blocks.
MAX_ONESHOT: constant(uint256) = 16384
MAX_UPDATE: constant(uint256) = 65536

# A 1 in the lowest bit of every 64-, 32-, 16- or 8-bit lane (used by _refget_id).
LANES64: constant(uint256) = max_value(uint256) // (2**64 - 1)
LANES32: constant(uint256) = max_value(uint256) // (2**32 - 1)
LANES16: constant(uint256) = max_value(uint256) // (2**16 - 1)
LANES8: constant(uint256) = max_value(uint256) // (2**8 - 1)

# FIPS 180-4 section 5.3.5: initial hash value H(0).
IV: constant(bytes8[8]) = [
    0x6a09e667f3bcc908, 0xbb67ae8584caa73b, 0x3c6ef372fe94f82b, 0xa54ff53a5f1d36f1,
    0x510e527fade682d1, 0x9b05688c2b3e6c1f, 0x1f83d9abfb41bd6b, 0x5be0cd19137e2179,
]

# FIPS 180-4 section 4.2.3: the 80 round constants K[0..79].
# Rounds 0..63 run as four passes (i = 0..3) of one 16-round unrolled body, and
# round 16*i + j of pass i needs K[16*i + j]. KP[j] packs the four candidates:
#     KP[j] = K[j] | K[16+j] << 64 | K[32+j] << 128 | K[48+j] << 192
# (so the hex reads K[48+j] K[32+j] K[16+j] K[j]) and pass i takes KP[j] >> 64*i.
# Only the low 64 bits of that are K[16*i + j]; the higher lanes ride along
# harmlessly because K is only ever added, never rotated.
KP: constant(bytes32[16]) = [
    0x19a4c116b8d2d0c827b70a8546d22ffce49b69c19ef14ad2428a2f98d728ae22,  # K[48], K[32], K[16], K[0]
    0x1e376c085141ab532e1b21385c26c926efbe4786384f25e37137449123ef65cd,  # K[49], K[33], K[17], K[1]
    0x2748774cdf8eeb994d2c6dfc5ac42aed0fc19dc68b8cd5b5b5c0fbcfec4d3b2f,  # K[50], K[34], K[18], K[2]
    0x34b0bcb5e19b48a853380d139d95b3df240ca1cc77ac9c65e9b5dba58189dbbc,  # K[51], K[35], K[19], K[3]
    0x391c0cb3c5c95a63650a73548baf63de2de92c6f592b02753956c25bf348b538,  # K[52], K[36], K[20], K[4]
    0x4ed8aa4ae3418acb766a0abb3c77b2a84a7484aa6ea6e48359f111f1b605d019,  # K[53], K[37], K[21], K[5]
    0x5b9cca4f7763e37381c2c92e47edaee65cb0a9dcbd41fbd4923f82a4af194f9b,  # K[54], K[38], K[22], K[6]
    0x682e6ff3d6b2b8a392722c851482353b76f988da831153b5ab1c5ed5da6d8118,  # K[55], K[39], K[23], K[7]
    0x748f82ee5defb2fca2bfe8a14cf10364983e5152ee66dfabd807aa98a3030242,  # K[56], K[40], K[24], K[8]
    0x78a5636f43172f60a81a664bbc423001a831c66d2db4321012835b0145706fbe,  # K[57], K[41], K[25], K[9]
    0x84c87814a1f0ab72c24b8b70d0f89791b00327c898fb213f243185be4ee4b28c,  # K[58], K[42], K[26], K[10]
    0x8cc702081a6439ecc76c51a30654be30bf597fc7beef0ee4550c7dc3d5ffb4e2,  # K[59], K[43], K[27], K[11]
    0x90befffa23631e28d192e819d6ef5218c6e00bf33da88fc272be5d74f27b896f,  # K[60], K[44], K[28], K[12]
    0xa4506cebde82bde9d69906245565a910d5a79147930aa72580deb1fe3b1696b1,  # K[61], K[45], K[29], K[13]
    0xbef9a3f7b2c67915f40e35855771202a06ca6351e003826f9bdc06a725c71235,  # K[62], K[46], K[30], K[14]
    0xc67178f2e372532b106aa07032bbd1b8142929670a0e6e70c19bf174cf692694,  # K[63], K[47], K[31], K[15]
]

# K[64..79] for the final 16 rounds.
KT: constant(bytes8[16]) = [
    0xca273eceea26619c, 0xd186b8c721c0c207, 0xeada7dd6cde0eb1e, 0xf57d4f7fee6ed178,
    0x06f067aa72176fba, 0x0a637dc5a2c898a6, 0x113f9804bef90dae, 0x1b710b35131c471b,
    0x28db77f523047d84, 0x32caab7b40c72493, 0x3c9ebe0a15c9bebc, 0x431d67c49c100d4c,
    0x4cc5d4becb3e42b6, 0x597f299cfc657e2a, 0x5fcb6fab3ad6faec, 0x6c44198c4a475817,
]


# ---------------------------------------------------------------------------
# Core
# ---------------------------------------------------------------------------

@internal
@pure
def _compress(hv: uint256[8], m0: uint256, m1: uint256, m2: uint256, m3: uint256) -> uint256[8]:
    """
    @dev SHA-512 compression function (FIPS 180-4 section 6.4.2) for one block.
         To embed SHA-512 in another contract copy _compress, _finish, _iv and
         the constants MASK64, DUP, IV, KP and KT, and absorb blocks the way
         sha512() does.
    @param hv Chaining value H(i-1): eight 64-bit words, each < 2**64.
    @param m0 Block bytes 0..31 as a big-endian uint256 (extract32 output);
              m1, m2 and m3 hold bytes 32..63, 64..95 and 96..127.
    @return H(i), eight 64-bit words.
    """
    # Message schedule window W[t-16 .. t-1], doubled. It starts as the sixteen
    # big-endian 64-bit words of the block and is advanced in place, sixteen
    # words at a time, after every sixteen rounds.
    w0: uint256 = unsafe_mul(m0 >> 192, DUP)
    w1: uint256 = unsafe_mul((m0 >> 128) & MASK64, DUP)
    w2: uint256 = unsafe_mul((m0 >> 64) & MASK64, DUP)
    w3: uint256 = unsafe_mul(m0 & MASK64, DUP)
    w4: uint256 = unsafe_mul(m1 >> 192, DUP)
    w5: uint256 = unsafe_mul((m1 >> 128) & MASK64, DUP)
    w6: uint256 = unsafe_mul((m1 >> 64) & MASK64, DUP)
    w7: uint256 = unsafe_mul(m1 & MASK64, DUP)
    w8: uint256 = unsafe_mul(m2 >> 192, DUP)
    w9: uint256 = unsafe_mul((m2 >> 128) & MASK64, DUP)
    w10: uint256 = unsafe_mul((m2 >> 64) & MASK64, DUP)
    w11: uint256 = unsafe_mul(m2 & MASK64, DUP)
    w12: uint256 = unsafe_mul(m3 >> 192, DUP)
    w13: uint256 = unsafe_mul((m3 >> 128) & MASK64, DUP)
    w14: uint256 = unsafe_mul((m3 >> 64) & MASK64, DUP)
    w15: uint256 = unsafe_mul(m3 & MASK64, DUP)
    # Working variables, doubled.
    a: uint256 = unsafe_mul(hv[0], DUP)
    b: uint256 = unsafe_mul(hv[1], DUP)
    c: uint256 = unsafe_mul(hv[2], DUP)
    d: uint256 = unsafe_mul(hv[3], DUP)
    e: uint256 = unsafe_mul(hv[4], DUP)
    f: uint256 = unsafe_mul(hv[5], DUP)
    g: uint256 = unsafe_mul(hv[6], DUP)
    h: uint256 = unsafe_mul(hv[7], DUP)
    t1: uint256 = 0

    # Each round t computes, with every rotation a single shift of a doubled word:
    #   T1 = h + S1(e) + Ch(e, f, g) + K[t] + W[t]
    #        S1(e) = rotr14 ^ rotr18 ^ rotr41      Ch = g ^ (e & (f ^ g))
    #   T2 = S0(a) + Maj(a, b, c)
    #        S0(a) = rotr28 ^ rotr34 ^ rotr39      Maj = (a & b) | (c & (a | b))
    #   new e = d + T1, written to d's slot;  new a = T1 + T2, written to h's slot.
    # The other six values stay where they are, so the roles move one slot per
    # round; the comment above each round names the local playing a..h.
    for i: uint256 in range(4):
        s: uint256 = i << 6  # pass i takes lane i of KP: rounds 16*i .. 16*i + 15

        # round 16i+0: a..h = a b c d e f g h
        t1 = unsafe_add(unsafe_add(h, (e >> 14) ^ (e >> 18) ^ (e >> 41)),
                        unsafe_add(unsafe_add(g ^ (e & (f ^ g)), convert(KP[0], uint256) >> s), w0))
        d = unsafe_mul(unsafe_add(d, t1) & MASK64, DUP)
        h = unsafe_mul(unsafe_add(t1, unsafe_add((a >> 28) ^ (a >> 34) ^ (a >> 39),
                                                 (a & b) | (c & (a | b)))) & MASK64, DUP)
        # round 16i+1: a..h = h a b c d e f g
        t1 = unsafe_add(unsafe_add(g, (d >> 14) ^ (d >> 18) ^ (d >> 41)),
                        unsafe_add(unsafe_add(f ^ (d & (e ^ f)), convert(KP[1], uint256) >> s), w1))
        c = unsafe_mul(unsafe_add(c, t1) & MASK64, DUP)
        g = unsafe_mul(unsafe_add(t1, unsafe_add((h >> 28) ^ (h >> 34) ^ (h >> 39),
                                                 (h & a) | (b & (h | a)))) & MASK64, DUP)
        # round 16i+2: a..h = g h a b c d e f
        t1 = unsafe_add(unsafe_add(f, (c >> 14) ^ (c >> 18) ^ (c >> 41)),
                        unsafe_add(unsafe_add(e ^ (c & (d ^ e)), convert(KP[2], uint256) >> s), w2))
        b = unsafe_mul(unsafe_add(b, t1) & MASK64, DUP)
        f = unsafe_mul(unsafe_add(t1, unsafe_add((g >> 28) ^ (g >> 34) ^ (g >> 39),
                                                 (g & h) | (a & (g | h)))) & MASK64, DUP)
        # round 16i+3: a..h = f g h a b c d e
        t1 = unsafe_add(unsafe_add(e, (b >> 14) ^ (b >> 18) ^ (b >> 41)),
                        unsafe_add(unsafe_add(d ^ (b & (c ^ d)), convert(KP[3], uint256) >> s), w3))
        a = unsafe_mul(unsafe_add(a, t1) & MASK64, DUP)
        e = unsafe_mul(unsafe_add(t1, unsafe_add((f >> 28) ^ (f >> 34) ^ (f >> 39),
                                                 (f & g) | (h & (f | g)))) & MASK64, DUP)
        # round 16i+4: a..h = e f g h a b c d
        t1 = unsafe_add(unsafe_add(d, (a >> 14) ^ (a >> 18) ^ (a >> 41)),
                        unsafe_add(unsafe_add(c ^ (a & (b ^ c)), convert(KP[4], uint256) >> s), w4))
        h = unsafe_mul(unsafe_add(h, t1) & MASK64, DUP)
        d = unsafe_mul(unsafe_add(t1, unsafe_add((e >> 28) ^ (e >> 34) ^ (e >> 39),
                                                 (e & f) | (g & (e | f)))) & MASK64, DUP)
        # round 16i+5: a..h = d e f g h a b c
        t1 = unsafe_add(unsafe_add(c, (h >> 14) ^ (h >> 18) ^ (h >> 41)),
                        unsafe_add(unsafe_add(b ^ (h & (a ^ b)), convert(KP[5], uint256) >> s), w5))
        g = unsafe_mul(unsafe_add(g, t1) & MASK64, DUP)
        c = unsafe_mul(unsafe_add(t1, unsafe_add((d >> 28) ^ (d >> 34) ^ (d >> 39),
                                                 (d & e) | (f & (d | e)))) & MASK64, DUP)
        # round 16i+6: a..h = c d e f g h a b
        t1 = unsafe_add(unsafe_add(b, (g >> 14) ^ (g >> 18) ^ (g >> 41)),
                        unsafe_add(unsafe_add(a ^ (g & (h ^ a)), convert(KP[6], uint256) >> s), w6))
        f = unsafe_mul(unsafe_add(f, t1) & MASK64, DUP)
        b = unsafe_mul(unsafe_add(t1, unsafe_add((c >> 28) ^ (c >> 34) ^ (c >> 39),
                                                 (c & d) | (e & (c | d)))) & MASK64, DUP)
        # round 16i+7: a..h = b c d e f g h a
        t1 = unsafe_add(unsafe_add(a, (f >> 14) ^ (f >> 18) ^ (f >> 41)),
                        unsafe_add(unsafe_add(h ^ (f & (g ^ h)), convert(KP[7], uint256) >> s), w7))
        e = unsafe_mul(unsafe_add(e, t1) & MASK64, DUP)
        a = unsafe_mul(unsafe_add(t1, unsafe_add((b >> 28) ^ (b >> 34) ^ (b >> 39),
                                                 (b & c) | (d & (b | c)))) & MASK64, DUP)
        # round 16i+8: a..h = a b c d e f g h
        t1 = unsafe_add(unsafe_add(h, (e >> 14) ^ (e >> 18) ^ (e >> 41)),
                        unsafe_add(unsafe_add(g ^ (e & (f ^ g)), convert(KP[8], uint256) >> s), w8))
        d = unsafe_mul(unsafe_add(d, t1) & MASK64, DUP)
        h = unsafe_mul(unsafe_add(t1, unsafe_add((a >> 28) ^ (a >> 34) ^ (a >> 39),
                                                 (a & b) | (c & (a | b)))) & MASK64, DUP)
        # round 16i+9: a..h = h a b c d e f g
        t1 = unsafe_add(unsafe_add(g, (d >> 14) ^ (d >> 18) ^ (d >> 41)),
                        unsafe_add(unsafe_add(f ^ (d & (e ^ f)), convert(KP[9], uint256) >> s), w9))
        c = unsafe_mul(unsafe_add(c, t1) & MASK64, DUP)
        g = unsafe_mul(unsafe_add(t1, unsafe_add((h >> 28) ^ (h >> 34) ^ (h >> 39),
                                                 (h & a) | (b & (h | a)))) & MASK64, DUP)
        # round 16i+10: a..h = g h a b c d e f
        t1 = unsafe_add(unsafe_add(f, (c >> 14) ^ (c >> 18) ^ (c >> 41)),
                        unsafe_add(unsafe_add(e ^ (c & (d ^ e)), convert(KP[10], uint256) >> s), w10))
        b = unsafe_mul(unsafe_add(b, t1) & MASK64, DUP)
        f = unsafe_mul(unsafe_add(t1, unsafe_add((g >> 28) ^ (g >> 34) ^ (g >> 39),
                                                 (g & h) | (a & (g | h)))) & MASK64, DUP)
        # round 16i+11: a..h = f g h a b c d e
        t1 = unsafe_add(unsafe_add(e, (b >> 14) ^ (b >> 18) ^ (b >> 41)),
                        unsafe_add(unsafe_add(d ^ (b & (c ^ d)), convert(KP[11], uint256) >> s), w11))
        a = unsafe_mul(unsafe_add(a, t1) & MASK64, DUP)
        e = unsafe_mul(unsafe_add(t1, unsafe_add((f >> 28) ^ (f >> 34) ^ (f >> 39),
                                                 (f & g) | (h & (f | g)))) & MASK64, DUP)
        # round 16i+12: a..h = e f g h a b c d
        t1 = unsafe_add(unsafe_add(d, (a >> 14) ^ (a >> 18) ^ (a >> 41)),
                        unsafe_add(unsafe_add(c ^ (a & (b ^ c)), convert(KP[12], uint256) >> s), w12))
        h = unsafe_mul(unsafe_add(h, t1) & MASK64, DUP)
        d = unsafe_mul(unsafe_add(t1, unsafe_add((e >> 28) ^ (e >> 34) ^ (e >> 39),
                                                 (e & f) | (g & (e | f)))) & MASK64, DUP)
        # round 16i+13: a..h = d e f g h a b c
        t1 = unsafe_add(unsafe_add(c, (h >> 14) ^ (h >> 18) ^ (h >> 41)),
                        unsafe_add(unsafe_add(b ^ (h & (a ^ b)), convert(KP[13], uint256) >> s), w13))
        g = unsafe_mul(unsafe_add(g, t1) & MASK64, DUP)
        c = unsafe_mul(unsafe_add(t1, unsafe_add((d >> 28) ^ (d >> 34) ^ (d >> 39),
                                                 (d & e) | (f & (d | e)))) & MASK64, DUP)
        # round 16i+14: a..h = c d e f g h a b
        t1 = unsafe_add(unsafe_add(b, (g >> 14) ^ (g >> 18) ^ (g >> 41)),
                        unsafe_add(unsafe_add(a ^ (g & (h ^ a)), convert(KP[14], uint256) >> s), w14))
        f = unsafe_mul(unsafe_add(f, t1) & MASK64, DUP)
        b = unsafe_mul(unsafe_add(t1, unsafe_add((c >> 28) ^ (c >> 34) ^ (c >> 39),
                                                 (c & d) | (e & (c | d)))) & MASK64, DUP)
        # round 16i+15: a..h = b c d e f g h a
        t1 = unsafe_add(unsafe_add(a, (f >> 14) ^ (f >> 18) ^ (f >> 41)),
                        unsafe_add(unsafe_add(h ^ (f & (g ^ h)), convert(KP[15], uint256) >> s), w15))
        e = unsafe_mul(unsafe_add(e, t1) & MASK64, DUP)
        a = unsafe_mul(unsafe_add(t1, unsafe_add((b >> 28) ^ (b >> 34) ^ (b >> 39),
                                                 (b & c) | (d & (b | c)))) & MASK64, DUP)

        # Advance the window by sixteen words. With local indices taken mod 16,
        #   w[j] = s1(w[j+14]) + w[j+9] + s0(w[j+1]) + w[j]      for j = 0, 1, ..., 15
        # is W[t] = s1(W[t-2]) + W[t-7] + s0(W[t-15]) + W[t-16] computed in place:
        # when w[j] is written, w[0..j-1] already hold new words and w[j..15] old ones.
        #   s0(x) = rotr1 ^ rotr8 ^ (x >> 7),   s1(x) = rotr19 ^ rotr61 ^ (x >> 6)
        # (the plain shifts read the undoubled word, x & MASK64).
        w0 = unsafe_mul(unsafe_add(unsafe_add((w14 >> 19) ^ (w14 >> 61) ^ ((w14 & MASK64) >> 6), w9),
                                   unsafe_add((w1 >> 1) ^ (w1 >> 8) ^ ((w1 & MASK64) >> 7), w0)) & MASK64, DUP)
        w1 = unsafe_mul(unsafe_add(unsafe_add((w15 >> 19) ^ (w15 >> 61) ^ ((w15 & MASK64) >> 6), w10),
                                   unsafe_add((w2 >> 1) ^ (w2 >> 8) ^ ((w2 & MASK64) >> 7), w1)) & MASK64, DUP)
        w2 = unsafe_mul(unsafe_add(unsafe_add((w0 >> 19) ^ (w0 >> 61) ^ ((w0 & MASK64) >> 6), w11),
                                   unsafe_add((w3 >> 1) ^ (w3 >> 8) ^ ((w3 & MASK64) >> 7), w2)) & MASK64, DUP)
        w3 = unsafe_mul(unsafe_add(unsafe_add((w1 >> 19) ^ (w1 >> 61) ^ ((w1 & MASK64) >> 6), w12),
                                   unsafe_add((w4 >> 1) ^ (w4 >> 8) ^ ((w4 & MASK64) >> 7), w3)) & MASK64, DUP)
        w4 = unsafe_mul(unsafe_add(unsafe_add((w2 >> 19) ^ (w2 >> 61) ^ ((w2 & MASK64) >> 6), w13),
                                   unsafe_add((w5 >> 1) ^ (w5 >> 8) ^ ((w5 & MASK64) >> 7), w4)) & MASK64, DUP)
        w5 = unsafe_mul(unsafe_add(unsafe_add((w3 >> 19) ^ (w3 >> 61) ^ ((w3 & MASK64) >> 6), w14),
                                   unsafe_add((w6 >> 1) ^ (w6 >> 8) ^ ((w6 & MASK64) >> 7), w5)) & MASK64, DUP)
        w6 = unsafe_mul(unsafe_add(unsafe_add((w4 >> 19) ^ (w4 >> 61) ^ ((w4 & MASK64) >> 6), w15),
                                   unsafe_add((w7 >> 1) ^ (w7 >> 8) ^ ((w7 & MASK64) >> 7), w6)) & MASK64, DUP)
        w7 = unsafe_mul(unsafe_add(unsafe_add((w5 >> 19) ^ (w5 >> 61) ^ ((w5 & MASK64) >> 6), w0),
                                   unsafe_add((w8 >> 1) ^ (w8 >> 8) ^ ((w8 & MASK64) >> 7), w7)) & MASK64, DUP)
        w8 = unsafe_mul(unsafe_add(unsafe_add((w6 >> 19) ^ (w6 >> 61) ^ ((w6 & MASK64) >> 6), w1),
                                   unsafe_add((w9 >> 1) ^ (w9 >> 8) ^ ((w9 & MASK64) >> 7), w8)) & MASK64, DUP)
        w9 = unsafe_mul(unsafe_add(unsafe_add((w7 >> 19) ^ (w7 >> 61) ^ ((w7 & MASK64) >> 6), w2),
                                   unsafe_add((w10 >> 1) ^ (w10 >> 8) ^ ((w10 & MASK64) >> 7), w9)) & MASK64, DUP)
        w10 = unsafe_mul(unsafe_add(unsafe_add((w8 >> 19) ^ (w8 >> 61) ^ ((w8 & MASK64) >> 6), w3),
                                    unsafe_add((w11 >> 1) ^ (w11 >> 8) ^ ((w11 & MASK64) >> 7), w10)) & MASK64, DUP)
        w11 = unsafe_mul(unsafe_add(unsafe_add((w9 >> 19) ^ (w9 >> 61) ^ ((w9 & MASK64) >> 6), w4),
                                    unsafe_add((w12 >> 1) ^ (w12 >> 8) ^ ((w12 & MASK64) >> 7), w11)) & MASK64, DUP)
        w12 = unsafe_mul(unsafe_add(unsafe_add((w10 >> 19) ^ (w10 >> 61) ^ ((w10 & MASK64) >> 6), w5),
                                    unsafe_add((w13 >> 1) ^ (w13 >> 8) ^ ((w13 & MASK64) >> 7), w12)) & MASK64, DUP)
        w13 = unsafe_mul(unsafe_add(unsafe_add((w11 >> 19) ^ (w11 >> 61) ^ ((w11 & MASK64) >> 6), w6),
                                    unsafe_add((w14 >> 1) ^ (w14 >> 8) ^ ((w14 & MASK64) >> 7), w13)) & MASK64, DUP)
        w14 = unsafe_mul(unsafe_add(unsafe_add((w12 >> 19) ^ (w12 >> 61) ^ ((w12 & MASK64) >> 6), w7),
                                    unsafe_add((w15 >> 1) ^ (w15 >> 8) ^ ((w15 & MASK64) >> 7), w14)) & MASK64, DUP)
        w15 = unsafe_mul(unsafe_add(unsafe_add((w13 >> 19) ^ (w13 >> 61) ^ ((w13 & MASK64) >> 6), w8),
                                    unsafe_add((w0 >> 1) ^ (w0 >> 8) ^ ((w0 & MASK64) >> 7), w15)) & MASK64, DUP)
    # Rounds 64..79 on the last sixteen schedule words.
    # round 64: a..h = a b c d e f g h
    t1 = unsafe_add(unsafe_add(h, (e >> 14) ^ (e >> 18) ^ (e >> 41)),
                    unsafe_add(unsafe_add(g ^ (e & (f ^ g)), convert(KT[0], uint256)), w0))
    d = unsafe_mul(unsafe_add(d, t1) & MASK64, DUP)
    h = unsafe_mul(unsafe_add(t1, unsafe_add((a >> 28) ^ (a >> 34) ^ (a >> 39),
                                             (a & b) | (c & (a | b)))) & MASK64, DUP)
    # round 65: a..h = h a b c d e f g
    t1 = unsafe_add(unsafe_add(g, (d >> 14) ^ (d >> 18) ^ (d >> 41)),
                    unsafe_add(unsafe_add(f ^ (d & (e ^ f)), convert(KT[1], uint256)), w1))
    c = unsafe_mul(unsafe_add(c, t1) & MASK64, DUP)
    g = unsafe_mul(unsafe_add(t1, unsafe_add((h >> 28) ^ (h >> 34) ^ (h >> 39),
                                             (h & a) | (b & (h | a)))) & MASK64, DUP)
    # round 66: a..h = g h a b c d e f
    t1 = unsafe_add(unsafe_add(f, (c >> 14) ^ (c >> 18) ^ (c >> 41)),
                    unsafe_add(unsafe_add(e ^ (c & (d ^ e)), convert(KT[2], uint256)), w2))
    b = unsafe_mul(unsafe_add(b, t1) & MASK64, DUP)
    f = unsafe_mul(unsafe_add(t1, unsafe_add((g >> 28) ^ (g >> 34) ^ (g >> 39),
                                             (g & h) | (a & (g | h)))) & MASK64, DUP)
    # round 67: a..h = f g h a b c d e
    t1 = unsafe_add(unsafe_add(e, (b >> 14) ^ (b >> 18) ^ (b >> 41)),
                    unsafe_add(unsafe_add(d ^ (b & (c ^ d)), convert(KT[3], uint256)), w3))
    a = unsafe_mul(unsafe_add(a, t1) & MASK64, DUP)
    e = unsafe_mul(unsafe_add(t1, unsafe_add((f >> 28) ^ (f >> 34) ^ (f >> 39),
                                             (f & g) | (h & (f | g)))) & MASK64, DUP)
    # round 68: a..h = e f g h a b c d
    t1 = unsafe_add(unsafe_add(d, (a >> 14) ^ (a >> 18) ^ (a >> 41)),
                    unsafe_add(unsafe_add(c ^ (a & (b ^ c)), convert(KT[4], uint256)), w4))
    h = unsafe_mul(unsafe_add(h, t1) & MASK64, DUP)
    d = unsafe_mul(unsafe_add(t1, unsafe_add((e >> 28) ^ (e >> 34) ^ (e >> 39),
                                             (e & f) | (g & (e | f)))) & MASK64, DUP)
    # round 69: a..h = d e f g h a b c
    t1 = unsafe_add(unsafe_add(c, (h >> 14) ^ (h >> 18) ^ (h >> 41)),
                    unsafe_add(unsafe_add(b ^ (h & (a ^ b)), convert(KT[5], uint256)), w5))
    g = unsafe_mul(unsafe_add(g, t1) & MASK64, DUP)
    c = unsafe_mul(unsafe_add(t1, unsafe_add((d >> 28) ^ (d >> 34) ^ (d >> 39),
                                             (d & e) | (f & (d | e)))) & MASK64, DUP)
    # round 70: a..h = c d e f g h a b
    t1 = unsafe_add(unsafe_add(b, (g >> 14) ^ (g >> 18) ^ (g >> 41)),
                    unsafe_add(unsafe_add(a ^ (g & (h ^ a)), convert(KT[6], uint256)), w6))
    f = unsafe_mul(unsafe_add(f, t1) & MASK64, DUP)
    b = unsafe_mul(unsafe_add(t1, unsafe_add((c >> 28) ^ (c >> 34) ^ (c >> 39),
                                             (c & d) | (e & (c | d)))) & MASK64, DUP)
    # round 71: a..h = b c d e f g h a
    t1 = unsafe_add(unsafe_add(a, (f >> 14) ^ (f >> 18) ^ (f >> 41)),
                    unsafe_add(unsafe_add(h ^ (f & (g ^ h)), convert(KT[7], uint256)), w7))
    e = unsafe_mul(unsafe_add(e, t1) & MASK64, DUP)
    a = unsafe_mul(unsafe_add(t1, unsafe_add((b >> 28) ^ (b >> 34) ^ (b >> 39),
                                             (b & c) | (d & (b | c)))) & MASK64, DUP)
    # round 72: a..h = a b c d e f g h
    t1 = unsafe_add(unsafe_add(h, (e >> 14) ^ (e >> 18) ^ (e >> 41)),
                    unsafe_add(unsafe_add(g ^ (e & (f ^ g)), convert(KT[8], uint256)), w8))
    d = unsafe_mul(unsafe_add(d, t1) & MASK64, DUP)
    h = unsafe_mul(unsafe_add(t1, unsafe_add((a >> 28) ^ (a >> 34) ^ (a >> 39),
                                             (a & b) | (c & (a | b)))) & MASK64, DUP)
    # round 73: a..h = h a b c d e f g
    t1 = unsafe_add(unsafe_add(g, (d >> 14) ^ (d >> 18) ^ (d >> 41)),
                    unsafe_add(unsafe_add(f ^ (d & (e ^ f)), convert(KT[9], uint256)), w9))
    c = unsafe_mul(unsafe_add(c, t1) & MASK64, DUP)
    g = unsafe_mul(unsafe_add(t1, unsafe_add((h >> 28) ^ (h >> 34) ^ (h >> 39),
                                             (h & a) | (b & (h | a)))) & MASK64, DUP)
    # round 74: a..h = g h a b c d e f
    t1 = unsafe_add(unsafe_add(f, (c >> 14) ^ (c >> 18) ^ (c >> 41)),
                    unsafe_add(unsafe_add(e ^ (c & (d ^ e)), convert(KT[10], uint256)), w10))
    b = unsafe_mul(unsafe_add(b, t1) & MASK64, DUP)
    f = unsafe_mul(unsafe_add(t1, unsafe_add((g >> 28) ^ (g >> 34) ^ (g >> 39),
                                             (g & h) | (a & (g | h)))) & MASK64, DUP)
    # round 75: a..h = f g h a b c d e
    t1 = unsafe_add(unsafe_add(e, (b >> 14) ^ (b >> 18) ^ (b >> 41)),
                    unsafe_add(unsafe_add(d ^ (b & (c ^ d)), convert(KT[11], uint256)), w11))
    a = unsafe_mul(unsafe_add(a, t1) & MASK64, DUP)
    e = unsafe_mul(unsafe_add(t1, unsafe_add((f >> 28) ^ (f >> 34) ^ (f >> 39),
                                             (f & g) | (h & (f | g)))) & MASK64, DUP)
    # round 76: a..h = e f g h a b c d
    t1 = unsafe_add(unsafe_add(d, (a >> 14) ^ (a >> 18) ^ (a >> 41)),
                    unsafe_add(unsafe_add(c ^ (a & (b ^ c)), convert(KT[12], uint256)), w12))
    h = unsafe_mul(unsafe_add(h, t1) & MASK64, DUP)
    d = unsafe_mul(unsafe_add(t1, unsafe_add((e >> 28) ^ (e >> 34) ^ (e >> 39),
                                             (e & f) | (g & (e | f)))) & MASK64, DUP)
    # round 77: a..h = d e f g h a b c
    t1 = unsafe_add(unsafe_add(c, (h >> 14) ^ (h >> 18) ^ (h >> 41)),
                    unsafe_add(unsafe_add(b ^ (h & (a ^ b)), convert(KT[13], uint256)), w13))
    g = unsafe_mul(unsafe_add(g, t1) & MASK64, DUP)
    c = unsafe_mul(unsafe_add(t1, unsafe_add((d >> 28) ^ (d >> 34) ^ (d >> 39),
                                             (d & e) | (f & (d | e)))) & MASK64, DUP)
    # round 78: a..h = c d e f g h a b
    t1 = unsafe_add(unsafe_add(b, (g >> 14) ^ (g >> 18) ^ (g >> 41)),
                    unsafe_add(unsafe_add(a ^ (g & (h ^ a)), convert(KT[14], uint256)), w14))
    f = unsafe_mul(unsafe_add(f, t1) & MASK64, DUP)
    b = unsafe_mul(unsafe_add(t1, unsafe_add((c >> 28) ^ (c >> 34) ^ (c >> 39),
                                             (c & d) | (e & (c | d)))) & MASK64, DUP)
    # round 79: a..h = b c d e f g h a
    t1 = unsafe_add(unsafe_add(a, (f >> 14) ^ (f >> 18) ^ (f >> 41)),
                    unsafe_add(unsafe_add(h ^ (f & (g ^ h)), convert(KT[15], uint256)), w15))
    e = unsafe_mul(unsafe_add(e, t1) & MASK64, DUP)
    a = unsafe_mul(unsafe_add(t1, unsafe_add((b >> 28) ^ (b >> 34) ^ (b >> 39),
                                             (b & c) | (d & (b | c)))) & MASK64, DUP)
    # Low 64 bits of (word + doubled variable) == word + variable (mod 2**64).
    return [
        unsafe_add(hv[0], a) & MASK64, unsafe_add(hv[1], b) & MASK64,
        unsafe_add(hv[2], c) & MASK64, unsafe_add(hv[3], d) & MASK64,
        unsafe_add(hv[4], e) & MASK64, unsafe_add(hv[5], f) & MASK64,
        unsafe_add(hv[6], g) & MASK64, unsafe_add(hv[7], h) & MASK64,
    ]


@internal
@pure
def _finish(hv: uint256[8], tail: uint256[4], total_len: uint256) -> uint256[8]:
    """
    @dev Message padding (FIPS 180-4 section 5.1.2) and the last one or two
         compressions.
    @param hv        State after all whole blocks of the message.
    @param tail      The last total_len % 128 message bytes as four big-endian
                     words, zero past the end of the message.
    @param total_len Message length in bytes.
    @return The final hash value H(N).
    """
    # The 128-bit length field must hold total_len * 8.
    assert total_len < 2**125, "sha512: message too long"
    r: uint256 = total_len & 127
    blk: uint256[4] = tail
    blk[r >> 5] |= 128 << ((31 - (r & 31)) << 3)  # byte 0x80 right after the message
    if r < 112:
        # One final block: the bit length fills its last 16 bytes.
        return self._compress(hv, blk[0], blk[1], blk[2], blk[3] | (total_len << 3))
    # No room for the length: finish this block, then a zero block ending in it.
    return self._compress(self._compress(hv, blk[0], blk[1], blk[2], blk[3]), 0, 0, 0, total_len << 3)


@internal
@pure
def _iv() -> uint256[8]:
    return [
        convert(IV[0], uint256), convert(IV[1], uint256), convert(IV[2], uint256), convert(IV[3], uint256),
        convert(IV[4], uint256), convert(IV[5], uint256), convert(IV[6], uint256), convert(IV[7], uint256),
    ]


@internal
@pure
def _digest(hv: uint256[8]) -> bytes32[2]:
    # H0 || H1 || ... || H7, big-endian.
    return [
        convert((hv[0] << 192) | (hv[1] << 128) | (hv[2] << 64) | hv[3], bytes32),
        convert((hv[4] << 192) | (hv[5] << 128) | (hv[6] << 64) | hv[7], bytes32),
    ]


@internal
@pure
def _refget_id(digest24: bytes24) -> String[35]:
    """
    @dev "SQ." + base64url(digest24) (RFC 4648 section 5). 24 bytes are exactly
         32 characters, so there is no padding. All 32 characters are produced
         at once inside one word, one character per byte.
    """
    x: uint256 = convert(digest24, uint256)  # the 192-bit big-endian value
    # Spread the 32 six-bit groups into the 32 bytes of x, most significant
    # first, halving the field width each step: 48-bit fields into 64-bit
    # lanes, then 24 into 32, 12 into 16 and 6 into 8 bits.
    m48: uint256 = 2**48 - 1
    x = ((x << 48) & (m48 << 192)) | ((x << 32) & (m48 << 128)) | ((x << 16) & (m48 << 64)) | (x & m48)
    x = ((x << 8) & (((2**24 - 1) << 32) * LANES64)) | (x & ((2**24 - 1) * LANES64))
    x = ((x << 4) & (((2**12 - 1) << 16) * LANES32)) | (x & ((2**12 - 1) * LANES32))
    x = ((x << 2) & ((63 << 8) * LANES16)) | (x & (63 * LANES16))
    # Map every byte v (0..63) to its character: "A" + v, plus 6 from v = 26
    # ("a"), minus 75 from v = 52 ("0"), minus 13 at v >= 62 ("-"), plus 49 at
    # v = 63 ("_"). geK has a 1 in each byte with v >= K: bit 7 of v + 128 - K.
    # No byte ever carries or borrows into its neighbour.
    ge26: uint256 = (unsafe_add(x, 102 * LANES8) >> 7) & LANES8
    ge52: uint256 = (unsafe_add(x, 76 * LANES8) >> 7) & LANES8
    ge62: uint256 = (unsafe_add(x, 66 * LANES8) >> 7) & LANES8
    ge63: uint256 = (unsafe_add(x, 65 * LANES8) >> 7) & LANES8
    x = unsafe_sub(
        unsafe_add(unsafe_add(x, 65 * LANES8), unsafe_add(unsafe_mul(ge26, 6), unsafe_mul(ge63, 49))),
        unsafe_add(unsafe_mul(ge52, 75), unsafe_mul(ge62, 13)),
    )
    return convert(concat(b"SQ.", convert(x, bytes32)), String[35])


# ---------------------------------------------------------------------------
# External API
# ---------------------------------------------------------------------------
# sha512() and sha512t24u() repeat the same absorb-and-pad code on purpose: a
# Bytes argument passed to an internal function is copied, and the second 16 KiB
# buffer costs about 7.8k gas per call (measured), a fifth of hashing a short
# message.

@external
@pure
def iv() -> uint256[8]:
    """
    @notice SHA-512 initial hash value H(0): the state to start update() from.
    """
    return self._iv()


@external
@pure
def sha512(data: Bytes[MAX_ONESHOT]) -> bytes32[2]:
    """
    @notice SHA-512 of `data` (at most 16384 bytes).
    @return The 64-byte digest as two big-endian words [digest[0:32], digest[32:64]].
    """
    n: uint256 = len(data)
    hv: uint256[8] = self._iv()
    for i: uint256 in range(n >> 7, bound=MAX_ONESHOT // 128):
        o: uint256 = i << 7
        hv = self._compress(
            hv,
            extract32(data, o, output_type=uint256),
            extract32(data, unsafe_add(o, 32), output_type=uint256),
            extract32(data, unsafe_add(o, 64), output_type=uint256),
            extract32(data, unsafe_add(o, 96), output_type=uint256),
        )
    # The last n % 128 bytes as four big-endian words, zero past the end of data.
    t: uint256[4] = empty(uint256[4])
    if n < 32:
        # Shorter than one word: zero-extend, then read it whole.
        t[0] = extract32(concat(data, empty(bytes32)), 0, output_type=uint256)
    else:
        base: uint256 = n - (n & 127)
        for q: uint256 in range(4):
            off: uint256 = unsafe_add(base, q << 5)
            if off >= n:
                break
            if unsafe_add(off, 32) <= n:
                t[q] = extract32(data, off, output_type=uint256)
            else:
                # Partial last word: the 32 bytes ending at n, shifted up by the
                # overhang so that the bytes past the end of data become zero.
                overhang: uint256 = unsafe_sub(unsafe_add(off, 32), n)
                t[q] = extract32(data, unsafe_sub(n, 32), output_type=uint256) << (overhang << 3)
    return self._digest(self._finish(hv, t, n))


@external
@pure
def sha512t24u(data: Bytes[MAX_ONESHOT]) -> bytes24:
    """
    @notice GA4GH sha512t24u of `data`: the first 24 bytes of SHA-512(data).
    @dev For a refget sequence digest pass the sequence as uppercase ASCII;
         refget_id() turns the result into "SQ.<base64url>".
    """
    n: uint256 = len(data)
    hv: uint256[8] = self._iv()
    for i: uint256 in range(n >> 7, bound=MAX_ONESHOT // 128):
        o: uint256 = i << 7
        hv = self._compress(
            hv,
            extract32(data, o, output_type=uint256),
            extract32(data, unsafe_add(o, 32), output_type=uint256),
            extract32(data, unsafe_add(o, 64), output_type=uint256),
            extract32(data, unsafe_add(o, 96), output_type=uint256),
        )
    # The last n % 128 bytes as four big-endian words, zero past the end of data.
    t: uint256[4] = empty(uint256[4])
    if n < 32:
        # Shorter than one word: zero-extend, then read it whole.
        t[0] = extract32(concat(data, empty(bytes32)), 0, output_type=uint256)
    else:
        base: uint256 = n - (n & 127)
        for q: uint256 in range(4):
            off: uint256 = unsafe_add(base, q << 5)
            if off >= n:
                break
            if unsafe_add(off, 32) <= n:
                t[q] = extract32(data, off, output_type=uint256)
            else:
                # Partial last word: the 32 bytes ending at n, shifted up by the
                # overhang so that the bytes past the end of data become zero.
                overhang: uint256 = unsafe_sub(unsafe_add(off, 32), n)
                t[q] = extract32(data, unsafe_sub(n, 32), output_type=uint256) << (overhang << 3)
    hv = self._finish(hv, t, n)
    # H0 || H1 || H2 are the first 24 bytes of the digest.
    return convert(slice(convert((hv[0] << 192) | (hv[1] << 128) | (hv[2] << 64), bytes32), 0, 24), bytes24)


@external
@pure
def refget_id(digest24: bytes24) -> String[35]:
    """
    @notice Formats a sha512t24u digest as a GA4GH refget identifier: "SQ." + base64url, no padding.
    @dev    refget_id(sha512t24u(seq)) for sequences up to 16384 bytes; for longer
            ones pass the first 24 bytes of finalize(...)[0].
    """
    return self._refget_id(digest24)


@external
@pure
def update(h: uint256[8], data: Bytes[MAX_UPDATE]) -> uint256[8]:
    """
    @notice Absorbs whole 128-byte blocks into a running SHA-512 state.
    @dev    Streaming protocol; every step can be a separate transaction:
              state = iv()
              state = update(state, chunk)  # repeat; len(chunk) % 128 == 0, <= 65536 bytes
              digest = finalize(state, tail, total_len)
            tail is the last total_len % 128 bytes of the message.
    @param h    Current state: iv() or the result of the previous update().
    @param data Whole blocks only: len(data) must be a multiple of 128.
    @return The new state, eight 64-bit words.
    """
    assert len(data) & 127 == 0, "sha512: data must be whole 128-byte blocks"
    for x: uint256 in h:
        assert x <= MASK64, "sha512: state word exceeds 64 bits"
    hv: uint256[8] = h
    for i: uint256 in range(len(data) >> 7, bound=MAX_UPDATE // 128):
        o: uint256 = i << 7
        hv = self._compress(
            hv,
            extract32(data, o, output_type=uint256),
            extract32(data, unsafe_add(o, 32), output_type=uint256),
            extract32(data, unsafe_add(o, 64), output_type=uint256),
            extract32(data, unsafe_add(o, 96), output_type=uint256),
        )
    return hv


@external
@pure
def finalize(h: uint256[8], tail: Bytes[128], total_len: uint256) -> bytes32[2]:
    """
    @notice Pads the last partial block and returns the digest of the streamed message.
    @param h         State after all whole blocks were absorbed with update().
    @param tail      The last total_len % 128 bytes of the message (empty if none).
    @param total_len Total message length in bytes: all update() data plus tail.
    @return [digest[0:32], digest[32:64]]; sha512t24u is the first 24 bytes of digest[0:32].
    """
    for x: uint256 in h:
        assert x <= MASK64, "sha512: state word exceeds 64 bits"
    assert len(tail) == total_len % 128, "sha512: tail length must be total_len % 128"
    # Zero-extend so that four whole words can be read.
    buf: Bytes[256] = concat(tail, empty(bytes32), empty(bytes32), empty(bytes32), empty(bytes32))
    words: uint256[4] = [
        extract32(buf, 0, output_type=uint256),
        extract32(buf, 32, output_type=uint256),
        extract32(buf, 64, output_type=uint256),
        extract32(buf, 96, output_type=uint256),
    ]
    return self._digest(self._finish(h, words, total_len))


@external
@pure
def update_words(h: uint256[8], words: DynArray[uint256, 2048]) -> uint256[8]:
    """
    @notice update() over big-endian 32-byte words, for callers that build the message in words
            (e.g. GsqAlias turning packed symbol codes into letters): 4 words per block.
    """
    assert len(words) & 3 == 0, "sha512: words must be whole 128-byte blocks"
    for x: uint256 in h:
        assert x <= MASK64, "sha512: state word exceeds 64 bits"
    hv: uint256[8] = h
    for i: uint256 in range(len(words) >> 2, bound=512):
        o: uint256 = i << 2
        hv = self._compress(hv, words[o], words[o + 1], words[o + 2], words[o + 3])
    return hv


@external
@pure
def finalize_words(h: uint256[8], tail: uint256[4], total_len: uint256) -> bytes32[2]:
    """
    @notice finalize() with the last total_len % 128 bytes given as four big-endian words, zero
            past the end of the message.
    """
    for x: uint256 in h:
        assert x <= MASK64, "sha512: state word exceeds 64 bits"
    r: uint256 = total_len & 127
    for k: uint256 in range(4):
        lo: uint256 = k << 5
        if r <= lo:
            assert tail[k] == 0, "sha512: tail beyond message"
        elif r < lo + 32:
            assert tail[k] & ((1 << ((lo + 32 - r) << 3)) - 1) == 0, "sha512: tail beyond message"
    return self._digest(self._finish(h, tail, total_len))
