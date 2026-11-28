// gl1-seq v3, JavaScript port: hash primitives.
//
// Keccak-256 (the EVM KECCAK256: original Keccak padding 0x01, not SHA3's 0x06), SHA-512 (for the
// GA4GH refget alias) and MD5 (refget v1 / CRAM M5). Synchronous, dependency-free, Uint8Array in
// and out; 64-bit words are handled as 32-bit halves, so no BigInt is used here. The module runs
// unchanged in browsers, Deno, Bun and Node.

// ------------------------------------------------------------------------------- Keccak-256
const KECCAK_RATE = 136; // bytes: 1600 - 2 * 256 bits

// Round constants (FIPS 202, Table 5), split into 32-bit halves at load time.
const RC64 = [
  0x0000000000000001n, 0x0000000000008082n, 0x800000000000808An, 0x8000000080008000n,
  0x000000000000808Bn, 0x0000000080000001n, 0x8000000080008081n, 0x8000000000008009n,
  0x000000000000008An, 0x0000000000000088n, 0x0000000080008009n, 0x000000008000000An,
  0x000000008000808Bn, 0x800000000000008Bn, 0x8000000000008089n, 0x8000000000008003n,
  0x8000000000008002n, 0x8000000000000080n, 0x000000000000800An, 0x800000008000000An,
  0x8000000080008081n, 0x8000000000008080n, 0x0000000080000001n, 0x8000000080008008n,
];
const RC_LO = new Int32Array(24);
const RC_HI = new Int32Array(24);
for (let i = 0; i < 24; i++) {
  RC_LO[i] = Number(RC64[i] & 0xffffffffn) | 0;
  RC_HI[i] = Number(RC64[i] >> 32n) | 0;
}

// Keccak-f[1600], unrolled (generated from the rotation offsets r[x][y] = [[0, 36, 3, 41, 18],
// [1, 44, 10, 45, 2], [62, 6, 43, 15, 61], [28, 55, 25, 21, 56], [27, 20, 39, 8, 14]] and the pi map
// B[y][(2x + 3y) mod 5] = rot(A[x][y], r[x][y])). The state is an Int32Array(50): lane x + 5y holds
// its low 32 bits at 2(x + 5y) and its high 32 bits at 2(x + 5y) + 1.
function keccakF(s) {
  let a0l = s[0], a0h = s[1], a1l = s[2], a1h = s[3], a2l = s[4], a2h = s[5], a3l = s[6], a3h = s[7], a4l = s[8], a4h = s[9],
    a5l = s[10], a5h = s[11], a6l = s[12], a6h = s[13], a7l = s[14], a7h = s[15], a8l = s[16], a8h = s[17], a9l = s[18], a9h = s[19],
    a10l = s[20], a10h = s[21], a11l = s[22], a11h = s[23], a12l = s[24], a12h = s[25], a13l = s[26], a13h = s[27], a14l = s[28], a14h = s[29],
    a15l = s[30], a15h = s[31], a16l = s[32], a16h = s[33], a17l = s[34], a17h = s[35], a18l = s[36], a18h = s[37], a19l = s[38], a19h = s[39],
    a20l = s[40], a20h = s[41], a21l = s[42], a21h = s[43], a22l = s[44], a22h = s[45], a23l = s[46], a23h = s[47], a24l = s[48], a24h = s[49];
  for (let round = 0; round < 24; round++) {
    const c0l = a0l ^ a5l ^ a10l ^ a15l ^ a20l;
    const c0h = a0h ^ a5h ^ a10h ^ a15h ^ a20h;
    const c1l = a1l ^ a6l ^ a11l ^ a16l ^ a21l;
    const c1h = a1h ^ a6h ^ a11h ^ a16h ^ a21h;
    const c2l = a2l ^ a7l ^ a12l ^ a17l ^ a22l;
    const c2h = a2h ^ a7h ^ a12h ^ a17h ^ a22h;
    const c3l = a3l ^ a8l ^ a13l ^ a18l ^ a23l;
    const c3h = a3h ^ a8h ^ a13h ^ a18h ^ a23h;
    const c4l = a4l ^ a9l ^ a14l ^ a19l ^ a24l;
    const c4h = a4h ^ a9h ^ a14h ^ a19h ^ a24h;
    const d0l = c4l ^ ((c1l << 1) | (c1h >>> 31));
    const d0h = c4h ^ ((c1h << 1) | (c1l >>> 31));
    a0l ^= d0l; a0h ^= d0h;
    a5l ^= d0l; a5h ^= d0h;
    a10l ^= d0l; a10h ^= d0h;
    a15l ^= d0l; a15h ^= d0h;
    a20l ^= d0l; a20h ^= d0h;
    const d1l = c0l ^ ((c2l << 1) | (c2h >>> 31));
    const d1h = c0h ^ ((c2h << 1) | (c2l >>> 31));
    a1l ^= d1l; a1h ^= d1h;
    a6l ^= d1l; a6h ^= d1h;
    a11l ^= d1l; a11h ^= d1h;
    a16l ^= d1l; a16h ^= d1h;
    a21l ^= d1l; a21h ^= d1h;
    const d2l = c1l ^ ((c3l << 1) | (c3h >>> 31));
    const d2h = c1h ^ ((c3h << 1) | (c3l >>> 31));
    a2l ^= d2l; a2h ^= d2h;
    a7l ^= d2l; a7h ^= d2h;
    a12l ^= d2l; a12h ^= d2h;
    a17l ^= d2l; a17h ^= d2h;
    a22l ^= d2l; a22h ^= d2h;
    const d3l = c2l ^ ((c4l << 1) | (c4h >>> 31));
    const d3h = c2h ^ ((c4h << 1) | (c4l >>> 31));
    a3l ^= d3l; a3h ^= d3h;
    a8l ^= d3l; a8h ^= d3h;
    a13l ^= d3l; a13h ^= d3h;
    a18l ^= d3l; a18h ^= d3h;
    a23l ^= d3l; a23h ^= d3h;
    const d4l = c3l ^ ((c0l << 1) | (c0h >>> 31));
    const d4h = c3h ^ ((c0h << 1) | (c0l >>> 31));
    a4l ^= d4l; a4h ^= d4h;
    a9l ^= d4l; a9h ^= d4h;
    a14l ^= d4l; a14h ^= d4h;
    a19l ^= d4l; a19h ^= d4h;
    a24l ^= d4l; a24h ^= d4h;
    const b0l = a0l, b0h = a0h;
    const b16l = (a5h << 4) | (a5l >>> 28), b16h = (a5l << 4) | (a5h >>> 28);
    const b7l = (a10l << 3) | (a10h >>> 29), b7h = (a10h << 3) | (a10l >>> 29);
    const b23l = (a15h << 9) | (a15l >>> 23), b23h = (a15l << 9) | (a15h >>> 23);
    const b14l = (a20l << 18) | (a20h >>> 14), b14h = (a20h << 18) | (a20l >>> 14);
    const b10l = (a1l << 1) | (a1h >>> 31), b10h = (a1h << 1) | (a1l >>> 31);
    const b1l = (a6h << 12) | (a6l >>> 20), b1h = (a6l << 12) | (a6h >>> 20);
    const b17l = (a11l << 10) | (a11h >>> 22), b17h = (a11h << 10) | (a11l >>> 22);
    const b8l = (a16h << 13) | (a16l >>> 19), b8h = (a16l << 13) | (a16h >>> 19);
    const b24l = (a21l << 2) | (a21h >>> 30), b24h = (a21h << 2) | (a21l >>> 30);
    const b20l = (a2h << 30) | (a2l >>> 2), b20h = (a2l << 30) | (a2h >>> 2);
    const b11l = (a7l << 6) | (a7h >>> 26), b11h = (a7h << 6) | (a7l >>> 26);
    const b2l = (a12h << 11) | (a12l >>> 21), b2h = (a12l << 11) | (a12h >>> 21);
    const b18l = (a17l << 15) | (a17h >>> 17), b18h = (a17h << 15) | (a17l >>> 17);
    const b9l = (a22h << 29) | (a22l >>> 3), b9h = (a22l << 29) | (a22h >>> 3);
    const b5l = (a3l << 28) | (a3h >>> 4), b5h = (a3h << 28) | (a3l >>> 4);
    const b21l = (a8h << 23) | (a8l >>> 9), b21h = (a8l << 23) | (a8h >>> 9);
    const b12l = (a13l << 25) | (a13h >>> 7), b12h = (a13h << 25) | (a13l >>> 7);
    const b3l = (a18l << 21) | (a18h >>> 11), b3h = (a18h << 21) | (a18l >>> 11);
    const b19l = (a23h << 24) | (a23l >>> 8), b19h = (a23l << 24) | (a23h >>> 8);
    const b15l = (a4l << 27) | (a4h >>> 5), b15h = (a4h << 27) | (a4l >>> 5);
    const b6l = (a9l << 20) | (a9h >>> 12), b6h = (a9h << 20) | (a9l >>> 12);
    const b22l = (a14h << 7) | (a14l >>> 25), b22h = (a14l << 7) | (a14h >>> 25);
    const b13l = (a19l << 8) | (a19h >>> 24), b13h = (a19h << 8) | (a19l >>> 24);
    const b4l = (a24l << 14) | (a24h >>> 18), b4h = (a24h << 14) | (a24l >>> 18);
    a0l = b0l ^ (~b1l & b2l); a0h = b0h ^ (~b1h & b2h);
    a1l = b1l ^ (~b2l & b3l); a1h = b1h ^ (~b2h & b3h);
    a2l = b2l ^ (~b3l & b4l); a2h = b2h ^ (~b3h & b4h);
    a3l = b3l ^ (~b4l & b0l); a3h = b3h ^ (~b4h & b0h);
    a4l = b4l ^ (~b0l & b1l); a4h = b4h ^ (~b0h & b1h);
    a5l = b5l ^ (~b6l & b7l); a5h = b5h ^ (~b6h & b7h);
    a6l = b6l ^ (~b7l & b8l); a6h = b6h ^ (~b7h & b8h);
    a7l = b7l ^ (~b8l & b9l); a7h = b7h ^ (~b8h & b9h);
    a8l = b8l ^ (~b9l & b5l); a8h = b8h ^ (~b9h & b5h);
    a9l = b9l ^ (~b5l & b6l); a9h = b9h ^ (~b5h & b6h);
    a10l = b10l ^ (~b11l & b12l); a10h = b10h ^ (~b11h & b12h);
    a11l = b11l ^ (~b12l & b13l); a11h = b11h ^ (~b12h & b13h);
    a12l = b12l ^ (~b13l & b14l); a12h = b12h ^ (~b13h & b14h);
    a13l = b13l ^ (~b14l & b10l); a13h = b13h ^ (~b14h & b10h);
    a14l = b14l ^ (~b10l & b11l); a14h = b14h ^ (~b10h & b11h);
    a15l = b15l ^ (~b16l & b17l); a15h = b15h ^ (~b16h & b17h);
    a16l = b16l ^ (~b17l & b18l); a16h = b16h ^ (~b17h & b18h);
    a17l = b17l ^ (~b18l & b19l); a17h = b17h ^ (~b18h & b19h);
    a18l = b18l ^ (~b19l & b15l); a18h = b18h ^ (~b19h & b15h);
    a19l = b19l ^ (~b15l & b16l); a19h = b19h ^ (~b15h & b16h);
    a20l = b20l ^ (~b21l & b22l); a20h = b20h ^ (~b21h & b22h);
    a21l = b21l ^ (~b22l & b23l); a21h = b21h ^ (~b22h & b23h);
    a22l = b22l ^ (~b23l & b24l); a22h = b22h ^ (~b23h & b24h);
    a23l = b23l ^ (~b24l & b20l); a23h = b23h ^ (~b24h & b20h);
    a24l = b24l ^ (~b20l & b21l); a24h = b24h ^ (~b20h & b21h);
    a0l ^= RC_LO[round]; a0h ^= RC_HI[round];
  }
  s[0] = a0l; s[1] = a0h; s[2] = a1l; s[3] = a1h; s[4] = a2l; s[5] = a2h; s[6] = a3l; s[7] = a3h; s[8] = a4l; s[9] = a4h;
  s[10] = a5l; s[11] = a5h; s[12] = a6l; s[13] = a6h; s[14] = a7l; s[15] = a7h; s[16] = a8l; s[17] = a8h; s[18] = a9l; s[19] = a9h;
  s[20] = a10l; s[21] = a10h; s[22] = a11l; s[23] = a11h; s[24] = a12l; s[25] = a12h; s[26] = a13l; s[27] = a13h; s[28] = a14l; s[29] = a14h;
  s[30] = a15l; s[31] = a15h; s[32] = a16l; s[33] = a16h; s[34] = a17l; s[35] = a17h; s[36] = a18l; s[37] = a18h; s[38] = a19l; s[39] = a19h;
  s[40] = a20l; s[41] = a20h; s[42] = a21l; s[43] = a21h; s[44] = a22l; s[45] = a22h; s[46] = a23l; s[47] = a23h; s[48] = a24l; s[49] = a24h;
}

function keccakAbsorb(s, src, off) {
  for (let i = 0; i < 34; i++) {
    const p = off + 4 * i;
    s[i] ^= src[p] | (src[p + 1] << 8) | (src[p + 2] << 16) | (src[p + 3] << 24);
  }
  keccakF(s);
}

/** Incremental Keccak-256: `new Keccak256().update(a).update(b).digest()` = keccak256(a | b). */
export class Keccak256 {
  constructor() {
    this.s = new Int32Array(50);
    this.buf = new Uint8Array(KECCAK_RATE);
    this.pos = 0;
    this.finished = false;
  }

  update(data) {
    if (this.finished) throw new Error("Keccak256: update after digest");
    const s = this.s, buf = this.buf;
    let i = 0;
    const n = data.length;
    if (this.pos > 0) {
      const take = Math.min(KECCAK_RATE - this.pos, n);
      buf.set(data.subarray(0, take), this.pos);
      this.pos += take;
      i = take;
      if (this.pos < KECCAK_RATE) return this;
      keccakAbsorb(s, buf, 0);
      this.pos = 0;
    }
    for (; i + KECCAK_RATE <= n; i += KECCAK_RATE) keccakAbsorb(s, data, i);
    if (i < n) {
      buf.set(data.subarray(i), 0);
      this.pos = n - i;
    }
    return this;
  }

  digest() {
    if (this.finished) throw new Error("Keccak256: digest called twice");
    this.finished = true;
    const buf = this.buf;
    buf.fill(0, this.pos);
    buf[this.pos] ^= 0x01;           // Keccak padding (pad10*1 with domain bits 01)
    buf[KECCAK_RATE - 1] ^= 0x80;
    keccakAbsorb(this.s, buf, 0);
    const out = new Uint8Array(32);
    for (let i = 0; i < 8; i++) {
      const w = this.s[i];
      out[4 * i] = w; out[4 * i + 1] = w >>> 8; out[4 * i + 2] = w >>> 16; out[4 * i + 3] = w >>> 24;
    }
    return out;
  }
}

/** Keccak-256 of the concatenation of the given byte arrays (32-byte Uint8Array). */
export function keccak256(...parts) {
  const k = new Keccak256();
  for (const p of parts) k.update(p);
  return k.digest();
}

// ------------------------------------------------------------------------------- SHA-512
const SHA512_K64 = [
  0x428a2f98d728ae22n, 0x7137449123ef65cdn, 0xb5c0fbcfec4d3b2fn, 0xe9b5dba58189dbbcn,
  0x3956c25bf348b538n, 0x59f111f1b605d019n, 0x923f82a4af194f9bn, 0xab1c5ed5da6d8118n,
  0xd807aa98a3030242n, 0x12835b0145706fben, 0x243185be4ee4b28cn, 0x550c7dc3d5ffb4e2n,
  0x72be5d74f27b896fn, 0x80deb1fe3b1696b1n, 0x9bdc06a725c71235n, 0xc19bf174cf692694n,
  0xe49b69c19ef14ad2n, 0xefbe4786384f25e3n, 0x0fc19dc68b8cd5b5n, 0x240ca1cc77ac9c65n,
  0x2de92c6f592b0275n, 0x4a7484aa6ea6e483n, 0x5cb0a9dcbd41fbd4n, 0x76f988da831153b5n,
  0x983e5152ee66dfabn, 0xa831c66d2db43210n, 0xb00327c898fb213fn, 0xbf597fc7beef0ee4n,
  0xc6e00bf33da88fc2n, 0xd5a79147930aa725n, 0x06ca6351e003826fn, 0x142929670a0e6e70n,
  0x27b70a8546d22ffcn, 0x2e1b21385c26c926n, 0x4d2c6dfc5ac42aedn, 0x53380d139d95b3dfn,
  0x650a73548baf63den, 0x766a0abb3c77b2a8n, 0x81c2c92e47edaee6n, 0x92722c851482353bn,
  0xa2bfe8a14cf10364n, 0xa81a664bbc423001n, 0xc24b8b70d0f89791n, 0xc76c51a30654be30n,
  0xd192e819d6ef5218n, 0xd69906245565a910n, 0xf40e35855771202an, 0x106aa07032bbd1b8n,
  0x19a4c116b8d2d0c8n, 0x1e376c085141ab53n, 0x2748774cdf8eeb99n, 0x34b0bcb5e19b48a8n,
  0x391c0cb3c5c95a63n, 0x4ed8aa4ae3418acbn, 0x5b9cca4f7763e373n, 0x682e6ff3d6b2b8a3n,
  0x748f82ee5defb2fcn, 0x78a5636f43172f60n, 0x84c87814a1f0ab72n, 0x8cc702081a6439ecn,
  0x90befffa23631e28n, 0xa4506cebde82bde9n, 0xbef9a3f7b2c67915n, 0xc67178f2e372532bn,
  0xca273eceea26619cn, 0xd186b8c721c0c207n, 0xeada7dd6cde0eb1en, 0xf57d4f7fee6ed178n,
  0x06f067aa72176fban, 0x0a637dc5a2c898a6n, 0x113f9804bef90daen, 0x1b710b35131c471bn,
  0x28db77f523047d84n, 0x32caab7b40c72493n, 0x3c9ebe0a15c9bebcn, 0x431d67c49c100d4cn,
  0x4cc5d4becb3e42b6n, 0x597f299cfc657e2an, 0x5fcb6fab3ad6faecn, 0x6c44198c4a475817n,
];
const SHA512_IV64 = [
  0x6a09e667f3bcc908n, 0xbb67ae8584caa73bn, 0x3c6ef372fe94f82bn, 0xa54ff53a5f1d36f1n,
  0x510e527fade682d1n, 0x9b05688c2b3e6c1fn, 0x1f83d9abfb41bd6bn, 0x5be0cd19137e2179n,
];
const SK_HI = new Int32Array(80);
const SK_LO = new Int32Array(80);
for (let i = 0; i < 80; i++) {
  SK_HI[i] = Number(SHA512_K64[i] >> 32n) | 0;
  SK_LO[i] = Number(SHA512_K64[i] & 0xffffffffn) | 0;
}
const W_HI = new Int32Array(80);
const W_LO = new Int32Array(80);

function sha512Block(H, src, off) {
  const wh = W_HI, wl = W_LO;
  for (let i = 0; i < 16; i++) {
    const p = off + 8 * i;
    wh[i] = (src[p] << 24) | (src[p + 1] << 16) | (src[p + 2] << 8) | src[p + 3];
    wl[i] = (src[p + 4] << 24) | (src[p + 5] << 16) | (src[p + 6] << 8) | src[p + 7];
  }
  for (let i = 16; i < 80; i++) {
    // s0 = rotr(w[i-15], 1) ^ rotr(w[i-15], 8) ^ (w[i-15] >>> 7)
    let xh = wh[i - 15], xl = wl[i - 15];
    const s0h = ((xh >>> 1) | (xl << 31)) ^ ((xh >>> 8) | (xl << 24)) ^ (xh >>> 7);
    const s0l = ((xl >>> 1) | (xh << 31)) ^ ((xl >>> 8) | (xh << 24)) ^ ((xl >>> 7) | (xh << 25));
    // s1 = rotr(w[i-2], 19) ^ rotr(w[i-2], 61) ^ (w[i-2] >>> 6)
    xh = wh[i - 2]; xl = wl[i - 2];
    const s1h = ((xh >>> 19) | (xl << 13)) ^ ((xl >>> 29) | (xh << 3)) ^ (xh >>> 6);
    const s1l = ((xl >>> 19) | (xh << 13)) ^ ((xh >>> 29) | (xl << 3)) ^ ((xl >>> 6) | (xh << 26));
    const lo = (s0l >>> 0) + (s1l >>> 0) + (wl[i - 7] >>> 0) + (wl[i - 16] >>> 0);
    wl[i] = lo | 0;
    wh[i] = (s0h + s1h + wh[i - 7] + wh[i - 16] + Math.floor(lo / 4294967296)) | 0;
  }
  let ah = H[0], al = H[1], bh = H[2], bl = H[3], chh = H[4], cl = H[5], dh = H[6], dl = H[7];
  let eh = H[8], el = H[9], fh = H[10], fl = H[11], gh = H[12], gl = H[13], hh = H[14], hl = H[15];
  for (let i = 0; i < 80; i++) {
    // S1 = rotr(e, 14) ^ rotr(e, 18) ^ rotr(e, 41)
    const S1h = ((eh >>> 14) | (el << 18)) ^ ((eh >>> 18) | (el << 14)) ^ ((el >>> 9) | (eh << 23));
    const S1l = ((el >>> 14) | (eh << 18)) ^ ((el >>> 18) | (eh << 14)) ^ ((eh >>> 9) | (el << 23));
    const chH = (eh & fh) ^ (~eh & gh);
    const chL = (el & fl) ^ (~el & gl);
    const t1l = (hl >>> 0) + (S1l >>> 0) + (chL >>> 0) + (SK_LO[i] >>> 0) + (wl[i] >>> 0);
    const t1h = hh + S1h + chH + SK_HI[i] + wh[i] + Math.floor(t1l / 4294967296);
    // S0 = rotr(a, 28) ^ rotr(a, 34) ^ rotr(a, 39)
    const S0h = ((ah >>> 28) | (al << 4)) ^ ((al >>> 2) | (ah << 30)) ^ ((al >>> 7) | (ah << 25));
    const S0l = ((al >>> 28) | (ah << 4)) ^ ((ah >>> 2) | (al << 30)) ^ ((ah >>> 7) | (al << 25));
    const mjH = (ah & bh) ^ (ah & chh) ^ (bh & chh);
    const mjL = (al & bl) ^ (al & cl) ^ (bl & cl);
    const t2l = (S0l >>> 0) + (mjL >>> 0);
    const t2h = S0h + mjH + Math.floor(t2l / 4294967296);
    hh = gh; hl = gl;
    gh = fh; gl = fl;
    fh = eh; fl = el;
    const elo = (dl >>> 0) + (t1l >>> 0);
    eh = (dh + t1h + Math.floor(elo / 4294967296)) | 0;
    el = elo | 0;
    dh = chh; dl = cl;
    chh = bh; cl = bl;
    bh = ah; bl = al;
    const alo = (t1l >>> 0) + (t2l >>> 0);
    ah = (t1h + t2h + Math.floor(alo / 4294967296)) | 0;
    al = alo | 0;
  }
  const add = (k, xh, xl) => {
    const lo = (H[k + 1] >>> 0) + (xl >>> 0);
    H[k] = (H[k] + xh + Math.floor(lo / 4294967296)) | 0;
    H[k + 1] = lo | 0;
  };
  add(0, ah, al); add(2, bh, bl); add(4, chh, cl); add(6, dh, dl);
  add(8, eh, el); add(10, fh, fl); add(12, gh, gl); add(14, hh, hl);
}

/** SHA-512 of a byte array (64-byte Uint8Array). */
export function sha512(data) {
  const H = new Int32Array(16);
  for (let i = 0; i < 8; i++) {
    H[2 * i] = Number(SHA512_IV64[i] >> 32n) | 0;
    H[2 * i + 1] = Number(SHA512_IV64[i] & 0xffffffffn) | 0;
  }
  const n = data.length;
  let off = 0;
  for (; off + 128 <= n; off += 128) sha512Block(H, data, off);
  const rest = n - off;
  const tail = new Uint8Array(rest < 112 ? 128 : 256);
  tail.set(data.subarray(off), 0);
  tail[rest] = 0x80;
  // 128-bit big-endian bit length; inputs are below 2^53 bytes, so only the low 64 bits are used
  const bitsHi = Math.floor(n / 0x20000000);
  const bitsLo = (n % 0x20000000) * 8;
  const e = tail.length;
  tail[e - 8] = bitsHi >>> 24; tail[e - 7] = bitsHi >>> 16; tail[e - 6] = bitsHi >>> 8; tail[e - 5] = bitsHi;
  tail[e - 4] = bitsLo >>> 24; tail[e - 3] = bitsLo >>> 16; tail[e - 2] = bitsLo >>> 8; tail[e - 1] = bitsLo;
  for (let p = 0; p < e; p += 128) sha512Block(H, tail, p);
  const out = new Uint8Array(64);
  for (let i = 0; i < 16; i++) {
    const w = H[i];
    out[4 * i] = w >>> 24; out[4 * i + 1] = w >>> 16; out[4 * i + 2] = w >>> 8; out[4 * i + 3] = w;
  }
  return out;
}

// ------------------------------------------------------------------------------- MD5
const MD5_K = new Int32Array([
  0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
  0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
  0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
  0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
  0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
  0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
  0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
  0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
]);
const MD5_S = [7, 12, 17, 22, 5, 9, 14, 20, 4, 11, 16, 23, 6, 10, 15, 21];
const MD5_M = new Int32Array(16);

function md5Block(st, src, off) {
  const M = MD5_M;
  for (let i = 0; i < 16; i++) {
    const p = off + 4 * i;
    M[i] = src[p] | (src[p + 1] << 8) | (src[p + 2] << 16) | (src[p + 3] << 24);
  }
  let a = st[0], b = st[1], c = st[2], d = st[3];
  for (let i = 0; i < 64; i++) {
    let f, g;
    const r = i >> 4;
    if (r === 0) { f = (b & c) | (~b & d); g = i; }
    else if (r === 1) { f = (b & d) | (c & ~d); g = (5 * i + 1) & 15; }
    else if (r === 2) { f = b ^ c ^ d; g = (3 * i + 5) & 15; }
    else { f = c ^ (b | ~d); g = (7 * i) & 15; }
    const s = MD5_S[(r << 2) | (i & 3)];
    const t = (a + f + MD5_K[i] + M[g]) | 0;
    a = d; d = c; c = b;
    b = (b + ((t << s) | (t >>> (32 - s)))) | 0;
  }
  st[0] = (st[0] + a) | 0; st[1] = (st[1] + b) | 0; st[2] = (st[2] + c) | 0; st[3] = (st[3] + d) | 0;
}

/** MD5 of a byte array (16-byte Uint8Array). */
export function md5(data) {
  const st = new Int32Array([0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476]);
  const n = data.length;
  let off = 0;
  for (; off + 64 <= n; off += 64) md5Block(st, data, off);
  const rest = n - off;
  const tail = new Uint8Array(rest < 56 ? 64 : 128);
  tail.set(data.subarray(off), 0);
  tail[rest] = 0x80;
  const bitsLo = (n % 0x20000000) * 8;      // 64-bit little-endian bit length
  const bitsHi = Math.floor(n / 0x20000000);
  const e = tail.length;
  tail[e - 8] = bitsLo; tail[e - 7] = bitsLo >>> 8; tail[e - 6] = bitsLo >>> 16; tail[e - 5] = bitsLo >>> 24;
  tail[e - 4] = bitsHi; tail[e - 3] = bitsHi >>> 8; tail[e - 2] = bitsHi >>> 16; tail[e - 1] = bitsHi >>> 24;
  for (let p = 0; p < e; p += 64) md5Block(st, tail, p);
  const out = new Uint8Array(16);
  for (let i = 0; i < 4; i++) {
    const w = st[i];
    out[4 * i] = w; out[4 * i + 1] = w >>> 8; out[4 * i + 2] = w >>> 16; out[4 * i + 3] = w >>> 24;
  }
  return out;
}
