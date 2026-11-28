// gl1-seq v3, JavaScript port: the normative core (SPEC.md sections 1-6).
//
//   hashing and integers (§1), profiles and normalization (§2), canonical leaves (§3),
//   content-defined segmentation (§4), internal nodes and sequence ids (§5), range and path
//   proofs (§6), plus the local-validity checker of THEORY.md Theorem 2.
//
// Plain ES2020 module, no dependencies, synchronous. Bytes are Uint8Array. Lengths and positions
// are JavaScript numbers (exact below 2^53, far beyond any real sequence); 64-bit hash arithmetic
// (mix64) runs on 32-bit halves in the hot loops and is also exposed with BigInt.

import { keccak256, Keccak256 } from "./hash.mjs";

export { keccak256, Keccak256 } from "./hash.mjs";

// ------------------------------------------------------------------------------- constants
export const SPEC_VERSION = 3;
export const D_LEAF = 0x00;     // sequence leaf or record page: K(0x00 | leaf)
export const D_NODE = 0x01;     // internal node (its bytes start with 0x01)
export const D_SEQ = 0x02;      // sequence id
export const D_RTREE = 0x03;    // record-tree id
export const D_VIEW = 0x04;     // sequence + annotation layers
export const D_DERIV = 0x05;    // derivation receipt
export const D_COMMIT = 0x06;   // commit
export const D_RECFLAG = 0x07;  // per-record hash used only for page boundaries
export const D_META = 0x08;     // metadata digest
export const D_ALIAS = 0x09;    // reserved: external alias claims

// ------------------------------------------------------------------------------- errors
export class GsqError extends Error {
  constructor(message) {
    super(message);
    this.name = this.constructor.name;
  }
}
export class NormalizationError extends GsqError {}
export class LeafError extends GsqError {}
export class TreeError extends GsqError {}
export class ProofError extends GsqError {}
export class RecordError extends GsqError {}
export class DeltaError extends GsqError {}

// ------------------------------------------------------------------------------- bytes
const HEX_PAIRS = [];
for (let i = 0; i < 256; i++) HEX_PAIRS.push((i < 16 ? "0" : "") + i.toString(16));

/** Lowercase hex without a prefix. */
export function hexOf(bytes) {
  let s = "";
  for (let i = 0; i < bytes.length; i++) s += HEX_PAIRS[bytes[i]];
  return s;
}

/** "0x"-prefixed lowercase hex, the form used throughout the JSON vectors and proofs. */
export function toHex(bytes) {
  return "0x" + hexOf(bytes);
}

function hexDigit(c) {
  if (c >= 48 && c <= 57) return c - 48;
  if (c >= 97 && c <= 102) return c - 87;
  if (c >= 65 && c <= 70) return c - 55;
  return -1;
}

/** Bytes of a hex string, with or without "0x". */
export function fromHex(s) {
  if (typeof s !== "string") throw new TypeError("hex string expected");
  const i0 = s.length >= 2 && s[0] === "0" && (s[1] === "x" || s[1] === "X") ? 2 : 0;
  const n = s.length - i0;
  if (n % 2) throw new GsqError("odd-length hex string");
  const out = new Uint8Array(n >> 1);
  for (let j = 0; j < out.length; j++) {
    const hi = hexDigit(s.charCodeAt(i0 + 2 * j));
    const lo = hexDigit(s.charCodeAt(i0 + 2 * j + 1));
    if (hi < 0 || lo < 0) throw new GsqError("invalid hex string");
    out[j] = (hi << 4) | lo;
  }
  return out;
}

/** Bytes from a Uint8Array, an ArrayBuffer (or view), an array of 0..255, or a "0x" hex string. */
export function bytesArg(x, what = "bytes") {
  if (x instanceof Uint8Array) return x;
  if (typeof x === "string") {
    if (x.startsWith("0x") || x.startsWith("0X")) return fromHex(x);
    throw new TypeError(`${what}: a string must be "0x"-prefixed hex`);
  }
  if (x instanceof ArrayBuffer) return new Uint8Array(x);
  if (ArrayBuffer.isView(x)) return new Uint8Array(x.buffer, x.byteOffset, x.byteLength);
  if (Array.isArray(x)) {
    const out = new Uint8Array(x.length);
    for (let i = 0; i < x.length; i++) {
      const v = x[i];
      if (!Number.isInteger(v) || v < 0 || v > 255) throw new TypeError(`${what}: array values must be 0..255`);
      out[i] = v;
    }
    return out;
  }
  throw new TypeError(`${what}: expected bytes`);
}

/** A byte argument that must have an exact length (ids, hashes, authors). */
export function bytesN(x, n, what = "value") {
  const b = bytesArg(x, what);
  if (b.length !== n) throw new GsqError(`${what} must be ${n} bytes`);
  return b;
}

export function concatBytes(...parts) {
  let n = 0;
  for (const p of parts) n += p.length;
  const out = new Uint8Array(n);
  let o = 0;
  for (const p of parts) {
    out.set(p, o);
    o += p.length;
  }
  return out;
}

export function equalBytes(a, b) {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

/** Lexicographic comparison (-1, 0, 1); equals unsigned big-endian order for equal lengths. */
export function compareBytes(a, b) {
  const n = Math.min(a.length, b.length);
  for (let i = 0; i < n; i++) if (a[i] !== b[i]) return a[i] < b[i] ? -1 : 1;
  return a.length === b.length ? 0 : (a.length < b.length ? -1 : 1);
}

/** ASCII string -> bytes (throws on any character above 0x7F). */
export function asciiBytes(s) {
  const out = new Uint8Array(s.length);
  for (let i = 0; i < s.length; i++) {
    const c = s.charCodeAt(i);
    if (c > 0x7f) throw new GsqError(`non-ASCII character at index ${i}`);
    out[i] = c;
  }
  return out;
}

/** Bytes -> string, one character per byte. */
export function bytesToAscii(b) {
  let s = "";
  for (let i = 0; i < b.length; i += 8192) s += String.fromCharCode.apply(null, b.subarray(i, i + 8192));
  return s;
}

// ------------------------------------------------------------------------------- integers
const TWO32 = 4294967296;

/** A non-negative or negative integer as a JS number, exact (number, BigInt or decimal string). */
export function toSafeInt(x, what = "value") {
  if (typeof x === "number") {
    if (Number.isSafeInteger(x)) return x;
  } else if (typeof x === "bigint") {
    if (x >= -9007199254740991n && x <= 9007199254740991n) return Number(x);
  } else if (typeof x === "string" && /^-?[0-9]+$/.test(x)) {
    const v = BigInt(x);
    if (v >= -9007199254740991n && v <= 9007199254740991n) return Number(v);
  }
  throw new GsqError(`${what} must be an integer of magnitude below 2^53`);
}

export function readU16(b, i) {
  return (b[i] << 8) | b[i + 1];
}

export function readU32(b, i) {
  return ((b[i] << 24) | (b[i + 1] << 16) | (b[i + 2] << 8) | b[i + 3]) >>> 0;
}

/** u64 as a number; throws if it is 2^53 or more. */
export function readU64(b, i) {
  const hi = readU32(b, i);
  if (hi >= 0x200000) throw new GsqError("u64 value of 2^53 or more is not supported");
  return hi * TWO32 + readU32(b, i + 4);
}

export function readU64Big(b, i) {
  return (BigInt(readU32(b, i)) << 32n) | BigInt(readU32(b, i + 4));
}

export function writeU16(out, i, x) {
  out[i] = x >>> 8;
  out[i + 1] = x;
}

export function writeU32(out, i, x) {
  out[i] = x >>> 24;
  out[i + 1] = x >>> 16;
  out[i + 2] = x >>> 8;
  out[i + 3] = x;
}

/** Writes a u64 (a non-negative safe integer or a BigInt below 2^64). */
export function writeU64(out, i, x) {
  if (typeof x === "bigint") {
    if (x < 0n || x >= 1n << 64n) throw new GsqError("u64 out of range");
    writeU32(out, i, Number(x >> 32n));
    writeU32(out, i + 4, Number(x & 0xffffffffn));
    return;
  }
  if (!Number.isSafeInteger(x) || x < 0) throw new GsqError("u64 must be a non-negative integer below 2^53 (or a BigInt)");
  writeU32(out, i, Math.floor(x / TWO32));
  writeU32(out, i + 4, x >>> 0);
}

export function u8(x) {
  if (!Number.isInteger(x) || x < 0 || x > 255) throw new GsqError("u8 out of range");
  return Uint8Array.of(x);
}

export function u16(x) {
  if (!Number.isInteger(x) || x < 0 || x > 0xffff) throw new GsqError("u16 out of range");
  const o = new Uint8Array(2);
  writeU16(o, 0, x);
  return o;
}

export function u32(x) {
  if (!Number.isInteger(x) || x < 0 || x > 0xffffffff) throw new GsqError("u32 out of range");
  const o = new Uint8Array(4);
  writeU32(o, 0, x);
  return o;
}

export function u64(x) {
  const o = new Uint8Array(8);
  writeU64(o, 0, x);
  return o;
}

/** be64(h): the first 8 bytes of a hash as a BigInt. */
export function be64(h) {
  return readU64Big(h, 0);
}

// ------------------------------------------------------------------------------- mix64
const M64 = 0xffffffffffffffffn;

/** SplitMix64 finalizer on BigInt (exact reference form of §1). */
export function mix64(z) {
  z = BigInt.asUintN(64, BigInt(z));
  z = ((z ^ (z >> 30n)) * 0xbf58476d1ce4e5b9n) & M64;
  z = ((z ^ (z >> 27n)) * 0x94d049bb133111ebn) & M64;
  return z ^ (z >> 31n);
}

// Fast path on 32-bit halves, used per symbol. The result is left in MIX_HI / MIX_LO (unsigned).
let MIX_HI = 0;
let MIX_LO = 0;
const C1H = 0xbf58476d, C1L = 0x1ce4e5b9, C2H = 0x94d049bb, C2L = 0x133111eb;

/** High 32 bits of the 64-bit product of two unsigned 32-bit integers. */
function mulhi32(a, b) {
  const a0 = a & 0xffff, a1 = a >>> 16, b0 = b & 0xffff, b1 = b >>> 16;
  const m1 = a1 * b0, m2 = a0 * b1;
  const t = ((a0 * b0) >>> 16) + (m1 & 0xffff) + (m2 & 0xffff);
  return (a1 * b1 + (m1 >>> 16) + (m2 >>> 16) + (t >>> 16)) >>> 0;
}

function mix64h(hi, lo) {
  hi >>>= 0;
  lo >>>= 0;
  lo = (lo ^ ((lo >>> 30) | (hi << 2))) >>> 0;
  hi = (hi ^ (hi >>> 30)) >>> 0;
  let nhi = (mulhi32(lo, C1L) + Math.imul(hi, C1L) + Math.imul(lo, C1H)) >>> 0;
  lo = Math.imul(lo, C1L) >>> 0;
  hi = nhi;
  lo = (lo ^ ((lo >>> 27) | (hi << 5))) >>> 0;
  hi = (hi ^ (hi >>> 27)) >>> 0;
  nhi = (mulhi32(lo, C2L) + Math.imul(hi, C2L) + Math.imul(lo, C2H)) >>> 0;
  lo = Math.imul(lo, C2L) >>> 0;
  hi = nhi;
  MIX_LO = (lo ^ ((lo >>> 31) | (hi << 1))) >>> 0;
  MIX_HI = (hi ^ (hi >>> 31)) >>> 0;
}

/** mix64 through the 32-bit fast path, returned as a BigInt (for testing the two agree). */
export function mix64Fast(z) {
  z = BigInt.asUintN(64, BigInt(z));
  mix64h(Number(z >> 32n), Number(z & 0xffffffffn));
  return (BigInt(MIX_HI) << 32n) | BigInt(MIX_LO);
}

/** seed(label) = u64 of K("gl1seq/v3/" | label)[0:8], as a BigInt. */
export function seed(label) {
  return be64(keccak256(asciiBytes("gl1seq/v3/" + label)));
}

function halves(x) {
  return [Number(x >> 32n), Number(x & 0xffffffffn)];
}

/** Flag rule shared by groups and pages: mix64(be64(h) XOR sigma) < 2^60 (sigma as two halves). */
export function hashFlag(h, sigHi, sigLo) {
  mix64h(readU32(h, 0) ^ sigHi, readU32(h, 4) ^ sigLo);
  return MIX_HI < 0x10000000;
}

/** sigma as [hi, lo] 32-bit halves for hashFlag. */
export function seedHalves(label) {
  return halves(seed(label));
}

// ------------------------------------------------------------------------------- profiles (§2)
export const DNA = 1, RNA = 2, PROTEIN = 3, TEXT = 4;
export const FAMILY_NUC = "nuc", FAMILY_AA = "aa", FAMILY_BYTE = "byte";
export const NUC_LETTERS = "-ACMGRSVTWYHKDBN";
export const AA_LETTERS = "-ACDEFGHIKLMNPQRSTVWYBZJUOX*";

function makeProfile(id, name, family, bits, letters) {
  return Object.freeze({ id, name, family, bits, letters, letterBytes: asciiBytes(letters) });
}

export const PROFILES = Object.freeze({
  [DNA]: makeProfile(DNA, "dna", FAMILY_NUC, 4, NUC_LETTERS),
  [RNA]: makeProfile(RNA, "rna", FAMILY_NUC, 4, NUC_LETTERS.replace("T", "U")),
  [PROTEIN]: makeProfile(PROTEIN, "protein", FAMILY_AA, 5, AA_LETTERS),
  [TEXT]: makeProfile(TEXT, "text", FAMILY_BYTE, 8, ""),
});

/** A profile by id (1-4), name ("dna", "rna", "protein", "text"), or profile object. */
export function getProfile(p) {
  if (p && typeof p === "object" && typeof p.id === "number" && PROFILES[p.id] === p) return p;
  if (typeof p === "string") {
    const s = p.toLowerCase();
    for (const k of [DNA, RNA, PROTEIN, TEXT]) if (PROFILES[k].name === s) return PROFILES[k];
    if (/^[0-9]+$/.test(p) && PROFILES[Number(p)]) return PROFILES[Number(p)];
  } else if (typeof p === "number" || typeof p === "bigint") {
    const q = PROFILES[Number(p)];
    if (q) return q;
  }
  throw new GsqError(`unknown profile ${String(p)}`);
}

export function familyOf(profile) {
  return getProfile(profile).family;
}

function buildLut(family) {
  const lut = new Uint8Array(256).fill(255);
  if (family === FAMILY_NUC) {
    for (let c = 0; c < NUC_LETTERS.length; c++) lut[NUC_LETTERS.charCodeAt(c)] = c;
    lut[0x55] = 8; // U and T share code 8; the profile decides how it renders
  } else if (family === FAMILY_AA) {
    for (let c = 0; c < AA_LETTERS.length; c++) lut[AA_LETTERS.charCodeAt(c)] = c;
  } else {
    for (let b = 0x21; b < 0x7f; b++) lut[b] = b;
  }
  return lut;
}

const LUTS = { [FAMILY_NUC]: buildLut(FAMILY_NUC), [FAMILY_AA]: buildLut(FAMILY_AA), [FAMILY_BYTE]: buildLut(FAMILY_BYTE) };

/**
 * Normalization (§2): returns { codes, mask }. `data` is a string (ASCII only) or bytes.
 * Removes the four whitespace bytes, records lowercase runs as soft-mask runs [start, length] and
 * folds them (nuc and aa), maps every byte through the profile table; any other byte is rejected.
 */
export function normalize(data, profile) {
  const prof = getProfile(profile);
  let raw;
  if (typeof data === "string") {
    raw = new Uint8Array(data.length);
    for (let i = 0; i < data.length; i++) {
      const c = data.charCodeAt(i);
      if (c > 0x7f) throw new NormalizationError(`non-ASCII character at index ${i}`);
      raw[i] = c;
    }
  } else {
    raw = bytesArg(data, "sequence");
  }
  const lut = LUTS[prof.family];
  const fold = prof.family !== FAMILY_BYTE;
  const codes = new Uint8Array(raw.length);
  const mask = [];
  let n = 0;
  let run = -1;
  for (let i = 0; i < raw.length; i++) {
    let b = raw[i];
    if (b === 0x20 || b === 0x09 || b === 0x0a || b === 0x0d) continue;
    if (fold) {
      if (b >= 0x61 && b <= 0x7a) {
        if (run < 0) run = n;
        b -= 0x20;
      } else if (run >= 0) {
        mask.push([run, n - run]);
        run = -1;
      }
    }
    const c = lut[b];
    if (c === 255) {
      const shown = b >= 0x20 && b < 0x7f ? ` ('${String.fromCharCode(b)}')` : "";
      throw new NormalizationError(`byte 0x${HEX_PAIRS[b]}${shown} at position ${n} is not in the ${prof.name} alphabet`);
    }
    codes[n++] = c;
  }
  if (run >= 0) mask.push([run, n - run]);
  return { codes: codes.slice(0, n), mask };
}

/** Letters of a code string (TEXT renders bytes as themselves) as a Uint8Array. */
export function renderBytes(codes, profile) {
  const prof = getProfile(profile);
  codes = bytesArg(codes, "codes");
  if (prof.family === FAMILY_BYTE) return Uint8Array.from(codes);
  const t = prof.letterBytes;
  const out = new Uint8Array(codes.length);
  for (let i = 0; i < codes.length; i++) {
    const c = codes[i];
    if (c >= t.length) throw new GsqError(`code ${c} has no letter in the ${prof.name} profile`);
    out[i] = t[c];
  }
  return out;
}

/** Letters of a code string as a JS string. */
export function render(codes, profile) {
  return bytesToAscii(renderBytes(codes, profile));
}

/** Complement of a nuc code: a bit permutation, A<->T (bit0<->bit3), C<->G (bit1<->bit2). */
export function complementCode(c) {
  return ((c & 1) << 3) | ((c & 8) >> 3) | ((c & 2) << 1) | ((c & 4) >> 1);
}

// ------------------------------------------------------------------------------- leaves (§3)
export const TAG_N2R = 0x01, TAG_N4 = 0x02, TAG_P5 = 0x03, TAG_B8 = 0x04, TAG_PAGE = 0x10;
export const TAG_FAMILY = Object.freeze({ 1: FAMILY_NUC, 2: FAMILY_NUC, 3: FAMILY_AA, 4: FAMILY_BYTE });

const TO2 = new Uint8Array(256);       // nuc code -> 2-bit track value (non-ACGT -> 0)
TO2[1] = 0; TO2[2] = 1; TO2[4] = 2; TO2[8] = 3;
const FROM2 = Uint8Array.of(1, 2, 4, 8); // 2-bit value -> nuc code
const IS_ACGT = new Uint8Array(256);
IS_ACGT[1] = IS_ACGT[2] = IS_ACGT[4] = IS_ACGT[8] = 1;

const ceilDiv = (a, b) => Math.ceil(a / b);

/** Maximal runs [off, len, code] of identical non-ACGT codes. */
export function nucRuns(codes) {
  const runs = [];
  const n = codes.length;
  let i = 0;
  while (i < n) {
    const c = codes[i];
    if (IS_ACGT[c]) {
      i++;
      continue;
    }
    let j = i + 1;
    while (j < n && codes[j] === c) j++;
    runs.push([i, j - i, c]);
    i = j;
  }
  return runs;
}

function countNucRuns(codes) {
  let r = 0;
  const n = codes.length;
  for (let i = 0; i < n; i++) {
    const c = codes[i];
    if (!IS_ACGT[c] && (i === 0 || codes[i - 1] !== c)) r++;
  }
  return r;
}

function checkCodes(family, codes) {
  if (family === FAMILY_NUC) {
    for (let i = 0; i < codes.length; i++) if (codes[i] > 15) throw new LeafError("nuc code out of range");
  } else if (family === FAMILY_AA) {
    for (let i = 0; i < codes.length; i++) if (codes[i] > 27) throw new LeafError("aa code out of range");
  } else if (family === FAMILY_BYTE) {
    for (let i = 0; i < codes.length; i++) {
      const c = codes[i];
      if (c < 0x21 || c > 0x7e) throw new LeafError("byte code out of range");
    }
  } else {
    throw new LeafError(`unknown family ${family}`);
  }
}

/** The canonical leaf of a segment of codes (§3). */
export function encodeLeaf(family, codes) {
  codes = bytesArg(codes, "codes");
  checkCodes(family, codes);
  return encodeLeafChecked(family, codes);
}

function encodeLeafChecked(family, codes) {
  const L = codes.length;
  if (L > 0xffffffff) throw new LeafError("leaf too long");
  if (family === FAMILY_NUC) {
    const runs = nucRuns(codes);
    const tl = ceilDiv(L, 4);
    const size2 = 7 + tl + 5 * runs.length;
    const size4 = 5 + ceilDiv(L, 2);
    if (size2 <= size4) {
      if (runs.length > 0xffff) throw new LeafError("too many runs for N2R");
      const out = new Uint8Array(size2);
      out[0] = TAG_N2R;
      writeU32(out, 1, L);
      writeU16(out, 5, runs.length);
      for (let j = 0; j < L; j++) out[7 + (j >> 2)] |= TO2[codes[j]] << (6 - 2 * (j & 3));
      let p = 7 + tl;
      for (const [off, ln, c] of runs) {
        if (off > 0xffff || ln > 0xffff) throw new LeafError("run does not fit N2R");
        writeU16(out, p, off);
        writeU16(out, p + 2, ln);
        out[p + 4] = c;
        p += 5;
      }
      return out;
    }
    const out = new Uint8Array(size4);
    out[0] = TAG_N4;
    writeU32(out, 1, L);
    for (let j = 0; j < L; j++) out[5 + (j >> 1)] |= codes[j] << (j & 1 ? 0 : 4);
    return out;
  }
  if (family === FAMILY_AA) {
    const out = new Uint8Array(5 + ceilDiv(5 * L, 8));
    out[0] = TAG_P5;
    writeU32(out, 1, L);
    let acc = 0, bits = 0, p = 5;
    for (let j = 0; j < L; j++) {
      acc = (acc << 5) | codes[j];
      bits += 5;
      if (bits >= 8) {
        bits -= 8;
        out[p++] = (acc >>> bits) & 255;
      }
      acc &= (1 << bits) - 1;
    }
    if (bits) out[p++] = (acc << (8 - bits)) & 255;
    return out;
  }
  const out = new Uint8Array(5 + L);
  out[0] = TAG_B8;
  writeU32(out, 1, L);
  out.set(codes, 5);
  return out;
}

const ZERO1 = Uint8Array.of(0);

/** Leaf hash = K(0x00 | leaf). Also the hash of a record page. */
export function leafHash(leaf) {
  return new Keccak256().update(ZERO1).update(leaf).digest();
}

export function leafLength(leaf) {
  return readU32(leaf, 1);
}

/**
 * Strict decoder (§3): returns { family, codes } or throws LeafError for any non-canonical bytes,
 * a length above the family's Lmax included (no tree can hold such a leaf).
 */
export function decodeLeaf(leaf) {
  leaf = bytesArg(leaf, "leaf");
  if (leaf.length < 5) throw new LeafError("leaf too short");
  const tag = leaf[0];
  const L = readU32(leaf, 1);
  const fam = TAG_FAMILY[tag];
  if (fam !== undefined && L > SEG[fam].lmax) throw new LeafError("leaf longer than its family's Lmax");
  if (tag === TAG_N2R) {
    if (leaf.length < 7) throw new LeafError("N2R header truncated");
    const R = readU16(leaf, 5);
    const tl = ceilDiv(L, 4);
    if (leaf.length !== 7 + tl + 5 * R) throw new LeafError("N2R length mismatch");
    if (L % 4 && leaf[7 + tl - 1] & ((1 << (2 * (4 - (L % 4)))) - 1)) throw new LeafError("N2R padding bits not zero");
    const codes = new Uint8Array(L);
    for (let j = 0; j < L; j++) codes[j] = FROM2[(leaf[7 + (j >> 2)] >>> (6 - 2 * (j & 3))) & 3];
    let prevEnd = -1, prevCode = -1;
    let p = 7 + tl;
    for (let r = 0; r < R; r++) {
      const off = readU16(leaf, p);
      const ln = readU16(leaf, p + 2);
      const c = leaf[p + 4];
      p += 5;
      if (ln === 0 || off + ln > L || c > 15 || IS_ACGT[c]) throw new LeafError("N2R invalid run");
      if (off < prevEnd || (off === prevEnd && c === prevCode)) throw new LeafError("N2R runs not sorted, disjoint and maximal");
      for (let k = off; k < off + ln; k++) {
        if (codes[k] !== 1) throw new LeafError("N2R placeholder bits not zero");
        codes[k] = c;
      }
      prevEnd = off + ln;
      prevCode = c;
    }
    if (7 + tl + 5 * R > 5 + ceilDiv(L, 2)) throw new LeafError("non-canonical: N4 is required for this segment");
    return { family: FAMILY_NUC, codes };
  }
  if (tag === TAG_N4) {
    if (leaf.length !== 5 + ceilDiv(L, 2)) throw new LeafError("N4 length mismatch");
    if (L % 2 && leaf[leaf.length - 1] & 0x0f) throw new LeafError("N4 padding nibble not zero");
    const codes = new Uint8Array(L);
    for (let j = 0; j < L; j++) codes[j] = (leaf[5 + (j >> 1)] >>> (j & 1 ? 0 : 4)) & 15;
    const R = countNucRuns(codes);
    if (7 + ceilDiv(L, 4) + 5 * R <= 5 + ceilDiv(L, 2)) throw new LeafError("non-canonical: N2R is required for this segment");
    return { family: FAMILY_NUC, codes };
  }
  if (tag === TAG_P5) {
    const nb = ceilDiv(5 * L, 8);
    if (leaf.length !== 5 + nb) throw new LeafError("P5 length mismatch");
    const rem = (5 * L) % 8;
    if (rem && leaf[leaf.length - 1] & ((1 << (8 - rem)) - 1)) throw new LeafError("P5 padding bits not zero");
    const codes = new Uint8Array(L);
    let acc = 0, bits = 0, j = 5;
    for (let k = 0; k < L; k++) {
      if (bits < 5) {
        acc = ((acc << 8) | leaf[j++]) & 0xffff;
        bits += 8;
      }
      bits -= 5;
      const c = (acc >>> bits) & 31;
      if (c > 27) throw new LeafError("P5 code out of range");
      codes[k] = c;
    }
    return { family: FAMILY_AA, codes };
  }
  if (tag === TAG_B8) {
    if (leaf.length !== 5 + L) throw new LeafError("B8 length mismatch");
    const codes = leaf.slice(5);
    for (let i = 0; i < L; i++) {
      const c = codes[i];
      if (c < 0x21 || c > 0x7e) throw new LeafError("B8 byte out of range");
    }
    return { family: FAMILY_BYTE, codes };
  }
  throw new LeafError(`unknown leaf tag 0x${HEX_PAIRS[tag]}`);
}

/** Random access to one symbol code of a valid leaf without decoding it. */
export function leafSymbol(leaf, i) {
  const tag = leaf[0];
  const L = readU32(leaf, 1);
  if (!(i >= 0 && i < L)) throw new RangeError("symbol index out of range");
  if (tag === TAG_N2R) {
    const R = readU16(leaf, 5);
    const base = 7 + ceilDiv(L, 4);
    let lo = 0, hi = R;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (readU16(leaf, base + 5 * mid) <= i) lo = mid + 1;
      else hi = mid;
    }
    if (lo) {
      const p = base + 5 * (lo - 1);
      if (i < readU16(leaf, p) + readU16(leaf, p + 2)) return leaf[p + 4];
    }
    return FROM2[(leaf[7 + (i >> 2)] >>> (6 - 2 * (i & 3))) & 3];
  }
  if (tag === TAG_N4) return (leaf[5 + (i >> 1)] >>> (i & 1 ? 0 : 4)) & 15;
  if (tag === TAG_P5) {
    const bit = 5 * i;
    const p = 5 + (bit >> 3);
    const w = (leaf[p] << 8) | (p + 1 < leaf.length ? leaf[p + 1] : 0);
    return (w >>> (11 - (bit & 7))) & 31;
  }
  if (tag === TAG_B8) return leaf[5 + i];
  throw new LeafError("unknown leaf tag");
}

// ------------------------------------------------------------------------------- segmentation (§4)
function segParams(family, bits, k, lmin, lmax, tau) {
  const sigma = seed("anchor/" + family);
  const [tauHi, tauLo] = halves(tau);
  const [sigHi, sigLo] = halves(sigma);
  return Object.freeze({ family, bits, k, lmin, lmax, tau, sigma, tauHi, tauLo, sigHi, sigLo });
}

export const SEG = Object.freeze({
  [FAMILY_NUC]: segParams(FAMILY_NUC, 4, 16, 1024, 16384, (1n << 64n) / 3072n),
  [FAMILY_AA]: segParams(FAMILY_AA, 5, 12, 2048, 8192, 1n << 53n),
  [FAMILY_BYTE]: segParams(FAMILY_BYTE, 8, 8, 1024, 16384, (1n << 64n) / 3072n),
});

function segOf(family) {
  const p = SEG[family];
  if (!p) throw new GsqError(`unknown family ${family}`);
  return p;
}

const C1L_0 = C1L & 0xffff, C1L_1 = C1L >>> 16, C2L_0 = C2L & 0xffff, C2L_1 = C2L >>> 16;

/**
 * Anchor positions p >= from of a code string (sorted Int32Array): k-mers rolled on 32-bit
 * halves and mix64 inlined (the per-symbol hot loop; mix64h is the same computation).
 */
function scanAnchors(codes, p, from) {
  const n = codes.length, b = p.bits;
  const start = Math.max(p.k - 1, from);
  const width = p.bits * p.k;
  const hiMask = width === 64 ? 0xffffffff : 2 ** (width - 32) - 1;
  const sh = 32 - b;
  const sigHi = p.sigHi, sigLo = p.sigLo, tauHi = p.tauHi, tauLo = p.tauLo;
  let out = new Int32Array(64 + (n >>> 10));
  let cnt = 0;
  let hi = 0, lo = 0;
  for (let i = 0; i < n; i++) {
    hi = ((hi << b) | (lo >>> sh)) & hiMask;
    lo = (lo << b) | codes[i];
    if (i < start) continue;
    let zh = (hi ^ sigHi) >>> 0, zl = (lo ^ sigLo) >>> 0;
    // z ^= z >> 30; z *= C1
    zl = (zl ^ ((zl >>> 30) | (zh << 2))) >>> 0;
    zh = (zh ^ (zh >>> 30)) >>> 0;
    let a0 = zl & 0xffff, a1 = zl >>> 16;
    let m1 = a1 * C1L_0, m2 = a0 * C1L_1;
    let t = ((a0 * C1L_0) >>> 16) + (m1 & 0xffff) + (m2 & 0xffff);
    zh = (a1 * C1L_1 + (m1 >>> 16) + (m2 >>> 16) + (t >>> 16) + Math.imul(zh, C1L) + Math.imul(zl, C1H)) >>> 0;
    zl = Math.imul(zl, C1L) >>> 0;
    // z ^= z >> 27; z *= C2
    zl = (zl ^ ((zl >>> 27) | (zh << 5))) >>> 0;
    zh = (zh ^ (zh >>> 27)) >>> 0;
    a0 = zl & 0xffff;
    a1 = zl >>> 16;
    m1 = a1 * C2L_0;
    m2 = a0 * C2L_1;
    t = ((a0 * C2L_0) >>> 16) + (m1 & 0xffff) + (m2 & 0xffff);
    zh = (a1 * C2L_1 + (m1 >>> 16) + (m2 >>> 16) + (t >>> 16) + Math.imul(zh, C2L) + Math.imul(zl, C2H)) >>> 0;
    zl = Math.imul(zl, C2L) >>> 0;
    // z ^= z >> 31; anchor iff z < tau
    const fh = (zh ^ (zh >>> 31)) >>> 0;
    if (fh < tauHi || (fh === tauHi && ((zl ^ ((zl >>> 31) | (zh << 1))) >>> 0) < tauLo)) {
      if (cnt === out.length) {
        const g = new Int32Array(out.length * 2);
        g.set(out);
        out = g;
      }
      out[cnt++] = i;
    }
  }
  return out.slice(0, cnt);
}

/** All anchor positions of a code string (sorted Int32Array). */
export function anchors(codes, family) {
  return scanAnchors(codes, segOf(family), 0);
}

/** Greedy cut positions (exclusive segment ends) of §4 for a sequence of length n. */
export function cutsFromAnchors(n, anchorPos, family) {
  const p = segOf(family);
  if (n === 0) return [0];
  const cuts = [];
  let b = 0, j = 0;
  while (b < n) {
    const lo = b + p.lmin - 1;
    const cap = Math.min(b + p.lmax, n);
    while (j < anchorPos.length && anchorPos[j] < lo) j++;
    const c = j < anchorPos.length && anchorPos[j] < cap ? anchorPos[j] + 1 : cap;
    cuts.push(c);
    b = c;
  }
  return cuts;
}

/** Leaf ends (exclusive) of a code string. */
export function segment(codes, family) {
  codes = bytesArg(codes, "codes");
  return cutsFromAnchors(codes.length, anchors(codes, family), family);
}

/** Local validity of one leaf's codes as the last leaf or as an inner leaf (§4). */
export function leafIsValid(codes, family, isLast) {
  const p = segOf(family);
  codes = bytesArg(codes, "codes");
  const L = codes.length;
  if (L === 0) return !!isLast;
  if (L > p.lmax) return false;
  // anchors at relative positions in [lmin - 1, L - 1]
  const a = scanAnchors(codes, p, p.lmin - 1);
  if (a.length && a[0] < L - 1) return false;   // an earlier cut was mandatory
  if (isLast) return true;
  const endAnchor = a.length > 0 && a[a.length - 1] === L - 1;
  return (L >= p.lmin && endAnchor) || L === p.lmax;
}

// ------------------------------------------------------------------------------- grouping (§5)
export const G_MIN = 4, G_MAX = 64;
const [G_SIG_HI, G_SIG_LO] = seedHalves("group");

/** flag(h) = mix64(be64(h) XOR seed("group")) < 2^60. */
export function groupFlag(h) {
  return hashFlag(h, G_SIG_HI, G_SIG_LO);
}

/** Greedy group ends (exclusive) over a list of item hashes. */
export function groupEnds(hashes) {
  const ends = [];
  const n = hashes.length;
  let s = 0;
  while (s < n) {
    const cap = Math.min(s + G_MAX, n);
    let e = cap;
    for (let j = s + G_MIN - 1; j < cap; j++) {
      if (groupFlag(hashes[j])) {
        e = j + 1;
        break;
      }
    }
    ends.push(e);
    s = e;
  }
  return ends;
}

/** Local validity of a node's grouping, from its child hashes (§5). */
export function nodeIsValid(childHashes, isLast) {
  const m = childHashes.length;
  if (m === 0 || m > G_MAX) return false;
  for (let j = G_MIN - 1; j < m - 1; j++) if (groupFlag(childHashes[j])) return false;
  if (isLast) return true;
  return (m >= G_MIN && groupFlag(childHashes[m - 1])) || m === G_MAX;
}

// ------------------------------------------------------------------------------- nodes and ids (§5)
/** node = 0x01 | level:u8 | m:u8 | m x (len:u64 | child_hash:32); children are { hash, len }. */
export function encodeNode(level, children) {
  const m = children.length;
  if (!(Number.isInteger(level) && level >= 1 && level <= 255) || m < 1 || m > G_MAX) throw new TreeError("bad node shape");
  const out = new Uint8Array(3 + 40 * m);
  out[0] = D_NODE;
  out[1] = level;
  out[2] = m;
  for (let i = 0; i < m; i++) {
    const { hash, len } = children[i];
    if (!(len >= 1)) throw new TreeError("a node child must span at least one symbol or record");
    if (hash.length !== 32) throw new TreeError("child hashes are 32 bytes");
    writeU64(out, 3 + 40 * i, len);
    out.set(hash, 11 + 40 * i);
  }
  return out;
}

/** Strict node decoder: { level, children: [{ hash, len }] }. */
export function decodeNode(node) {
  node = bytesArg(node, "node");
  if (node.length < 3 || node[0] !== D_NODE) throw new TreeError("not a node");
  const level = node[1], m = node[2];
  if (level < 1 || m < 1 || m > G_MAX || node.length !== 3 + 40 * m) throw new TreeError("bad node encoding");
  const children = new Array(m);
  for (let i = 0; i < m; i++) {
    const p = 3 + 40 * i;
    if (readU32(node, p) >= 0x200000) throw new TreeError("bad node encoding: child length of 2^53 or more");
    const len = readU64(node, p);
    if (len < 1) throw new TreeError("bad node encoding: empty child");
    children[i] = { hash: node.slice(p + 8, p + 40), len };
  }
  return { level, children };
}

/** sequence id = K(0x02 | profile:u8 | 0x03 | n:u64 | top:32). */
export function seqId(profile, n, top) {
  const b = new Uint8Array(43);
  b[0] = D_SEQ;
  b[1] = getProfile(profile).id;
  b[2] = SPEC_VERSION;
  writeU64(b, 3, toSafeInt(n, "n"));
  b.set(bytesN(top, 32, "top"), 11);
  return keccak256(b);
}

/** Map key for a hash. */
export function hkey(h) {
  return hexOf(h);
}

/**
 * Groups items ({ hash, len }) level by level until one remains (§5). Returns the levels, the
 * given items first. Node bytes are stored in `objects` (a Map from hkey to bytes) when given.
 */
export function buildLevels(items, objects = null, base = 0) {
  const levels = [items];
  while (levels[levels.length - 1].length > 1) {
    const cur = levels[levels.length - 1];
    const lvl = base + levels.length;
    const ends = groupEnds(cur.map((it) => it.hash));
    const next = [];
    let s = 0;
    for (const e of ends) {
      const kids = cur.slice(s, e);
      const node = encodeNode(lvl, kids);
      const h = keccak256(node);
      if (objects) objects.set(hkey(h), node);
      let len = 0;
      for (const k of kids) len += k.len;
      next.push({ hash: h, len });
      s = e;
    }
    levels.push(next);
  }
  return levels;
}

/** A built sequence tree: the canonical tree of (profile, codes). */
export class SeqTree {
  constructor(profile, n, cuts, levels, objects) {
    this.profile = profile;
    this.n = n;
    this.cuts = cuts;          // exclusive leaf ends; cuts[cuts.length - 1] === n
    this.levels = levels;      // levels[0] = leaves, each level a list of { hash, len }
    this.objects = objects;    // Map hkey -> leaf or node bytes (null if built without objects)
    this._id = null;
  }

  get top() {
    return this.levels[this.levels.length - 1][0].hash;
  }

  get id() {
    if (!this._id) this._id = seqId(this.profile, this.n, this.top);
    return this._id;
  }

  get depth() {
    return this.levels.length - 1;
  }

  get leaves() {
    return this.levels[0];
  }

  leafStarts() {
    return [0, ...this.cuts.slice(0, -1)];
  }

  /** The stored bytes of a leaf or node, by hash. */
  object(h) {
    if (!this.objects) throw new TreeError("this tree was built without objects");
    const v = this.objects.get(hkey(h));
    if (!v) throw new TreeError("unknown object " + toHex(h));
    return v;
  }

  prove(start, end) {
    return prove(this, start, end);
  }

  pathProof(pos) {
    return pathProof(this, pos);
  }
}

/**
 * The canonical tree of a code string (§4-§5). `opts.objects === false` keeps only hashes and
 * lengths (enough for ids, not for proofs), which saves memory on large sequences.
 */
export function buildTree(codes, profile, opts = {}) {
  const prof = getProfile(profile);
  codes = bytesArg(codes, "codes");
  const fam = prof.family;
  checkCodes(fam, codes);
  const n = codes.length;
  const cuts = cutsFromAnchors(n, anchors(codes, fam), fam);
  const objects = opts.objects === false ? null : new Map();
  const leaves = [];
  let s = 0;
  for (const c of cuts) {
    const leaf = encodeLeafChecked(fam, codes.subarray(s, c));
    const h = leafHash(leaf);
    if (objects) objects.set(hkey(h), leaf);
    leaves.push({ hash: h, len: c - s });
    s = c;
  }
  const levels = buildLevels(leaves, objects);
  return new SeqTree(prof.id, n, cuts, levels, objects);
}

/** Normalize letters and build their tree: { tree, codes, mask }. */
export function buildFromText(text, profile, opts = {}) {
  const { codes, mask } = normalize(text, profile);
  return { tree: buildTree(codes, profile, opts), codes, mask };
}

// ------------------------------------------------------------------------------- local validity
/**
 * Checks that (profile, n, top) is the canonical tree of *some* sequence with local checks only
 * (what GsqStore does on write; THEORY.md Theorem 2). `get(hash, kind)` returns stored bytes or
 * null/undefined (kind is "node" or "leaf"). Returns the number of objects checked; throws TreeError.
 */
export function checkTree(profile, n, top, get) {
  const fam = getProfile(profile).family;
  n = toSafeInt(n, "n");
  top = bytesN(top, 32, "top");
  let count = 0;
  const asNode = (h) => {
    const node = get(h, "node");
    return node && node.length > 0 && node[0] === D_NODE && equalBytes(keccak256(node), h) ? node : null;
  };
  const decode = (node) => {
    try {
      return decodeNode(node);
    } catch (e) {
      throw new TreeError(e.message);
    }
  };
  const walk = (h, span, isLast, wantLevel) => {
    count++;
    const node = wantLevel !== 0 ? asNode(h) : null;
    if (node) {
      const { level, children } = decode(node);
      if (wantLevel !== null && level !== wantLevel) throw new TreeError("level mismatch");
      let sum = 0;
      for (const c of children) sum += c.len;
      if (sum !== span) throw new TreeError("length mismatch");
      if (!nodeIsValid(children.map((c) => c.hash), isLast)) throw new TreeError("grouping rule violated");
      children.forEach((c, i) => walk(c.hash, c.len, isLast && i === children.length - 1, level - 1));
      return;
    }
    const leaf = get(h, "leaf");
    if (!leaf || !equalBytes(leafHash(leaf), h)) throw new TreeError("missing or mismatched object");
    if (wantLevel !== null && wantLevel !== 0) throw new TreeError("leaf at internal level");
    let dec;
    try {
      dec = decodeLeaf(leaf);
    } catch (e) {
      throw new TreeError("non-canonical leaf: " + e.message);
    }
    if (dec.family !== fam || dec.codes.length !== span) throw new TreeError("leaf family/length mismatch");
    if (!leafIsValid(dec.codes, fam, isLast)) throw new TreeError("segmentation rule violated");
  };
  const topNode = asNode(top);
  if (topNode && decode(topNode).children.length < 2) throw new TreeError("top node must have at least two children");
  walk(top, n, true, null);
  return count;
}

/** checkTree over the objects of a built tree (a self-check of the builder). */
export function checkBuiltTree(tree) {
  return checkTree(tree.profile, tree.n, tree.top, (h) => tree.objects.get(hkey(h)));
}

// ------------------------------------------------------------------------------- range proofs (§6)
/** A range proof for [start, end), byte-identical to the Python reference's prove(). */
export function prove(tree, start, end) {
  start = toSafeInt(start, "start");
  end = toSafeInt(end, "end");
  if (!(start >= 0 && start <= end && end <= tree.n)) throw new RangeError("range out of bounds");
  const nodes = [];
  const leaves = [];
  const seen = new Set();
  // identical subtrees can occur at several offsets (runs of N): each object once, but always
  // descend so every covering leaf is reached
  const walk = (h, level, off) => {
    const key = hkey(h);
    if (level === 0) {
      if (!seen.has(key)) {
        seen.add(key);
        leaves.push(tree.object(h));
      }
      return;
    }
    const node = tree.object(h);
    if (!seen.has(key)) {
      seen.add(key);
      nodes.push(node);
    }
    let o = off;
    for (const c of decodeNode(node).children) {
      if (o < end && o + c.len > start) walk(c.hash, level - 1, o);
      o += c.len;
    }
  };
  if (start < end) walk(tree.top, tree.depth, 0);
  return {
    gsq: 3, kind: "range", id: toHex(tree.id), profile: tree.profile, n: tree.n, top: toHex(tree.top),
    start, end, nodes: nodes.map(toHex), leaves: leaves.map(toHex),
  };
}

/** Runs a verifier so that any failure, malformed input included, surfaces as a GsqError. */
export function asVerdict(fn, Err = ProofError) {
  try {
    return fn();
  } catch (e) {
    if (e instanceof GsqError) throw e;
    throw new Err("malformed input: " + (e && e.message ? e.message : String(e)));
  }
}

/**
 * Verifies a range proof (the JSON of prove(), `gsq prove`, or a gsq_get result holding one).
 * Returns { codes, text } for [start, end); throws a GsqError (usually ProofError) when the proof
 * does not check out. The caller compares proof.id with the id it trusts. Memory grows with the
 * codes verified so far, never with the claimed end - start (anyone can make a valid id for any
 * n). SPEC §6 asks verifiers to take a bound on end - start: pass `opts.maxRange` (the browser app
 * passes 20,000,000), as a small proof of identical leaves can claim a long range whose
 * verification takes time in proportion to it.
 */
export function verifyProof(proof, opts = {}) {
  return asVerdict(() => verifyProofUnchecked(proof, opts));
}

/** A proof's hex field, as strictly as the reference reads it: an optional "0x", an even number of hex digits. */
function proofHex(x) {
  if (typeof x !== "string") throw new ProofError("expected a hex string");
  const t = x.startsWith("0x") ? x.slice(2) : x;
  if (t.length % 2 || !/^[0-9a-fA-F]*$/.test(t)) throw new ProofError("malformed hex string");
  return fromHex(t);
}

/** A proof's integer: a JSON integer or a string of at most 20 decimal digits, below 2^64 (the reference's _u64). */
function proofInt(v, what) {
  const ok = (typeof v === "number" && Number.isInteger(v)) || typeof v === "bigint" || (typeof v === "string" && /^[0-9]{1,20}$/.test(v));
  const x = ok ? BigInt(v) : -1n;
  if (x < 0n || x >= 1n << 64n) throw new ProofError(`${what} must be an integer below 2^64`);
  return toSafeInt(x, what);
}

function verifyProofUnchecked(proof, opts) {
  if (proof && typeof proof === "object" && proof.proof && typeof proof.proof === "object" && !("top" in proof)) proof = proof.proof;
  if (!proof || typeof proof !== "object") throw new ProofError("not a range proof");
  for (const k of ["profile", "n", "top", "start", "end"]) if (!(k in proof)) throw new ProofError(`missing field '${k}'`);
  const profile = proofInt(proof.profile, "profile");
  const n = proofInt(proof.n, "n");
  const top = proofHex(proof.top);
  const start = proofInt(proof.start, "start");
  const end = proofInt(proof.end, "end");
  const fam = getProfile(profile).family;
  if (top.length !== 32) throw new ProofError("a top hash has 32 bytes");
  const nodesIn = proof.nodes === undefined ? [] : proof.nodes, leavesIn = proof.leaves === undefined ? [] : proof.leaves;
  if (!Array.isArray(nodesIn) || !Array.isArray(leavesIn)) throw new ProofError("nodes and leaves are lists");
  if (!equalBytes(seqId(profile, n, top), proofHex(proof.id))) throw new ProofError("header does not hash to id");
  if (!(start >= 0 && start <= end && end <= n)) throw new ProofError("range out of bounds");
  // the canonical tree of the empty sequence is the empty leaf: any other top is a second id for it (SPEC §4)
  if (n === 0 && !equalBytes(top, leafHash(encodeLeaf(fam, new Uint8Array(0))))) throw new ProofError("an empty sequence's top must be the empty leaf");
  if (opts.maxRange !== undefined && opts.maxRange !== null) {
    const maxRange = toSafeInt(opts.maxRange, "maxRange");
    if (end - start > maxRange) throw new ProofError(`the proof claims ${end - start} symbols, more than the ${maxRange} allowed`);
  }
  const nodeMap = new Map();
  for (const x of nodesIn) {
    const b = proofHex(x);
    if (!b.length) throw new ProofError("objects are never empty");
    if (b.length > 3 + 40 * 64) throw new ProofError("object larger than any valid object");   // as the binary decoder refuses it
    if (b[0] === D_NODE) nodeMap.set(hkey(keccak256(b)), b);
  }
  const leafList = leavesIn.map(proofHex);
  if (leafList.some((b) => !b.length)) throw new ProofError("objects are never empty");
  if (leafList.some((b) => b.length > 5 + 16384)) throw new ProofError("object larger than any valid object");
  const leafMap = new Map();
  for (const b of leafList) leafMap.set(hkey(leafHash(b)), b);
  // the output grows as verified codes arrive (like the reference's bytearray): nothing is sized
  // from the claimed range before the objects that cover it have been checked
  let out = new Uint8Array(Math.min(end - start, 1 << 16));
  let pos = 0;
  const walk = (h, span, off, wantLevel) => {
    const key = hkey(h);
    if (wantLevel !== 0 && nodeMap.has(key)) {
      const { level, children } = decodeNode(nodeMap.get(key));
      if (wantLevel !== null && level !== wantLevel) throw new ProofError("level mismatch");
      let sum = 0;
      for (const c of children) sum += c.len;
      if (sum !== span) throw new ProofError("length mismatch");
      let o = off;
      for (const c of children) {
        if (o < end && o + c.len > start) walk(c.hash, c.len, o, level - 1);
        o += c.len;
      }
      return;
    }
    if ((wantLevel !== null && wantLevel !== 0) || !leafMap.has(key)) throw new ProofError("missing object for hash " + toHex(h));
    const { family, codes } = decodeLeaf(leafMap.get(key));
    if (family !== fam || codes.length !== span) throw new ProofError("leaf family/length mismatch");
    const a = Math.max(start, off) - off;
    const b = Math.min(end, off + span) - off;
    if (pos + (b - a) > end - start) throw new ProofError("proof covers more than the range");
    if (pos + (b - a) > out.length) {
      const grown = new Uint8Array(Math.min(end - start, Math.max(2 * out.length, pos + (b - a))));
      grown.set(out.subarray(0, pos));
      out = grown;
    }
    out.set(codes.subarray(a, b), pos);
    pos += b - a;
  };
  if (start < end) walk(top, n, 0, null);
  if (pos !== end - start) throw new ProofError("incomplete proof");
  const got = out.length === pos ? out : out.slice(0, pos);
  return { codes: got, text: render(got, profile) };
}

/** Size in bytes of the preimages carried by a proof. */
export function proofSize(proof) {
  let s = 0;
  for (const x of proof.nodes) s += (x.length - 2) / 2;
  for (const x of proof.leaves) s += (x.length - 2) / 2;
  return s;
}

/** Path proof (EVM form): the ordered nodes from the top and the leaf holding `pos`. */
export function pathProof(tree, pos) {
  pos = toSafeInt(pos, "pos");
  if (!(pos >= 0 && pos < tree.n)) throw new RangeError("position out of range");
  const nodes = [];
  let h = tree.top, level = tree.depth, off = 0;
  while (level > 0) {
    const node = tree.object(h);
    nodes.push(node);
    for (const c of decodeNode(node).children) {
      if (pos < off + c.len) {
        h = c.hash;
        break;
      }
      off += c.len;
    }
    level--;
  }
  return { pos, nodes: nodes.map(toHex), leaf: toHex(tree.object(h)), leaf_offset: off };
}

/**
 * Verifies a path proof with every check SPEC §6 makes a MUST, like the reference's verify_path:
 * the header hashes to the id, 0 <= pos < n, each node hashes to the item above it, is well formed
 * (1 to G_MAX children, none empty), has the level equal to its height in the path and child
 * lengths adding up to its span, and the leaf hashes to the last item and has its length. The
 * leaf is also decoded strictly and its family checked. header = { id, profile, n, top } and
 * path = { pos, nodes, leaf }, or one object with all seven fields: verifyPath(proof). Returns
 * { code, leafOffset }; throws a ProofError on any mismatch or malformed input.
 */
export function verifyPath(header, path = header) {
  return asVerdict(() => verifyPathUnchecked(header, path));
}

function verifyPathUnchecked(header, path) {
  const profile = toSafeInt(header.profile, "profile");
  const n = toSafeInt(header.n, "n");
  const top = bytesN(bytesArg(header.top, "top"), 32, "top");
  if (!equalBytes(seqId(profile, n, top), bytesArg(header.id, "id"))) throw new ProofError("id mismatch");
  const pos = toSafeInt(path.pos, "pos");
  if (!(pos >= 0 && pos < n)) throw new ProofError("path: pos");
  const nodes = path.nodes.map((x) => bytesArg(x, "node"));
  const depth = nodes.length;
  let h = top, span = n, off = 0;
  for (let d = 0; d < depth; d++) {
    const node = nodes[d];
    if (!equalBytes(keccak256(node), h)) throw new ProofError("path: node hash");
    let dec;
    try {
      dec = decodeNode(node);
    } catch (e) {
      throw new ProofError("path: node shape: " + e.message);
    }
    if (dec.level !== depth - d) throw new ProofError("path: node level");
    let acc = 0, total = 0, found = false, nxt = null, nspan = 0;
    for (const c of dec.children) {
      if (!found) {
        if (pos < off + acc + c.len) {
          nxt = c.hash;
          nspan = c.len;
          found = true;
        } else {
          acc += c.len;
        }
      }
      total += c.len;
    }
    if (!found || total !== span) throw new ProofError("path: child lengths");
    h = nxt;
    span = nspan;
    off += acc;
  }
  const leaf = bytesArg(path.leaf, "leaf");
  if (!equalBytes(leafHash(leaf), h)) throw new ProofError("path: leaf hash");
  let family, codes;
  try {
    ({ family, codes } = decodeLeaf(leaf));
  } catch (e) {
    throw new ProofError("path: leaf shape: " + e.message);
  }
  if (family !== getProfile(profile).family) throw new ProofError("path: leaf family");
  if (codes.length !== span) throw new ProofError("path: leaf length");
  return { code: codes[pos - off], leafOffset: off };
}
