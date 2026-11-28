// gl1-seq v3.2, JavaScript port: binary encodings (SPEC.md §6.1), splice certificates and
// certified receipts (§9.1).
//
//   parseJson: gl1-seq JSON documents read from text as strictly as the reference's loads;
//   encodeProof / decodeProof, encodeCertificate / decodeCertificate (kind 0x02),
//   encodeCertificateCompact / decodeCertificateCompact (kind 0x03, SPEC 3.2), encodeBinary /
//     decodeBinary: the binary forms; the decoders are strict as §6.1 requires and return the JSON
//     forms, with the ids recomputed from the headers; the encoders refuse what the JSON verifier
//     refuses, and the compact encoder writes byte for byte what the reference's writes;
//   verifyCertificate: the verification procedure of §9.1, step by step, with the caller's bounds
//     on symbols compared and on walk steps;
//   certify: the certificate generator. It runs the same walk with access to the objects and
//     records the objects it opens, in the order it opens them, so it writes byte for byte what
//     the reference's gl1seq.certify.certify writes for the same pieces and output;
//   editPieces, receiptPieces: the piece tables of an edit script and of SLICE, CONCAT and APPLY;
//   verifyReceiptBundle, certifyReceipt, certifyRecompute: certified receipts (§9.1);
//   coordinateMap, lift, origin: the coordinate map an accepted certificate proves;
//   chainFile, certifiedChain: that map as a UCSC chain file (for liftOver, CrossMap), as the
//     reference's chain_file and its service's verify_certificate(chain=True) write it.
//
// Mirrors gl1seq/binary.py and gl1seq/certify.py. Plain ES2020 module, no dependencies,
// synchronous. Trees are { profile, n, top } (a SeqTree works); pieces are { tree, start, end }
// (codes [start, end) of a tree) or { codes } (literal codes). Object stores are a function
// (hash bytes) -> bytes | null, or a Map from hkey(hash) to bytes, like SeqTree.objects.

import {
  CODE_LIMITS, KIND_DELTA, OP_APPLY, OP_CONCAT, OP_NAMES, OP_SLICE, TAG_REF, asEdit, buildRtree, decodeRecord,
  opCode, pyRepr, readUvarint, receiptId, runOp, unzigzag,
} from "./layers.mjs";
import {
  D_NODE, D_SEQ, FAMILY_BYTE, G_MAX, GsqError, LeafError, SEG, SPEC_VERSION, buildTree, bytesArg, bytesN, concatBytes,
  decodeLeaf, decodeNode, encodeLeaf, equalBytes, fromHex, getProfile, hexOf, hkey, keccak256, leafHash, leafIsValid,
  nodeIsValid, normalize, readU32, readU64Big, render, seqId, toHex, toSafeInt, verifyProof, writeU64,
} from "./core.mjs";

export class BinaryError extends GsqError {}
export class CertError extends GsqError {}

/** Runs fn so that every failure, malformed input included, is an `Err` (the cause is kept). */
function verdict(fn, Err) {
  try {
    return fn();
  } catch (e) {
    if (e instanceof Err) throw e;
    const w = new Err(e && e.message ? e.message : String(e));
    w.cause = e;
    throw w;
  }
}

const MAX_SAFE = 9007199254740991n;
const TWO64 = 1n << 64n;
/** A u64 or uvarint value: a number when JavaScript holds it exactly, else a BigInt. */
const exact = (v) => (v <= MAX_SAFE ? Number(v) : v);

/**
 * Bytes of a hex string, as strictly as the reference's _hx reads them: an optional "0x" and an
 * even number of hex digits (no "0X", whitespace or sign); bytes pass through. Anything else is an `Err`.
 */
function hexBytes(x, what, Err = CertError) {
  if (x instanceof Uint8Array) return x;
  if (typeof x !== "string") throw new Err(`${what}: expected a hex string`);
  const t = x.startsWith("0x") ? x.slice(2) : x;
  if (t.length % 2 || !/^[0-9a-fA-F]*$/.test(t)) throw new Err(`${what}: malformed hex string`);
  return fromHex(t);
}

/**
 * A u64 as the reference's _uint reads every integer of a certificate, receipt or history: a JSON
 * integer, or a string of at most 20 decimal digits, below 2^64; never a float, a boolean, or a
 * signed or padded string. Values of 2^53 or more are refused as well, as everywhere in this port
 * (no sequence a JavaScript program holds is that long). Returns a number.
 */
function uintOf(v, what, Err = CertError) {
  const x = u64Of(v, what, Err);
  if (typeof x === "bigint") throw new Err(`${what} of 2^53 or more is beyond what this port handles`);
  return x;
}

/** The u64 rule of uintOf with no further limit: a number when JavaScript holds it exactly, else a BigInt. */
function u64Of(v, what, Err) {
  let x;
  if (typeof v === "boolean") throw new Err(`${what} must be an integer`);
  if (typeof v === "bigint") x = v;
  else if (typeof v === "number" && Number.isInteger(v)) x = BigInt(v);
  else if (typeof v === "string" && /^[0-9]{1,20}$/.test(v)) x = BigInt(v);
  else throw new Err(`${what} must be an integer below 2^64`);
  if (x < 0n) throw new Err(`${what} must not be negative`);
  if (x >= TWO64) throw new Err(`${what} must be below 2^64`);
  return exact(x);
}

// ------------------------------------------------------------------------------- JSON text
const MAX_JSON_DEPTH = 1000;
const isDig = (c) => c >= 0x30 && c <= 0x39;
const isWs = (c) => c === 0x20 || c === 0x09 || c === 0x0a || c === 0x0d;
const ESCAPES = { 0x22: '"', 0x5c: "\\", 0x2f: "/", 0x62: "\b", 0x66: "\f", 0x6e: "\n", 0x72: "\r", 0x74: "\t" };

/** A recursive-descent reader of one JSON text (RFC 8259) with the refusals of the reference's loads. */
class JsonText {
  constructor(s) {
    this.s = s;
    this.i = 0;
    this.depth = 0;
  }

  fail(what) {
    throw new CertError(`not JSON: ${what} at character ${this.i}`);
  }

  ws() {
    while (this.i < this.s.length && isWs(this.s.charCodeAt(this.i))) this.i++;
  }

  document() {
    this.ws();
    const v = this.value();
    this.ws();
    if (this.i !== this.s.length) this.fail("extra data");
    return v;
  }

  value() {
    const s = this.s, c = s.charCodeAt(this.i);
    if (c === 0x7b) return this.container(true);
    if (c === 0x5b) return this.container(false);
    if (c === 0x22) return this.string();
    if (c === 0x2d || isDig(c)) return this.number();
    for (const [w, v] of [["true", true], ["false", false], ["null", null]]) {
      if (s.startsWith(w, this.i)) {
        this.i += w.length;
        return v;
      }
    }
    for (const w of ["NaN", "Infinity"]) if (s.startsWith(w, this.i)) throw new CertError(`${w} is not JSON`);
    return this.fail("expecting a value");
  }

  number() {
    const s = this.s, i0 = this.i;
    let i = i0;
    if (s.charCodeAt(i) === 0x2d) {
      i++;
      if (s.startsWith("Infinity", i)) throw new CertError("-Infinity is not JSON");
    }
    if (s.charCodeAt(i) === 0x30) i++;
    else if (isDig(s.charCodeAt(i))) while (isDig(s.charCodeAt(i))) i++;
    else return this.fail("expecting a value");
    const intEnd = i;
    let frac = false;
    if (s.charCodeAt(i) === 0x2e && isDig(s.charCodeAt(i + 1))) {
      for (i += 2; isDig(s.charCodeAt(i));) i++;
      frac = true;
    }
    const e = s.charCodeAt(i);
    if (e === 0x65 || e === 0x45) {
      let j = i + 1;
      if (s.charCodeAt(j) === 0x2b || s.charCodeAt(j) === 0x2d) j++;
      if (isDig(s.charCodeAt(j))) {
        while (isDig(s.charCodeAt(j))) j++;
        i = j;
        frac = true;
      }
    }
    this.i = i;
    if (frac) throw new CertError(`numbers are integers, not ${s.slice(i0, i)}`);
    const v = BigInt(s.slice(i0, intEnd));
    return v >= -MAX_SAFE && v <= MAX_SAFE ? Number(v) : v;
  }

  string() {
    const s = this.s;
    let i = this.i + 1, run = i, out = "";
    for (;;) {
      if (i >= s.length) {
        this.i = i;
        this.fail("unterminated string");
      }
      const c = s.charCodeAt(i);
      if (c === 0x22) break;
      if (c < 0x20) {
        this.i = i;
        this.fail("invalid control character in a string");
      }
      if (c !== 0x5c) {
        i++;
        continue;
      }
      out += s.slice(run, i);
      const e = s.charCodeAt(i + 1);
      if (ESCAPES[e] !== undefined) {
        out += ESCAPES[e];
        i += 2;
      } else if (e === 0x75 && /^[0-9a-fA-F]{4}$/.test(s.slice(i + 2, i + 6))) {
        out += String.fromCharCode(parseInt(s.slice(i + 2, i + 6), 16));
        i += 6;
      } else {
        this.i = i;
        this.fail("invalid escape");
      }
      run = i;
    }
    this.i = i + 1;
    return out + s.slice(run, i);
  }

  container(isObject) {
    const s = this.s, close = isObject ? 0x7d : 0x5d;
    if (++this.depth > MAX_JSON_DEPTH) this.fail("nested too deep");
    this.i++;
    const out = isObject ? {} : [];
    const keys = new Set();
    this.ws();
    if (s.charCodeAt(this.i) === close) {
      this.i++;
      this.depth--;
      return out;
    }
    for (;;) {
      this.ws();
      if (isObject) {
        if (s.charCodeAt(this.i) !== 0x22) this.fail("expecting a property name in double quotes");
        const k = this.string();
        this.ws();
        if (s.charCodeAt(this.i) !== 0x3a) this.fail("expecting ':'");
        this.i++;
        this.ws();
        const v = this.value();
        if (keys.has(k)) throw new CertError(`repeated key ${pyRepr(k)}`);
        keys.add(k);
        Object.defineProperty(out, k, { value: v, enumerable: true, writable: true, configurable: true });
      } else {
        out.push(this.value());
      }
      this.ws();
      const c = s.charCodeAt(this.i);
      if (c === close) {
        this.i++;
        this.depth--;
        return out;
      }
      if (c !== 0x2c) this.fail(isObject ? "expecting ',' or '}'" : "expecting ',' or ']'");
      this.i++;
    }
  }
}

/**
 * A gl1-seq JSON document (a certificate, a certified receipt, a history bundle or a range proof)
 * read from text, as the reference's certify.loads reads it: `text` is a string, or bytes that
 * must be UTF-8 and must not start with a byte-order mark. Standard JSON only (RFC 8259: no
 * comments, trailing commas, single quotes or raw control characters), and none of what JSON.parse
 * would resolve silently: a key repeated within one object, NaN or Infinity, a number written with
 * a fraction or an exponent (every number of these documents is an integer; -0 reads as 0).
 * Integers beyond ±(2^53 - 1) come back exactly, as BigInts. Throws a CertError.
 */
export function parseJson(text) {
  return verdict(() => {
    if (typeof text !== "string") {
      let b;
      if (text instanceof Uint8Array) b = text;
      else if (text instanceof ArrayBuffer) b = new Uint8Array(text);
      else throw new CertError("JSON text must be a string or UTF-8 bytes");
      if (b.length >= 3 && b[0] === 0xef && b[1] === 0xbb && b[2] === 0xbf) throw new CertError("JSON text must not start with a byte-order mark");
      try {
        text = new TextDecoder("utf-8", { fatal: true, ignoreBOM: true }).decode(b);
      } catch (e) {
        throw new CertError("JSON text must be UTF-8");
      }
    }
    if (text.charCodeAt(0) === 0xfeff) throw new CertError("JSON text must not start with a byte-order mark");
    return new JsonText(text).document();
  }, CertError);
}

/** An integer from a number, a BigInt or a decimal string, as a BigInt in [0, 2^64). */
function u64Value(x, what, Err) {
  let v = null;
  if (typeof x === "bigint") v = x;
  else if (typeof x === "number" && Number.isSafeInteger(x)) v = BigInt(x);
  else if (typeof x === "string" && /^[0-9]+$/.test(x)) v = BigInt(x);
  if (v === null || v < 0n || v >= TWO64) throw new Err(`${what} must be an integer in [0, 2^64)`);
  return v;
}

// ------------------------------------------------------------------------------- binary forms (§6.1)
export const BIN_RANGE = 0x01, BIN_SPLICE = 0x02, BIN_SPLICE_COMPACT = 0x03;
export const MAX_NODE_BYTES = 3 + 40 * 64, MAX_LEAF_BYTES = 5 + 16384;
const MAGIC = Uint8Array.of(0x47, 0x53, 0x51, 0x03);   // "GSQ" | 0x03

const isMagic = (b) => b.length >= 4 && b[0] === 0x47 && b[1] === 0x53 && b[2] === 0x51 && b[3] === 0x03;

/** Minimal unsigned LEB128 (SPEC §1). */
function uv(x, what = "varint") {
  let v = u64Value(x, what, BinaryError);
  const out = [];
  for (;;) {
    const b = Number(v & 0x7fn);
    v >>= 7n;
    if (!v) {
      out.push(b);
      return Uint8Array.from(out);
    }
    out.push(b | 0x80);
  }
}

function u64Bytes(x, what) {
  const o = new Uint8Array(8);
  writeU64(o, 0, u64Value(x, what, BinaryError));
  return o;
}

function hash32(x, what) {
  const b = hexBytes(x, what, BinaryError);
  if (b.length !== 32) throw new BinaryError(`${what}: a top hash has 32 bytes`);
  return b;
}

function profileOf(p, Err) {
  try {
    return getProfile(typeof p === "string" && /^[0-9]+$/.test(p) ? Number(p) : p);
  } catch (e) {
    throw new Err(`unknown profile ${String(p)}`);
  }
}

/**
 * objects = uvarint(#nodes) | (uvarint(len) | node)* | uvarint(#leaves) | (uvarint(len) | leaf)*,
 * from hex strings or bytes, as the decoder reads them back: none empty, none larger than the
 * largest valid node or leaf (an encoder never writes what its decoder refuses).
 */
function writeObjects(nodes, leaves) {
  const parts = [];
  for (const [list, cap] of [[nodes, MAX_NODE_BYTES], [leaves, MAX_LEAF_BYTES]]) {
    parts.push(uv(list.length));
    for (const x of list) {
      const b = hexBytes(x, "object", BinaryError);
      if (!b.length) throw new BinaryError("objects are never empty");
      if (b.length > cap) throw new BinaryError("object larger than any valid object");
      parts.push(uv(b.length), b);
    }
  }
  return parts;
}

/** Strict reader of the binary forms; every refusal is a BinaryError. */
class Reader {
  constructor(b) {
    this.b = b;
    this.i = 0;
  }

  take(k) {
    const left = this.b.length - this.i;
    if (typeof k === "bigint" ? k > BigInt(left) : k > left) throw new BinaryError("truncated");
    k = Number(k);
    const x = this.b.subarray(this.i, this.i + k);
    this.i += k;
    return x;
  }

  u8() {
    return this.take(1)[0];
  }

  u64() {
    return exact(readU64Big(this.take(8), 0));
  }

  /** A minimal uvarint below 2^64, as a BigInt. */
  uv() {
    let x = 0n;
    for (let j = 0; j < 10; j++) {
      const c = this.u8();
      x |= BigInt(c & 0x7f) << BigInt(7 * j);
      if (!(c & 0x80)) {
        if (j && c === 0) throw new BinaryError("non-minimal varint");
        if (x >= TWO64) throw new BinaryError("varint out of range");
        return x;
      }
    }
    throw new BinaryError("overlong varint");
  }

  /** A count of entries of at least `unit` bytes each that must fit in what is left (as the reference reads it). */
  count(unit) {
    const k = this.uv();
    if (k * BigInt(unit) > BigInt(this.b.length - this.i)) throw new BinaryError("count runs past the end");
    return Number(k);
  }

  objects() {
    const out = [];
    for (const cap of [MAX_NODE_BYTES, MAX_LEAF_BYTES]) {
      const list = [];
      for (let k = this.count(2); k > 0; k--) {
        const ln = this.uv();
        if (ln > BigInt(cap)) throw new BinaryError("object larger than any valid object");
        list.push(toHex(this.take(ln)));
      }
      out.push(list);
    }
    return out;
  }

  end() {
    if (this.i !== this.b.length) throw new BinaryError("trailing bytes");
  }
}

/** The sequence id of a header whose n may be any u64 (a number or a BigInt). */
function headerId(profile, n, top) {
  const b = new Uint8Array(43);
  b[0] = D_SEQ;
  b[1] = profile;
  b[2] = SPEC_VERSION;
  writeU64(b, 3, n);
  b.set(top, 11);
  return toHex(keccak256(b));
}

/** A field of a JSON form an encoder reads: present, or a BinaryError naming it (as the reference's KeyError). */
function field(obj, key) {
  if (!Object.prototype.hasOwnProperty.call(obj, key)) throw new BinaryError(`missing field ${pyRepr(key)}`);
  return obj[key];
}

/**
 * Binary form of a range proof (SPEC §6.1, kind 0x01): "GSQ" | 0x03 | 0x01 | profile | n | top |
 * start | end | objects. The header is checked as the JSON verifier checks it (gsq 3, integers by
 * the u64 rule, a 32-byte top, an `id`, if present, that hashes from the header), since the binary
 * form drops the id and the decoder recomputes it: encoding never turns a refused proof into an
 * accepted one.
 */
export function encodeProof(proof) {
  return verdict(() => {
    if (!proof || typeof proof !== "object" || proof.gsq !== 3 || proof.kind !== "range") throw new BinaryError("not a gl1-seq range proof");
    const profile = u64Of(field(proof, "profile"), "profile", BinaryError);
    const prof = profileOf(profile, BinaryError);
    const n = u64Of(field(proof, "n"), "n", BinaryError), top = hash32(field(proof, "top"), "top");
    const start = u64Of(field(proof, "start"), "start", BinaryError), end = u64Of(field(proof, "end"), "end", BinaryError);
    if ("id" in proof && !equalBytes(hexBytes(proof.id, "id", BinaryError), fromHex(headerId(prof.id, n, top)))) {
      throw new BinaryError("the header does not hash to the id");
    }
    const nodes = proof.nodes === undefined ? [] : proof.nodes, leaves = proof.leaves === undefined ? [] : proof.leaves;
    if (!Array.isArray(nodes) || !Array.isArray(leaves)) throw new BinaryError("nodes and leaves are lists");
    return concatBytes(MAGIC, Uint8Array.of(BIN_RANGE, prof.id), u64Bytes(n, "n"), top, u64Bytes(start, "start"), u64Bytes(end, "end"),
      ...writeObjects(nodes, leaves));
  }, BinaryError);
}

/**
 * The JSON form of a binary range proof (bytes or "0x" hex), with its id recomputed; throws a
 * BinaryError for anything §6.1 refuses. Lengths and positions of 2^53 or more come back as
 * BigInts (verifyProof refuses them, as this port documents).
 */
export function decodeProof(data) {
  return verdict(() => {
    const r = new Reader(bytesArg(data, "binary proof"));
    if (!isMagic(r.take(4)) || r.u8() !== BIN_RANGE) throw new BinaryError("not a gl1-seq binary range proof");
    const prof = profileOf(r.u8(), BinaryError);
    const n = r.u64(), top = r.take(32), start = r.u64(), end = r.u64();
    const [nodes, leaves] = r.objects();
    r.end();
    return { gsq: 3, kind: "range", id: headerId(prof.id, n, top), profile: prof.id, n, top: toHex(top), start, end, nodes, leaves };
  }, BinaryError);
}

/**
 * The codes of a literal piece's letters: symbols of the profile, uppercase for nucleotides and
 * proteins, without whitespace, and spelled exactly as the profile renders their codes (no U in
 * DNA, no T in RNA), so that the JSON form is canonical (SPEC §9.1); anything else is refused with
 * an `Err`.
 */
function letterCodes(text, prof, Err) {
  let bad = typeof text !== "string";
  for (let j = 0; !bad && j < text.length; j++) {
    const c = text.charCodeAt(j);
    bad = c < 0x21 || c > 0x7e || (prof.family !== FAMILY_BYTE && c >= 0x61 && c <= 0x7a);
  }
  if (bad) throw new Err("letters must be symbols of the profile, uppercase, without whitespace");
  let codes;
  try {
    codes = normalize(text, prof).codes;
  } catch (e) {
    throw new Err("letters: " + e.message);
  }
  if (render(codes, prof) !== text) throw new Err("letters must be the profile's spelling of their codes");
  return codes;
}

/**
 * Binary form of a splice certificate (SPEC §6.1, kind 0x02). Every field is read by the JSON
 * verifier's own parser (integers by the u64 rule, strict hex, 32-byte tops, ids that hash from
 * their headers, letters of the profile in uppercase without whitespace, pieces inside their
 * inputs' numbering), as the reference's encoder reads them: encoding never turns a refused
 * certificate into an accepted one. Literal pieces are written as the codes of their letters.
 */
export function encodeCertificate(cert) {
  return verdict(() => {
    let c;
    try {
      c = parseCertificate(cert);
    } catch (e) {
      throw new BinaryError(e.message);
    }
    const parts = [MAGIC, Uint8Array.of(BIN_SPLICE, c.profile), uv(c.inputs.length)];
    for (const t of c.inputs) parts.push(u64Bytes(t.n, "input n"), t.top);
    parts.push(uv(c.pieces.length));
    for (const pc of c.pieces) {
      if (pc.codes) parts.push(Uint8Array.of(0x01), uv(pc.codes.length), pc.codes);
      else parts.push(Uint8Array.of(0x00), uv(pc.input), uv(pc.start), uv(pc.end));
    }
    parts.push(u64Bytes(c.out.n, "output n"), c.out.top, ...writeObjects(c.nodes, c.leaves));
    return concatBytes(...parts);
  }, BinaryError);
}

/** The JSON form of a binary splice certificate (bytes or "0x" hex); throws a BinaryError for anything §6.1 refuses. */
export function decodeCertificate(data) {
  return verdict(() => {
    const r = new Reader(bytesArg(data, "binary certificate"));
    if (!isMagic(r.take(4)) || r.u8() !== BIN_SPLICE) throw new BinaryError("not a gl1-seq binary splice certificate");
    const prof = profileOf(r.u8(), BinaryError);
    const [lo, hi] = CODE_LIMITS[prof.family];
    const inputs = [];
    for (let k = r.count(40); k > 0; k--) {
      const n = r.u64(), top = r.take(32);
      inputs.push({ id: headerId(prof.id, n, top), n, top: toHex(top) });
    }
    const pieces = [];
    for (let k = r.count(2); k > 0; k--) {
      const tag = r.u8();
      if (tag === 0x00) {
        const input = r.uv(), start = r.uv(), end = r.uv();
        pieces.push({ input: exact(input), start: exact(start), end: exact(end) });
      } else if (tag === 0x01) {
        const codes = r.take(r.uv());
        for (let j = 0; j < codes.length; j++) {
          if (codes[j] < lo || codes[j] > hi) throw new BinaryError("literal code outside the profile's alphabet");
        }
        pieces.push({ letters: render(codes, prof) });
      } else {
        throw new BinaryError("unknown piece tag");
      }
    }
    const n = r.u64(), top = r.take(32);
    const [nodes, leaves] = r.objects();
    r.end();
    return {
      gsq: 3, kind: "splice", profile: prof.id, inputs, pieces, output: { id: headerId(prof.id, n, top), n, top: toHex(top) },
      nodes, leaves,
    };
  }, BinaryError);
}

// ------------------------------------------------------------------------------- compact certificates (3.2)
// Kind 0x03 carries the same JSON certificate as kind 0x02 in fewer bytes (SPEC §6.1, gl1seq/binary.py):
// literal letters packed by the leaf codec, and every output object that the certificate's own input
// objects and letters determine written as a derivation instead of bytes:
//
//   kind 0x03  profile:u8 | uvarint(#inputs) | #inputs x (n:u64 | top:32)
//              | uvarint(#pieces) | cpieces | n:u64 | top:32 | cobjects
//   cpiece   = 0x00 | uvarint(input) | uvarint(start) | uvarint(end)
//            | 0x01 | uvarint(len) | len codes (one byte each, as in kind 0x02)
//            | 0x02 | uvarint(len) | ceil(len / Lmax) x (uvarint(b) | b bytes: the canonical leaf of the chunk)
//   cobjects = uvarint(#nodes) | #nodes x cnode | uvarint(#leaves) | #leaves x cleaf
//   cnode    = 0x00 | uvarint(len) | node                      | 0x01 | uvarint(base) | level:u8 | uvarint(#ops) | ops
//   op       = 0x00 | uvarint(i) | uvarint(j)  (children [i, j) of node `base`) | 0x01 | hash:32 | uvarint(len)
//   cleaf    = 0x00 | uvarint(len) | leaf                      | 0x01 | uvarint(#segs) | segs
//   seg      = kind:u8 (0: leaf entry, 1: letters piece) | uvarint(src) | uvarint(a) | uvarint(b)
//
// Decoding yields the JSON certificate with every object's bytes in its list position, so verification
// is unchanged: the compact form saves bytes and never checks anything.

/** One byte array from a list of any length (concatBytes takes its parts as arguments). */
function joinBytes(parts) {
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

/**
 * A node's level and children as the reference's decode_node reads them, refusing what it refuses
 * with its messages (as BinaryErrors). Each child keeps its 40-byte entry (len:u64 | hash:32) as is,
 * and its length is a BigInt (any u64), so copied children are exact.
 */
function nodeEntries(node) {
  if (node.length < 3 || node[0] !== D_NODE) throw new BinaryError("not a node");
  const level = node[1], m = node[2];
  if (level < 1 || m < 1 || m > G_MAX || node.length !== 3 + 40 * m) throw new BinaryError("bad node encoding");
  const kids = new Array(m);
  for (let i = 0; i < m; i++) {
    const p = 3 + 40 * i;
    const len = readU64Big(node, p);
    if (len < 1n) throw new BinaryError("bad node encoding: empty child");
    kids[i] = { entry: node.subarray(p, p + 40), hash: node.subarray(p + 8, p + 40), len };
  }
  return { level, kids };
}

/** The reference's bisect.bisect_right over a list sorted by key(item): how many items have a key of at most x. */
function bisectBy(items, x, key) {
  let lo = 0, hi = items.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (x < key(items[mid])) hi = mid;
    else lo = mid + 1;
  }
  return lo;
}

const ident = (v) => v;
const first = (v) => v[0];
const bmin = (a, b) => (a < b ? a : b);

/** A packed letters piece: 0x02 | uvarint(len) | the canonical leaves of consecutive chunks of Lmax codes, the last shorter (the reference's _pack_letters). */
function packLetters(codes, fam, lm) {
  const parts = [Uint8Array.of(0x02), uv(codes.length)];
  for (let i = 0; i < codes.length; i += lm) {
    const leaf = encodeLeaf(fam, codes.subarray(i, i + lm));
    parts.push(uv(leaf.length), leaf);
  }
  return joinBytes(parts);
}

/**
 * The parts of the compact form of a certificate, in order, as the reference's _compact_parts makes
 * them (and encode_certificate_compact joins them). Positions are BigInts, as the reference's integers
 * are unbounded: a node may claim any child length, and the encoder reads what the certificate claims.
 */
function compactParts(cert) {
  let c;
  try {
    c = parseCertificate(cert);
  } catch (e) {
    throw new BinaryError(e.message);
  }
  const fam = profileOf(c.profile, BinaryError).family, lm = SEG[fam].lmax;
  const { inputs, pieces, nodes, leaves } = c;
  const out = [MAGIC, Uint8Array.of(BIN_SPLICE_COMPACT, c.profile), uv(inputs.length)];
  for (const t of inputs) out.push(u64Bytes(t.n, "input n"), t.top);
  out.push(uv(pieces.length));
  for (const pc of pieces) {
    if (pc.codes) {
      const packed = packLetters(pc.codes, fam, lm);
      const plain = joinBytes([Uint8Array.of(0x01), uv(pc.codes.length), pc.codes]);     // shorter for a few letters
      out.push(packed.length < plain.length ? packed : plain);
    } else {
      out.push(Uint8Array.of(0x00), uv(pc.input), uv(pc.start), uv(pc.end));
    }
  }
  out.push(u64Bytes(c.out.n, "output n"), c.out.top);

  // decoded objects (one the reference cannot decode is written as is: the verifier will refuse it)
  const nodeKids = new Map(), nodeDec = new Map(), nodeIx = new Map();      // by hash: kids, first index; by index: decoded
  nodes.forEach((x, i) => {
    const h = hkey(keccak256(x));
    if (!nodeIx.has(h)) nodeIx.set(h, i);
    let d;
    try {
      d = nodeEntries(x);
    } catch (e) {
      if (e instanceof BinaryError) return;
      throw e;
    }
    for (const k of d.kids) k.key = hexOf(k.entry);                        // (hash, len) as one key
    nodeDec.set(i, d);
    if (!nodeKids.has(h)) nodeKids.set(h, d.kids);
  });
  const leafIx = new Map(), leafCodes = new Map();                          // by hash: first index; by index: codes
  leaves.forEach((x, i) => {
    let d;
    try {
      d = decodeLeaf(x);
    } catch (e) {
      if (e instanceof LeafError) return;
      throw e;
    }
    if (d.family !== fam) return;
    leafCodes.set(i, d.codes);
    const h = hkey(leafHash(x));
    if (!leafIx.has(h)) leafIx.set(h, i);
  });

  // which objects belong to the inputs (written as is) and where the leaves under a top lie: first
  // positions, each node expanded once (identical subtrees of a run would be visited exponentially often)
  const positions = (top, n, leafPos, seen) => {
    const stack = [[top, 0n, BigInt(n)]];
    while (stack.length) {
      const [h, start, span] = stack.pop();
      const k = hkey(h);
      const kids = nodeKids.get(k);
      if (kids !== undefined) {
        if (seen.has(k)) continue;
        seen.add(k);
        let s = start + span;
        for (let j = kids.length - 1; j >= 0; j--) {
          s -= kids[j].len;
          stack.push([kids[j].hash, s, kids[j].len]);
        }
      } else if (leafIx.has(k)) {
        const i = leafIx.get(k);
        if (!leafPos.has(i)) leafPos.set(i, [start, start + span]);
      }
    }
  };
  const inNodes = new Set(), inLeafPos = [];
  for (const t of inputs) {
    const pos = new Map(), seen = new Set();
    positions(t.top, t.n, pos, seen);
    for (const k of seen) inNodes.add(nodeIx.get(k));
    inLeafPos.push(pos);
  }
  const inLeaves = new Set();
  for (const pos of inLeafPos) for (const i of pos.keys()) inLeaves.add(i);
  const outLeafPos = new Map();
  positions(c.out.top, c.out.n, outLeafPos, new Set());

  // output offsets of the pieces, and each input's leaves sorted by (start, end, index). Positions come
  // from the lengths that nodes claim, which a malformed certificate may misstate (the walk refuses
  // it), so a leaf is derived only from leaves whose claimed span is their real length, and only when
  // the pieces are well formed and add up to the output's length: an encoder writes nothing its
  // decoder refuses, and a certificate it cannot derive is written as is (the reference's derive_leaves)
  const plens = pieces.map((pc) => (pc.codes ? BigInt(pc.codes.length) : BigInt(pc.end) - BigInt(pc.start)));
  let sum = 0n;
  for (const l of plens) sum += l;
  const deriveLeaves = plens.every((l) => l >= 0n) && sum === BigInt(c.out.n);
  const starts = [];
  let x = 0n;
  for (const l of plens) {
    starts.push(x);
    x += l > 0n ? l : 0n;
  }
  const total = x;
  const cmp = (p, q) => (p[0] < q[0] ? -1 : p[0] > q[0] ? 1 : p[1] < q[1] ? -1 : p[1] > q[1] ? 1 : p[2] - q[2]);
  const byStart = inLeafPos.map((pos) => [...pos].filter(([i, [s, e]]) => s >= 0n && e - s === BigInt(leafCodes.get(i).length))
    .map(([i, [s, e]]) => [s, e, i]).sort(cmp));
  const treeIndex = new Map();
  inputs.forEach((t, k) => {
    if (!treeIndex.has(t.key)) treeIndex.set(t.key, k);
  });

  /** Codes [u, v) of input k as segments of its leaves, or false (the reference's cover). */
  const cover = (k, u, v, segs) => {
    const lst = byStart[k];
    while (u < v) {
      const j = bisectBy(lst, u, first) - 1;                                // the last leaf that starts at or before u
      if (j < 0 || !(lst[j][0] <= u && u < lst[j][1])) return false;
      const [s, e, i] = lst[j];
      const b = bmin(v, e);
      segs.push([0, i, u - s, b - s]);
      u = b;
    }
    return true;
  };
  /** Output codes [s, e) as segments of input leaves and letters pieces, or null (the reference's leaf_from_pieces). */
  const leafFromPieces = (s, e) => {
    if (!(0n <= s && s < e && e <= total)) return null;
    const segs = [];
    let j = bisectBy(starts, s, ident) - 1;
    if (j < 0) return null;
    while (s < e && j < pieces.length) {
      const pc = pieces[j], p0 = starts[j];
      const a = s - p0, b = bmin(e, p0 + plens[j]) - p0;
      if (b > a) {
        if (pc.codes) segs.push([1, j, a, b]);
        else if (!cover(treeIndex.get(pc.tree.key), BigInt(pc.start) + a, BigInt(pc.start) + b, segs)) return null;
        s = p0 + b;
      }
      j++;
    }
    return s === e && segs.length ? segs : null;
  };
  /** The leaf the decoder builds from `segs`, under the decoder's own rules, or null (the reference's rebuilt). */
  const rebuilt = (segs) => {
    const parts = [];
    let n = 0n;
    for (const [kind, src, a, b] of segs) {
      const codes = kind === 0 ? leafCodes.get(src) : pieces[src].codes;
      if (!(0n <= a && a < b && b <= BigInt(codes.length)) || n + b - a > BigInt(lm)) return null;
      parts.push(codes.subarray(Number(a), Number(b)));
      n += b - a;
    }
    return n > 0n ? encodeLeaf(fam, joinBytes(parts)) : null;
  };
  const segBytes = (segs) => {
    let n = uv(segs.length).length;
    for (const [, src, a, b] of segs) n += 1 + uv(src).length + uv(a).length + uv(b).length;
    return n;
  };

  // output leaves: the codes of the input leaves and letters under their first position
  const leafOut = leaves.map((x, i) => {
    const lit = joinBytes([Uint8Array.of(0x00), uv(x.length), x]);
    if (!deriveLeaves || inLeaves.has(i) || !outLeafPos.has(i) || !leafCodes.has(i)) return lit;
    try {
      const segs = leafFromPieces(...outLeafPos.get(i));
      if (segs === null || segBytes(segs) + 1 >= lit.length) return lit;
      const leaf = rebuilt(segs);
      if (leaf === null || !equalBytes(leaf, x)) return lit;
      const der = [Uint8Array.of(0x01), uv(segs.length)];
      for (const [kind, src, a, b] of segs) der.push(Uint8Array.of(kind), uv(src), uv(a), uv(b));
      return joinBytes(der);
    } catch (e) {
      return lit;                       // an inconsistency the walk will refuse: no derivation
    }
  });

  // output nodes: children copied from the input node that shares most of them, and new children
  const holders = new Map();                                               // child key -> input nodes holding it
  for (const i of [...inNodes].sort((p, q) => p - q)) {
    const d = nodeDec.get(i);
    if (!d) continue;
    for (const k of d.kids) {
      const l = holders.get(k.key);
      if (l) l.push(i);
      else holders.set(k.key, [i]);
    }
  }
  const nodeOut = nodes.map((x, i) => {
    const lit = joinBytes([Uint8Array.of(0x00), uv(x.length), x]);
    const d = nodeDec.get(i);
    if (inNodes.has(i) || !d) return lit;
    const score = new Map();
    for (const k of d.kids) for (const j of holders.get(k.key) || []) score.set(j, (score.get(j) || 0) + 1);
    if (!score.size) return lit;
    let base = -1;                                                         // the most shared, then the first
    for (const [j, sc] of score) if (base < 0 || sc > score.get(base) || (sc === score.get(base) && j < base)) base = j;
    const bk = nodeDec.get(base).kids, kk = d.kids, where = new Map();
    bk.forEach((k, p) => {
      if (!where.has(k.key)) where.set(k.key, p);
    });
    const ops = [];
    let nops = 0;
    for (let q = 0; q < kk.length; nops++) {
      const p = where.get(kk[q].key);
      if (p === undefined) {
        ops.push(Uint8Array.of(0x01), kk[q].hash, uv(kk[q].len));
        q++;
      } else {
        let r = 1;
        while (q + r < kk.length && p + r < bk.length && kk[q + r].key === bk[p + r].key) r++;
        ops.push(Uint8Array.of(0x00), uv(p), uv(p + r));
        q += r;
      }
    }
    const der = joinBytes([Uint8Array.of(0x01), uv(base), Uint8Array.of(d.level), uv(nops), ...ops]);
    const rebuilt = joinBytes([Uint8Array.of(D_NODE, d.level, kk.length), ...kk.map((k) => k.entry)]);
    return der.length < lit.length && equalBytes(rebuilt, x) ? der : lit;
  });
  out.push(uv(nodes.length));
  for (const e of nodeOut) out.push(e);
  out.push(uv(leaves.length));
  for (const e of leafOut) out.push(e);
  return out;
}

/**
 * Compact binary form of a splice certificate (SPEC 3.2 §6.1, kind 0x03), byte for byte as the
 * reference's encode_certificate_compact writes it; decodeCertificateCompact (or decodeBinary) gives
 * the certificate back. Every field is read by the JSON verifier's own parser, as for kind 0x02, so
 * encoding never turns a refused certificate into an accepted one. Objects under an input's top are
 * written as they are; an output leaf is written as the codes of the input leaves and letters it
 * consists of, and an output node as children copied from the input node that shares most of them
 * plus new children, wherever that is shorter and rebuilds exactly the same bytes; letters are packed
 * as canonical leaves where that is shorter. Leaves are derived only when the pieces are well formed and
 * add up to the output's length, from input leaves whose claimed span is their real length, and only
 * by segments the decoder accepts; anything else is written as is, so the decoder always gives the
 * certificate back. Throws a BinaryError for a certificate the verifier's parser refuses.
 */
export function encodeCertificateCompact(cert) {
  return verdict(() => joinBytes(compactParts(cert)), BinaryError);
}

/** The codes of a tag-0x02 letters piece: canonical leaves of Lmax codes each (the last shorter) of the family (the reference's _read_letters). */
function readLetters(r, fam, lm) {
  const total = r.uv();
  if (total > BigInt(r.b.length) * 8n) throw new BinaryError("letters run past the end");    // b bytes never hold 8 b codes
  const want = Number(total), parts = [];
  let got = 0;
  while (got < want) {
    const ln = r.uv();
    if (ln > BigInt(MAX_LEAF_BYTES)) throw new BinaryError("letters chunk larger than any leaf");
    const raw = r.take(ln);
    let d;
    try {
      d = decodeLeaf(raw);
    } catch (e) {
      throw new BinaryError("letters chunk: " + e.message);
    }
    if (d.family !== fam) throw new BinaryError("letters of another family");
    if (d.codes.length !== Math.min(lm, want - got) || !equalBytes(encodeLeaf(fam, d.codes), raw)) {
      throw new BinaryError("letters chunk of the wrong length");
    }
    parts.push(d.codes);
    got += d.codes.length;
  }
  return joinBytes(parts);
}

/** uvarint(#entries) | entries: a literal object (tag 0x00) as bytes, or a derivation read by `derived` (tag 0x01). */
function compactEntries(r, cap, derived) {
  const list = [];
  for (let k = r.count(2); k > 0; k--) {
    const tag = r.u8();
    if (tag === 0x00) {
      const ln = r.uv();
      if (ln === 0n || ln > BigInt(cap)) throw new BinaryError(ln ? "object larger than any valid object" : "objects are never empty");
      list.push(r.take(ln));
    } else if (tag === 0x01) {
      list.push(derived(r));
    } else {
      throw new BinaryError("unknown object tag");
    }
  }
  return list;
}

/** uvarint(base) | level:u8 | uvarint(#ops) | ops, read as written (ranges i < j, new children of length 1 or more). */
function readNodeDerivation(r) {
  const base = r.uv(), level = r.u8(), ops = [];
  for (let k = r.count(3); k > 0; k--) {
    const op = r.u8();
    if (op === 0x00) {
      const i = r.uv(), j = r.uv();
      if (!(i < j)) throw new BinaryError("empty or reversed child range");
      ops.push([0, i, j]);
    } else if (op === 0x01) {
      const h = r.take(32), ln = r.uv();
      if (ln < 1n) throw new BinaryError("a node child spans at least one symbol");
      ops.push([1, h, ln]);
    } else {
      throw new BinaryError("unknown node op");
    }
  }
  if (!ops.length) throw new BinaryError("a derived node has children");
  return { base, level, ops };
}

/** uvarint(#segs) | segs, read as written (kinds 0 and 1, ranges a < b). */
function readLeafDerivation(r) {
  const segs = [];
  for (let k = r.count(4); k > 0; k--) {
    const kind = r.u8(), src = r.uv(), a = r.uv(), z = r.uv();
    if ((kind !== 0 && kind !== 1) || !(a < z)) throw new BinaryError("bad leaf segment");
    segs.push([kind, src, a, z]);
  }
  if (!segs.length) throw new BinaryError("a derived leaf has segments");
  return { segs };
}

/**
 * The bytes of every node entry: literal ones as they are, derived ones as encode_node(level,
 * children), each counted by `grow` in list order. A derived node's children are counted before any
 * is copied (a range outside its base, then the shape, as the reference refuses them), so that a few
 * bytes of copy ops never make the decoder hold millions of children.
 */
function rebuildNodes(raw, grow) {
  const cache = new Map();
  const baseKids = (j) => {
    if (j >= BigInt(raw.length) || !(raw[Number(j)] instanceof Uint8Array)) throw new BinaryError("a derived node names a missing or derived base");
    const i = Number(j);
    let kids = cache.get(i);
    if (!kids) {
      try {
        kids = nodeEntries(raw[i]).kids;
      } catch (e) {
        throw new BinaryError("base node: " + e.message);
      }
      cache.set(i, kids);
    }
    return kids;
  };
  return raw.map((x) => {
    if (x instanceof Uint8Array) {
      grow(x.length);
      return x;
    }
    const bk = baseKids(x.base);
    let m = 0;
    for (const op of x.ops) {                                // ranges first, then the count: nothing is copied yet
      if (op[0] === 0) {
        if (op[2] > BigInt(bk.length)) throw new BinaryError("child range outside the base node");
        m += Number(op[2] - op[1]);
      } else {
        m += 1;
      }
    }
    if (x.level < 1 || m < 1 || m > G_MAX) throw new BinaryError("derived node: bad node shape");
    const parts = [Uint8Array.of(D_NODE, x.level, m)];
    for (const op of x.ops) {
      if (op[0] === 0) for (let q = Number(op[1]); q < Number(op[2]); q++) parts.push(bk[q].entry);
      else parts.push(u64Bytes(op[2], "child length"), op[1]);
    }
    const node = joinBytes(parts);
    grow(node.length);
    return node;
  });
}

/**
 * The bytes of every leaf entry: literal ones as they are, derived ones as the canonical leaf of their
 * segments' codes, each counted by `grow` in list order. A segment's codes are counted against Lmax
 * before they are copied.
 */
function rebuildLeaves(raw, letters, fam, lm, grow) {
  const cache = new Map();
  const sourceCodes = (j) => {
    if (j >= BigInt(raw.length) || !(raw[Number(j)] instanceof Uint8Array)) throw new BinaryError("a derived leaf names a missing or derived leaf");
    const i = Number(j);
    let codes = cache.get(i);
    if (!codes) {
      let d;
      try {
        d = decodeLeaf(raw[i]);
      } catch (e) {
        throw new BinaryError("source leaf: " + e.message);
      }
      if (d.family !== fam) throw new BinaryError("source leaf of another family");
      codes = d.codes;
      cache.set(i, codes);
    }
    return codes;
  };
  return raw.map((x) => {
    if (x instanceof Uint8Array) {
      grow(x.length);
      return x;
    }
    const parts = [];
    let total = 0;
    for (const [kind, src, a, z] of x.segs) {
      let codes;
      if (kind === 0) {
        codes = sourceCodes(src);
      } else {
        codes = src < BigInt(Number.MAX_SAFE_INTEGER) ? letters.get(Number(src)) : undefined;
        if (codes === undefined) throw new BinaryError("a derived leaf names a missing letters piece");
      }
      if (z > BigInt(codes.length)) throw new BinaryError("leaf segment outside its source");
      const k = Number(z - a);
      if (total + k > lm) throw new BinaryError("derived leaf longer than Lmax");      // counted before the copy
      parts.push(codes.subarray(Number(a), Number(z)));
      total += k;
    }
    const leaf = encodeLeaf(fam, joinBytes(parts));
    grow(leaf.length);
    return leaf;
  });
}

/** The caller's bound on the bytes a compact certificate may decode to: null (none) or a non-negative integer. */
function bytesBound(opts) {
  const v = opts && opts.maxBytes;
  if (v === undefined || v === null) return null;
  let x;
  try {
    x = toSafeInt(v, "maxBytes");
  } catch (e) {
    throw new BinaryError(e.message);
  }
  if (x < 0) throw new BinaryError("maxBytes must not be negative");
  return x;
}

/**
 * The JSON form of a compact splice certificate (kind 0x03; bytes or "0x" hex): exactly the JSON
 * certificate its kind 0x02 form decodes to, ids recomputed from the headers and every derived object
 * rebuilt in its list position, so that verification is unchanged. Throws a BinaryError, with the
 * reference's message, for everything §6.1 refuses: what kind 0x02 refuses, and an unknown object tag
 * or node op; a derivation naming a missing or derived entry; a child range or leaf segment that is
 * empty, reversed or outside its source; a derived node without children, with more than 64 or at
 * level 0; a new child of length 0; a derived leaf without segments or over Lmax codes; a segment of
 * a piece that holds no letters; letters chunks that are not the canonical leaves of Lmax codes each
 * (the last shorter) in the profile's family.
 *
 * Derivations make the decoded certificate larger than its encoding (a derived leaf of a few bytes
 * stands for up to Lmax codes), and decoding comes before the walk's work bounds apply, so a caller
 * that decodes untrusted bytes passes `opts.maxBytes`, a bound on the bytes of letters and objects
 * the decoder builds, counted in order (letters as their pieces are read, then nodes, then leaves);
 * past it, "decoded certificate larger than the bound of <maxBytes> bytes". verifyCertificate and
 * coordinateMap pass their `maxSymbols`, as the reference's service passes its symbol budget.
 */
export function decodeCertificateCompact(data, opts = {}) {
  return verdict(() => {
    const maxBytes = bytesBound(opts);
    let built = 0;
    const grow = (k) => {
      built += k;
      if (maxBytes !== null && built > maxBytes) throw new BinaryError(`decoded certificate larger than the bound of ${maxBytes} bytes`);
    };
    const r = new Reader(bytesArg(data, "binary certificate"));
    if (!isMagic(r.take(4)) || r.u8() !== BIN_SPLICE_COMPACT) throw new BinaryError("not a gl1-seq compact splice certificate");
    const prof = profileOf(r.u8(), BinaryError), fam = prof.family, lm = SEG[fam].lmax;
    const [lo, hi] = CODE_LIMITS[fam];
    const inputs = [];
    for (let k = r.count(40); k > 0; k--) {
      const n = r.u64(), top = r.take(32);
      inputs.push({ id: headerId(prof.id, n, top), n, top: toHex(top) });
    }
    const pieces = [], letters = new Map();
    for (let k = r.count(2); k > 0; k--) {
      const tag = r.u8();
      if (tag === 0x00) {
        const input = r.uv(), start = r.uv(), end = r.uv();
        pieces.push({ input: exact(input), start: exact(start), end: exact(end) });
      } else if (tag === 0x01 || tag === 0x02) {
        let codes;
        if (tag === 0x02) {
          codes = readLetters(r, fam, lm);
        } else {
          codes = r.take(r.uv());
          for (let j = 0; j < codes.length; j++) {
            if (codes[j] < lo || codes[j] > hi) throw new BinaryError("literal code outside the profile's alphabet");
          }
        }
        grow(codes.length);
        letters.set(pieces.length, codes);
        pieces.push({ letters: render(codes, prof) });
      } else {
        throw new BinaryError("unknown piece tag");
      }
    }
    const n = r.u64(), top = r.take(32);
    const rawNodes = compactEntries(r, MAX_NODE_BYTES, readNodeDerivation);
    const rawLeaves = compactEntries(r, MAX_LEAF_BYTES, readLeafDerivation);
    r.end();
    const nodes = rebuildNodes(rawNodes, grow), leaves = rebuildLeaves(rawLeaves, letters, fam, lm, grow);
    return {
      gsq: 3, kind: "splice", profile: prof.id, inputs, pieces, output: { id: headerId(prof.id, n, top), n, top: toHex(top) },
      nodes: nodes.map(toHex), leaves: leaves.map(toHex),
    };
  }, BinaryError);
}

/**
 * Binary form of a range proof or a splice certificate: certificates in the compact kind 0x03 (SPEC
 * 3.2: implementations SHOULD write it; the reference's binary.encode does), or in kind 0x02 when
 * `compact` is false.
 */
export function encodeBinary(obj, compact = true) {
  if (obj && obj.kind === "range") return encodeProof(obj);
  return compact ? encodeCertificateCompact(obj) : encodeCertificate(obj);
}

/** The JSON form of a splice certificate in either binary kind (0x02, or 0x03 compact under the bound `maxBytes`, null for none). */
function decodeSplice(b, maxBytes) {
  return b.length >= 5 && isMagic(b) && b[4] === BIN_SPLICE_COMPACT ? decodeCertificateCompact(b, { maxBytes }) : decodeCertificate(b);
}

/**
 * The JSON form of any binary object, by its kind byte: a range proof (0x01) or a splice certificate
 * (0x02, or 0x03 compact). `opts.maxBytes` bounds what a compact certificate may decode to (see
 * decodeCertificateCompact; the other kinds decode to no more than their own size); pass it for
 * untrusted bytes, as the reference's service and CLI pass their symbol budget.
 */
export function decodeBinary(data, opts = {}) {
  return verdict(() => {
    const maxBytes = bytesBound(opts);
    const b = bytesArg(data, "binary object");
    if (b.length < 5 || !isMagic(b)) throw new BinaryError("not a gl1-seq binary object");
    if (b[4] === BIN_RANGE) return decodeProof(b);
    return b[4] === BIN_SPLICE_COMPACT ? decodeCertificateCompact(b, { maxBytes }) : decodeCertificate(b);
  }, BinaryError);
}

// ------------------------------------------------------------------------------- trees, pieces, object stores
class Tree {
  constructor(profile, n, top) {
    this.profile = profile;
    this.n = n;
    this.top = top;
    this.key = `${profile}:${n}:${hexOf(top)}`;
    this._id = null;
  }

  get id() {
    if (!this._id) this._id = seqId(this.profile, this.n, this.top);
    return this._id;
  }
}

/** A tree from { profile, n, top } (a SeqTree, or top as "0x" hex). */
function asTree(x, what = "tree") {
  if (x instanceof Tree) return x;
  if (!x || typeof x !== "object") throw new CertError(`${what}: expected { profile, n, top }`);
  const n = toSafeInt(x.n, `${what} length`);
  if (n < 0) throw new CertError(`${what}: negative length`);
  return new Tree(getProfile(x.profile).id, n, bytesN(hexBytes(x.top, `${what} top`), 32, `${what} top`));
}

const isLiteral = (pc) => !!pc && typeof pc === "object" && ("codes" in pc || "letters" in pc);
const pieceLength = (pc) => (pc.codes ? pc.codes.length : pc.end - pc.start);

/** A function hash -> bytes | null from a function or a Map keyed by hkey(hash). */
function getter(store, what) {
  if (typeof store === "function") return store;
  if (store instanceof Map) return (h) => store.get(hkey(h));
  throw new CertError(`${what} must be a function (hash) -> bytes or a Map from hkey(hash) to bytes`);
}

/**
 * The piece table of an edit script (sorted, disjoint [{ pos, del, ins }], as gl1seq.splice.edit_pieces):
 * the untouched ranges of `tree` as { tree, start, end } and each insertion as { codes }.
 */
export function editPieces(tree, edits) {
  return verdict(() => {
    const n = toSafeInt(tree.n, "n");
    const out = [];
    let last = 0;
    for (const e0 of edits) {
      const e = asEdit(e0);
      if (e.pos < last || e.del < 0 || e.pos + e.del > n) throw new CertError("edit script must be sorted, disjoint and inside the sequence");
      if (e.pos > last) out.push({ tree, start: last, end: e.pos });
      if (e.ins.length) out.push({ codes: e.ins });
      last = e.pos + e.del;
    }
    if (last < n) out.push({ tree, start: last, end: n });
    return out;
  }, CertError);
}

// ------------------------------------------------------------------------------- object sources
/** The objects a certificate carries, by hash: a node by K(node), a leaf by K(0x00 | leaf). */
class CertSource {
  constructor(nodes, leaves) {
    this.nodes = new Map();
    this.leaves = new Map();
    for (const x of nodes) if (x.length && x[0] === D_NODE) this.nodes.set(hkey(keccak256(x)), x);
    for (const x of leaves) this.leaves.set(hkey(leafHash(x)), x);
  }

  node(h) {
    return this.nodes.get(hkey(h)) || null;
  }

  leaf(h) {
    return this.leaves.get(hkey(h)) || null;
  }
}

/** Objects of a store (new objects first), recording the ones the walk opens, in order. */
class StoreSource {
  constructor(get, extra) {
    this.get = getter(get, "the object store");
    this.extra = extra ? getter(extra, "the new objects") : null;
    this.usedNodes = new Map();
    this.usedLeaves = new Map();
  }

  raw(h) {
    let x = this.extra ? this.extra(h) : null;
    if (x === null || x === undefined) x = this.get(h);
    return x === null || x === undefined ? null : bytesArg(x, "stored object");
  }

  node(h) {
    const x = this.raw(h);
    if (!x || !x.length || x[0] !== D_NODE || !equalBytes(keccak256(x), h)) return null;
    const k = hkey(h);
    if (!this.usedNodes.has(k)) this.usedNodes.set(k, x);
    return x;
  }

  leaf(h) {
    const x = this.raw(h);
    if (!x || !equalBytes(leafHash(x), h)) return null;
    const k = hkey(h);
    if (!this.usedLeaves.has(k)) this.usedLeaves.set(k, x);
    return x;
  }
}

// ------------------------------------------------------------------------------- the walk (§9.1)
// Lists are arrays used as stacks whose last element is the head. Tokens:
//   { k: "i", h, span, level, rm }   an input item (rm: it ends at its tree's length)
//   { k: "o", h, span, level, end }  an output item (end: the output position where it ends)
//   { k: "c", c }                    decoded codes

const sumLens = (children) => {
  let s = 0;
  for (const c of children) s += c.len;
  return s;
};

const EMPTY = new Uint8Array(0);

class Walk {
  constructor(src, profile, maxSymbols = null, maxSteps = null) {
    this.src = src;
    this.fam = getProfile(profile).family;
    this.max = maxSymbols;
    this.maxSteps = maxSteps;
    this.compared = 0;        // symbols decoded and compared
    this.steps = 0;           // iterations of the walk, plus input nodes opened for the frontier
    this.expandedOut = 0;
    this.expandedIn = 0;
    this.matched = 0;
    this.valid = new Map();   // output leaves already checked, by hash and role
    this.codes = new Map();   // decoded leaves (identical leaves recur in runs)
  }

  node(h, what) {
    const x = this.src.node(h);
    if (!x) throw new CertError(`missing ${what} node ${toHex(h)}`);
    try {
      return decodeNode(x);
    } catch (e) {
      throw new CertError(`${what} node: ${e.message}`);
    }
  }

  leaf(h, what) {
    const k = hkey(h);
    let c = this.codes.get(k);
    if (c) return c;
    const x = this.src.leaf(h);
    if (!x) throw new CertError(`missing ${what} leaf ${toHex(h)}`);
    let d;
    try {
      d = decodeLeaf(x);
    } catch (e) {
      throw new CertError(`${what} leaf: ${e.message}`);
    }
    if (d.family !== this.fam) throw new CertError(`${what} leaf of another family`);
    c = d.codes;
    if (this.codes.size > 256) this.codes.clear();
    this.codes.set(k, c);
    return c;
  }

  topLevel(top, n, what) {
    if (n === 0) return 0;
    if (this.src.node(top)) return this.node(top, what).level;
    if (this.src.leaf(top)) return 0;
    throw new CertError(`missing ${what} top ${toHex(top)}`);
  }

  count(k) {
    this.compared += k;
    if (this.max !== null && this.compared > this.max) throw new CertError(`certificate needs more than ${this.max} symbols compared`);
  }

  /**
   * One step of work. Work is not bounded by the certificate's size: in a run of identical items
   * two segmentations out of step never meet again, and the walk matches the run item by item
   * (THEORY Prop 8.1), so a small certificate can stand for an astronomical number of matches. The
   * caller's budget bounds it (SPEC §9.1); steps are counted exactly where the reference counts them.
   */
  step() {
    this.steps++;
    if (this.maxSteps !== null && this.steps > this.maxSteps) throw new CertError(`certificate needs more than ${this.maxSteps} walk steps`);
  }

  /** The input list of [a, b) of t: maximal subtrees inside the range, and codes of the leaves that straddle a or b. */
  frontier(t, a, b, out) {
    const tl = this.topLevel(t.top, t.n, "input");
    if (tl === 0) {
      if (a === 0 && b === t.n) {
        out.push({ k: "i", h: t.top, span: t.n, level: 0, rm: true });
      } else {
        const codes = this.leaf(t.top, "input");
        if (codes.length !== t.n) throw new CertError("input leaf length");
        this.count(b - a);
        out.push({ k: "c", c: codes.subarray(a, b) });
      }
      return;
    }
    this.range(t, t.top, tl, 0, t.n, a, b, out);
  }

  range(t, h, level, start, span, a, b, out) {
    const end = start + span;
    if (end <= a || start >= b) return;
    if (a <= start && end <= b) {
      out.push({ k: "i", h, span, level, rm: end === t.n });
      return;
    }
    if (level === 0) {
      const codes = this.leaf(h, "input");
      if (codes.length !== span) throw new CertError("input leaf length");
      const lo = Math.max(a, start) - start, hi = Math.min(b, end) - start;
      this.count(hi - lo);
      out.push({ k: "c", c: codes.subarray(lo, hi) });
      return;
    }
    this.step();                                       // a node partly inside the range, before it is read
    const nd = this.node(h, "input");
    if (nd.level !== level || sumLens(nd.children) !== span) throw new CertError("input node does not fit its parent");
    this.expandedIn++;
    let s = start;
    for (const c of nd.children) {
      this.range(t, c.hash, level - 1, s, c.len, a, b, out);
      s += c.len;
    }
  }

  /** Step 2: an input item of a higher level is replaced by its children (the last inherits rm). */
  expandIn(inp) {
    const it = inp.pop();
    const nd = this.node(it.h, "input");
    if (nd.level !== it.level || sumLens(nd.children) !== it.span) throw new CertError("input node does not fit its parent");
    this.expandedIn++;
    const last = nd.children.length - 1;
    for (let j = last; j >= 0; j--) {
      const c = nd.children[j];
      inp.push({ k: "i", h: c.hash, span: c.len, level: it.level - 1, rm: it.rm && j === last });
    }
  }

  /** Step 3: an output node is checked (level, lengths, grouping rule for its role) and replaced by its children. */
  expandOut(out, n) {
    const it = out.pop();
    const nd = this.node(it.h, "output");
    if (nd.level !== it.level) throw new CertError("output node at the wrong level");
    if (sumLens(nd.children) !== it.span) throw new CertError("output node lengths do not add up");
    if (!nodeIsValid(nd.children.map((c) => c.hash), it.end === n)) throw new CertError("output node breaks the grouping rule");
    this.expandedOut++;
    let e = it.end;
    for (let j = nd.children.length - 1; j >= 0; j--) {
      const c = nd.children[j];
      out.push({ k: "o", h: c.hash, span: c.len, level: it.level - 1, end: e });
      e -= c.len;
    }
  }

  /** Step 4: an output leaf is decoded and checked (cut rule for its role, length) and replaced by its codes. */
  openOutLeaf(out, n) {
    const it = out.pop();
    const last = it.end === n;
    const key = hkey(it.h) + (last ? "+" : "-");
    let codes = this.valid.get(key);
    if (!codes) {
      codes = this.leaf(it.h, "output");
      if (!leafIsValid(codes, this.fam, last)) throw new CertError("output leaf breaks the cut rule");
      this.valid.set(key, codes);
    }
    if (codes.length !== it.span) throw new CertError("output leaf length");
    this.expandedOut++;
    this.count(it.span);
    out.push({ k: "c", c: codes });
  }

  /** The procedure of §9.1 over the output tree and the input list (a stack, head last). */
  run(outTree, inp) {
    const n = outTree.n;
    if (n === 0) {
      if (!equalBytes(outTree.top, leafHash(encodeLeaf(this.fam, EMPTY)))) throw new CertError("an empty output must be the empty leaf");
      if (contributes(inp)) throw new CertError("output is shorter than the pieces");
      return;
    }
    const tl = this.topLevel(outTree.top, n, "output");
    const out = [];
    if (tl === 0) {
      out.push({ k: "o", h: outTree.top, span: n, level: 0, end: n });
    } else {
      if (this.node(outTree.top, "output").children.length < 2) throw new CertError("output top has fewer than two children");
      out.push({ k: "o", h: outTree.top, span: n, level: tl, end: n });
      this.expandOut(out, n);
    }
    while (out.length) {
      if (!inp.length) throw new CertError("output is longer than the pieces");
      this.step();                                     // one per iteration, before the heads are compared
      const o = out[out.length - 1], i = inp[inp.length - 1];
      if (o.k === "o") {
        if (i.k === "i" && i.span === o.span && i.level === o.level && equalBytes(i.h, o.h) && (!i.rm || o.end === n)) {
          out.pop();                                   // step 1: the same subtree, in a role it was checked for
          inp.pop();
          this.matched++;
        } else if (i.k === "i" && i.level > o.level) {
          this.expandIn(inp);                          // step 2
        } else if (o.level > 0) {
          this.expandOut(out, n);                      // step 3
        } else {
          this.openOutLeaf(out, n);                    // step 4
        }
        continue;
      }
      if (i.k === "i") {                               // step 2, against codes (level -1)
        if (i.level > 0) {
          this.expandIn(inp);
        } else {
          inp.pop();
          const codes = this.leaf(i.h, "input");
          if (codes.length !== i.span) throw new CertError("input leaf length");
          this.count(i.span);
          inp.push({ k: "c", c: codes });
        }
        continue;
      }
      const oc = o.c, ic = i.c;                        // step 5: both are codes
      const k = Math.min(oc.length, ic.length);
      for (let j = 0; j < k; j++) if (oc[j] !== ic[j]) throw new CertError("output content differs from the pieces");
      out.pop();
      inp.pop();
      if (oc.length > k) out.push({ k: "c", c: oc.subarray(k) });
      if (ic.length > k) inp.push({ k: "c", c: ic.subarray(k) });
    }
    if (contributes(inp)) throw new CertError("output is shorter than the pieces");
  }
}

/** Whether tokens left on the input list hold any symbol (items of length 0 hold none). */
const contributes = (inp) => inp.some((t) => (t.k === "i" ? t.span : t.c.length) > 0);

/** The input list of the pieces (a stack, head last); pieces are { tree, start, end } or { codes }. */
function inputList(walk, pieces) {
  const toks = [];
  for (const pc of pieces) {
    if (pc.codes) {
      if (pc.codes.length) toks.push({ k: "c", c: pc.codes });
      continue;
    }
    if (!(pc.start >= 0 && pc.start <= pc.end && pc.end <= pc.tree.n)) throw new CertError("piece outside its input");
    if (pc.end > pc.start) walk.frontier(pc.tree, pc.start, pc.end, toks);
  }
  return toks.reverse();
}

// ------------------------------------------------------------------------------- certificates
function listField(obj, key, required = false) {
  const v = obj[key];
  if (v === undefined && !required) return [];
  if (!Array.isArray(v)) throw new CertError(`${key} must be a list`);
  return v;
}

const isPlainObject = (x) => !!x && typeof x === "object" && !Array.isArray(x) && !(x instanceof Uint8Array);

/** A certificate's header, pieces and objects, with the checks of the reference's _parse, in its order. */
function parseCertificate(cert) {
  if (!isPlainObject(cert) || cert.gsq !== 3 || cert.kind !== "splice") throw new CertError("not a gl1-seq splice certificate");
  let prof;
  try {
    prof = getProfile(uintOf(cert.profile, "profile"));
  } catch (e) {
    throw new CertError("bad profile: " + e.message);
  }
  for (const key of ["inputs", "pieces", "nodes", "leaves"]) listField(cert, key);
  const header = (d, what) => {
    if (!isPlainObject(d)) throw new CertError(`malformed certificate: a ${what} header is an object`);
    if (!("n" in d) || !("top" in d)) throw new CertError(`malformed certificate: KeyError ${pyRepr("n" in d ? "top" : "n")}`);
    const n = uintOf(d.n, `${what} length`);
    const top = hexBytes(d.top, `${what} top`);
    if (top.length !== 32) throw new CertError(`bad ${what} header`);
    const t = new Tree(prof.id, n, top);
    if ("id" in d && !equalBytes(hexBytes(d.id, `${what} id`), t.id)) throw new CertError(`${what} header does not hash to its id`);
    return t;
  };
  const emptyTop = leafHash(encodeLeaf(prof.family, EMPTY));
  const inputs = listField(cert, "inputs").map((d) => {
    const t = header(d, "input");
    // the canonical tree of the empty sequence is the empty leaf: any other top is a second id for it (SPEC §4)
    if (t.n === 0 && !equalBytes(t.top, emptyTop)) throw new CertError("an empty input's top must be the empty leaf");
    return t;
  });
  const pieces = [];
  for (const d of listField(cert, "pieces")) {
    if (isPlainObject(d) && "letters" in d) {
      pieces.push({ codes: letterCodes(d.letters, prof, CertError) });
    } else {
      const k = uintOf(isPlainObject(d) ? d.input : undefined, "piece input");
      if (k >= inputs.length) throw new CertError("piece names a missing input");
      pieces.push({ tree: inputs[k], start: uintOf(d.start, "piece start"), end: uintOf(d.end, "piece end"), input: k });
    }
  }
  if (!("output" in cert)) throw new CertError("malformed certificate: KeyError 'output'");
  const out = header(cert.output, "output");
  const nodes = listField(cert, "nodes").map((x) => hexBytes(x, "node"));
  const leaves = listField(cert, "leaves").map((x) => hexBytes(x, "leaf"));
  // no valid object is empty (and the binary form could not carry one), nor larger than the
  // largest valid node or leaf (which the binary decoder refuses)
  if (nodes.some((x) => !x.length) || leaves.some((x) => !x.length)) throw new CertError("objects are never empty");
  if (nodes.some((x) => x.length > MAX_NODE_BYTES) || leaves.some((x) => x.length > MAX_LEAF_BYTES)) {
    throw new CertError("object larger than any valid object");
  }
  return { profile: prof.id, inputs, pieces, out, nodes, leaves };
}

/** A work bound from the caller's options: null (no bound) or a non-negative integer. */
function maxOpt(opts, key) {
  const v = opts && opts[key];
  if (v === undefined || v === null) return null;
  const x = toSafeInt(v, key);
  if (x < 0) throw new CertError(`${key} must not be negative`);
  return x;
}

/** { maxSymbols, maxSteps } from the caller's options. */
const boundsOf = (opts) => ({ maxSymbols: maxOpt(opts, "maxSymbols"), maxSteps: maxOpt(opts, "maxSteps") });

/** Coordinate-map segments of parsed pieces: [output start, output end, input index | null, input start]. */
function segmentsOf(pieces) {
  const segs = [];
  let o = 0;
  for (const pc of pieces) {
    const ln = pieceLength(pc);
    if (ln) segs.push(pc.codes ? [o, o + ln, null, 0] : [o, o + ln, pc.input, pc.start]);
    o += ln;
  }
  return segs;
}

/** The procedure of §9.1 on a certificate (JSON or bytes): { summary, segments }; throws a CertError. */
function verifyMap(cert, bounds) {
  if (cert instanceof Uint8Array) cert = decodeSplice(cert, bounds.maxSymbols);     // decoding counts as work, as in the reference's service
  const c = parseCertificate(cert);
  const walk = new Walk(new CertSource(c.nodes, c.leaves), c.profile, bounds.maxSymbols, bounds.maxSteps);
  walk.run(c.out, inputList(walk, c.pieces));
  let bytes = 0;
  for (const x of c.nodes) bytes += x.length;
  for (const x of c.leaves) bytes += x.length;
  const summary = {
    output: toHex(c.out.id), n: c.out.n, inputs: c.inputs.map((t) => toHex(t.id)), pieces: c.pieces.length,
    nodes: c.nodes.length, leaves: c.leaves.length, bytes, symbols_compared: walk.compared,
    matched_subtrees: walk.matched, expanded_output: walk.expandedOut, expanded_input: walk.expandedIn, steps: walk.steps,
  };
  return { summary, segments: segmentsOf(c.pieces) };
}

/**
 * Verifies a splice certificate (its JSON form, or its binary form as bytes) with the procedure
 * of SPEC §9.1. Returns a summary { output, n, inputs, pieces, nodes, leaves, bytes,
 * symbols_compared, matched_subtrees, expanded_output, expanded_input, steps } (the keys of the
 * reference's verify_certificate); throws a CertError for any certificate it refuses. Accepted
 * means: the output's content is the concatenation of the pieces, and when the inputs are
 * canonical trees, the output is the canonical tree of it.
 *
 * Work is bounded by the caller, not by the certificate's size (SPEC §9.1 "Work bounds"):
 * `opts.maxSymbols` bounds the symbols decoded and compared and `opts.maxSteps` the steps of the
 * walk (its iterations plus the input nodes opened for the frontier, counted as the reference
 * counts them). A verifier of untrusted certificates sets both: services use 4,000,000 steps and
 * 50,000,000 symbols. Without them the work is unbounded, as in the reference's library. Bytes of a
 * compact certificate (kind 0x03) are decoded with `maxSymbols` as the bound on the bytes they decode
 * to, as the reference's service does: decoding counts as work.
 */
export function verifyCertificate(cert, opts = {}) {
  return verdict(() => verifyMap(cert, boundsOf(opts)).summary, CertError);
}

/**
 * Verifies a splice certificate (JSON or bytes), or a certified receipt whose proof is a
 * certificate, and returns { summary, segments }: the coordinate map the certificate proves
 * (SPEC §9.1, THEORY Cor 6.2), one segment [output start, output end, input, input start] per
 * non-empty piece in output order, input null (and input start 0) for a literal piece. Output
 * symbols [o0, o1) of a segment equal input symbols [s, s + o1 - o0) of input `input` (an index
 * into summary.inputs). Only these positive statements are proven: an input range no piece copies,
 * or a literal piece, says how the piece table describes the output, not that the symbols are
 * absent from it or new. Throws a CertError if the certificate or receipt is refused; takes the
 * bounds of verifyCertificate.
 */
export function coordinateMap(cert, opts = {}) {
  return verdict(() => {
    const bounds = boundsOf(opts);
    if (isPlainObject(cert) && cert.kind === "certified_receipt") {
      const r = verifyReceipt(cert, bounds);
      if (!r.segments) throw new CertError("a receipt certified by recomputation has no coordinate map");
      return r;
    }
    return verifyMap(cert, bounds);
  }, CertError);
}

/** Intervals [start, end) with start <= end, integers by the u64 rule (the reference's _check_intervals). */
function checkIntervals(intervals) {
  if (!Array.isArray(intervals)) throw new CertError("intervals are a list of [start, end) pairs");
  return intervals.map((iv) => {
    if (!Array.isArray(iv) || iv.length !== 2) throw new CertError("intervals are [start, end) pairs");
    const a = uintOf(iv[0], "interval start"), b = uintOf(iv[1], "interval end");
    if (a > b) throw new CertError("intervals are [start, end) with start <= end");
    return [a, b];
  });
}

function bisectRight(a, x) {
  let lo = 0, hi = a.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (x < a[mid]) hi = mid;
    else lo = mid + 1;
  }
  return lo;
}

const byPairs = (p, q) => p[0] - q[0] || p[1] - q[1] || (p[2] ?? 0) - (q[2] ?? 0);

/**
 * Images in the output of intervals [a, b) of input `input`, through coordinate-map segments: one
 * list per interval, in output order (several images when the input range was copied more than
 * once, none when no piece copies it). Strict: only whole images, an interval inside one copied
 * piece; loose: every copied part, clipped. An empty interval [a, a) has, strictly, an empty image
 * at every copied piece whose input range contains a (its end included), and none loosely; as the
 * reference's lift. An image is proven; no image is not a proof that the symbols are absent from
 * the output (they may be restated by a literal piece, or occur elsewhere).
 */
export function lift(segments, intervals, input = 0, strict = true) {
  return verdict(() => {
    const own = [];
    for (const [o0, o1, k, s] of segments) if (k === input) own.push([s, s + (o1 - o0), o0]);
    own.sort(byPairs);
    const starts = own.map((x) => x[0]);
    const reach = [];                      // the furthest input end so far
    let m = -Infinity;
    for (const x of own) reach.push((m = Math.max(m, x[1])));
    return checkIntervals(intervals).map(([a, b]) => {
      const imgs = [];
      for (let j = bisectRight(starts, strict ? a : Math.max(a, b - 1)) - 1; j >= 0 && reach[j] > a - (a === b ? 1 : 0); j--) {
        const [s, e, o0] = own[j];
        if (strict) {
          if (s <= a && b <= e && (a < b || s < e)) imgs.push([o0 + a - s, o0 + b - s]);
        } else {
          const x = Math.max(a, s), y = Math.min(b, e);
          if (x < y) imgs.push([o0 + x - s, o0 + y - s]);
        }
      }
      return imgs.sort(byPairs);
    });
  }, CertError);
}

/**
 * Where the output symbols of each interval [a, b) come from, through coordinate-map segments:
 * [output start, output end, input, input start] for copied parts and [output start, output end,
 * null, 0] for literal ones, in output order; as the reference's origin.
 */
export function origin(segments, intervals) {
  return verdict(() => {
    const starts = segments.map((x) => x[0]);
    return checkIntervals(intervals).map(([a, b]) => {
      const parts = [];
      for (let j = Math.max(0, bisectRight(starts, a) - 1); j < segments.length && segments[j][0] < b; j++) {
        const [o0, o1, k, s] = segments[j];
        const x = Math.max(a, o0), y = Math.min(b, o1);
        if (x < y) parts.push([x, y, k, k !== null && k !== undefined ? s + x - o0 : 0]);
      }
      return parts;
    });
  }, CertError);
}

// ------------------------------------------------------------------------------- chain files
/** Python's str.isspace, one character at a time (not \s: U+001C-U+001F and U+0085 are whitespace to it, U+FEFF is not). */
const PY_SPACE = new Set([0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x1c, 0x1d, 0x1e, 0x1f, 0x20, 0x85, 0xa0, 0x1680, 0x2000, 0x2001,
  0x2002, 0x2003, 0x2004, 0x2005, 0x2006, 0x2007, 0x2008, 0x2009, 0x200a, 0x2028, 0x2029, 0x202f, 0x205f, 0x3000]);
const hasPySpace = (s) => {
  for (let i = 0; i < s.length; i++) if (PY_SPACE.has(s.charCodeAt(i))) return true;
  return false;
};

/**
 * The coordinate map of a verified certificate as a UCSC chain file, as the reference's chain_file
 * writes it, so that liftOver, CrossMap and other chain consumers lift through it unchanged (target:
 * an input, the assembly lifted from; query: the output). Every block is a copied piece, which the
 * certificate proves holds the same symbols; pieces adjacent on both sides make one block; a chain is
 * a maximal run of one input's blocks that advances on both sides, so a duplicated or moved range
 * gives a chain of its own; chain ids count from 1 across the inputs, and a chain's score is the total
 * size of its blocks. Literal pieces and input ranges no piece copies are gaps, statements about the
 * piece table and not about the sequences. `segments` are coordinateMap's; `inputNames` default to
 * input0, input1, ...; names are non-empty and hold no whitespace (Python's); each of `comments`
 * becomes a "#" line at the top. Throws a CertError.
 */
export function chainFile(segments, inputSizes, outputSize, inputNames = null, outputName = "output", comments = []) {
  return verdict(() => {
    const sizes = Array.from(inputSizes);
    const names = inputNames === null || inputNames === undefined ? sizes.map((_, k) => `input${k}`) : Array.from(inputNames);
    if (names.length !== sizes.length) throw new CertError("one name per input");
    for (const nm of [...names, outputName]) {
      if (typeof nm !== "string" || !nm || hasPySpace(nm)) throw new CertError("chain names are non-empty and contain no whitespace");
    }
    const out = Array.from(comments, (c) => {
      if (typeof c !== "string") throw new CertError("chain comments are text");
      return "#" + c;
    });
    let cid = 0;
    sizes.forEach((tsize, k) => {
      const blocks = [];                                   // [input start, output start, length]
      for (const [o0, o1, kk, s] of segments) {
        if (kk === k && o1 > o0) {
          const last = blocks[blocks.length - 1];
          if (last && last[0] + last[2] === s && last[1] + last[2] === o0) last[2] += o1 - o0;   // adjacent on both sides: one block
          else blocks.push([s, o0, o1 - o0]);
        }
      }
      let run = [];
      for (const blk of [...blocks, null]) {
        const end = run[run.length - 1];
        if (blk !== null && run.length && blk[0] >= end[0] + end[2] && blk[1] >= end[1] + end[2]) {
          run.push(blk);                                   // advances on both sides: the same chain
          continue;
        }
        if (run.length) {
          cid++;
          let score = 0;
          for (const b of run) score += b[2];
          out.push(`chain ${score} ${names[k]} ${tsize} + ${run[0][0]} ${end[0] + end[2]} ${outputName} ${outputSize} + ${run[0][1]} ${end[1] + end[2]} ${cid}`);
          for (let j = 0; j + 1 < run.length; j++) {
            const a = run[j], b = run[j + 1];
            out.push(`${a[2]}\t${b[0] - a[0] - a[2]}\t${b[1] - a[1] - a[2]}`);
          }
          out.push(String(end[2]), "");
        }
        run = blk !== null ? [blk] : [];
      }
    });
    return out.join("\n") + (out.length && out[out.length - 1] !== "" ? "\n" : "");
  }, CertError);
}

const CHAIN_NOTE = "gl1-seq certified chain: every block is a copied piece of a verified splice certificate between these sequence ids";

/**
 * The chain file the reference's service writes for a certificate (JSON, bytes or "0x" hex) or a
 * certified receipt (api.verify_certificate with chain=True): verified first, then chainFile of its
 * coordinate map with the service's comment lines ("gl1-seq certified chain: ...", "output <name>
 * <output id>", and "input <name> <id>" for each input, ids recomputed from the profile, n and top).
 * `opts.names` (one per input, then the output's) defaults to input0, input1, ..., output. Returns
 * { kind, summary, segments, chain }; throws a CertError with the reference's message (a history has
 * no chain file, nor has a receipt certified by recomputation). Takes the bounds of
 * verifyCertificate; bytes are decoded under maxSymbols, as the service decodes them.
 */
export function certifiedChain(cert, opts = {}) {
  return verdict(() => {
    const bounds = boundsOf(opts);
    if (typeof cert === "string") {
      const t = cert.startsWith("0x") ? cert.slice(2) : cert;     // the reference's _hx
      if (t.length % 2 || !/^[0-9a-fA-F]*$/.test(t)) throw new CertError("malformed hex string");
      cert = decodeBinary(fromHex(t), { maxBytes: bounds.maxSymbols });
    } else if (cert instanceof Uint8Array) {
      cert = decodeBinary(cert, { maxBytes: bounds.maxSymbols });
    }
    if (!isPlainObject(cert)) throw new CertError("not a gl1-seq certificate, receipt or history");
    const kind = cert.kind;
    if (kind === "history") throw new CertError("origin and chain files come from the certificate of one change, not a history");
    let map, c = cert;
    if (kind === "certified_receipt") {
      map = verifyReceipt(cert, bounds);
      c = cert.certificate;
      if (c === undefined || c === null || !map.segments) throw new CertError("a receipt certified by recomputation has no coordinate map");
    } else {
      map = verifyMap(cert, bounds);
    }
    const p = parseCertificate(c);
    const sizes = p.inputs.map((t) => t.n);
    const given = opts.names;                                       // as the service reads it: an empty list means the defaults
    const named = !(given === undefined || given === null || given === false || given === 0 || given === "" || (Array.isArray(given) && !given.length));
    const names = named ? Array.from(given) : [...sizes.map((_, k) => `input${k}`), "output"];
    if (names.length !== sizes.length + 1) throw new CertError("names: one per input, then the output's");
    const outName = names[names.length - 1];
    const comments = [CHAIN_NOTE, `output ${String(outName)} ${map.summary.output ?? ""}`,
      ...p.inputs.map((t, k) => `input ${String(names[k])} ${toHex(t.id)}`)];
    const chain = chainFile(map.segments, sizes, p.out.n, names.slice(0, -1), outName, comments);
    return { kind: kind || "splice", summary: map.summary, segments: map.segments, chain };
  }, CertError);
}

/** Bytes of the objects a certificate carries (its binary payload without framing). */
export function certificateSize(cert) {
  let s = 0;
  for (const x of cert.nodes || []) s += (x.length - 2) / 2;
  for (const x of cert.leaves || []) s += (x.length - 2) / 2;
  return s;
}

/** Internal pieces from public ones: trees deduplicated by (profile, n, top), literals as codes. */
function piecesOf(pieces, profile) {
  const trees = new Map();
  return pieces.map((pc) => {
    if (isLiteral(pc)) return { codes: "codes" in pc ? bytesArg(pc.codes, "codes") : normalize(pc.letters, profile).codes };
    let t = asTree(pc.tree, "piece tree");
    if (trees.has(t.key)) t = trees.get(t.key);
    else trees.set(t.key, t);
    return { tree: t, start: toSafeInt(pc.start, "start"), end: toSafeInt(pc.end, "end") };
  });
}

/**
 * The certificate walk with access to objects. `listed` trees come first in the inputs, in their
 * order, whether a piece uses them or not (a receipt's inputs, when a delta replaces the whole
 * base); trees the pieces use are added after them. The top of every input a piece uses is
 * opened where the first such piece stands, as the reference opens it.
 */
function certifyWith(getObject, pieces, out, newObjects, listed = []) {
  const src = new StoreSource(getObject, newObjects);
  const walk = new Walk(src, out.profile);
  const inputs = [], index = new Map(), opened = new Set();
  for (const t of listed) {
    if (index.has(t.key)) continue;
    if (t.profile !== out.profile) throw new CertError("inputs of another profile");
    index.set(t.key, inputs.length);
    inputs.push(t);
  }
  for (const pc of pieces) {
    if (pc.codes || opened.has(pc.tree.key)) continue;
    if (!index.has(pc.tree.key)) {
      if (pc.tree.profile !== out.profile) throw new CertError("pieces of another profile");
      index.set(pc.tree.key, inputs.length);
      inputs.push(pc.tree);
    }
    opened.add(pc.tree.key);
    walk.topLevel(pc.tree.top, pc.tree.n, "input");    // every used input top is carried
  }
  walk.run(out, inputList(walk, pieces));
  return {
    gsq: 3, kind: "splice", profile: out.profile,
    inputs: inputs.map((t) => ({ id: toHex(t.id), n: t.n, top: toHex(t.top) })),
    pieces: pieces.map((pc) => (pc.codes ? { letters: render(pc.codes, out.profile) }
      : { input: index.get(pc.tree.key), start: pc.start, end: pc.end })),
    output: { id: toHex(out.id), n: out.n, top: toHex(out.top) },
    nodes: [...src.usedNodes.values()].map(toHex),
    leaves: [...src.usedLeaves.values()].map(toHex),
  };
}

/**
 * The splice certificate that `output` is the concatenation of `pieces` (SPEC §9.1), as the
 * reference's certify writes it: the objects the verification procedure opens, in the order it
 * opens them. `getObject` reads the stored objects (the inputs', and the output's unless
 * `newObjects` has them): a function (hash) -> bytes | null, or a Map keyed by hkey(hash).
 * `output` is { profile, n, top } or a SeqTree; when `newObjects` is omitted, a SeqTree's own
 * objects are used. Pieces are { tree, start, end } and { codes } (editPieces makes them).
 * `inputs` (trees, optional) are listed first in the certificate's inputs, in this order, even if
 * no piece uses them; trees the pieces use follow. Throws a CertError if the statement is false or
 * an object is missing.
 */
export function certify(getObject, pieces, output, newObjects, inputs) {
  return verdict(() => {
    const out = asTree(output, "output");
    const extra = newObjects !== undefined && newObjects !== null ? newObjects : output && output.objects instanceof Map ? output.objects : null;
    const listed = inputs === undefined || inputs === null ? [] : inputs.map((t) => asTree(t, "input"));
    return certifyWith(getObject, piecesOf(pieces, out.profile), out, extra, listed);
  }, CertError);
}

// ------------------------------------------------------------------------------- certified receipts
/** The piece table of an APPLY: base ranges between the edits, each insertion as a literal or a whole input. */
function deltaPieces(base, records, refs) {
  const fam = getProfile(base.profile).family;
  const n = BigInt(base.n);
  const out = [];
  let last = 0n, shift = 0n, prevEnd = -1n;
  for (const r0 of records) {
    const r = bytesArg(r0, "delta record");
    if (r.length < 8) throw new CertError("short delta record");
    let dl, z, i;
    try {
      [dl, i] = readUvarint(r, 5);
      [z, i] = readUvarint(r, i);
    } catch (e) {
      throw new CertError("delta record: " + e.message);
    }
    let pos = BigInt(r[0]) * 4294967296n + BigInt(readU32(r, 1));
    let sb = unzigzag(z);
    let ins, nIns;
    if (i < r.length && r[i] === TAG_REF) {
      const body = r.subarray(i + 1);
      const t = body.length === 32 ? refs.get(hexOf(body)) : undefined;
      if (!t) throw new CertError("by-reference insertion of a sequence the bundle does not carry");
      if (t.profile !== base.profile || t.n <= 4000) throw new CertError("by-reference insertion of another profile or too short");
      ins = { tree: t, start: 0, end: t.n };
      nIns = BigInt(t.n);
    } else {
      let d;
      try {
        d = decodeRecord(r, { family: fam });
      } catch (e) {
        throw new CertError("delta record: " + e.message);
      }
      pos = BigInt(d.pos);
      dl = BigInt(d.del);
      sb = BigInt(d.shift);
      ins = { codes: d.ins };
      nIns = BigInt(d.ins.length);
    }
    if (sb !== shift) throw new CertError("delta records: inconsistent shift_before");
    if (pos <= prevEnd || (dl === 0n && nIns === 0n) || pos + dl > n) throw new CertError("delta records are not a canonical script of the base");
    if (pos > last) out.push({ tree: base, start: Number(last), end: Number(pos) });
    if (nIns) out.push(ins);
    last = prevEnd = pos + dl;
    shift += nIns - dl;
  }
  if (last < n) out.push({ tree: base, start: Number(last), end: base.n });
  return out;
}

function receiptPiecesOf(op, inputs, params, records, refs) {
  if (op === OP_SLICE) {
    if (params.length !== 16 || inputs.length !== 1) throw new CertError("slice takes one input and 16 parameter bytes");
    const s = readU64Big(params, 0), e = readU64Big(params, 8);
    if (!(s <= e && e <= BigInt(inputs[0].n))) throw new CertError("slice out of range");
    return [{ tree: inputs[0], start: Number(s), end: Number(e) }];
  }
  if (op === OP_CONCAT) {
    if (params.length || !inputs.length || new Set(inputs.map((t) => t.profile)).size !== 1) {
      throw new CertError("concat takes one or more inputs of one profile and no parameters");
    }
    return inputs.map((t) => ({ tree: t, start: 0, end: t.n }));
  }
  if (op === OP_APPLY) {
    if (params.length !== 32 || inputs.length !== 1) throw new CertError("apply takes one input and a delta id");
    let id = null;
    if (records) {
      try {
        id = buildRtree(KIND_DELTA, records).id;
      } catch (e) {
        throw new CertError("the delta records do not hash to the delta id: " + e.message);
      }
    }
    if (!id || !equalBytes(id, params)) throw new CertError("the delta records do not hash to the delta id");
    return deltaPieces(inputs[0], records, refs);
  }
  throw new CertError("only slice, concat and apply have piece tables");
}

/** A Map from hexOf(id) to tree, from a Map (values are trees) or a list of trees. */
function refMap(refs) {
  const m = new Map();
  if (refs === undefined || refs === null) return m;
  const list = refs instanceof Map ? [...refs.values()] : refs;
  for (const x of list) {
    const t = asTree(x, "inserted sequence");
    m.set(hexOf(t.id), t);
  }
  return m;
}

/**
 * The piece table of a SLICE, CONCAT or APPLY derivation (SPEC §9.1), as { tree, start, end } and
 * { codes } pieces. For APPLY, `deltaRecords` must rebuild the DELTA record tree whose id is
 * `params`; `refs` (trees, or a Map of them) are the sequences its by-reference records insert.
 */
export function receiptPieces(op, inputs, params, deltaRecords = null, refs = null) {
  return verdict(() => receiptPiecesOf(opCode(op), inputs.map((x) => asTree(x, "input")), hexBytes(params, "params"),
    deltaRecords === null || deltaRecords === undefined ? null : deltaRecords.map((r) => hexBytes(r, "delta record")), refMap(refs)), CertError);
}

/** Pieces with empty ones dropped and adjacent literals joined (one canonical form, as the reference's _norm). */
function normPieces(pieces) {
  const out = [];
  for (const pc of pieces) {
    const len = pieceLength(pc);
    if (len < 0) throw new CertError("piece outside its input");
    if (!len) continue;
    const prev = out[out.length - 1];
    if (pc.codes && prev && prev.codes) out[out.length - 1] = { codes: concatBytes(prev.codes, pc.codes) };
    else out.push(pc);
  }
  return out;
}

function samePieces(a, b) {
  if (a.length !== b.length) return false;
  for (let j = 0; j < a.length; j++) {
    const x = a[j], y = b[j];
    if (!!x.codes !== !!y.codes) return false;
    if (x.codes ? !equalBytes(x.codes, y.codes)
      : x.tree.key !== y.tree.key || x.start !== y.start || x.end !== y.end) return false;
  }
  return true;
}

const OPS_BY_NAME = Object.freeze({ slice: 1, concat: 2, revcomp: 3, translate: 4, apply: 5, convert: 6 });

/**
 * Verifies a certified receipt (SPEC §9.1), in either form: a splice certificate whose pieces are
 * the op's piece table (SLICE, CONCAT, APPLY with its delta records), or whole range proofs of
 * the inputs from which the op and the output id are recomputed (any op but APPLY). In both, the
 * receipt id must be K(0x05 | op | n | inputs | K(params) | output id). The certificate's inputs
 * must be exactly the receipt's inputs and the sequences the APPLY delta inserts by reference; the
 * bundle may carry, in `input_certificates` ({ "0x<id>": certificate }), a certificate that builds
 * such a sequence from its letters alone. Returns the certificate's summary (or { output, n,
 * recomputed_symbols }) with { receipt, op, assumes_canonical, certified_inputs }:
 * `assumes_canonical` lists what the statement rests on, the receipt's inputs (without repeats, in
 * order) and then every by-reference sequence without an input certificate (sorted by id), and
 * `certified_inputs` the by-reference sequences certified from letters (sorted). Accepted means:
 * the output is the canonical tree of op(inputs) whenever every sequence of `assumes_canonical` is
 * a canonical tree. Throws a CertError otherwise. Takes the bounds of verifyCertificate (for
 * recomputation, maxSymbols bounds each proof's range).
 */
export function verifyReceiptBundle(bundle, opts = {}) {
  return verdict(() => verifyReceipt(bundle, boundsOf(opts)).summary, CertError);
}

/** The checks of verifyReceiptBundle: { summary, segments } (segments null for recomputation). */
function verifyReceipt(bundle, bounds) {
  if (!isPlainObject(bundle) || bundle.gsq !== 3 || bundle.kind !== "certified_receipt") throw new CertError("not a certified receipt");
  const op = typeof bundle.op === "string" && Object.prototype.hasOwnProperty.call(OPS_BY_NAME, bundle.op) ? OPS_BY_NAME[bundle.op] : 0;
  if (!op) throw new CertError("unknown op");
  const inIds = listField(bundle, "inputs").map((x) => hexBytes(x, "input id"));
  const params = hexBytes(bundle.params === undefined ? "0x" : bundle.params, "params");
  const assumed = [...new Set(inIds.map(toHex))];
  const certifiedInputs = [];
  let summary, outId, segments = null;
  if ("certificate" in bundle) {
    const cert = bundle.certificate;
    const c = parseCertificate(cert);
    const byId = new Map();
    for (const t of c.inputs) byId.set(hexOf(t.id), t);
    const inputs = inIds.map((x) => {
      const t = byId.get(hexOf(x));
      if (!t) throw new CertError("the certificate does not cover the receipt's inputs");
      return t;
    });
    const records = "delta_records" in bundle ? listField(bundle, "delta_records").map((x) => hexBytes(x, "delta record")) : null;
    const want = receiptPiecesOf(op, inputs, params, records, byId);
    if (!samePieces(normPieces(want), normPieces(c.pieces))) throw new CertError("the certificate's pieces are not the op's");
    // every input of the certificate is a receipt input or a sequence the delta inserts by reference
    const inSet = new Set(inIds.map(hexOf));
    const byRef = new Set();
    for (const pc of want) if (!pc.codes && !inSet.has(hexOf(pc.tree.id))) byRef.add(hexOf(pc.tree.id));
    const uses = new Set([...inSet, ...byRef]);
    if (byId.size !== uses.size || [...byId.keys()].some((x) => !uses.has(x))) throw new CertError("the certificate has inputs the derivation does not use");
    const ic = bundle.input_certificates === undefined ? {} : bundle.input_certificates;
    if (!isPlainObject(ic)) throw new CertError("input_certificates must map sequence ids to certificates");
    const known = new Map();
    for (const [key, v] of Object.entries(ic)) known.set(hexOf(hexBytes(key, "input certificate key")), v);
    if ([...known.keys()].some((x) => !byRef.has(x))) throw new CertError("input_certificates for a sequence the delta does not insert by reference");
    for (const rid of [...byRef].sort()) {                       // equal-length lowercase hex: the order of the ids' bytes
      if (known.has(rid)) {
        const si = verifyMap(known.get(rid), bounds).summary;
        if (si.output !== "0x" + rid || si.inputs.length) throw new CertError("an input certificate must build its sequence from letters alone");
        certifiedInputs.push("0x" + rid);
      } else {
        assumed.push("0x" + rid);
      }
    }
    ({ summary, segments } = verifyMap(cert, bounds));
    outId = c.out.id;
  } else if ("recompute" in bundle) {
    if (op === OP_APPLY) throw new CertError("APPLY is certified by its piece table, not by recomputation");
    const rc = bundle.recompute;
    if (!isPlainObject(rc)) throw new CertError("malformed certified receipt: the recompute section is an object");
    const proofs = listField(rc, "proofs", true);
    const pids = proofs.map((p) => hexBytes(isPlainObject(p) ? p.id : undefined, "proof id"));
    if (pids.length !== inIds.length || pids.some((x, j) => !equalBytes(x, inIds[j]))) throw new CertError("the proofs do not cover the receipt's inputs");
    const ins = [];
    let budget = bounds.maxSymbols;                    // one budget for all the inputs together
    for (const p of proofs) {
      if (uintOf(p.start, "proof start") !== 0 || uintOf(p.end, "proof end") !== uintOf(p.n, "proof length")) {
        throw new CertError("recomputation needs whole-sequence proofs");
      }
      const { codes } = verifyProof(p, budget === null ? {} : { maxRange: budget });
      if (budget !== null) budget -= codes.length;
      ins.push({ profile: uintOf(p.profile, "proof profile"), codes });
    }
    let res;
    try {
      res = runOp(op, ins, params);
    } catch (e) {
      throw new CertError("derivation: " + e.message);
    }
    const t = buildTree(res.codes, res.profile, { objects: false });
    if (!isPlainObject(rc.output) || !equalBytes(hexBytes(rc.output.id, "output id"), t.id)) throw new CertError("recomputed output differs");
    outId = t.id;
    summary = { output: toHex(t.id), n: t.n, recomputed_symbols: ins.reduce((acc, x) => acc + x.codes.length, 0) };
  } else {
    throw new CertError("nothing to verify");
  }
  if (!equalBytes(receiptId(op, inIds, params, outId), hexBytes(bundle.receipt, "receipt"))) throw new CertError("receipt id does not match");
  summary.receipt = bundle.receipt;
  summary.op = bundle.op;
  summary.assumes_canonical = assumed;
  summary.certified_inputs = certifiedInputs;
  return { summary, segments };
}

/**
 * A certified receipt for a SLICE, CONCAT or APPLY derivation, as the reference's certify_receipt
 * writes it. `inputs` are trees (listed first in the certificate's inputs, even if no piece uses
 * them); `opts.output` is the output tree (a SeqTree, whose objects are used unless
 * `opts.newObjects` is given); for APPLY, `opts.deltaRecords` (the DELTA records whose tree id is
 * `params`) and `opts.refs` (the trees its by-reference records insert). Unless
 * `opts.inputCertificates` is false, the bundle carries for each sequence inserted by reference a
 * certificate that builds it from its letters (read through `getObject`), so that the receipt's
 * own inputs are the only sequences a verifier must take as canonical.
 */
export function certifyReceipt(getObject, op, inputs, params, opts = {}) {
  return verdict(() => {
    op = opCode(op);
    params = hexBytes(params, "params");
    const trees = inputs.map((x) => asTree(x, "input"));
    const records = opts.deltaRecords === undefined || opts.deltaRecords === null ? null : opts.deltaRecords.map((r) => hexBytes(r, "delta record"));
    const pieces = receiptPiecesOf(op, trees, params, records, refMap(opts.refs));
    if (!opts.output) throw new CertError("certifyReceipt needs the output tree (opts.output)");
    const out = asTree(opts.output, "output");
    const extra = opts.newObjects ? opts.newObjects : opts.output.objects instanceof Map ? opts.output.objects : null;
    const bundle = {
      gsq: 3, kind: "certified_receipt", op: OP_NAMES[op], inputs: trees.map((t) => toHex(t.id)), params: toHex(params),
      receipt: toHex(receiptId(op, trees.map((t) => t.id), params, out.id)), certificate: certifyWith(getObject, pieces, out, extra, trees),
    };
    if (records) bundle.delta_records = records.map(toHex);
    if (opts.inputCertificates !== false) {
      const own = new Set(trees.map((t) => t.key));
      const made = {};
      let any = false;
      for (const pc of pieces) {
        if (pc.codes || own.has(pc.tree.key)) continue;
        const id = toHex(pc.tree.id);
        if (Object.prototype.hasOwnProperty.call(made, id)) continue;
        const codes = verifyProof(wholeProof(new StoreSource(getObject, null), pc.tree)).codes;
        Object.defineProperty(made, id, { value: certifyWith(getObject, [{ codes }], pc.tree, null), enumerable: true, writable: true, configurable: true });
        any = true;
      }
      if (any) bundle.input_certificates = made;
    }
    return bundle;
  }, CertError);
}

/** A range proof of [0, n) of a stored tree, read through a store (the reference's _whole_proof). */
function wholeProof(src, t) {
  const tl = new Walk(src, t.profile, null).topLevel(t.top, t.n, "input");
  const nodes = [], leaves = [], seen = new Set();
  const rec = (h, level) => {
    const k = hkey(h);
    if (seen.has(k)) return;
    seen.add(k);
    if (level === 0) {
      const x = src.leaf(h);
      if (!x) throw new CertError("missing leaf " + toHex(h));
      leaves.push(toHex(x));
      return;
    }
    const x = src.node(h);
    if (!x) throw new CertError("missing node " + toHex(h));
    nodes.push(toHex(x));
    for (const c of decodeNode(x).children) rec(c.hash, level - 1);
  };
  if (t.n) rec(t.top, tl);
  return { gsq: 3, kind: "range", id: toHex(t.id), profile: t.profile, n: t.n, top: toHex(t.top), start: 0, end: t.n, nodes, leaves };
}

/**
 * A certified receipt by recomputation (any op but APPLY, whose records such a bundle does not
 * carry), as the reference's certify_recompute writes it: whole range proofs of the inputs, read
 * through `getObject`, and the output's id. Inputs longer than `opts.maxSymbols` (10,000,000) are
 * refused, since verification work and size follow their length.
 */
export function certifyRecompute(getObject, op, inputs, params, opts = {}) {
  return verdict(() => {
    op = opCode(op);
    if (op === OP_APPLY) throw new CertError("APPLY is certified by its piece table (certifyReceipt), not by recomputation");
    params = hexBytes(params, "params");
    const max = maxOpt(opts, "maxSymbols");
    const limit = max === null ? 10000000 : max;
    const src = new StoreSource(getObject, null);
    const trees = inputs.map((x) => asTree(x, "input"));
    const proofs = [], ins = [];
    for (const t of trees) {
      if (t.n > limit) throw new CertError("input too long to certify by recomputation");
      const p = wholeProof(src, t);
      ins.push({ profile: t.profile, codes: verifyProof(p).codes });
      proofs.push(p);
    }
    const res = runOp(op, ins, params);
    const out = buildTree(res.codes, res.profile, { objects: false });
    return {
      gsq: 3, kind: "certified_receipt", op: OP_NAMES[op], inputs: trees.map((t) => toHex(t.id)), params: toHex(params),
      receipt: toHex(receiptId(op, trees.map((t) => t.id), params, out.id)),
      recompute: { proofs, output: { id: toHex(out.id), profile: res.profile, n: out.n } },
    };
  }, CertError);
}
