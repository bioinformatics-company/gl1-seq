// Solidity ABI encoding and decoding for the calls the genome browser makes (no dependencies).
// Types: uintN, bool, address, bytes32, bytes, string, T[] and tuples "(T1,T2,...)".
import { keccak256, asciiBytes, toHex, fromHex } from "../../../ports/js/gsq.mjs";

export function selector(sig) {
  return keccak256(asciiBytes(sig)).slice(0, 4);
}

export function splitTypes(s) {
  const out = [];
  let depth = 0, cur = "";
  for (const c of s) {
    if (c === "," && depth === 0) { out.push(cur); cur = ""; continue; }
    if (c === "(") depth++;
    if (c === ")") depth--;
    cur += c;
  }
  if (cur) out.push(cur);
  return out;
}

function isDynamic(t) {
  if (t.endsWith("[]") || t === "bytes" || t === "string") return true;
  if (t.startsWith("(")) return splitTypes(t.slice(1, -1)).some(isDynamic);
  return false;
}

function staticSize(t) {
  if (t.startsWith("(")) return splitTypes(t.slice(1, -1)).reduce((a, x) => a + staticSize(x), 0);
  return 32;
}

function word(n) {
  const b = new Uint8Array(32);
  let x = BigInt(n);
  for (let i = 31; i >= 0 && x > 0n; i--) { b[i] = Number(x & 0xffn); x >>= 8n; }
  return b;
}

function cat(parts) {
  let n = 0;
  for (const p of parts) n += p.length;
  const out = new Uint8Array(n);
  let o = 0;
  for (const p of parts) { out.set(p, o); o += p.length; }
  return out;
}

function encOne(t, v) {
  if (t === "bytes" || t === "string") {
    const b = typeof v === "string" ? (t === "string" ? new TextEncoder().encode(v) : fromHex(v)) : v;
    const pad = new Uint8Array((32 - (b.length % 32)) % 32);
    return cat([word(b.length), b, pad]);
  }
  if (t.endsWith("[]")) return cat([word(v.length), encodeArgs(Array(v.length).fill(t.slice(0, -2)), v)]);
  if (t.startsWith("(")) return encodeArgs(splitTypes(t.slice(1, -1)), v);
  if (t === "bytes32") { const b = typeof v === "string" ? fromHex(v) : v; if (b.length !== 32) throw new Error("bytes32 expected"); return b; }
  if (t === "address") { const b = typeof v === "string" ? fromHex(v) : v; return cat([new Uint8Array(12), b]); }
  if (t === "bool") return word(v ? 1 : 0);
  if (t.startsWith("uint")) return word(v);
  throw new Error("unsupported ABI type " + t);
}

export function encodeArgs(types, values) {
  const heads = [], tails = [];
  let headLen = 0;
  for (const t of types) headLen += isDynamic(t) ? 32 : staticSize(t);
  let off = headLen;
  types.forEach((t, i) => {
    if (isDynamic(t)) {
      const e = encOne(t, values[i]);
      heads.push(word(off));
      tails.push(e);
      off += e.length;
    } else {
      heads.push(encOne(t, values[i]));
    }
  });
  return cat([...heads, ...tails]);
}

export function calldata(sig, ...values) {
  const types = splitTypes(sig.slice(sig.indexOf("(") + 1, -1));
  return cat([selector(sig), encodeArgs(types, values)]);
}

function readUint(d, p) {
  let x = 0n;
  for (let i = 0; i < 32; i++) x = (x << 8n) | BigInt(d[p + i]);
  return x;
}

function num(x) {
  return x <= BigInt(Number.MAX_SAFE_INTEGER) ? Number(x) : x;
}

function decStatic(t, d, p) {
  if (t.startsWith("(")) return decTuple(splitTypes(t.slice(1, -1)), d, p);
  if (p + 32 > d.length) throw new Error("ABI data too short");
  if (t === "bytes32") return toHex(d.slice(p, p + 32));
  if (t === "address") return toHex(d.slice(p + 12, p + 32));
  if (t === "bool") return readUint(d, p) !== 0n;
  if (t.startsWith("uint")) return num(readUint(d, p));
  throw new Error("unsupported ABI type " + t);
}

function decValue(t, d, start) {
  if (t === "bytes" || t === "string") {
    const n = Number(readUint(d, start));
    if (start + 32 + n > d.length) throw new Error("ABI data too short");
    const b = d.slice(start + 32, start + 32 + n);
    return t === "string" ? new TextDecoder().decode(b) : b;
  }
  if (t.endsWith("[]")) {
    const n = Number(readUint(d, start));
    return decTuple(Array(n).fill(t.slice(0, -2)), d, start + 32);
  }
  if (t.startsWith("(")) return decTuple(splitTypes(t.slice(1, -1)), d, start);
  return decStatic(t, d, start);
}

function decTuple(types, d, start) {
  const out = [];
  let p = start;
  for (const t of types) {
    if (isDynamic(t)) {
      out.push(decValue(t, d, start + Number(readUint(d, p))));
      p += 32;
    } else {
      out.push(decStatic(t, d, p));
      p += staticSize(t);
    }
  }
  return out;
}

export function decode(types, data) {
  return decTuple(types, data, 0);
}
