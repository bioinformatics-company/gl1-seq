// gl1-seq v3, JavaScript port: the layers above the core (SPEC.md sections 7-11).
//
//   record trees, pages, inclusion and absence proofs, record formats and leaf-aligned soft
//   masks (§7, §8.3); edit scripts, delta records, apply, variant normalization, liftover and
//   three-way merge (§8, §10.2, §10.3); derivation receipts (§9); metadata digests, commits and
//   views (§10.1, §8.3); refget / MD5 / CID aliases (§11).

import { keccak256, md5, sha512 } from "./hash.mjs";
import {
  AA_LETTERS, D_COMMIT, D_DERIV, D_LEAF, D_META, D_RECFLAG, D_RTREE, D_VIEW, DNA, DeltaError, FAMILY_AA, asVerdict,
  FAMILY_BYTE, FAMILY_NUC, GsqError, LeafError, PROFILES, PROTEIN, RNA, RecordError, SPEC_VERSION, TAG_PAGE,
  asciiBytes, buildLevels, buildTree, bytesArg, bytesN, bytesToAscii, compareBytes, complementCode,
  concatBytes, decodeLeaf, decodeNode, encodeLeaf, equalBytes, fromHex, getProfile, hashFlag, hexOf, hkey,
  leafHash, readU16, readU32, renderBytes, seedHalves, toHex, toSafeInt, writeU16, writeU64,
} from "./core.mjs";

// ------------------------------------------------------------------------------- record trees (§7)
export const R_MIN = 4, R_MAX = 64, B_CAP = 8192, MAX_RECORD = 4096;
const [P_SIG_HI, P_SIG_LO] = seedHalves("page");

export const KIND_ASSEMBLY = 1, KIND_MAP = 2, KIND_SET = 3, KIND_MASK = 4, KIND_DELTA = 5, KIND_LIST = 6;
export const KIND_NAMES = Object.freeze({ 1: "assembly", 2: "map", 3: "set", 4: "mask", 5: "delta", 6: "list" });
export const SORTED_KINDS = Object.freeze([KIND_MAP, KIND_SET, KIND_DELTA]);
export const LEAF_ALIGNED_KINDS = Object.freeze([KIND_MASK]);

const RECFLAG_TAG = Uint8Array.of(D_RECFLAG);

/** rflag(r) = mix64(be64(K(0x07 | r)) XOR seed("page")) < 2^60. */
export function recordFlag(rec) {
  return hashFlag(keccak256(RECFLAG_TAG, bytesArg(rec, "record")), P_SIG_HI, P_SIG_LO);
}

/** End (exclusive) of the page that starts at record s. */
export function pageNextEnd(records, s) {
  const n = records.length;
  let tot = 0;
  for (let i = s; i < n; i++) {
    tot += records[i].length;
    const j = i - s;
    if ((j >= R_MIN - 1 && recordFlag(records[i])) || j + 1 === R_MAX || tot >= B_CAP) return i + 1;
  }
  return n;
}

/** Page ends (exclusive) of a record list. */
export function pageEnds(records) {
  const ends = [];
  let s = 0;
  while (s < records.length) {
    s = pageNextEnd(records, s);
    ends.push(s);
  }
  return ends;
}

/** Local validity of one page's records as the last page or as an inner page. */
export function pageIsValid(records, isLast) {
  const m = records.length;
  if (m === 0) return !!isLast;
  let tot = 0;
  for (let j = 0; j < m; j++) {
    const r = records[j];
    if (r.length > MAX_RECORD) return false;
    tot += r.length;
    const cut = (j >= R_MIN - 1 && recordFlag(r)) || j + 1 === R_MAX || tot >= B_CAP;
    if (cut && j < m - 1) return false;
    if (j === m - 1) return isLast ? true : cut;
  }
  return true;
}

/** page = 0x10 | count:u16 | count x (len:u16 | record). */
export function encodePage(records) {
  let size = 3;
  for (const r of records) {
    if (r.length > MAX_RECORD) throw new RecordError("record too large");
    size += 2 + r.length;
  }
  if (records.length > 0xffff) throw new RecordError("too many records for one page");
  const out = new Uint8Array(size);
  out[0] = TAG_PAGE;
  writeU16(out, 1, records.length);
  let p = 3;
  for (const r of records) {
    writeU16(out, p, r.length);
    out.set(r, p + 2);
    p += 2 + r.length;
  }
  return out;
}

/**
 * Strict page decoder: the list of records. A page holds at most R_MAX records of at most 4,096
 * bytes each (an empty page is only ever the whole tree of an empty list, which the tree checks).
 */
export function decodePage(page) {
  page = bytesArg(page, "page");
  if (page.length < 3 || page[0] !== TAG_PAGE) throw new RecordError("not a page");
  const m = readU16(page, 1);
  if (m > R_MAX) throw new RecordError("a page holds at most R_MAX records");
  const out = [];
  let p = 3;
  for (let k = 0; k < m; k++) {
    if (p + 2 > page.length) throw new RecordError("bad page");
    const ln = readU16(page, p);
    if (ln > MAX_RECORD || p + 2 + ln > page.length) throw new RecordError("bad page");
    out.push(page.slice(p + 2, p + 2 + ln));
    p += 2 + ln;
  }
  if (p !== page.length) throw new RecordError("trailing bytes in page");
  return out;
}

/** rtree id = K(0x03 | kind:u8 | 0x03 | count:u64 | top:32). */
export function rtreeId(kind, count, top) {
  const b = new Uint8Array(43);
  b[0] = D_RTREE;
  b[1] = toSafeInt(kind, "kind");
  b[2] = SPEC_VERSION;
  writeU64(b, 3, toSafeInt(count, "count"));
  b.set(bytesN(top, 32, "top"), 11);
  return keccak256(b);
}

/** Sort key of sorted kinds: the first 32 bytes, right-padded with zeros. */
export function sortKey(rec) {
  const k = new Uint8Array(32);
  k.set(rec.subarray(0, 32));
  return k;
}

/** Kind rules for records[lo:hi] (and, for sorted kinds, their order against the neighbours). */
export function checkRecords(kind, records, lo = 0, hi = null) {
  hi = hi === null ? records.length : hi;
  if (SORTED_KINDS.includes(kind)) {
    for (let i = Math.max(lo, 1); i < Math.min(hi + 1, records.length); i++) {
      if (!(compareBytes(sortKey(records[i - 1]), sortKey(records[i])) < 0)) {
        throw new RecordError("records of a sorted kind must be strictly ascending");
      }
    }
  }
  if (kind === KIND_MASK) for (let i = lo; i < hi; i++) parseMaskRecord(records[i]);
  if (kind === KIND_SET) {
    for (let i = lo; i < hi; i++) if (records[i].length !== 32) throw new RecordError("set records are 32-byte ids");
  }
  if (kind === KIND_ASSEMBLY && hi > lo) {
    // member names are unique: a name must resolve to one record (SPEC §7.1)
    const names = records.map((r) => parseAssemblyRecord(r).name);
    const count = new Map();
    for (const nm of names) count.set(nm, (count.get(nm) || 0) + 1);
    const dup = names.find((nm) => count.get(nm) > 1);
    if (dup !== undefined) throw new RecordError(`assembly member names must be unique (${pyRepr(dup)} repeats)`);
  }
}

/** A built record tree. */
export class RTree {
  constructor(kind, count, pageEnds, levels, objects, records) {
    this.kind = kind;
    this.count = count;
    this.pageEnds = pageEnds;
    this.levels = levels;
    this.objects = objects;
    this.records = records;
    this._id = null;
  }

  get top() {
    return this.levels[this.levels.length - 1][0].hash;
  }

  get id() {
    if (!this._id) this._id = rtreeId(this.kind, this.count, this.top);
    return this._id;
  }

  get depth() {
    return this.levels.length - 1;
  }

  object(h) {
    const v = this.objects.get(hkey(h));
    if (!v) throw new RecordError("unknown object " + toHex(h));
    return v;
  }
}

/** The canonical record tree of a record list (§7). */
export function buildRtree(kind, records, opts = {}) {
  records = records.map((r) => bytesArg(r, "record"));
  if (opts.check !== false) checkRecords(kind, records);
  const ends = records.length ? pageEnds(records) : [0];
  const objects = new Map();
  const pages = [];
  let s = 0;
  for (const e of ends) {
    const page = encodePage(records.slice(s, e));
    const h = leafHash(page);
    objects.set(hkey(h), page);
    pages.push({ hash: h, len: e - s });
    s = e;
  }
  const levels = buildLevels(pages, objects);
  return new RTree(kind, records.length, ends, levels, objects, records);
}

/** Inclusion proof of record i (top-down node preimages and its page), as the Python reference. */
export function proveIndex(t, i) {
  i = toSafeInt(i, "index");
  if (!(i >= 0 && i < t.count)) throw new RangeError("record index out of range");
  const nodes = [];
  let h = t.top, level = t.depth, off = 0;
  while (level > 0) {
    const node = t.object(h);
    nodes.push(node);
    for (const c of decodeNode(node).children) {
      if (i < off + c.len) {
        h = c.hash;
        break;
      }
      off += c.len;
    }
    level--;
  }
  return {
    gsq: 3, kind: "record", rtree: toHex(t.id), rkind: t.kind, count: t.count, top: toHex(t.top),
    index: i, nodes: nodes.map(toHex), page: toHex(t.object(h)), page_offset: off,
  };
}

/** Verifies an inclusion proof; returns the record bytes. The caller compares proof.rtree with the id it trusts. */
export function verifyIndex(proof) {
  return asVerdict(() => verifyIndexUnchecked(proof), RecordError);
}

function verifyIndexUnchecked(proof) {
  const top = bytesN(fromHex(proof.top), 32, "top");
  const count = toSafeInt(proof.count, "count");
  if (!equalBytes(rtreeId(toSafeInt(proof.rkind, "rkind"), count, top), fromHex(proof.rtree))) {
    throw new RecordError("header does not hash to rtree id");
  }
  const i = proof.index;
  if (typeof i !== "number" || !Number.isInteger(i) || !(i >= 0 && i < count)) throw new RecordError("record index out of range");
  const nodes = proof.nodes.map(fromHex);
  let h = top, span = count, off = 0;
  for (let d = 0; d < nodes.length; d++) {
    const node = nodes[d];
    if (!equalBytes(keccak256(node), h)) throw new RecordError("node hash");
    const { level, children } = decodeNode(node);
    let sum = 0;
    for (const c of children) sum += c.len;
    if (level !== nodes.length - d || sum !== span) throw new RecordError("node level/length");
    for (const c of children) {
      if (i < off + c.len) {
        h = c.hash;
        span = c.len;
        break;
      }
      off += c.len;
    }
  }
  const page = fromHex(proof.page);
  if (!equalBytes(leafHash(page), h)) throw new RecordError("page hash");
  const recs = decodePage(page);
  if (recs.length !== span) throw new RecordError("page length");
  return recs[i - off];
}

function keyOf(key) {
  const b = typeof key === "string" && !key.startsWith("0x") ? asciiBytes(key) : bytesArg(key, "key");
  const k = new Uint8Array(32);
  k.set(b.subarray(0, 32));
  return k;
}

/**
 * Sorted kinds: inclusion proof of the record whose sort key equals `key`, or a non-inclusion
 * proof made of the two adjacent records that bracket it (either may be absent at the ends).
 * `key` is bytes or an ASCII string.
 */
export function lookup(t, key) {
  const k = keyOf(key);
  let lo = 0, hi = t.count;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (compareBytes(sortKey(t.records[mid]), k) < 0) lo = mid + 1;
    else hi = mid;
  }
  if (lo < t.count && equalBytes(sortKey(t.records[lo]), k)) return { found: true, proof: proveIndex(t, lo) };
  return {
    found: false, left: lo > 0 ? proveIndex(t, lo - 1) : null, right: lo < t.count ? proveIndex(t, lo) : null,
    key: toHex(k),
  };
}

/**
 * Verifies a lookup result: the record if present, null if provably absent; throws otherwise.
 * With `rtree` (an id), every proof must be against that record tree.
 */
export function verifyLookup(res, key, rtree = null) {
  return asVerdict(() => verifyLookupUnchecked(res, key, rtree), RecordError);
}

function verifyLookupUnchecked(res, key, rtree) {
  const k = keyOf(key);
  const want = rtree === null ? null : toHex(bytesN(bytesArg(rtree, "rtree"), 32, "rtree"));
  const sameTree = (p) => {
    if (want !== null && toHex(fromHex(p.rtree)) !== want) throw new RecordError("proof is for another record tree");
  };
  if (res.found) {
    sameTree(res.proof);
    const rec = verifyIndex(res.proof);
    if (!equalBytes(sortKey(rec), k)) throw new RecordError("wrong record");
    return rec;
  }
  const left = res.left || null, right = res.right || null;
  if (!left && !right) throw new RecordError("absence needs at least one bracketing record");
  if (left) sameTree(left);
  if (right) sameTree(right);
  if (left && !(compareBytes(sortKey(verifyIndex(left)), k) < 0)) throw new RecordError("left bracket is not below the key");
  if (right && !(compareBytes(k, sortKey(verifyIndex(right))) < 0)) throw new RecordError("right bracket is not above the key");
  if (left && right) {
    if (left.rtree !== right.rtree || toSafeInt(right.index) !== toSafeInt(left.index) + 1) {
      throw new RecordError("brackets are not adjacent records of one tree");
    }
  } else if (left) {
    if (toSafeInt(left.index) !== toSafeInt(left.count) - 1) throw new RecordError("left bracket must be the last record");
  } else if (toSafeInt(right.index) !== 0) {
    throw new RecordError("right bracket must be the first record");
  }
  return null;
}

// ------------------------------------------------------------------------------- record formats
function printable(b) {
  for (let i = 0; i < b.length; i++) if (b[i] < 0x21 || b[i] > 0x7e) return false;
  return true;
}

/**
 * Python's repr of a string: the form in which the reference's messages quote names and keys
 * (single quotes, unless the text holds one and no double quote; backslash escapes).
 */
export function pyRepr(s) {
  s = String(s);
  const q = s.includes("'") && !s.includes('"') ? '"' : "'";
  let out = q;
  for (const ch of s) {
    const c = ch.codePointAt(0);
    if (ch === "\\" || ch === q) out += "\\" + ch;
    else if (ch === "\n") out += "\\n";
    else if (ch === "\r") out += "\\r";
    else if (ch === "\t") out += "\\t";
    else if (c < 0x20 || (c >= 0x7f && c < 0xa0)) out += "\\x" + c.toString(16).padStart(2, "0");
    else if (c >= 0xd800 && c <= 0xdfff) out += "\\u" + c.toString(16).padStart(4, "0");
    else out += ch;
  }
  return out + q;
}

/** ASSEMBLY record: name_len:u8 | name | seq id:32 | n:u64 [| soft-mask rtree id:32]. */
export function assemblyRecord(name, sid, length, mask = null) {
  let nb;
  try {
    nb = typeof name === "string" ? asciiBytes(name) : bytesArg(name, "name");
  } catch (e) {
    throw new RecordError("assembly names are 1..255 printable ASCII bytes");
  }
  if (nb.length < 1 || nb.length > 255 || !printable(nb)) throw new RecordError("assembly names are 1..255 printable ASCII bytes");
  sid = bytesArg(sid, "id");
  if (sid.length !== 32 || (mask !== null && mask !== undefined && bytesArg(mask).length !== 32)) {
    throw new RecordError("ids are 32 bytes");
  }
  const m = mask === null || mask === undefined ? new Uint8Array(0) : bytesArg(mask);
  const n8 = new Uint8Array(8);
  writeU64(n8, 0, toSafeInt(length, "n"));
  return concatBytes(Uint8Array.of(nb.length), nb, sid, n8, m);
}

/** Parses an ASSEMBLY record: { name, id, n, mask } (mask null when absent). */
export function parseAssemblyRecord(rec) {
  rec = bytesArg(rec, "record");
  if (rec.length < 1) throw new RecordError("bad assembly record");
  const n = rec[0];
  if (rec.length !== 41 + n && rec.length !== 73 + n) throw new RecordError("bad assembly record");
  const nameBytes = rec.subarray(1, 1 + n);
  if (n < 1 || !printable(nameBytes)) throw new RecordError("assembly names are 1..255 printable ASCII bytes");
  const hi = readU32(rec, 33 + n);
  if (hi >= 0x200000) throw new RecordError("sequence length of 2^53 or more");
  return {
    name: bytesToAscii(nameBytes), id: rec.slice(1 + n, 33 + n), n: hi * 4294967296 + readU32(rec, 37 + n),
    mask: rec.length === 73 + n ? rec.slice(41 + n, 73 + n) : null,
  };
}

/** MAP record: key (1..32 printable bytes, right-padded with 0x00 to 32) | value. */
export function mapRecord(key, value) {
  const kb = typeof key === "string" ? asciiBytes(key) : bytesArg(key, "key");
  if (kb.length < 1 || kb.length > 32 || !printable(kb)) throw new RecordError("map keys are 1..32 printable ASCII bytes");
  const v = bytesArg(value, "value");
  const out = new Uint8Array(32 + v.length);
  out.set(kb);
  out.set(v, 32);
  return out;
}

export const MASK_BITMAP = 0xff;   // first byte of a bitmap mask record (a run list starts below 0x40)

const bitmapBytes = (leafLen) => (leafLen + 7) >> 3;

/**
 * Runs [offset, length] of one leaf-aligned soft-mask record: a run list (offset:u16 | length:u16)*
 * ascending, disjoint, non-adjacent, lengths >= 1, or a bitmap 0xFF | one bit per symbol (MSB first,
 * padding bits zero), the bitmap exactly when 1 + ceil(L/8) < 4 x runs. With `leafLen`, offsets
 * are checked against the leaf and the choice of form against its size.
 */
export function parseMaskRecord(rec, leafLen = null) {
  rec = bytesArg(rec, "record");
  if (rec.length > 0 && rec[0] === MASK_BITMAP) {
    const bits = rec.subarray(1);
    let L = leafLen;
    if (L === null || L === undefined) {
      if (!bits.length) throw new RecordError("empty mask bitmap");
      L = 8 * bits.length;
    } else if (bits.length !== bitmapBytes(L)) {
      throw new RecordError("a mask bitmap has one bit per symbol of its leaf");
    }
    for (let i = L; i < 8 * bits.length; i++) {
      if ((bits[i >> 3] >> (7 - (i & 7))) & 1) throw new RecordError("mask bitmap padding bits must be zero");
    }
    const out = [];
    let start = -1;
    for (let i = 0; i < L; i++) {
      const set = (bits[i >> 3] >> (7 - (i & 7))) & 1;
      if (set && start < 0) start = i;
      else if (!set && start >= 0) {
        out.push([start, i - start]);
        start = -1;
      }
    }
    if (start >= 0) out.push([start, L - start]);
    if (4 * out.length <= 1 + bits.length) throw new RecordError("non-canonical mask record: a run list is required here");
    return out;
  }
  if (rec.length % 4) throw new RecordError("mask records are (offset:u16 | length:u16) pairs or a 0xFF bitmap");
  const out = [];
  let end = -1;
  for (let i = 0; i < rec.length; i += 4) {
    const off = readU16(rec, i), ln = readU16(rec, i + 2);
    if (ln === 0 || off <= end) throw new RecordError("mask runs must be ascending, disjoint, non-adjacent and non-empty");
    out.push([off, ln]);
    end = off + ln;
  }
  if (leafLen !== null && leafLen !== undefined) {
    if (out.length && end > leafLen) throw new RecordError("mask run beyond its leaf");
    if (rec.length > 1 + bitmapBytes(leafLen)) throw new RecordError("non-canonical mask record: a bitmap is required here");
  }
  return out;
}

/** The canonical record of a leaf's runs (leaf-relative, sorted, merged). */
export function maskRecord(runs, leafLen) {
  if (4 * runs.length <= 1 + bitmapBytes(leafLen)) {
    const out = new Uint8Array(4 * runs.length);
    runs.forEach(([a, ln], i) => {
      writeU16(out, 4 * i, a);
      writeU16(out, 4 * i + 2, ln);
    });
    return out;
  }
  const out = new Uint8Array(1 + bitmapBytes(leafLen));
  out[0] = MASK_BITMAP;
  for (const [a, ln] of runs) for (let i = a; i < a + ln; i++) out[1 + (i >> 3)] |= 0x80 >> (i & 7);
  return out;
}

/**
 * Leaf-aligned soft-mask records for leaves ending at `cuts` (the first starting at `start`):
 * record j lists the parts of the (sorted, merged) runs inside leaf j, relative to it.
 */
export function maskTrack(cuts, runs, start = 0) {
  const out = [];
  let ri = 0, s = start;
  for (const c of cuts) {
    while (ri < runs.length && runs[ri][0] + runs[ri][1] <= s) ri++;
    const inside = [];
    for (let k = ri; k < runs.length && runs[k][0] < c; k++) {
      const a = Math.max(runs[k][0], s), b = Math.min(runs[k][0] + runs[k][1], c);
      if (a < b) inside.push([a - s, b - a]);
    }
    out.push(maskRecord(inside, c - s));
    s = c;
  }
  return out;
}

/** Absolute [start, length] runs of a leaf-aligned soft mask; runs split at leaf boundaries are joined. */
export function maskTrackRuns(cuts, records, start = 0) {
  if (cuts.length !== records.length) throw new RecordError("a leaf-aligned layer has one record per leaf");
  const runs = [];
  let s = start;
  cuts.forEach((c, j) => {
    for (const [off, ln] of parseMaskRecord(records[j], c - s)) {
      const a = s + off;
      const last = runs[runs.length - 1];
      if (last && last[0] + last[1] === a) last[1] += ln;
      else runs.push([a, ln]);
    }
    s = c;
  });
  return runs;
}

/** Sort and merge overlapping or adjacent [start, length] runs. */
export function mergeRuns(runs) {
  const rs = runs.filter((r) => r[1] > 0).map((r) => [r[0], r[1]]);
  rs.sort((x, y) => x[0] - y[0] || x[1] - y[1]);
  const out = [];
  for (const [s, l] of rs) {
    const last = out[out.length - 1];
    if (last && s <= last[0] + last[1]) last[1] = Math.max(last[1], s + l - last[0]);
    else out.push([s, l]);
  }
  return out;
}

/** The soft-mask layer (MASK record tree) of a sequence tree and its runs, or null if nothing is masked. */
export function buildMaskLayer(tree, runs) {
  const merged = mergeRuns(runs);
  if (!merged.length) return null;
  const last = merged[merged.length - 1];
  if (last[0] + last[1] > tree.n) throw new RecordError("soft-mask run beyond the end of the sequence");
  return buildRtree(KIND_MASK, maskTrack(tree.cuts, merged));
}

// ------------------------------------------------------------------------------- edits (§8)
/** An edit replaces base[pos : pos + del] by the codes `ins`. Accepts { pos, del | dellen, ins }. */
export function asEdit(e) {
  if (Array.isArray(e)) e = { pos: e[0], del: e[1], ins: e[2] };
  const del = e.del !== undefined ? e.del : e.dellen;
  const ins = e.ins === undefined || e.ins === null ? new Uint8Array(0) : bytesArg(e.ins, "ins");
  return { pos: toSafeInt(e.pos, "pos"), del: toSafeInt(del === undefined ? 0 : del, "del"), ins };
}

/** Canonical edit script: sorted, no no-ops, touching edits merged, overlaps rejected. */
export function canonicalize(edits, baseLen = null) {
  const es = edits.map(asEdit).filter((e) => e.del || e.ins.length);
  es.sort((a, b) => a.pos - b.pos || a.del - b.del);
  const out = [];
  for (const e of es) {
    if (e.pos < 0 || e.del < 0 || (baseLen !== null && e.pos + e.del > baseLen)) throw new DeltaError("edit out of range");
    const p = out[out.length - 1];
    if (p && e.pos <= p.pos + p.del) {
      if (e.pos < p.pos + p.del) throw new DeltaError(`overlapping edits at ${p.pos} and ${e.pos}`);
      out[out.length - 1] = { pos: p.pos, del: p.del + e.del, ins: concatBytes(p.ins, e.ins) };
    } else {
      out.push(e);
    }
  }
  return out;
}

/** apply(base, E): the untouched base ranges and the insertions in order. */
export function apply(codes, edits) {
  codes = bytesArg(codes, "codes");
  const es = canonicalize(edits, codes.length);
  let total = codes.length;
  for (const e of es) total += e.ins.length - e.del;
  const out = new Uint8Array(total);
  let o = 0, last = 0;
  for (const e of es) {
    out.set(codes.subarray(last, e.pos), o);
    o += e.pos - last;
    out.set(e.ins, o);
    o += e.ins.length;
    last = e.pos + e.del;
  }
  out.set(codes.subarray(last), o);
  return out;
}

export function resultLength(baseLen, edits) {
  let n = baseLen;
  for (const e of edits.map(asEdit)) n += e.ins.length - e.del;
  return n;
}

function runStart(base, pos, c, lo) {
  while (pos > lo && base[pos - 1] === c) pos--;
  return pos;
}

/**
 * Variant normalization (§8.2): trim the common suffix and prefix of deleted and inserted codes,
 * then left-align a pure insertion or deletion, never moving left of `lo`.
 */
export function normalizeEdit(base, e, lo = 0) {
  base = bytesArg(base, "base");
  e = asEdit(e);
  const ref0 = base.slice(e.pos, e.pos + e.del);
  const alt0 = e.ins;
  let pos = e.pos;
  let rl = ref0.length, al = alt0.length;
  while (rl && al && ref0[rl - 1] === alt0[al - 1]) {
    rl--;
    al--;
  }
  let rs = 0, as = 0;
  while (rs < rl && as < al && ref0[rs] === alt0[as]) {
    rs++;
    as++;
    pos++;
  }
  const ref = ref0.subarray(rs, rl);
  let alt = alt0.slice(as, al);
  if (!ref.length && alt.length) {                // insertion
    if (alt.every((c) => c === alt[0])) {         // a homopolymer: jump to the run's start
      if (pos > lo) pos = runStart(base, pos, alt[0], lo);
    } else {
      while (pos > lo && base[pos - 1] === alt[alt.length - 1]) {
        alt.copyWithin(1, 0, alt.length - 1);
        alt[0] = base[pos - 1];
        pos--;
      }
    }
  } else if (ref.length && !alt.length) {         // deletion
    const d = ref.length;
    if (ref.every((c) => c === ref[0])) {
      if (pos > lo) pos = runStart(base, pos, ref[0], lo);
    } else {
      while (pos > lo && base[pos - 1] === base[pos + d - 1]) pos--;
    }
  }
  return { pos, del: ref.length, ins: alt };
}

/** Normalizes every edit of a script; an edit never slides into (or next to) the previous one. */
export function normalizeEdits(base, edits) {
  base = bytesArg(base, "base");
  const out = [];
  for (const e of canonicalize(edits, base.length)) {
    const p = out[out.length - 1];
    const lo = p ? p.pos + p.del + 1 : 0;
    const n = normalizeEdit(base, e, Math.min(lo, e.pos));
    if (n.del || n.ins.length) out.push(n);
  }
  return canonicalize(out, base.length);
}

// ------------------------------------------------------------------------------- varints (§1)
const TWO64 = 1n << 64n;

/** Minimal unsigned LEB128 of a value below 2^64 (number or BigInt). */
export function uvarint(x) {
  let v = BigInt(x);
  if (v < 0n || v >= TWO64) throw new DeltaError("varint out of range");
  const out = [];
  for (;;) {
    const b = Number(v & 0x7fn);
    v >>= 7n;
    if (v) {
      out.push(b | 0x80);
    } else {
      out.push(b);
      return Uint8Array.from(out);
    }
  }
}

/** Strict uvarint reader: [value (BigInt), next offset]. */
export function readUvarint(b, i) {
  let v = 0n;
  for (let k = 0; k < 10; k++) {
    if (i + k >= b.length) throw new DeltaError("truncated varint");
    const c = b[i + k];
    v |= BigInt(c & 0x7f) << BigInt(7 * k);
    if (c < 0x80) {
      if (k > 0 && c === 0) throw new DeltaError("non-minimal varint");
      if (v >= TWO64) throw new DeltaError("varint out of range");
      return [v, i + k + 1];
    }
  }
  throw new DeltaError("varint too long");
}

/** zigzag(s) = 2s for s >= 0, -2s - 1 for s < 0 (BigInt). */
export function zigzag(s) {
  s = BigInt(s);
  return s >= 0n ? s << 1n : ((-s) << 1n) - 1n;
}

export function unzigzag(v) {
  v = BigInt(v);
  return v & 1n ? -((v + 1n) >> 1n) : v >> 1n;
}

/** zvarint(s) = uvarint(zigzag(s)). */
export function zvarint(s) {
  return uvarint(zigzag(s));
}

// ------------------------------------------------------------------------------- delta records (§8.1)
export const RAW_MAX = 127, LEAF_MAX = 4000, POS_MAX = 2 ** 40, TAG_LEAF = 128, TAG_REF = 129;
export const CODE_LIMITS = Object.freeze({ [FAMILY_NUC]: [0, 15], [FAMILY_AA]: [0, 27], [FAMILY_BYTE]: [33, 126] });

/** A decoded integer as a number when JavaScript represents it exactly, else as a BigInt. */
function exact(v) {
  return v <= 9007199254740991n && v >= -9007199254740991n ? Number(v) : v;
}

/** record = pos:u40 | uvarint(del) | zvarint(shift_before) | tag:u8 | payload. */
export function encodeRecord(pos, del, shift, tag, payload) {
  if (!(Number.isSafeInteger(pos) && pos >= 0 && pos < POS_MAX)) throw new DeltaError("position out of range");
  if (!(Number.isInteger(tag) && tag >= 0 && tag <= 255)) throw new DeltaError("bad tag");
  const p5 = new Uint8Array(5);
  p5[0] = Math.floor(pos / 4294967296);
  p5[1] = pos >>> 24;
  p5[2] = pos >>> 16;
  p5[3] = pos >>> 8;
  p5[4] = pos;
  return concatBytes(p5, uvarint(del), zvarint(shift), Uint8Array.of(tag), bytesArg(payload, "payload"));
}

function resolved(got, family) {
  let rfam = null, ins;
  if (got instanceof Uint8Array || typeof got === "string" || got instanceof ArrayBuffer) {
    ins = bytesArg(got, "resolved codes");
  } else if (Array.isArray(got) && got.length === 2 && typeof got[0] === "string") {
    rfam = got[0];
    ins = bytesArg(got[1], "resolved codes");
  } else if (got && typeof got === "object" && "codes" in got) {
    rfam = got.family === undefined ? null : got.family;
    ins = bytesArg(got.codes, "resolved codes");
  } else {
    throw new DeltaError("by-reference insertion could not be resolved");
  }
  if (rfam !== null && family !== null && rfam !== family) throw new DeltaError("by-reference insertion of another family");
  return ins;
}

/**
 * Strictly parses one delta record: { pos, del, shift, ins }. `family` checks the alphabet of raw
 * codes and the family of an inline leaf; `resolve(id)` returns the codes of a by-reference
 * insertion (a Uint8Array, or { family, codes }). `del` and `shift` are exact: numbers, or BigInts
 * when their magnitude reaches 2^53 (the record format allows any u64 deletion length).
 */
export function decodeRecord(r, opts = {}) {
  r = bytesArg(r, "record");
  const family = opts.family === undefined ? null : opts.family;
  const resolve = opts.resolve || null;
  if (r.length < 8) throw new DeltaError("short delta record");
  const pos = r[0] * 4294967296 + readU32(r, 1);
  const [dl, i1] = readUvarint(r, 5);
  const [z, i2] = readUvarint(r, i1);
  const del = exact(dl);
  const shift = exact(unzigzag(z));
  if (i2 >= r.length) throw new DeltaError("missing tag");
  const tag = r[i2];
  const body = r.subarray(i2 + 1);
  let ins;
  if (tag <= RAW_MAX) {
    if (body.length !== tag) throw new DeltaError("raw insertion length");
    ins = body.slice();
    if (family !== null) {
      const lim = CODE_LIMITS[family];
      if (!lim) throw new DeltaError(`unknown family ${family}`);
      for (const c of ins) if (c < lim[0] || c > lim[1]) throw new DeltaError("inserted code outside the alphabet");
    }
  } else if (tag === TAG_LEAF) {
    let dec;
    try {
      dec = decodeLeaf(body);
    } catch (e) {
      if (e instanceof LeafError) throw new DeltaError("non-canonical insertion leaf: " + e.message);
      throw e;
    }
    ins = dec.codes;
    if (!(ins.length > RAW_MAX && ins.length <= LEAF_MAX) || (family !== null && dec.family !== family)) {
      throw new DeltaError("insertion leaf length or family");
    }
  } else if (tag === TAG_REF) {
    if (body.length !== 32) throw new DeltaError("bad by-reference record");
    if (!resolve) throw new DeltaError("by-reference insertion needs a resolver");
    ins = resolved(resolve(body.slice()), family);
    if (ins.length <= LEAF_MAX) throw new DeltaError("by-reference insertion must be longer than 4000 codes");
  } else {
    throw new DeltaError("unknown insertion tag");
  }
  return { pos, del, shift, ins };
}

/** Records of the canonical script of `edits`; `opts.byRef(codes)` registers a long insertion and returns its id. */
export function toRecords(edits, family, opts = {}) {
  const lim = CODE_LIMITS[family];
  if (!lim) throw new DeltaError(`unknown family ${family}`);
  const recs = [];
  let shift = 0;
  for (const e of canonicalize(edits)) {
    const n = e.ins.length;
    let tag, payload;
    if (n <= RAW_MAX) {
      for (const c of e.ins) if (c < lim[0] || c > lim[1]) throw new DeltaError("inserted code outside the alphabet");
      tag = n;
      payload = e.ins;
    } else if (n <= LEAF_MAX) {
      tag = TAG_LEAF;
      payload = encodeLeaf(family, e.ins);
    } else {
      if (!opts.byRef) throw new DeltaError("insertion longer than 4000 codes: register it and pass byRef");
      tag = TAG_REF;
      payload = bytesN(opts.byRef(e.ins), 32, "by-reference id");
    }
    recs.push(encodeRecord(e.pos, e.del, shift, tag, payload));
    shift += n - e.del;
  }
  return recs;
}

/**
 * Decodes delta records into their canonical edit script (checks shifts and canonical order). The
 * running shift is exact; a deletion of 2^53 codes or more is refused here, as it fits no sequence
 * (the reference refuses it when the script is applied).
 */
export function fromRecords(records, opts = {}) {
  const out = [];
  let shift = 0n;
  for (const r of records) {
    const { pos, del, shift: sb, ins } = decodeRecord(r, opts);
    if (BigInt(sb) !== shift) throw new DeltaError("inconsistent shift_before");
    if (typeof del === "bigint") throw new DeltaError("a deletion of 2^53 codes or more fits no sequence");
    out.push({ pos, del, ins });
    shift += BigInt(ins.length) - BigInt(del);
  }
  for (let k = 0; k < out.length; k++) {
    const e = out[k];
    if (!(e.del || e.ins.length) || (k > 0 && !(e.pos > out[k - 1].pos + out[k - 1].del))) {
      throw new DeltaError("delta records are not canonical");
    }
  }
  return out;
}

/** The DELTA record tree of an edit script. */
export function buildDelta(edits, family, opts = {}) {
  return buildRtree(KIND_DELTA, toRecords(edits, family, opts));
}

/** Applies delta records to base codes (every rule of §8.1 checked, `family` from the base). */
export function applyDelta(codes, records, opts = {}) {
  return apply(codes, fromRecords(records, opts));
}

/** Result coordinate y -> { kind: "base", pos } or { kind: "ins", edit, offset } through a canonical script. */
export function mapPosition(edits, y) {
  let shift = 0;
  const es = edits.map(asEdit);
  for (let k = 0; k < es.length; k++) {
    const e = es[k];
    const startB = e.pos + shift;
    if (y < startB) return { kind: "base", pos: y - shift };
    if (y < startB + e.ins.length) return { kind: "ins", edit: k, offset: y - startB };
    shift += e.ins.length - e.del;
  }
  return { kind: "base", pos: y - shift };
}

// ------------------------------------------------------------------------------- liftover (§10.3)
function bisectLeft(a, x) {
  let lo = 0, hi = a.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (a[mid] < x) lo = mid + 1;
    else hi = mid;
  }
  return lo;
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

/** Coordinate mapping through a canonical edit script. */
export class Lifter {
  constructor(edits) {
    this.edits = canonicalize(edits);
    this.starts = this.edits.map((e) => e.pos);
    this.shift = [0];
    for (const e of this.edits) this.shift.push(this.shift[this.shift.length - 1] + e.ins.length - e.del);
  }

  /** New coordinate of base symbol x, or null if x was deleted or replaced. */
  point(x) {
    const k = bisectRight(this.starts, x);
    if (k && x < this.edits[k - 1].pos + this.edits[k - 1].del) return null;
    return x + this.shift[k];
  }

  /** Indices of edits that change the interior of [start, end). */
  touching(start, end) {
    const lo = bisectLeft(this.starts, start);
    const hi = bisectLeft(this.starts, end);
    const out = [];
    if (lo > 0 && this.edits[lo - 1].pos + this.edits[lo - 1].del > start) out.push(lo - 1);
    for (let i = lo; i < hi; i++) {
      const e = this.edits[i];
      if (!(e.pos === start && e.del === 0)) out.push(i);
    }
    return out;
  }

  _left(x) {
    const k = bisectRight(this.starts, x);
    if (k && this.edits[k - 1].pos < x && x < this.edits[k - 1].pos + this.edits[k - 1].del) {
      return this.edits[k - 1].pos + this.shift[k - 1];          // inside an edit: include it
    }
    const kk = bisectLeft(this.starts, x);
    let y = x + this.shift[kk];
    if (kk < this.edits.length && this.edits[kk].pos === x && this.edits[kk].del === 0) y += this.edits[kk].ins.length;
    return y;
  }

  _right(x) {
    const k = bisectRight(this.starts, x);
    if (k && this.edits[k - 1].pos < x && x < this.edits[k - 1].pos + this.edits[k - 1].del) {
      const e = this.edits[k - 1];
      return e.pos + this.shift[k - 1] + e.ins.length;
    }
    return x + this.shift[bisectLeft(this.starts, x)];
  }

  /** New [start, end) of base interval [start, end): strict (null if its interior changed) or loose. */
  interval(start, end, strict = true) {
    if (end <= start || (strict && this.touching(start, end).length)) return null;
    const ns = this._left(start), ne = this._right(end);
    return ne > ns ? [ns, ne] : null;
  }
}

/** Soft-mask runs lifted through an edit script (loose mode) and merged. */
export function liftRuns(runs, edits) {
  const lf = new Lifter(edits);
  const out = [];
  for (const [s, l] of runs) {
    const r = lf.interval(s, s + l, false);
    if (r) out.push([r[0], r[1] - r[0]]);
  }
  return mergeRuns(out);
}

// ------------------------------------------------------------------------------- three-way merge (§10.2)
/** Whether two edits from different sides must be resolved together. */
export function interacts(x, y) {
  const xs = x.pos, xe = x.pos + x.del, ys = y.pos, ye = y.pos + y.del;
  if (x.del && y.del && xs < ye && ys < xe) return true;                       // overlapping replaced spans
  if ((!x.del && ys < xs && xs < ye) || (!y.del && xs < ys && ys < xe)) return true;  // insertion inside the other span
  return x.ins.length > 0 && y.ins.length > 0 && Math.max(xs, ys) <= Math.min(xe, ye);   // touching, both insert
}

/**
 * diff3-style merge at symbol resolution (the reference merge3). Returns { merged, conflicts }:
 * merged is the canonical merged script, or null when there are conflicts. `prefer` is null,
 * "ours" or "theirs".
 */
export function merge3(base, ours, theirs, prefer = null) {
  base = bytesArg(base, "base");
  const items = [
    ...canonicalize(ours, base.length).map((e) => [e, 0]),
    ...canonicalize(theirs, base.length).map((e) => [e, 1]),
  ];
  items.sort((a, b) => a[0].pos - b[0].pos || (a[0].pos + a[0].del) - (b[0].pos + b[0].del) || a[1] - b[1]);
  const parent = items.map((_, i) => i);
  const find = (i) => {
    while (parent[i] !== i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  for (let i = 0; i < items.length; i++) {
    const [ei, si] = items[i];
    const endI = ei.pos + ei.del;
    for (let j = i + 1; j < items.length && items[j][0].pos <= endI; j++) {
      const [ej, sj] = items[j];
      if (sj !== si && interacts(ei, ej)) parent[find(j)] = find(i);
    }
  }
  const clusters = new Map();
  items.forEach((it, i) => {
    const r = find(i);
    if (!clusters.has(r)) clusters.set(r, []);
    clusters.get(r).push(it);
  });
  const groups = [...clusters.values()];
  groups.sort((a, b) => a[0][0].pos - b[0][0].pos || a[0][0].del - b[0][0].del);
  const result = [];
  const conflicts = [];
  for (const members of groups) {
    const sides = new Set(members.map((m) => m[1]));
    if (sides.size === 1) {
      for (const [e] of members) result.push(e);
      continue;
    }
    const S = Math.min(...members.map(([e]) => e.pos));
    const E = Math.max(...members.map(([e]) => e.pos + e.del));
    const baseR = base.slice(S, E);
    const mine = members.filter((m) => m[1] === 0).map((m) => m[0]);
    const other = members.filter((m) => m[1] === 1).map((m) => m[0]);
    const local = (es) => es.map((e) => ({ pos: e.pos - S, del: e.del, ins: e.ins }));
    const oR = apply(baseR, local(mine));
    const tR = apply(baseR, local(other));
    if (equalBytes(oR, tR)) {
      result.push(...mine);
      continue;
    }
    if (baseR.length === oR.length && oR.length === tR.length) {
      const merged = Uint8Array.from(baseR);
      const bad = [];
      for (let k = 0; k < baseR.length; k++) {
        const b = baseR[k], o = oR[k], t = tR[k];
        if (o === t || t === b) merged[k] = o;
        else if (o === b) merged[k] = t;
        else {
          bad.push(k);
          merged[k] = prefer !== "theirs" ? o : t;
        }
      }
      if (bad.length && prefer === null) {
        conflicts.push({ start: S, end: E, base: baseR, ours: oR, theirs: tR, positions: bad.map((k) => S + k) });
        continue;
      }
      for (let k = 0; k < baseR.length; k++) {
        if (merged[k] !== baseR[k]) result.push({ pos: S + k, del: 1, ins: Uint8Array.of(merged[k]) });
      }
      continue;
    }
    if (prefer === "ours") result.push(...mine);
    else if (prefer === "theirs") result.push(...other);
    else conflicts.push({ start: S, end: E, base: baseR, ours: oR, theirs: tR });
  }
  if (conflicts.length) return { merged: null, conflicts };
  return { merged: canonicalize(result, base.length), conflicts: [] };
}

// ------------------------------------------------------------------------------- derivations (§9)
export const OP_SLICE = 1, OP_CONCAT = 2, OP_REVCOMP = 3, OP_TRANSLATE = 4, OP_APPLY = 5, OP_CONVERT = 6;
export const OP_NAMES = Object.freeze({ 1: "slice", 2: "concat", 3: "revcomp", 4: "translate", 5: "apply", 6: "convert" });
const OP_BY_NAME = { slice: 1, concat: 2, revcomp: 3, translate: 4, apply: 5, convert: 6 };

export function opCode(op) {
  if (typeof op === "string") {
    const c = OP_BY_NAME[op.toLowerCase()];
    if (c) return c;
  } else if (OP_NAMES[op]) {
    return op;
  }
  throw new GsqError(`unknown op ${String(op)}`);
}

// NCBI standard code (table 1); table 11 has the same amino acids (it differs in start codons).
const AA1 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const NUC_BIT = { T: 8, C: 2, A: 1, G: 4 };
const AA_CODE = {};
for (let i = 0; i < AA_LETTERS.length; i++) AA_CODE[AA_LETTERS[i]] = i;
const X_CODE = AA_CODE.X, STOP_CODE = AA_CODE["*"];

// CODON[(c1 << 8) | (c2 << 4) | c3] for every triple of nuc codes 0..15: the one residue all
// IUPAC expansions share, else X; a codon with a gap code is X.
const CODON = new Uint8Array(4096);
{
  const t1 = new Uint8Array(4096);
  let i = 0;
  for (const a of "TCAG") for (const b of "TCAG") for (const c of "TCAG") t1[(NUC_BIT[a] << 8) | (NUC_BIT[b] << 4) | NUC_BIT[c]] = AA_CODE[AA1[i++]];
  const expand = (code) => [1, 2, 4, 8].filter((b) => code & b);
  for (let c1 = 0; c1 < 16; c1++) {
    for (let c2 = 0; c2 < 16; c2++) {
      for (let c3 = 0; c3 < 16; c3++) {
        let aa = X_CODE;
        if (c1 && c2 && c3) {
          const seen = new Set();
          for (const x of expand(c1)) for (const y of expand(c2)) for (const z of expand(c3)) seen.add(t1[(x << 8) | (y << 4) | z]);
          if (seen.size === 1) aa = [...seen][0];
        }
        CODON[(c1 << 8) | (c2 << 4) | c3] = aa;
      }
    }
  }
}

export function translateCodon(c1, c2, c3) {
  return CODON[((c1 & 15) << 8) | ((c2 & 15) << 4) | (c3 & 15)];
}

/** Translation from `frame` with NCBI table 1 or 11; with toStop the output ends before the first stop. */
export function translate(codes, frame = 0, table = 1, toStop = false) {
  if (table !== 1 && table !== 11) throw new GsqError("supported genetic codes: 1, 11");
  codes = bytesArg(codes, "codes");
  const out = [];
  for (let i = frame; i < codes.length - 2; i += 3) {
    const aa = CODON[(codes[i] << 8) | (codes[i + 1] << 4) | codes[i + 2]];
    if (toStop && aa === STOP_CODE) break;
    out.push(aa);
  }
  return Uint8Array.from(out);
}

/** Reverse complement of nuc codes. */
export function revcomp(codes) {
  codes = bytesArg(codes, "codes");
  const n = codes.length;
  const out = new Uint8Array(n);
  for (let i = 0; i < n; i++) out[n - 1 - i] = complementCode(codes[i]);
  return out;
}

/** receipt id = K(0x05 | op:u8 | n_inputs:u8 | inputs (32 each) | K(params) | output id:32). */
export function receiptId(op, inputs, params, output) {
  op = opCode(op);
  if (inputs.length > 255) throw new GsqError("too many inputs");
  const ins = inputs.map((x) => bytesN(x, 32, "input id"));
  return keccak256(Uint8Array.of(D_DERIV, op, ins.length), ...ins, keccak256(bytesArg(params, "params")), bytesN(output, 32, "output id"));
}

export function sliceParams(start, end) {
  const p = new Uint8Array(16);
  writeU64(p, 0, toSafeInt(start, "start"));
  writeU64(p, 8, toSafeInt(end, "end"));
  return p;
}

export function translateParams(frame = 0, table = 1, toStop = false) {
  return Uint8Array.of(frame, table, toStop ? 1 : 0);
}

export function convertParams(toProfile) {
  return Uint8Array.of(getProfile(toProfile).id);
}

/**
 * Evaluates op on inputs [{ profile, codes }] with the parameter checks of the contracts
 * (GsqOps): exact parameter lengths, frame 0..2, to_stop 0 or 1, DNA <-> RNA conversion only. For APPLY,
 * `opts.resolveDelta(deltaId, family)` returns the delta's records (checked as §8.1 requires) or
 * its edit script (inserted codes checked against the alphabet). Returns { profile, codes }.
 */
export function runOp(op, inputs, params, opts = {}) {
  op = opCode(op);
  params = bytesArg(params, "params");
  const ins = inputs.map((x) => ({ profile: getProfile(x.profile).id, codes: bytesArg(x.codes, "codes") }));
  const one = () => {
    if (ins.length !== 1) throw new GsqError(`${OP_NAMES[op]} takes one input`);
    return ins[0];
  };
  if (op === OP_SLICE) {
    const x = one();
    if (params.length !== 16) throw new GsqError("slice params are start:u64 | end:u64");
    const s = toSafeInt(new DataView(params.buffer, params.byteOffset).getBigUint64(0));
    const e = toSafeInt(new DataView(params.buffer, params.byteOffset).getBigUint64(8));
    if (!(s >= 0 && s <= e && e <= x.codes.length)) throw new GsqError("slice out of range");
    return { profile: x.profile, codes: x.codes.slice(s, e) };
  }
  if (op === OP_CONCAT) {
    if (!ins.length) throw new GsqError("concat needs inputs");
    if (params.length !== 0) throw new GsqError("concat takes no params");
    if (new Set(ins.map((x) => x.profile)).size !== 1) throw new GsqError("concat needs one profile");
    return { profile: ins[0].profile, codes: concatBytes(...ins.map((x) => x.codes)) };
  }
  if (op === OP_REVCOMP) {
    const x = one();
    if (params.length !== 0) throw new GsqError("revcomp takes no params");
    if (getProfile(x.profile).family !== FAMILY_NUC) throw new GsqError("revcomp needs a nucleotide profile");
    return { profile: x.profile, codes: revcomp(x.codes) };
  }
  if (op === OP_TRANSLATE) {
    const x = one();
    if (params.length !== 3) throw new GsqError("translate params are frame:u8 | table:u8 | to_stop:u8");
    if (getProfile(x.profile).family !== FAMILY_NUC) throw new GsqError("translate needs a nucleotide profile");
    if (params[0] > 2) throw new GsqError("translate frame must be 0..2");
    // one derivation, one receipt id: any other to_stop byte would name the same output twice
    if (params[2] > 1) throw new GsqError("translate to_stop is 0 or 1");
    return { profile: PROTEIN, codes: translate(x.codes, params[0], params[1], params[2] === 1) };
  }
  if (op === OP_APPLY) {
    const x = one();
    if (params.length !== 32) throw new GsqError("apply params are a delta rtree id");
    if (!opts.resolveDelta) throw new GsqError("apply needs resolveDelta");
    const fam = getProfile(x.profile).family;
    const got = opts.resolveDelta(params.slice(), fam);
    const isRecords = Array.isArray(got) && got.length && (got[0] instanceof Uint8Array || typeof got[0] === "string");
    const edits = isRecords ? fromRecords(got, { family: fam }) : got.map(asEdit);
    const [lo, hi] = CODE_LIMITS[fam];
    for (const e of edits) for (const c of e.ins) if (c < lo || c > hi) throw new DeltaError("inserted code outside the alphabet");
    return { profile: x.profile, codes: apply(x.codes, edits) };
  }
  if (op === OP_CONVERT) {
    const x = one();
    if (params.length !== 1) throw new GsqError("convert params are to_profile:u8");
    const to = params[0];
    if (!((x.profile === DNA && to === RNA) || (x.profile === RNA && to === DNA))) throw new GsqError("convert supports DNA <-> RNA");
    return { profile: to, codes: x.codes };
  }
  throw new GsqError("unknown op");
}

/** Recomputes a derivation and returns { output (sequence id), receipt, profile, codes }. */
export function derive(op, inputs, params, opts = {}) {
  const res = runOp(op, inputs, params, opts);
  const output = buildTree(res.codes, res.profile, { objects: false }).id;
  const inputIds = inputs.map((x) => x.id ? bytesN(x.id, 32, "input id") : buildTree(x.codes, x.profile, { objects: false }).id);
  return { output, receipt: receiptId(op, inputIds, params, output), profile: res.profile, codes: res.codes };
}

// ------------------------------------------------------------------------------- metadata, commits, views
const HEX4 = (c) => "\\u" + c.toString(16).padStart(4, "0");
const MAX_META_INT = 9007199254740991;

/**
 * A JSON string literal as §10.1 escapes it: `"` and `\\` with a backslash; \\b \\f \\n \\r \\t;
 * other code points below U+0020 and U+007F as \\u00xx; everything above U+007F as lowercase
 * \\uxxxx per UTF-16 code unit (a surrogate pair above U+FFFF). Unpaired surrogates are refused.
 */
function jsonString(s, isKey) {
  let out = '"';
  for (let i = 0; i < s.length; i++) {
    const c = s.charCodeAt(i);
    if (c >= 0x20 && c < 0x7f) {
      out += c === 0x22 ? '\\"' : c === 0x5c ? "\\\\" : s[i];
      continue;
    }
    if (isKey && c > 0x7f) throw new GsqError("metadata keys must be ASCII strings");
    if (c === 0x0a) out += "\\n";
    else if (c === 0x0d) out += "\\r";
    else if (c === 0x09) out += "\\t";
    else if (c === 0x08) out += "\\b";
    else if (c === 0x0c) out += "\\f";
    else if (c >= 0xd800 && c <= 0xdbff) {
      const d = i + 1 < s.length ? s.charCodeAt(i + 1) : 0;
      if (!(d >= 0xdc00 && d <= 0xdfff)) throw new GsqError("metadata strings must not hold unpaired surrogates");
      out += HEX4(c) + HEX4(d);
      i++;
    } else if (c >= 0xdc00 && c <= 0xdfff) {
      throw new GsqError("metadata strings must not hold unpaired surrogates");
    } else {
      out += HEX4(c);
    }
  }
  return out + '"';
}

/** Arrays and objects nest at most this deep in metadata (§10.1; `[[]]` is two deep). */
export const MAX_META_DEPTH = 32;
const DEPTH_ERROR = `metadata nests arrays and objects at most ${MAX_META_DEPTH} deep`;

/**
 * Canonical JSON of §10.1, equal to Python's json.dumps(value, sort_keys=True, separators=(",",
 * ":"), ensure_ascii=True): null, booleans, integers within ±(2^53 - 1) (numbers, or BigInts in
 * that range), strings of Unicode scalar values, arrays, and plain objects with ASCII keys sorted
 * by byte value, nested at most MAX_META_DEPTH deep; no whitespace; the text is ASCII. Anything
 * else throws a GsqError. For metadata given as JSON text, use canonicalJsonText.
 */
export function canonicalJson(obj) {
  const enc = (o, depth) => {
    if (o === null) return "null";
    if (o === true) return "true";
    if (o === false) return "false";
    if (typeof o === "bigint") {
      if (o > BigInt(MAX_META_INT) || o < -BigInt(MAX_META_INT)) throw new GsqError("metadata integers must lie within ±(2^53 - 1)");
      return o.toString();
    }
    if (typeof o === "number") {
      if (!Number.isInteger(o)) throw new GsqError("metadata numbers must be integers (no floats)");
      if (o > MAX_META_INT || o < -MAX_META_INT) throw new GsqError("metadata integers must lie within ±(2^53 - 1)");
      return String(o === 0 ? 0 : o);
    }
    if (typeof o === "string") return jsonString(o, false);
    if (Array.isArray(o)) {
      if (depth >= MAX_META_DEPTH) throw new GsqError(DEPTH_ERROR);
      return "[" + Array.from(o, (x) => enc(x, depth + 1)).join(",") + "]";    // a hole reads as undefined: refused
    }
    if (typeof o === "object" && (Object.getPrototypeOf(o) === Object.prototype || Object.getPrototypeOf(o) === null)) {
      if (depth >= MAX_META_DEPTH) throw new GsqError(DEPTH_ERROR);
      const keys = Object.keys(o);
      for (const k of keys) if (o[k] === undefined) throw new GsqError("undefined is not a JSON value");
      keys.sort((a, b) => (a < b ? -1 : a > b ? 1 : 0));
      return "{" + keys.map((k) => jsonString(k, true) + ":" + enc(o[k], depth + 1)).join(",") + "}";
    }
    throw new GsqError(`metadata cannot hold a value of type ${typeof o}`);
  };
  try {
    return enc(obj, 0);
  } catch (e) {
    if (e instanceof RangeError) throw new GsqError("metadata too large: " + e.message);
    throw e;
  }
}

/** meta digest = K(0x08 | canonical JSON). */
export function metaDigest(obj) {
  return keccak256(Uint8Array.of(D_META), asciiBytes(canonicalJson(obj)));
}

const isDigit = (c) => c >= 0x30 && c <= 0x39;

/**
 * One pass over a text JSON.parse has accepted: refuses a number written with a fraction or an
 * exponent, a key repeated within one object (keys compared after unescaping), and arrays and
 * objects nested more than MAX_META_DEPTH deep.
 */
function scanMetaText(s) {
  const frames = [];          // per open container: a Set of its keys for an object, null for an array
  let expectKey = false;      // the next string literal is a key of the innermost object
  for (let i = 0; i < s.length; i++) {
    const c = s.charCodeAt(i);
    if (c === 0x22) {
      let j = i + 1;
      while (j < s.length && s.charCodeAt(j) !== 0x22) j += s.charCodeAt(j) === 0x5c ? 2 : 1;
      if (expectKey) {
        const keys = frames[frames.length - 1];
        const key = JSON.parse(s.slice(i, j + 1));
        if (keys.has(key)) throw new GsqError(`repeated key ${JSON.stringify(key)} in metadata`);
        keys.add(key);
        expectKey = false;
      }
      i = j;
    } else if (c === 0x7b || c === 0x5b) {
      if (frames.length >= MAX_META_DEPTH) throw new GsqError(DEPTH_ERROR);
      frames.push(c === 0x7b ? new Set() : null);
      expectKey = c === 0x7b;
    } else if (c === 0x7d || c === 0x5d) {
      frames.pop();
      expectKey = false;
    } else if (c === 0x2c) {
      expectKey = frames.length > 0 && frames[frames.length - 1] !== null;
    } else if (c === 0x2d || isDigit(c)) {
      let j = i + 1;
      for (let d; j < s.length && (isDigit((d = s.charCodeAt(j))) || d === 0x2e || d === 0x65 || d === 0x45 || d === 0x2b || d === 0x2d); j++) {
        if (d === 0x2e || d === 0x65 || d === 0x45) {
          throw new GsqError(`metadata numbers are integers written without a fraction or exponent, not ${s.slice(i, i + 24)}`);
        }
      }
      i = j - 1;
    }
  }
}

/**
 * Metadata read from JSON text as §10.1 asks of every reader, like the reference's
 * parse_metadata_json: `text` is a string, or bytes that must be UTF-8 (decoded strictly); it
 * must not start with a byte-order mark, must be standard JSON (RFC 8259: no NaN, Infinity,
 * comments, trailing commas or raw control characters), must not repeat a key within one object,
 * and must write every number as an integer, without a fraction or exponent (1.0, 1e2 and -0.0
 * are refused; -0 is 0). The value must then meet canonicalJson's rules. Returns the value; any
 * refusal is a GsqError. A lone surrogate code unit in a string (no UTF-8 text holds one) is
 * refused as the lone surrogate code point it is to the reference, even where a JavaScript string
 * would pair it with an escaped half.
 */
export function parseMetadataJson(text) {
  return readMetadata(text)[0];
}

function readMetadata(text) {
  if (typeof text !== "string") {
    let b;
    if (text instanceof Uint8Array) b = text;
    else if (text instanceof ArrayBuffer) b = new Uint8Array(text);
    else if (ArrayBuffer.isView(text)) b = new Uint8Array(text.buffer, text.byteOffset, text.byteLength);
    else throw new GsqError("metadata text must be a string or UTF-8 bytes (a Uint8Array or ArrayBuffer)");
    if (b.length >= 3 && b[0] === 0xef && b[1] === 0xbb && b[2] === 0xbf) throw new GsqError("metadata text must not start with a byte-order mark");
    try {
      text = new TextDecoder("utf-8", { fatal: true, ignoreBOM: true }).decode(b);
    } catch (e) {
      throw new GsqError("metadata text is not UTF-8");
    }
  }
  if (text.charCodeAt(0) === 0xfeff) throw new GsqError("metadata text must not start with a byte-order mark");
  for (let i = 0; i < text.length; i++) {
    const c = text.charCodeAt(i);
    if (c < 0xd800 || c > 0xdfff) continue;
    const d = text.charCodeAt(i + 1);
    if (c > 0xdbff || !(d >= 0xdc00 && d <= 0xdfff)) throw new GsqError("metadata strings must not hold unpaired surrogates");
    i++;
  }
  let v;
  try {
    v = JSON.parse(text, (k, x) => (x === 0 ? 0 : x));        // -0 reads as the integer 0
  } catch (e) {
    throw new GsqError("not a JSON text (RFC 8259): " + (e && e.message));
  }
  scanMetaText(text);
  return [v, canonicalJson(v)];
}

/** Canonical JSON of metadata given as JSON text (a string or UTF-8 bytes): canonicalJson(parseMetadataJson(text)). */
export function canonicalJsonText(text) {
  return readMetadata(text)[1];
}

/** meta digest of metadata given as JSON text (see parseMetadataJson). */
export function metaDigestText(text) {
  return keccak256(Uint8Array.of(D_META), asciiBytes(canonicalJsonText(text)));
}

const ZERO32 = new Uint8Array(32);

/** commit id = K(0x06 | tree:32 | n_parents:u8 | pd:32 | author:20 | time:u64 | meta:32), at most 8 parents. */
export function commitId(tree, parents, author, time, meta) {
  if (parents.length > 8) throw new GsqError("a commit has at most 8 parents");
  let pd = ZERO32;
  for (const p of parents) pd = keccak256(pd, bytesN(p, 32, "parent"));
  const t = new Uint8Array(8);
  writeU64(t, 0, typeof time === "bigint" ? time : toSafeInt(time, "time"));
  return keccak256(Uint8Array.of(D_COMMIT), bytesN(tree, 32, "tree"), Uint8Array.of(parents.length), pd,
    bytesN(author, 20, "author"), t, bytesN(meta, 32, "meta"));
}

/** view id = K(0x04 | seq id:32 | n_layers:u8 | n_layers x (layer_kind:u8 | rtree id:32)); layers are [kind, id]. */
export function viewId(seq, layers) {
  if (layers.length > 255) throw new GsqError("too many layers");
  const parts = [Uint8Array.of(D_VIEW), bytesN(seq, 32, "sequence id"), Uint8Array.of(layers.length)];
  for (const [kind, id] of layers) {
    const k = toSafeInt(kind, "layer kind");
    if (k < 0 || k > 255) throw new GsqError("a layer kind is a byte (0..255)");
    parts.push(Uint8Array.of(k), bytesN(id, 32, "layer id"));
  }
  return keccak256(...parts);
}

// ------------------------------------------------------------------------------- aliases (§11)
/**
 * The letters refget hashes, or null when the alias is undefined: every symbol must render as a
 * letter A-Z (SPEC §11, GsqAlias.vy): no gap or stop, and in TEXT no lowercase, digit or punctuation.
 */
export function refgetText(codes, profile) {
  const txt = renderBytes(codes, profile);
  for (let i = 0; i < txt.length; i++) if (txt[i] < 0x41 || txt[i] > 0x5a) return null;
  return txt;
}

const B64URL = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";

/** Unpadded base64url. */
export function base64url(b) {
  let s = "";
  let i = 0;
  for (; i + 3 <= b.length; i += 3) {
    const v = (b[i] << 16) | (b[i + 1] << 8) | b[i + 2];
    s += B64URL[v >> 18] + B64URL[(v >> 12) & 63] + B64URL[(v >> 6) & 63] + B64URL[v & 63];
  }
  if (b.length - i === 1) {
    const v = b[i] << 16;
    s += B64URL[v >> 18] + B64URL[(v >> 12) & 63];
  } else if (b.length - i === 2) {
    const v = (b[i] << 16) | (b[i + 1] << 8);
    s += B64URL[v >> 18] + B64URL[(v >> 12) & 63] + B64URL[(v >> 6) & 63];
  }
  return s;
}

/** GA4GH sha512t24u digest. */
export function sha512t24u(data) {
  return base64url(sha512(bytesArg(data, "data")).subarray(0, 24));
}

/** GA4GH refget v2 id "SQ." + sha512t24u(letters), or null. */
export function refgetId(codes, profile) {
  const t = refgetText(codes, profile);
  return t === null ? null : "SQ." + sha512t24u(t);
}

/** MD5 of the same letters (refget v1, CRAM M5), lowercase hex, or null. */
export function md5Id(codes, profile) {
  const t = refgetText(codes, profile);
  return t === null ? null : hexOf(md5(t));
}

const B32 = "abcdefghijklmnopqrstuvwxyz234567";

function base32(b) {
  let bits = 0, val = 0, out = "";
  for (let i = 0; i < b.length; i++) {
    val = ((val << 8) | b[i]) & 0xfff;
    bits += 8;
    while (bits >= 5) {
      bits -= 5;
      out += B32[(val >> bits) & 31];
    }
  }
  if (bits) out += B32[(val << (5 - bits)) & 31];
  return out;
}

/** CIDv1 (raw codec, keccak-256 multihash) of the exact hashed preimage of an object. */
export function cidRawKeccak(preimage) {
  return "b" + base32(concatBytes(Uint8Array.of(0x01, 0x55, 0x1b, 0x20), keccak256(bytesArg(preimage, "preimage"))));
}

/** CID of a leaf or record page: the preimage is 0x00 | bytes, so the multihash equals the gl1-seq hash. */
export function leafCid(leafOrPage) {
  return cidRawKeccak(concatBytes(Uint8Array.of(D_LEAF), bytesArg(leafOrPage, "leaf")));
}

/** CID of an internal node (its preimage is the node bytes). */
export function nodeCid(node) {
  return cidRawKeccak(node);
}
