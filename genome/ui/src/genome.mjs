// The genome model over a source: the assembly and its sequences, their overview and soft-mask
// layers, the public genomes and their haplotype deltas, sequence windows, variants, liftover,
// statistics, whole-sequence reconstruction and range proofs. Every id is recomputed from what is
// read (sequence ids, record-tree ids) and every object is checked by the source.
import {
  toHex, fromHex, hexOf, equalBytes, decodeLeaf, decodeNode, decodePage, decodeRecord, readUvarint, unzigzag,
  parseAssemblyRecord, parseMaskRecord, seqId, rtreeId, prove, render,
} from "../../../ports/js/gsq.mjs";
import { parseGeneLayer, parseIndex, parseProteins, LAYER_GENES, LAYER_GENE_INDEX, LAYER_PROTEINS } from "./genes.mjs";

export const LAYER_OVERVIEW = 1, LAYER_MASK = 2;
const ZERO32 = "0x" + "0".repeat(64);

export class ModelError extends Error {}

function u64(b, o) { return Number(new DataView(b.buffer, b.byteOffset + o, 8).getBigUint64(0)); }
function u32(b, o) { return new DataView(b.buffer, b.byteOffset + o, 4).getUint32(0); }
function u16(b, o) { return (b[o] << 8) | b[o + 1]; }
function ascii(b) { return String.fromCharCode(...b); }

/** A manifest record: one sequence and haplotype of a genome (genome/README.md). */
export function parseManifestRecord(r) {
  if (r[0] !== 1) throw new ModelError("manifest record version " + r[0]);
  const ln = r[1];
  if (r.length !== 2 + ln + 105) throw new ModelError("manifest record of " + r.length + " bytes");
  const name = ascii(r.subarray(2, 2 + ln));
  const o = 2 + ln;
  return {
    name, hap: r[o], baseN: u64(r, o + 1), deltaCount: u64(r, o + 9), deltaTop: toHex(r.subarray(o + 17, o + 49)),
    resultN: u64(r, o + 49), resultId: toHex(r.subarray(o + 57, o + 89)),
    snv: u32(r, o + 89), ins: u32(r, o + 93), del: u32(r, o + 97), complex: u32(r, o + 101),
  };
}

/** A layers record: 0x01 | name_len | name | layer:u8 | count:u64 | top:32. */
export function parseLayerRecord(r) {
  if (r[0] !== 1) throw new ModelError("layer record version " + r[0]);
  const ln = r[1];
  if (r.length !== 2 + ln + 41) throw new ModelError("layer record of " + r.length + " bytes");
  const o = 2 + ln;
  return { name: ascii(r.subarray(2, o)), layer: r[o], count: u64(r, o + 1), top: toHex(r.subarray(o + 9, o + 41)) };
}

export function classify(e) {
  if (e.del === 1 && e.ins.length === 1) return "snv";
  if (e.del === 0) return "ins";
  if (e.ins.length === 0) return "del";
  return "complex";
}

export function variantKey(e) {
  return e.pos + ":" + e.del + ":" + hexOf(e.ins);
}

/** Apply sorted, non-overlapping edits to codes (one allocation). */
export function applyEdits(codes, edits) {
  let n = codes.length;
  for (const e of edits) n += e.ins.length - e.del;
  const out = new Uint8Array(n);
  let o = 0, last = 0;
  for (const e of edits) {
    out.set(codes.subarray(last, e.pos), o); o += e.pos - last;
    out.set(e.ins, o); o += e.ins.length;
    last = e.pos + e.del;
  }
  out.set(codes.subarray(last), o);
  return out;
}

/** Index of the first edit whose end (pos + del, at least pos + 1) is after x. */
export function firstAfter(edits, x) {
  let lo = 0, hi = edits.length;
  while (lo < hi) {
    const m = (lo + hi) >> 1;
    if (edits[m].pos + Math.max(edits[m].del, 1) <= x) lo = m + 1; else hi = m;
  }
  return lo;
}

/** Edits that touch [start, end] as region reads count them (an insertion at either end included). */
export function editsTouching(edits, start, end) {
  return edits.filter((d) => (d.del > 0 && d.pos < end && d.pos + d.del > start) || (d.del === 0 && start <= d.pos && d.pos <= end))
    .map((d) => ({ pos: d.pos, del: d.del, ins: d.ins }));
}

export function editsIn(edits, start, end) {
  const out = [];
  for (let k = firstAfter(edits, start); k < edits.length && edits[k].pos < end; k++) out.push(edits[k]);
  return out;
}

// 5.11.17: a haplotype's edits are read for the region on view (Model.hapRegion), not the whole delta
// at once. A region's list holds the edits that touch it, each with its shift, and `base`: the shift
// before its first edit (the net length the edits before the region add), so that coordinates inside
// the region come out as from the whole list.

/** The most records a haplotype's region read takes without being asked: about 170 delta pages. */
export let REGION_RECORDS = 3000;
/** For the page's checks: another limit (the views read it at once). */
export function setRegionRecords(n) { REGION_RECORDS = n; }

/** The window a sequence opens on: 60 kb at its middle. */
export function defaultWindow(n) {
  const c = Math.floor(n / 2);
  return [Math.max(0, c - 30000), Math.min(n, c + 30000)];
}

/** The span read for a window [start, end) of a haplotype's edits: the window and as much again on
 *  each side (`wide` times as much: the span read ahead of a move), rounded out to a power of two at
 *  least the window wide (nearby windows share a span); the window alone when that holds more than
 *  REGION_RECORDS of its records, at the delta's mean density; null when even the window does (its
 *  edits are then read on request: the whole delta). */
export function readSpan(e, start, end, wide = 1) {
  const n = e.baseN;
  start = Math.max(0, Math.min(n, start));
  end = Math.max(start, Math.min(n, end));
  const per = e.deltaCount / Math.max(1, n), w = Math.max(1, end - start);
  let q = 1024;
  while (q < w) q *= 2;
  let lo = Math.max(0, Math.floor((start - wide * w) / q) * q), hi = Math.min(n, Math.ceil((end + wide * w) / q) * q);
  if ((hi - lo) * per > REGION_RECORDS) { lo = start; hi = end; }
  if ((hi - lo) * per > REGION_RECORDS) return null;
  return [lo, hi];
}

/** Whether a haplotype's edits at hand ({ edits, lo, hi, whole }) cover [a, b]. */
export function spanCovers(h, a, b) {
  return !!(h && h.edits) && (h.whole || (h.lo <= a && b <= h.hi));
}

/** Reference coordinate -> haplotype coordinate (deleted bases map to where the deletion is). The
 *  edits may be a region's (x inside it): its `base` is the shift before its first edit. */
export function refToHap(edits, x) {
  let lo = 0, hi = edits.length;
  while (lo < hi) {                  // edits that end at or before x (insertions at x count: they come first)
    const m = (lo + hi) >> 1;
    if (edits[m].pos + edits[m].del <= x) lo = m + 1; else hi = m;
  }
  const shift = lo > 0 ? edits[lo - 1].shiftAfter : (edits.base || 0);
  const e = edits[lo];
  if (e && e.pos <= x && x < e.pos + e.del) return { pos: e.pos + shift + e.ins.length, deleted: true };
  return { pos: x + shift, deleted: false };
}

/** Haplotype coordinate -> reference coordinate, or the insertion it falls in. */
export function hapToRef(edits, y) {
  let lo = 0, hi = edits.length;
  while (lo < hi) {                  // edits whose result start (pos + shift before) is at or before y
    const m = (lo + hi) >> 1;
    if (edits[m].pos + edits[m].shift <= y) lo = m + 1; else hi = m;
  }
  const k = lo - 1;
  if (k >= 0) {
    const e = edits[k], start = e.pos + e.shift;
    if (y < start + e.ins.length) return { kind: "ins", edit: e, offset: y - start, refPos: e.pos };
    return { kind: "base", pos: y - e.shiftAfter };
  }
  return { kind: "base", pos: y - (edits.base || 0) };
}

/** Object reads gathered from many concurrent readers into one getObjects call per turn of the
 *  event loop: the region reads of a thousand haplotypes go out together, a few requests per step. */
export class Batcher {
  constructor(src) { this.src = src; this.pending = new Map(); this.timer = null; this.batches = 0; }
  get(id) {
    const k = hexOf(id);
    const p = this.pending.get(k);
    if (p) return p.promise;
    let resolve, reject;
    const promise = new Promise((res, rej) => { resolve = res; reject = rej; });
    this.pending.set(k, { id, promise, resolve, reject });
    if (!this.timer) this.timer = setTimeout(() => this._flush(), 0);
    return promise;
  }
  async _flush() {
    this.timer = null;
    const batch = [...this.pending.values()];
    this.pending.clear();
    this.batches++;
    try {
      const objs = await this.src.getObjects(batch.map((b) => b.id));
      for (const b of batch) b.resolve(objs.get(hexOf(b.id)));
    } catch (e) { for (const b of batch) b.reject(e); }
  }
}

function recordPosEnd(r) {
  const pos = r[0] * 4294967296 + ((r[1] << 24) >>> 0) + (r[2] << 16) + (r[3] << 8) + r[4];
  return [pos, pos + Number(readUvarint(r, 5)[0])];
}

/** An overview layer's records: per leaf its length, G+C, non-ACGT and soft-masked counts, and leaf
 *  starts. */
function overviewCounts(recs) {
  let leaves = 0;
  for (const r of recs) leaves += r[0];
  const len = new Uint32Array(leaves), gc = new Uint32Array(leaves), nn = new Uint32Array(leaves), masked = new Uint32Array(leaves);
  const starts = new Float64Array(leaves + 1);
  let i = 0;
  for (const r of recs) {
    for (let j = 0; j < r[0]; j++, i++) {
      const o = 1 + 8 * j;
      len[i] = u16(r, o); gc[i] = u16(r, o + 2); nn[i] = u16(r, o + 4); masked[i] = u16(r, o + 6);
      starts[i + 1] = starts[i] + len[i];
    }
  }
  return { leaves, len, gc, nn, masked, starts };
}

/** A delta record's shift_before (the net length its predecessors add). */
function recordShift(r) {
  const [, i1] = readUvarint(r, 5);
  return Number(unzigzag(readUvarint(r, i1)[0]));
}

export class Model {
  constructor(source) {
    this.src = source;
    this.leafCodes = new Map();       // decoded leaves (bounded)
    this.leafBytes = 0;
    this.manifests = new Map();
    this.editCache = new Map();
    this.overviews = new Map();
    this.ovGuess = new Map();         // 5.11.17: overview counts not yet checked, for where region searches look first
    this.fullRefs = new Map();
    this.leafIndexes = new Map();     // per sequence: every leaf's length and start, from the tree's nodes
    this.layerIssues = new Map();     // per sequence: why a layer is not used
    this.geneLayers = new Map();      // per sequence: its genes
    this.assemblyLayers = {};         // the assembly's own layers: the gene index and the proteins
    this.inflight = new Map();        // 5.11.16: key -> the read under way, which a second caller waits for
  }

  /** 5.11.16: one read of `key` at a time: a caller that asks while it is under way waits for it. */
  _shared(key, f) {
    let p = this.inflight.get(key);
    if (!p) {
      p = f().finally(() => { if (this.inflight.get(key) === p) this.inflight.delete(key); });
      this.inflight.set(key, p);
    }
    return p;
  }

  /** `hint`: { genomes: [names], chrom } the view will show first (5.11.16: their manifests and
   *  deltas begin to be read beside the assembly's records; the first four genomes without a hint). */
  async open(hint = {}) {
    this.info = await this.src.init();
    this.allAssemblies = this.src.assemblies();
    this.allGenomes = this.src.genomes();
    if (!this.allAssemblies.length) throw new ModelError("the source holds no assembly");
    const a = this.allAssemblies.find((x) => x.status === 0) || this.allAssemblies[0];
    const want = (hint.genomes || []).filter(Boolean);
    const ours = this.allGenomes.filter((g) => g.assemblyId === a.id && g.status === 0);
    const first = want.length ? ours.filter((g) => want.includes(g.name)) : ours.slice(0, 4);
    this._asm = this.useAssembly(a);
    this._asm.catch(() => {});
    // the genomes the first view shows: their manifests and (5.11.17) the edits of the window it opens
    // on, read while the assembly is (the view asks for the same spans and gets these reads)
    for (const g of first) {
      this.manifest(g).then((es) => {
        const name = hint.chrom || (es[0] && es[0].name);
        for (const e of es) {
          if (e.name !== name) continue;
          const w = hint.window || defaultWindow(e.baseN), sp = readSpan(e, w[0], w[1]);
          if (sp) this.hapRegion(g, e, sp[0], sp[1]).catch(() => {});
        }
      }).catch(() => {});
    }
    await this._asm;
    return this;
  }

  async useAssembly(a) {
    if (!equalBytes(rtreeId(1, a.count, fromHex(a.top)), fromHex(a.id))) throw new ModelError("assembly id does not match its top and count");
    const hasLayers = a.layersTop && a.layersTop !== ZERO32;
    const [recs, layerRecs] = await Promise.all([this.records(a.top, a.count),       // 5.11.16: side by side
      hasLayers ? this.records(a.layersTop, a.layersCount) : Promise.resolve([])]);
    const members = recs.map((r) => {
      const m = parseAssemblyRecord(r);
      return { name: m.name, id: toHex(m.id), n: m.n, maskId: m.mask ? toHex(m.mask) : null };
    });
    const names = new Set();
    for (const m of members) {
      if (names.has(m.name)) throw new ModelError("the assembly repeats the name " + m.name);
      names.add(m.name);
    }
    const seqs = await this.src.sequences(members.map((m) => m.id));
    members.forEach((m, i) => {
      const s = seqs[i];
      if (!s) throw new ModelError(`sequence ${m.name} (${m.id}) is not registered`);
      if (s.n !== m.n || !equalBytes(seqId(s.profile, s.n, fromHex(s.top)), fromHex(m.id))) {
        throw new ModelError(`sequence ${m.name}: the registered top does not give its id`);
      }
      m.top = s.top.toLowerCase();
      m.profile = s.profile;
    });
    const layers = new Map();
    if (hasLayers) {
      for (const r of layerRecs) {
        const l = parseLayerRecord(r);
        if (!layers.has(l.name)) layers.set(l.name, {});
        layers.get(l.name)[{ [LAYER_OVERVIEW]: "overview", [LAYER_MASK]: "mask", [LAYER_GENES]: "genes", [LAYER_GENE_INDEX]: "geneIndex",
          [LAYER_PROTEINS]: "proteins" }[l.layer] || "layer" + l.layer] = l;
      }
    }
    this.overviews.clear(); this.ovGuess.clear(); this.fullRefs.clear(); this.leafIndexes.clear(); this.layerIssues.clear(); this.geneLayers.clear();
    this.assemblyLayers = layers.get("*") || {};
    this._geneIndex = this._proteins = null;
    for (const m of members) {
      const L = Object.assign({}, layers.get(m.name) || {});
      // a soft-mask layer is used only when the assembly's own record names it (the list of layers is
      // registry data that the ids do not cover)
      if (L.mask && !(m.maskId && equalBytes(rtreeId(4, L.mask.count, fromHex(L.mask.top)), fromHex(m.maskId)))) {
        delete L.mask;
        this.layerIssues.set(m.name, "its soft-mask layer is not the one the assembly's record names");
      }
      m.layers = L;
    }
    this.assembly = a;
    this.members = members;
    this.byName = new Map(members.map((m) => [m.name, m]));
    this.genomes = this.allGenomes.filter((g) => g.assemblyId === a.id);
    return members;
  }

  member(name) {
    const m = this.byName.get(name);
    if (!m) throw new ModelError("no sequence " + name);
    return m;
  }

  // --------------------------------------------------------------------------- trees
  /** The leaves (or pages) of a tree that overlap [start, end), in order, each object checked:
   *  node levels step down by one, children lengths add up to their parent's. */
  async walk(top, n, start, end, opts = {}) {
    if (start >= end) return [];
    let cur = [{ id: fromHex(top), off: 0, len: n, level: null }];
    const items = [];
    let fetched = 0;
    while (cur.length) {
      const objs = await this.src.getObjects(cur.map((c) => c.id), opts.low ? { low: true } : undefined);
      const next = [];
      for (const c of cur) {
        const o = objs.get(hexOf(c.id));
        if (opts.keep) opts.keep.set(hexOf(c.id), o.data);
        if (o.kind === "node") {
          const lvl = o.data[1];
          if (c.level !== null && lvl !== c.level) throw new ModelError("a node is not one level below its parent");
          const { children } = decodeNode(o.data);
          let sum = 0;
          for (const ch of children) sum += ch.len;
          if (sum !== c.len) throw new ModelError("a node's children do not add up to its length");
          let p = c.off;
          for (const ch of children) {
            if (p < end && p + ch.len > start) next.push({ id: ch.hash, off: p, len: ch.len, level: lvl - 1 });
            p += ch.len;
          }
        } else {
          if (c.level !== null && c.level !== 0) throw new ModelError("a leaf stands where a node should");
          items.push({ id: c.id, data: o.data, off: c.off, len: c.len });
        }
      }
      fetched += cur.length;
      if (opts.progress) opts.progress(fetched, items.length);
      cur = next;
    }
    items.sort((a, b) => a.off - b.off);
    return items;
  }

  async records(top, count, lo = 0, hi = count, opts = {}) {
    if (count === 0 || lo >= hi) return [];
    const pages = await this.walk(top, count, lo, hi, opts);
    const out = [];
    for (const p of pages) {
      const rs = decodePage(p.data);
      if (rs.length !== p.len) throw new ModelError("a page holds another number of records than its parent says");
      for (let i = 0; i < rs.length; i++) {
        const k = p.off + i;
        if (k >= lo && k < hi) out.push(rs[i]);
      }
    }
    return out;
  }

  _leaf(item) {
    const k = hexOf(item.id);
    let c = this.leafCodes.get(k);
    if (c && c.length !== item.len) throw new ModelError("a leaf's length differs from its parent's record");
    if (!c) {
      c = decodeLeaf(item.data).codes;
      if (c.length !== item.len) throw new ModelError("a leaf's length differs from its parent's record");
      this.leafCodes.set(k, c);
      this.leafBytes += c.length;
      while (this.leafBytes > 256 * 1024 * 1024 && this.leafCodes.size > 1) {
        const [k0, v0] = this.leafCodes.entries().next().value;
        this.leafCodes.delete(k0);
        this.leafBytes -= v0.length;
      }
    }
    return c;
  }

  /** The reference codes of [start, end) of a sequence. */
  async sequence(name, start, end, opts = {}) {
    const m = this.member(name);
    start = Math.max(0, start); end = Math.min(m.n, end);
    const full = this.fullRefs.get(name);
    if (full) return full.subarray(start, end);
    const leaves = await this.walk(m.top, m.n, start, end, opts);
    const out = new Uint8Array(Math.max(0, end - start));
    for (const L of leaves) {
      const c = this._leaf(L);
      const a = Math.max(start, L.off), b = Math.min(end, L.off + L.len);
      out.set(c.subarray(a - L.off, b - L.off), a - start);
    }
    return out;
  }

  /** The whole reference sequence (kept for the session: tools and reconstruction reuse it). */
  async fullSequence(name, progress) {
    let s = this.fullRefs.get(name);
    if (s) return s;
    const m = this.member(name);
    s = await this.sequence(name, 0, m.n, { progress });
    this.fullRefs.set(name, s);
    return s;
  }

  // --------------------------------------------------------------------------- layers
  /** Every leaf's length and start, read from the sequence tree's nodes (the leaves themselves are not
   *  read): the boundaries the sequence id commits to, by which layers are placed. */
  async leafIndex(name) {
    if (this.leafIndexes.has(name)) return this.leafIndexes.get(name);
    return this._shared("leafIndex:" + name, () => this._leafIndex(name));
  }

  async _leafIndex(name) {
    const m = this.member(name);
    const lens = [];
    let cur = [{ id: fromHex(m.top), len: m.n, level: null }];
    while (cur.length) {                       // level by level, in order: level 1's children are the leaves
      const objs = await this.src.getObjects(cur.map((c) => c.id));
      const next = [];
      for (const c of cur) {
        const o = objs.get(hexOf(c.id));
        if (o.kind !== "node") {
          if (c.level !== null) throw new ModelError("a leaf stands where a node should");
          lens.push(c.len);                    // a sequence of one leaf
          continue;
        }
        const lvl = o.data[1];
        if (c.level !== null && lvl !== c.level) throw new ModelError("a node is not one level below its parent");
        const { children } = decodeNode(o.data);
        let sum = 0;
        for (const ch of children) sum += ch.len;
        if (sum !== c.len) throw new ModelError("a node's children do not add up to its length");
        if (lvl === 1) for (const ch of children) lens.push(ch.len);
        else for (const ch of children) next.push({ id: ch.hash, len: ch.len, level: lvl - 1 });
      }
      cur = next;
    }
    const starts = new Float64Array(lens.length + 1);
    for (let i = 0; i < lens.length; i++) starts[i + 1] = starts[i] + lens[i];
    const idx = { leaves: lens.length, len: Uint32Array.from(lens), starts };
    this.leafIndexes.set(name, idx);
    return idx;
  }

  // --------------------------------------------------------------------------- genes and proteins
  /** The genes of a sequence (its gene layer), or null without one. Gene layers are curated data, as
   *  the assembly's list of layers names them: every object is checked, what they say is the curator's. */
  async genes(name) {
    if (this.geneLayers.has(name)) return this.geneLayers.get(name);
    return this._shared("genes:" + name, async () => {
      const L = this.member(name).layers.genes;
      const g = L ? parseGeneLayer(await this.records(L.top, L.count)) : null;
      this.geneLayers.set(name, g);
      return g;
    });
  }

  hasGenes() { return !!this.assemblyLayers.geneIndex || this.members.some((m) => m.layers.genes); }

  /** The assembly's gene index: { meta, rows: [{ symbol, sequence, start, end, gene, record }] }. */
  async geneIndex() {
    if (this._geneIndex) return this._geneIndex;
    return this._shared("geneIndex", async () => {
      const L = this.assemblyLayers.geneIndex;
      this._geneIndex = L ? parseIndex(await this.records(L.top, L.count)) : { meta: {}, rows: [] };
      return this._geneIndex;
    });
  }

  /** The assembly's proteins: { meta, rows, byGene }; each row names a protein sequence tree. */
  async proteins() {
    if (this._proteins) return this._proteins;
    return this._shared("proteins", () => this._readProteins());
  }

  async _readProteins() {
    const L = this.assemblyLayers.proteins;
    const p = L ? parseProteins(await this.records(L.top, L.count)) : { meta: {}, rows: [] };
    p.byGene = new Map();
    for (const r of p.rows) {
      r.id = toHex(seqId(3, r.n, r.top));
      if (!p.byGene.has(r.gene)) p.byGene.set(r.gene, []);
      p.byGene.get(r.gene).push(r);
    }
    this._proteins = p;
    return p;
  }

  /** A protein's residues (letters), read from its sequence tree: every leaf checked, as for DNA. */
  async proteinLetters(row) {
    const leaves = await this.walk(toHex(row.top), row.n, 0, row.n);
    let s = "";
    for (const L of leaves) {
      const c = this._leaf(L);
      s += render(c, "protein");
    }
    if (s.length !== row.n) throw new ModelError(`protein ${row.accession}: ${s.length} residues, ${row.n} recorded`);
    return s;
  }

  /** Why a sequence's layers are not (all) used, or null. */
  layerIssue(name) { return this.layerIssues.get(name) || null; }

  /** Per-leaf length, G+C, non-ACGT and soft-masked counts, and leaf starts (null without the layer).
   *  The leaf lengths must be the sequence tree's; the counts are as registered (Rebuild compares
   *  them with the bases, `overviewCheck`). */
  async overview(name) {
    if (this.overviews.has(name)) return this.overviews.get(name);
    return this._shared("overview:" + name, () => this._overview(name));
  }

  async _overview(name) {
    const m = this.member(name);
    const L = m.layers.overview;
    if (!L) { this.overviews.set(name, null); return null; }
    const [recs, idx] = await Promise.all([this.records(L.top, L.count), this.leafIndex(name)]);   // 5.11.16: side by side
    const ov = overviewCounts(recs);
    let same = ov.leaves === idx.leaves;
    for (let k = 0; same && k < ov.leaves; k++) same = ov.len[k] === idx.len[k];
    if (!same) {
      this.layerIssues.set(name, "its overview layer's leaves are not those of the sequence tree");
      this.overviews.set(name, null);
      return null;
    }
    this.overviews.set(name, ov);
    return ov;
  }

  /** 5.11.17: a sequence's overview counts as a guess of where its bases are (for where a region search
   *  first looks), read without waiting for their check against the sequence tree; the assembly's
   *  layers first (Model.open starts region reads before they are read). Never fails: no guess. */
  _guessFor(name) {
    if (this.overviews.get(name) || this.ovGuess.has(name)) return Promise.resolve();
    return this._shared("guess:" + name, async () => {
      if (this._asm) await this._asm;
      if (this.overviews.get(name) || this.ovGuess.has(name)) return;
      const m = this.byName && this.byName.get(name), L = m && m.layers && m.layers.overview;
      this.ovGuess.set(name, L ? overviewCounts(await this.records(L.top, L.count)) : null);
    }).catch(() => {});
  }

  /** The overview's counts against the bases of the whole sequence: the leaves whose G+C or
   *  non-ACGT counts differ (null without an overview). */
  async overviewCheck(name) {
    const ov = await this.overview(name);
    if (!ov) return null;
    const codes = await this.fullSequence(name);
    let bad = 0;
    for (let i = 0; i < ov.leaves; i++) {
      let gc = 0, nn = 0;
      for (let p = ov.starts[i], e = ov.starts[i + 1]; p < e; p++) {
        const c = codes[p];
        if (c === 2 || c === 4) gc++;
        else if (c !== 1 && c !== 8) nn++;
      }
      if (gc !== ov.gc[i] || nn !== ov.nn[i]) bad++;
    }
    return { leaves: ov.leaves, differ: bad };
  }

  static leafAt(ov, pos) {
    let lo = 0, hi = ov.leaves - 1;
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (ov.starts[mid] <= pos) lo = mid; else hi = mid - 1;
    }
    return lo;
  }

  /** Soft-masked runs [a, b) inside [start, end): the mask layer's record of each leaf, placed at the
   *  leaf's start in the sequence tree. */
  async maskRuns(name, start, end) {
    const m = this.member(name);
    const L = m.layers.mask;
    if (!L || start >= end) return [];
    const idx = await this.leafIndex(name);
    if (L.count !== idx.leaves) throw new ModelError(`the soft-mask layer of ${name} has ${L.count} records for ${idx.leaves} leaves`);
    const i0 = Model.leafAt(idx, start), i1 = Model.leafAt(idx, end - 1);
    const recs = await this.records(L.top, L.count, i0, i1 + 1);
    const out = [];
    recs.forEach((r, j) => {
      const i = i0 + j, base = idx.starts[i];
      for (const [o, l] of parseMaskRecord(r, idx.len[i])) {
        const a = Math.max(start, base + o), b = Math.min(end, base + o + l);
        if (a < b) out.push([a, b]);
      }
    });
    return out;
  }

  // --------------------------------------------------------------------------- genomes
  async manifest(g, opts = {}) {
    if (this.manifests.has(g.id)) return this.manifests.get(g.id);
    if (!equalBytes(rtreeId(6, g.count, fromHex(g.top)), fromHex(g.id))) throw new ModelError(`genome ${g.name}: manifest id does not match`);
    return this._shared("manifest:" + g.id, async () => {
      const entries = (await this.records(g.top, g.count, 0, g.count, opts)).map(parseManifestRecord);
      this.manifests.set(g.id, entries);
      return entries;
    });
  }

  async entries(g, chrom) {
    return (await this.manifest(g)).filter((e) => e.name === chrom);
  }

  /** The edits of one haplotype: {pos, del, ins, shift, shiftAfter}, from its DELTA record tree. */
  async edits(g, e) {
    const key = g.id + "/" + e.name + "/" + e.hap;
    if (this.editCache.has(key)) return this.editCache.get(key);
    return this._shared("edits:" + key, () => this._edits(g, key, e));
  }

  async _edits(g, key, e) {
    const recs = await this.records(e.deltaTop, e.deltaCount, 0, e.deltaCount, { low: true });   // 5.11.16: a bulk read
    // by-reference insertions name registered sequences: read them first (the decoder is synchronous)
    const refs = new Map();
    for (const r of recs) {
      const [, i1] = readUvarint(r, 5);
      const [, i2] = readUvarint(r, i1);
      if (r[i2] === 129) refs.set(hexOf(r.subarray(i2 + 1)), null);
    }
    if (refs.size) await this._insertedSequences(refs);
    const edits = [];
    let shift = 0;
    for (const r of recs) {
      const d = decodeRecord(r, { family: "nuc", resolve: (sid) => refs.get(hexOf(sid)) });
      if (d.shift !== shift) throw new ModelError("delta records: inconsistent shift_before");
      if (edits.length && d.pos <= edits[edits.length - 1].pos + edits[edits.length - 1].del) throw new ModelError("delta records are not canonical");
      shift += d.ins.length - d.del;
      edits.push({ pos: d.pos, del: d.del, ins: d.ins, shift: d.shift, shiftAfter: shift });
    }
    if (e.baseN + shift !== e.resultN) throw new ModelError(`${g.name} ${e.name}/${e.hap}: the delta gives ${e.baseN + shift} codes, the manifest ${e.resultN}`);
    this.editCache.set(key, edits);
    return edits;
  }

  /** The edits of one haplotype that touch [start, end] (deleted bases in [start, end), or an
   *  insertion at a position in [start, end]), reading only the delta pages that hold them, as
   *  gl1seq/genome/reader.py region_edits does: an interpolation search by position for the first edit
   *  whose deleted bases end at or after `start`, alternating with bisection, then the pages up to
   *  `end`. `get(id)` reads one object ({ data, kind }); a Batcher's get gathers many haplotypes' reads. */
  async regionEdits(e, start, end, get = null, opts = {}) {
    get = get || ((id) => this.src.getObject(id));
    const count = e.deltaCount;
    if (!count || end < start) {
      const none = [];
      if (opts.shifts) none.base = count ? e.resultN - e.baseN : 0;   // end < start: not asked for
      return none;
    }
    const top = fromHex(e.deltaTop);
    const pages = new Map();
    // 5.11.16: the tree's nodes read ahead, level by level, each level at once, while there are at most
    // 64 nodes to a level: a probe of the search below then costs one read (its page), not one read per
    // level. A larger tree is read along the probes' paths only, as before.
    for (let level = [top]; level.length && level.length <= 64;) {
      const objs = await Promise.all(level.map((h) => get(h)));
      const next = [];
      for (const o of objs) {
        if (o.kind !== "node" || o.data[1] < 2) continue;       // a level-1 node's children are pages
        for (const ch of decodeNode(o.data).children) next.push(ch.hash);
      }
      level = next;
    }
    const unitAt = async (k) => {
      let h = top, ln = count, off = 0, level = null;
      for (;;) {
        const o = await get(h);
        if (o.kind !== "node") {
          if (level !== null && level !== 0) throw new ModelError("a page stands where a node should");
          return { off, data: o.data, len: ln };
        }
        const { level: lvl, children } = decodeNode(o.data);
        if (level !== null && lvl !== level) throw new ModelError("a node is not one level below its parent");
        let sum = 0;
        for (const ch of children) sum += ch.len;
        if (sum !== ln) throw new ModelError("a node's children do not add up to its length");
        let next = null;
        for (const ch of children) { if (k < off + ch.len) { next = ch; break; } off += ch.len; }
        if (!next) throw new ModelError("a record index outside its tree");
        h = next.hash; ln = next.len; level = lvl - 1;
      }
    };
    const page = async (k) => {
      const u = await unitAt(k);
      if (!pages.has(u.off)) {
        const rs = decodePage(u.data);
        if (rs.length !== u.len) throw new ModelError("a page holds another number of records than its parent says");
        pages.set(u.off, rs);
      }
      return [u.off, pages.get(u.off)];
    };
    // 5.11.17: the first probe where the sequence's sequenced bases put `start` (its overview layer, when
    // the page has read it: records lie only where there are bases), the next three where the density of
    // records in the page just read puts it, then interpolation and bisection in turn, as before (each
    // probe leaves its page out of the range, so the search ends). `opts.guess`: that overview's read,
    // waited for here, after the read-ahead
    if (opts.guess) await opts.guess;
    const frac = this._sequencedFraction(e.name, e.baseN, start);
    let lo = 0, hi = count, loPos = 0, hiPos = Math.max(e.baseN, start + 1), step = 0, first = null;
    let guess = frac === null ? null : Math.floor(count * frac);
    while (lo < hi) {
      let k;
      if (guess !== null && step <= 3) k = guess;
      else k = step % 2 === 0 && hiPos > loPos ? lo + Math.floor((hi - lo) * Math.max(0, start - loPos) / (hiPos - loPos)) : Math.floor((lo + hi) / 2);
      k = Math.min(Math.max(k, lo), hi - 1);
      step++;
      const [off, rs] = await page(k);
      const [lastPos, lastEnd] = recordPosEnd(rs[rs.length - 1]), [firstPos, firstEnd] = recordPosEnd(rs[0]);
      const dens = rs.length / Math.max(1, lastPos - firstPos);          // records a base, about here
      if (lastEnd < start) { lo = off + rs.length; loPos = lastEnd; guess = lo + Math.floor((start - lastEnd) * dens); }
      else if (firstEnd >= start) { hi = off; hiPos = firstPos; guess = hi - 1 - Math.floor((firstPos - start) * dens); }
      else { first = off + rs.findIndex((r) => recordPosEnd(r)[1] >= start); break; }
    }
    if (first === null) first = lo;
    // the records from `first` until one starts after `end`, page after page; 5.11.16: the pages that
    // follow are read ahead, eight at a time (the records of a page say how many there are, so the
    // read-ahead stops at the end of the tree)
    const raw = [];
    let i = first, ahead = 0, firstRec = null;
    for (let stop = false; !stop && i < count;) {
      const [off, rs] = await page(i);
      if (firstRec === null) firstRec = rs[i - off];            // record `first`: its shift is the region's when none touches it
      for (let j = i - off; j < rs.length; j++, i++) {
        if (recordPosEnd(rs[j])[0] > end) { stop = true; break; }
        raw.push(rs[j]);
      }
      if (!stop && i < count && i >= ahead) {
        // the pages of the records the rest of the region holds at this page's density, and a quarter
        // more, all at once (5.11.17: 5.11.16 read eight pages at a time): every fourth record's page,
        // since a page holds at least four records but the tree's last; a page asked for twice is read
        // once. One step for their level-1 nodes, one for the pages, where 5.11.16 took two for every
        // eight pages
        const p0 = recordPosEnd(rs[0])[0], p1 = recordPosEnd(rs[rs.length - 1])[0];
        const dens = rs.length / Math.max(1, p1 - p0);
        const last = Math.min(count, i + Math.min(1024, Math.ceil(Math.max(0, end - p1) * dens * 1.25) + 4));
        const ks = [];
        for (let k = i; k < last; k += 4) ks.push(k);
        ahead = last;
        await Promise.all(ks.map((k) => page(k).catch(() => null)));
      }
    }
    // by-reference insertions name registered sequences: read them first (the decoder is synchronous)
    const refs = new Map();
    for (const r of raw) {
      const [, i1] = readUvarint(r, 5);
      const [, i2] = readUvarint(r, i1);
      if (r[i2] === 129) refs.set(hexOf(r.subarray(i2 + 1)), null);
    }
    if (refs.size) await this._insertedSequences(refs);
    const out = [];
    let prevShift = null, prevEnd = -1, base = null;
    for (const r of raw) {
      const d = decodeRecord(r, { family: "nuc", resolve: (sid) => refs.get(hexOf(sid)) });
      if (prevShift !== null && d.shift !== prevShift) throw new ModelError("delta records: inconsistent shift_before");
      if (d.pos <= prevEnd || !(d.del || d.ins.length)) throw new ModelError("delta records are not canonical");
      const after = d.shift + d.ins.length - d.del;
      prevShift = after; prevEnd = d.pos + d.del;
      // 5.11.17: the shift before the region: that of the first record not wholly before `start`
      // (a deletion that ends at `start` is before it, and does not touch it)
      if (base === null && !(d.del > 0 && d.pos + d.del <= start)) base = d.shift;
      if ((d.del > 0 && d.pos < end && d.pos + d.del > start) || (d.del === 0 && start <= d.pos && d.pos <= end)) {
        out.push(opts.shifts ? { pos: d.pos, del: d.del, ins: d.ins, shift: d.shift, shiftAfter: after } : { pos: d.pos, del: d.del, ins: d.ins });
      }
    }
    if (opts.shifts) {
      if (base === null) {
        // no record of the region: every record read ends at `start`, or none was read; then the shift
        // is that after them, of the next record, or (past the last record) the delta's whole one
        base = raw.length ? prevShift : firstRec ? recordShift(firstRec) : e.resultN - e.baseN;
      }
      out.base = base;
    }
    return out;
  }

  /** 5.11.17: one haplotype's edits that touch [lo, hi], read by position (regionEdits, only the delta
   *  pages that hold them), each with its shift and shiftAfter, the list's `base` the shift before it:
   *  { edits, lo, hi, whole: false }; or its whole delta when that has been read: { whole: true }.
   *  `opts.low`: read after the view's reads (a read ahead of where the view may go). */
  async hapRegion(g, e, lo, hi, opts = {}) {
    const key = g.id + "/" + e.name + "/" + e.hap;
    const all = this.editCache.get(key);
    if (all) return { edits: all, lo: 0, hi: e.baseN, whole: true };
    const low = !!opts.low;
    return this._shared(`region:${key}:${lo}:${hi}:${low}`, async () => {
      const edits = await this.regionEdits(e, lo, hi, low ? (id) => this.src.getObject(id, { low: true }) : null, { shifts: true, guess: this._guessFor(e.name) });
      return { edits, lo, hi, whole: false };
    });
  }

  /** The share of a sequence's sequenced bases (not N) before x, from its overview layer when the page
   *  has read it, or null: where a region search first looks. A guess only: the search reads the pages. */
  _sequencedFraction(name, n, x) {
    const ov = this.overviews.get(name) || this.ovGuess.get(name);
    if (!ov || ov.starts[ov.leaves] !== n) return null;
    if (!ov.seqBefore) {
      const c = new Float64Array(ov.leaves + 1);
      for (let i = 0; i < ov.leaves; i++) c[i + 1] = c[i] + Math.max(0, ov.len[i] - ov.nn[i]);
      ov.seqBefore = c;
    }
    const total = ov.seqBefore[ov.leaves];
    if (!(total > 0)) return null;
    const p = Math.max(0, Math.min(n - 1, x)), i = Model.leafAt(ov, p);
    const part = ov.len[i] ? ((p - ov.starts[i]) / ov.len[i]) * Math.max(0, ov.len[i] - ov.nn[i]) : 0;
    return Math.min(1, Math.max(0, (ov.seqBefore[i] + part) / total));
  }

  /** Every haplotype the genomes have of `chrom`, with its edits that touch [lo, hi], read by region
   *  for all of them at once (one Batcher): [{ genome, hap, ploidy, edits }], genome by genome. */
  async cohortHaplotypes(genomes, chrom, lo, hi, progress = null) {
    const b = new Batcher(this.src);
    const mans = await Promise.all(genomes.map((g) => this.entries(g, chrom)));
    const list = [];
    genomes.forEach((g, i) => { for (const e of mans[i]) list.push({ g, e, ploidy: mans[i].length }); });
    let done = 0;
    const haps = await Promise.all(list.map(async ({ g, e, ploidy }) => {
      const key = g.id + "/" + e.name + "/" + e.hap;
      const whole = this.editCache.get(key);
      const edits = whole ? editsTouching(whole, lo, hi) : await this.regionEdits(e, lo, hi, (id) => b.get(id));
      done++;
      if (progress) progress(done, list.length);
      return { genome: g.name, hap: e.hap, ploidy, edits };
    }));
    return { haps, batches: b.batches };
  }

  /** The sequences that by-reference insertions name (registered, each checked against its id), read
   *  side by side into `refs` (hex id -> codes). */
  async _insertedSequences(refs) {
    const ids = [...refs.keys()].map((k) => "0x" + k);
    const seqs = await this.src.sequences(ids);
    await Promise.all(ids.map(async (id, i) => {
      const s = seqs[i];
      if (!s || !equalBytes(seqId(s.profile, s.n, fromHex(s.top)), fromHex(id))) throw new ModelError("an insertion names an unregistered sequence");
      const leaves = await this.walk(s.top, s.n, 0, s.n);
      const codes = new Uint8Array(s.n);
      for (const L of leaves) codes.set(this._leaf(L), L.off);
      refs.set(id.slice(2), codes);
    }));
  }

  /** 5.11.16: the manifests of an assembly's genomes when there are at most `limit` of them (a page or
   *  two each), read once the first view is drawn, so that ticking a genome waits only for its delta. */
  prefetchManifests(limit = 16) {
    if (this.genomes.length <= limit) for (const g of this.genomes) this.manifest(g, { low: true }).catch(() => {});
  }

  /** {hap -> edits} of every haplotype a genome has for a sequence. */
  async haplotypes(g, chrom) {
    const es = await this.entries(g, chrom);
    const all = await Promise.all(es.map((e) => this.edits(g, e)));         // 5.11.16: the haplotypes side by side
    const out = new Map();
    es.forEach((e, i) => out.set(e.hap, { entry: e, edits: all[i] }));
    return out;
  }

  // --------------------------------------------------------------------------- analyses
  /** Counts by class, heterozygous and homozygous sites, transitions and transversions (with codes). */
  static stats(haps, ref = null, start = 0) {
    const s = { snv: 0, ins: 0, del: 0, complex: 0, sites: 0, het: 0, hom: 0, ts: 0, tv: 0, indelLengths: new Map() };
    const keys = new Map();
    for (const [h, { edits }] of haps) {
      for (const e of edits) {
        s[classify(e)]++;
        const k = variantKey(e);
        keys.set(k, (keys.get(k) || 0) + 1);
        const c = classify(e);
        if (c === "ins" || c === "del") {
          const l = c === "ins" ? e.ins.length : -e.del;
          s.indelLengths.set(l, (s.indelLengths.get(l) || 0) + 1);
        }
        if (c === "snv" && ref && e.pos >= start && e.pos - start < ref.length) {
          const r = ref[e.pos - start], a = e.ins[0];
          const pur = (x) => x === 1 || x === 4;
          if ((pur(r) && pur(a)) || (!pur(r) && !pur(a))) s.ts++; else s.tv++;
        }
      }
    }
    s.sites = keys.size;
    if (haps.size === 2) for (const v of keys.values()) (v === 2 ? s.hom++ : s.het++);
    else s.hom = keys.size;
    return s;
  }

  /** Haplotype sequence of a window of the reference: [ref start, end) through one haplotype. */
  static haplotypeWindow(ref, start, edits) {
    const end = start + ref.length;
    const es = editsIn(edits, start, end);
    const parts = [];
    let last = start;
    for (const e of es) {
      const a = Math.max(e.pos, start);
      if (a > last) parts.push(ref.subarray(last - start, a - start));
      if (e.pos >= start) parts.push(e.ins);
      last = Math.min(end, Math.max(last, e.pos + e.del));
    }
    if (last < end) parts.push(ref.subarray(last - start));
    let n = 0;
    for (const p of parts) n += p.length;
    const out = new Uint8Array(n);
    let o = 0;
    for (const p of parts) { out.set(p, o); o += p.length; }
    return out;
  }

  /** Range proof of [start, end) of a reference sequence (SPEC §6), from the objects alone. */
  async proof(name, start, end) {
    const m = this.member(name);
    const keep = new Map();
    await this.walk(m.top, m.n, start, end, { keep });
    const topBytes = keep.get(m.top.slice(2));
    const depth = topBytes && topBytes.length >= 43 && topBytes[0] === 1 && topBytes.length === 3 + 40 * topBytes[2] ? topBytes[1] : 0;
    const lite = {
      profile: m.profile, n: m.n, top: fromHex(m.top), depth, id: fromHex(m.id),
      object: (h) => { const v = keep.get(hexOf(h)); if (!v) throw new ModelError("object missing for the proof"); return v; },
    };
    return prove(lite, start, end);
  }

  /** The text of codes (IUPAC letters). */
  static text(codes) { return render(codes, 1); }
}
