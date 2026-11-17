// One transcript across many genomes: the browser's port of gl1seq/genome/cohort.py, giving the same
// results (genome/ui/check.py compares them, key for key and export for export). Every variant of the
// haplotypes on the transcript, annotated (Sequence Ontology terms and VEP impact, HGVS g./c./n./p.,
// location, cDNA/CDS/protein positions, codons, amino acids) with its carriers and frequencies; every
// haplotype's consequence and protein (read through the 3' UTR when its stop is lost or its frame
// shifts); the distinct proteins and coding sequences; the proteins aligned from the edits; exports.
// Coordinates are 0-based, half-open; a reference is a Ref or Pieces (both answer get(a, b), as the
// genes engine reads a reference); edits are { pos, del, ins } with ins as codes.
import { normalize, buildTree, toHex } from "../../../ports/js/gsq.mjs";
import * as GN from "./genes.mjs";

export const NUC = "-ACMGRSVTWYHKDBN";
const COMP = Uint8Array.of(0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15);
export const MARGIN = 128, SPLICE_FLANK = 8, REGION_FLANK = 20, FLANK = 5000;

export const TERMS = [
  ["splice_acceptor_variant", "HIGH"], ["splice_donor_variant", "HIGH"], ["stop_gained", "HIGH"],
  ["frameshift_variant", "HIGH"], ["stop_lost", "HIGH"], ["start_lost", "HIGH"],
  ["inframe_insertion", "MODERATE"], ["inframe_deletion", "MODERATE"], ["missense_variant", "MODERATE"],
  ["protein_altering_variant", "MODERATE"],
  ["splice_donor_5th_base_variant", "LOW"], ["splice_region_variant", "LOW"], ["splice_donor_region_variant", "LOW"],
  ["splice_polypyrimidine_tract_variant", "LOW"], ["incomplete_terminal_codon_variant", "LOW"],
  ["start_retained_variant", "LOW"], ["stop_retained_variant", "LOW"], ["synonymous_variant", "LOW"],
  ["coding_sequence_variant", "MODIFIER"], ["5_prime_UTR_variant", "MODIFIER"], ["3_prime_UTR_variant", "MODIFIER"],
  ["non_coding_transcript_exon_variant", "MODIFIER"], ["intron_variant", "MODIFIER"], ["NMD_transcript_variant", "MODIFIER"],
  ["non_coding_transcript_variant", "MODIFIER"], ["upstream_gene_variant", "MODIFIER"], ["downstream_gene_variant", "MODIFIER"],
];
export const RANK = Object.fromEntries(TERMS.map(([t], i) => [t, i]));
export const IMPACT = Object.fromEntries(TERMS);
export const IMPACTS = ["HIGH", "MODERATE", "LOW", "MODIFIER"];
const CODING_TERM = { missense: "missense_variant", stop_gained: "stop_gained", stop_lost: "stop_lost", start_lost: "start_lost",
  frameshift: "frameshift_variant", inframe_deletion: "inframe_deletion", inframe_insertion: "inframe_insertion",
  inframe_indel: "protein_altering_variant", protein_altering: "protein_altering_variant" };
const NEUTRAL = ["same", "synonymous"];
const SEVERITY = GN.SEVERITY;

export class CohortError extends Error {}
class RefRange extends RangeError {}

/** c / n rounded to six decimals, half up, in exact integer arithmetic (as cohort.py's ratio). */
export function ratio(c, n) { return n ? Math.floor((2 * c * 1e6 + n) / (2 * n)) / 1e6 : 0; }
/** A ratio as text: fixed point, at most six decimals, no trailing zeros (cohort.py's num). */
export function num(x) { return x.toFixed(6).replace(/0+$/, "").replace(/\.$/, ""); }

// ------------------------------------------------------------------------------- references
/** Reference codes of [start, start + codes.length); `length`: the whole sequence's, when known. */
export class Ref {
  constructor(codes, start = 0, length = null) { this.codes = codes; this.start = start; this.end = start + codes.length; this.length = length; this.hits = []; }
  bounds(x) {
    if (!(this.start <= x && x < this.end)) throw new RefRange(`the reference read [${this.start}, ${this.end}) does not cover ${x}`);
    return [this.start, this.end];
  }
  at(x) { this.bounds(x); return this.codes[x - this.start]; }
  get(a, b) {
    if (b <= a) return new Uint8Array(0);
    if (a < this.start || b > this.end) throw new RefRange(`the reference read [${this.start}, ${this.end}) does not cover [${a}, ${b})`);
    return this.codes.subarray(a - this.start, b - this.start);
  }
}

/** Reference codes of several disjoint stretches [[start, codes]]: a slice must lie in one. */
export class Pieces {
  constructor(pieces, length = null) {
    this.p = [...pieces].sort((x, y) => x[0] - y[0]);
    this.start = this.p.length ? this.p[0][0] : 0;
    this.end = this.p.reduce((m, [s, c]) => Math.max(m, s + c.length), 0);
    this.length = length;
    this.hits = [];
  }
  _find(a, b) {
    let lo = 0, hi = this.p.length - 1;
    while (lo < hi) { const m = (lo + hi + 1) >> 1; if (this.p[m][0] <= a) lo = m; else hi = m - 1; }
    const q = this.p[lo];
    if (!q || q[0] > a || b > q[0] + q[1].length) throw new RefRange(`no stretch of the reference read covers [${a}, ${b})`);
    return q;
  }
  bounds(x) { const [s, c] = this._find(x, x + 1); return [s, s + c.length]; }
  at(x) { const [s, c] = this._find(x, x + 1); return c[x - s]; }
  get(a, b) {
    if (b <= a) return new Uint8Array(0);
    const [s, c] = this._find(a, b);
    return c.subarray(a - s, b - s);
  }
}

export function letters(codes) { let s = ""; for (const c of codes) s += NUC[c]; return s; }
export function rc(codes) { const n = codes.length, out = new Uint8Array(n); for (let i = 0; i < n; i++) out[n - 1 - i] = COMP[codes[i]]; return out; }
const a3 = (x) => GN.AA3[x] || "Xaa";
const eqBytes = (a, b) => a.length === b.length && a.every((x, i) => x === b[i]);
function cmpBytes(a, b) {
  const n = Math.min(a.length, b.length);
  for (let i = 0; i < n; i++) if (a[i] !== b[i]) return a[i] - b[i];
  return a.length - b.length;
}
const cmpStr = (a, b) => (a < b ? -1 : a > b ? 1 : 0);
function concat(parts) {
  let n = 0;
  for (const p of parts) n += p.length;
  const out = new Uint8Array(n);
  let o = 0;
  for (const p of parts) { out.set(p, o); o += p.length; }
  return out;
}
const ex = (sec, phase) => sec.filter((o) => o >= phase).map((o) => o - phase);
const hexKey = (b) => Array.from(b, (x) => x.toString(16).padStart(2, "0")).join("");

// ------------------------------------------------------------------------------- transcript geometry
export class TxMap {
  constructor(gene, t) {
    this.gene = gene; this.t = t;
    this.minus = gene.strand === "-";
    const exs = [...t.exons].map(([s, e]) => [s, e]).sort((x, y) => x[0] - y[0] || x[1] - y[1]);
    this.ex = this.minus ? exs.reverse() : exs;
    this.cum = [0];
    for (const [s, e] of this.ex) this.cum.push(this.cum[this.cum.length - 1] + e - s);
    this.length = this.cum[this.cum.length - 1];
    this.n = this.ex.length;
    this.coding = t.coding;
    if (t.coding) {
      this.c1 = this.tpos(this.minus ? t.cdsEnd - 1 : t.cdsStart);
      this.clast = this.tpos(this.minus ? t.cdsStart : t.cdsEnd - 1);
    }
  }
  exonOf(x) { for (let k = 0; k < this.n; k++) { const [s, e] = this.ex[k]; if (s <= x && x < e) return k; } return -1; }
  tpos(x) {
    const k = this.exonOf(x);
    if (k < 0) throw new CohortError(`${x} is not exonic`);
    const [s, e] = this.ex[k];
    return this.cum[k] + (this.minus ? e - 1 - x : x - s) + 1;
  }
  where(x) {
    const k = this.exonOf(x);
    if (k >= 0) return ["exon", k];
    const first = this.ex[0], last = this.ex[this.n - 1];
    if (this.minus) {
      if (x >= first[1]) return ["up", x - first[1] + 1];
      if (x < last[0]) return ["down", last[0] - x];
      for (let j = 0; j < this.n - 1; j++) if (this.ex[j + 1][1] <= x && x < this.ex[j][0]) return ["intron", j];
    } else {
      if (x < first[0]) return ["up", first[0] - x];
      if (x >= last[1]) return ["down", x - last[1] + 1];
      for (let j = 0; j < this.n - 1; j++) if (this.ex[j][1] <= x && x < this.ex[j + 1][0]) return ["intron", j];
    }
    throw new CohortError(`position ${x} not placed`);
  }
  intron(k) { return this.minus ? [this.ex[k + 1][1], this.ex[k][0]] : [this.ex[k][1], this.ex[k + 1][0]]; }
  intronOffsets(k, x) { const [s, e] = this.intron(k); return this.minus ? [e - x, x - s + 1] : [x - s + 1, e - x]; }
  cnum(tp) {
    if (!this.coding) return tp < 1 ? `-${1 - tp}` : tp > this.length ? `*${tp - this.length}` : String(tp);
    if (tp < this.c1) return `-${this.c1 - tp}`;
    if (tp > this.clast) return `*${tp - this.clast}`;
    return String(tp - this.c1 + 1);
  }
  posText(x) {
    const [w, k] = this.where(x);
    if (w === "exon") return this.cnum(this.tpos(x));
    if (w === "intron") {
      const [d, a] = this.intronOffsets(k, x);
      const up = this.minus ? this.ex[k][0] : this.ex[k][1] - 1;
      const down = this.minus ? this.ex[k + 1][1] - 1 : this.ex[k + 1][0];
      return d <= a ? this.cnum(this.tpos(up)) + `+${d}` : this.cnum(this.tpos(down)) + `-${a}`;
    }
    if (w === "up") return this.cnum(1 - k);
    return this.cnum(this.length + k);
  }
  segment(x) {
    const [w, k] = this.where(x);
    if (w === "exon") return this.ex[k];
    if (w === "intron") return this.intron(k);
    return null;
  }
  label(x) {
    const [w, k] = this.where(x);
    if (w === "exon") return `exon ${k + 1}/${this.n}`;
    if (w === "intron") return `intron ${k + 1}/${this.n - 1}`;
    return w === "up" ? "upstream" : "downstream";
  }
  spanLabel(xs) {
    const exs = new Set(), ins = new Set();
    let up = false, down = false;
    for (const x of xs) {
      const [w, k] = this.where(x);
      if (w === "exon") exs.add(k + 1); else if (w === "intron") ins.add(k + 1); else if (w === "up") up = true; else down = true;
    }
    const parts = up ? ["upstream"] : [];
    const r = (s) => { const a = Math.min(...s), b = Math.max(...s); return s.size === 1 ? String(a) : `${a}-${b}`; };
    if (exs.size) parts.push(`exon ${r(exs)}/${this.n}`);
    if (ins.size) parts.push(`intron ${r(ins)}/${this.n - 1}`);
    if (down) parts.push("downstream");
    return parts.join(", ");
  }
  edge(x, k) {
    const [s, e] = this.ex[k];
    const to5 = this.minus ? e - 1 - x : x - s, to3 = this.minus ? x - s : e - 1 - x;
    return (k > 0 && to5 < 3) || (k < this.n - 1 && to3 < 3);
  }
}

// ------------------------------------------------------------------------------- shifting and describing
const BIG = 2 ** 52;

/** A pure insertion or deletion moved as far as it stays the same change (cohort.py shift). */
export function shift(ref, pos, dl, ins, lo, hi, right) {
  if (!((dl > 0 && !ins.length) || (dl === 0 && ins.length))) return [pos, dl, ins];
  let a, b;
  try { [a, b] = ref.bounds(dl === 0 && !right ? pos - 1 : pos); } catch (e) { if (e instanceof RefRange) return [pos, dl, ins]; throw e; }
  const L = Math.max(lo, a), H = Math.min(hi, b);
  let stopped;
  if (dl > 0) {
    if (right) { while (pos + dl < H && ref.at(pos) === ref.at(pos + dl)) pos++; stopped = pos + dl === H; }
    else { while (pos - 1 >= L && ref.at(pos - 1) === ref.at(pos + dl - 1)) pos--; stopped = pos === L; }
  } else {
    let s = Uint8Array.from(ins);
    if (right) {
      while (L <= pos && pos < H && ref.at(pos) === s[0]) { s = concat([s.subarray(1), [ref.at(pos)]]); pos++; }
      stopped = pos === H;
    } else {
      while (L < pos && pos <= H && ref.at(pos - 1) === s[s.length - 1]) { s = concat([[ref.at(pos - 1)], s.subarray(0, s.length - 1)]); pos--; }
      stopped = pos === L;
    }
    ins = s;
  }
  if (stopped && ref.hits) {
    const short = right ? H === b && b < hi && (ref.length === null || b < ref.length) : L === a && a > lo && a > 0;
    if (short) ref.hits.push(pos);
  }
  return [pos, dl, ins];
}

export function kindOf(dl, ins) {
  if (dl === 1 && ins.length === 1) return "snv";
  if (dl === 0) return "ins";
  if (!ins.length) return "del";
  return dl === ins.length ? "mnv" : "delins";
}

function covers(ref, a, b) { try { ref.get(a, b); return true; } catch (e) { if (e instanceof RefRange) return false; throw e; } }

export function hgvsG(ref, chrom, e) {
  const [pos, dl, ins] = shift(ref, e.pos, e.del, e.ins, 0, BIG, true);
  const k = kindOf(dl, ins);
  if (k === "snv") return `${chrom}:g.${pos + 1}${NUC[ref.at(pos)]}>${NUC[ins[0]]}`;
  if (k === "del") return `${chrom}:g.${pos + 1}${dl === 1 ? "" : "_" + (pos + dl)}del`;
  if (k === "ins") {
    const n = ins.length;
    if (covers(ref, pos - n, pos) && eqBytes(ref.get(pos - n, pos), ins)) return `${chrom}:g.${pos - n + 1}${n === 1 ? "" : "_" + pos}dup`;
    return `${chrom}:g.${pos}_${pos + 1}ins${letters(ins)}`;
  }
  if (dl >= 2 && eqBytes(ins, rc(ref.get(pos, pos + dl)))) return `${chrom}:g.${pos + 1}_${pos + dl}inv`;
  return `${chrom}:g.${pos + 1}${dl === 1 ? "" : "_" + (pos + dl)}delins${letters(ins)}`;
}

export function hgvsTx(ref, m, e) {
  const pre = m.coding ? "c." : "n.";
  let pos = e.pos, dl = e.del, ins = e.ins;
  if (dl === 0 || !ins.length) {
    const x = dl ? pos : (m.minus ? pos - 1 : pos);
    const seg = m.segment(x) || [0, BIG];
    if (seg[0] <= pos && pos + dl <= seg[1]) [pos, dl, ins] = shift(ref, pos, dl, ins, seg[0], seg[1], !m.minus);
  }
  const k = kindOf(dl, ins);
  const firstLast = m.minus ? (a, b) => [b - 1, a] : (a, b) => [a, b - 1];
  const txIns = m.minus ? rc(ins) : ins;
  if (k === "snv") { const r = ref.at(pos); return `${pre}${m.posText(pos)}${m.minus ? NUC[COMP[r]] : NUC[r]}>${letters(txIns)}`; }
  if (k === "ins") {
    const n = ins.length;
    if (m.minus) {
      if (covers(ref, pos, pos + n) && eqBytes(ref.get(pos, pos + n), ins)) {
        const [a, b] = firstLast(pos, pos + n);
        return `${pre}${m.posText(a)}${n === 1 ? "" : "_" + m.posText(b)}dup`;
      }
      return `${pre}${m.posText(pos)}_${m.posText(pos - 1)}ins${letters(txIns)}`;
    }
    if (covers(ref, pos - n, pos) && eqBytes(ref.get(pos - n, pos), ins)) {
      const [a, b] = firstLast(pos - n, pos);
      return `${pre}${m.posText(a)}${n === 1 ? "" : "_" + m.posText(b)}dup`;
    }
    return `${pre}${m.posText(pos - 1)}_${m.posText(pos)}ins${letters(txIns)}`;
  }
  const [a, b] = firstLast(pos, pos + dl);
  const span = m.posText(a) + (dl === 1 ? "" : "_" + m.posText(b));
  if (k === "del") return `${pre}${span}del`;
  if (dl >= 2 && eqBytes(ins, rc(ref.get(pos, pos + dl)))) return `${pre}${span}inv`;
  return `${pre}${span}delins${letters(txIns)}`;
}

export function vcfAlleles(ref, e) {
  const pos = e.pos, dl = e.del, ins = e.ins;
  const r = letters(ref.get(pos, pos + dl)), a = letters(ins);
  if (dl && ins.length) return [pos + 1, r, a];
  if (pos > 0) { const b = NUC[ref.at(pos - 1)]; return [pos, b + r, b + a]; }
  const b = NUC[ref.at(pos + dl)];
  return [1, r + b, a + b];
}

// ------------------------------------------------------------------------------- the coding region read on
export function extIvs(gene, t) {
  const out = [];
  for (const [s, e] of [...t.exons].sort((x, y) => x[0] - y[0])) {
    const [a, b] = gene.strand === "-" ? [s, Math.min(e, t.cdsEnd)] : [Math.max(s, t.cdsStart), e];
    if (b > a) out.push([a, b]);
  }
  return out;
}

export function extCodes(ref, gene, t) {
  const c = concat(extIvs(gene, t).map(([s, e]) => ref.get(s, e)));
  return gene.strand === "-" ? rc(c) : c;
}

export function extEdits(gene, t, edits) {
  const ivs = extIvs(gene, t);
  const total = ivs.reduce((x, [s, e]) => x + e - s, 0);
  const out = [];
  let acc = 0, across = 0;
  for (const [s, e] of ivs) {
    for (const ed of edits) {
      const a = ed.pos, b = ed.pos + ed.del;
      if ((ed.del > 0 && s <= a && b <= e) || (ed.del === 0 && s < a && a < e)) {
        if (gene.strand === "-") out.push({ o: total - (acc + (b - s)), dl: ed.del, ins: rc(ed.ins) });
        else out.push({ o: acc + (a - s), dl: ed.del, ins: ed.ins });
      } else if (ed.del > 0 && a < e && b > s) across++;
    }
    acc += e - s;
  }
  out.sort((x, y) => x.o - y.o || x.dl - y.dl);
  return [out, across];
}

export function readProtein(ext, phase, table, sec) {
  const aa = GN.translate(ext.subarray(phase), table, ex(sec, phase));
  const k = aa.indexOf("*");
  return k < 0 ? [aa, false] : [aa.slice(0, k), true];
}

export function hapProtein(ref, gene, t, edits, ext0 = null) {
  ext0 = ext0 || extCodes(ref, gene, t);
  const [ee, across] = extEdits(gene, t, edits);
  const alt = GN.applyCdsEdits(ext0, ee);
  const sec = ee.length ? GN.secAfter(t.sec, ee) : [...t.sec];
  const [p, complete] = readProtein(alt, t.phase, t.code, sec);
  const h = GN.hapCds(ref, edits, gene, t);
  const n = t.phase + 3 * (p.length + (complete ? 1 : 0));
  return { protein: p, complete, cds: alt.subarray(0, n), edits: ee, uncertain: !!(h.splice || across || h.across) };
}

export function refine(pc, refCds, ext0, ce, t) {
  if (pc.class === "same") return pc;
  const rp = GN.translate(refCds.subarray(t.phase), t.code, ex(t.sec, t.phase));
  const secAlt = GN.secAfter(t.sec, ce);
  const altCds = GN.applyCdsEdits(refCds, ce);
  const lost = rp.endsWith("*") && !rp.slice(0, -1).includes("*") && !["frameshift", "stop_lost", "stop_gained", "start_lost"].includes(pc.class)
    && !GN.translate(altCds.subarray(t.phase), t.code, ex(secAlt, t.phase)).includes("*");
  if (pc.hgvs.endsWith("Ter?)") || lost) {
    const aa = GN.translate(GN.applyCdsEdits(ext0, ce).subarray(t.phase), t.code, ex(secAlt, t.phase));
    if (lost) {
      let i = 0;
      while (i < Math.min(rp.length, aa.length) && rp[i] === aa[i]) i++;
      const q = aa.indexOf("*", i);
      let desc;
      if (i < rp.length && rp[i] === "*") desc = `p.(Ter${i + 1}${i < aa.length ? a3(aa[i]) : ""}extTer${q >= 0 ? q - i : "?"})`;
      else {
        const tail = q >= 0 ? aa.slice(i, q) : aa.slice(i);
        desc = `p.(${a3(rp[i])}${i + 1}_Ter${rp.length}delins${[...tail].map(a3).join("")}${q >= 0 ? "Ter" : ""})`;
      }
      return { class: "stop_lost", hgvs: desc, pos: i + 1 };
    }
    const i = pc.pos - 1, q = aa.indexOf("*", i);
    if (q >= 0) pc = Object.assign({}, pc, { hgvs: pc.hgvs.slice(0, -2) + `${q - i + (pc.class === "frameshift" ? 1 : 0)})` });
  }
  if (pc.class === "synonymous" && ce.length) {
    const k = Math.floor((ce[0].o - t.phase) / 3);
    if (k >= 0 && k < rp.length) pc = Object.assign({}, pc, { hgvs: `p.(${a3(rp[k])}${k + 1}=)`, pos: k + 1 });
  }
  return pc;
}

export function proteinChange(ref, gene, t, edits, refCds = null, ext0 = null) {
  refCds = refCds || GN.cdsCodes(ref, gene, t);
  ext0 = ext0 || extCodes(ref, gene, t);
  const ce = GN.cdsEdits(edits, gene, t);
  const pc = GN.proteinChange(refCds, GN.applyCdsEdits(refCds, ce), t.phase, t.code, t.sec, GN.secAfter(t.sec, ce));
  return refine(pc, refCds, ext0, ce, t);
}

function codons(refCds, altCds, o, dl, nIns, phase, table) {
  const a = o - phase;
  let k0, k1;
  if (dl === 0 && ((a % 3) + 3) % 3 === 0) { k0 = a / 3; k1 = a / 3 - 1; }
  else { k0 = Math.floor(a / 3); k1 = Math.floor((a + Math.max(dl, 1) - 1) / 3); }
  let rseg, aseg, rtxt, atxt;
  if (k1 >= k0) {
    const r0 = phase + 3 * k0, r1 = phase + 3 * (k1 + 1);
    rseg = refCds.subarray(r0, r1); aseg = altCds.subarray(r0, r1 + nIns - dl);
    const off = o - r0;
    rtxt = letters(rseg.subarray(0, off)).toLowerCase() + letters(rseg.subarray(off, off + dl)) + letters(rseg.subarray(off + dl)).toLowerCase();
    atxt = letters(aseg.subarray(0, off)).toLowerCase() + letters(aseg.subarray(off, off + nIns)) + letters(aseg.subarray(off + nIns)).toLowerCase();
  } else {
    rseg = new Uint8Array(0); aseg = altCds.subarray(o, o + nIns);
    rtxt = ""; atxt = letters(aseg);
  }
  const tr = (s) => (s.length ? GN.translate(s, table) + (s.length % 3 ? "X" : "") : "-");
  const ppos = k1 >= k0 ? (k1 === k0 ? `${k0 + 1}` : `${k0 + 1}-${k1 + 1}`) : `${k0}-${k0 + 1}`;
  const cpos = dl ? (dl === 1 ? `${o + 1}` : `${o + 1}-${o + dl}`) : `${o}-${o + 1}`;
  const ra = tr(rseg), aa = tr(aseg);
  return [`${rtxt || "-"}/${atxt || "-"}`, ra === aa ? ra : `${ra}/${aa}`, ppos, cpos];
}

// ------------------------------------------------------------------------------- one variant on one transcript
function touch(ins, offs, lo, hi) {
  if (ins) return lo <= Math.min(...offs) && Math.max(...offs) <= hi;
  return offs.some((o) => lo <= o && o <= hi);
}

function codonBases(m, first) {
  const ivs = GN.cdsIntervals(m.t);
  const txOrder = m.minus ? [...ivs].reverse() : ivs;
  const walk = first ? txOrder : [...txOrder].reverse();
  const pos = [];
  for (const [s, e] of walk) {
    const backwards = m.minus === first;
    if (backwards) { for (let x = e - 1; x >= s; x--) { pos.push(x); if (pos.length === 3) return new Set(pos); } }
    else { for (let x = s; x < e; x++) { pos.push(x); if (pos.length === 3) return new Set(pos); } }
  }
  return new Set(pos);
}

export function annotate(ref, m, e, refCds = null, ext0 = null) {
  const t = m.t, gene = m.gene;
  const ins = e.del === 0;
  const xs = ins ? [e.pos - 1, e.pos] : Array.from({ length: e.del }, (_, i) => e.pos + i);
  const places = xs.map((x) => m.where(x));
  const v = { hgvs_c: hgvsTx(ref, m, e), location: m.spanLabel(xs) };
  const terms = new Set();
  const kinds = places.map(([w]) => w);
  const kset = new Set(kinds);
  const subset = (allowed) => [...kset].every((k) => allowed.includes(k));
  if (ins) {
    if (kset.has("up") && subset(["up", "exon"])) terms.add("upstream_gene_variant");
    else if (kset.has("down") && subset(["down", "exon"])) terms.add("downstream_gene_variant");
  } else {
    if (kset.has("up")) terms.add("upstream_gene_variant");
    if (kset.has("down")) terms.add("downstream_gene_variant");
  }
  const by = new Map();
  xs.forEach((x, i) => { const [w, k] = places[i]; if (w === "intron") { if (!by.has(k)) by.set(k, []); by.get(k).push(m.intronOffsets(k, x)); } });
  for (const offs of by.values()) {
    if (ins && offs.length < 2) continue;
    const ds = offs.map(([d]) => d), as = offs.map(([, a]) => a);
    const donor = touch(ins, ds, 1, 2), acceptor = touch(ins, as, 1, 2);
    if (donor) terms.add("splice_donor_variant");
    if (acceptor) terms.add("splice_acceptor_variant");
    if ((ins && !(donor || acceptor)) || (!ins && offs.some(([d, a]) => d >= 3 && a >= 3))) terms.add("intron_variant");
    if (touch(ins, ds, 5, 5)) terms.add("splice_donor_5th_base_variant");
    if (touch(ins, ds, 3, 6)) terms.add("splice_donor_region_variant");
    if (touch(ins, ds, 3, SPLICE_FLANK) || touch(ins, as, 3, SPLICE_FLANK)) terms.add("splice_region_variant");
    if (touch(ins, as, 3, 17)) terms.add("splice_polypyrimidine_tract_variant");
  }
  const exonIns = ins && kinds[0] === "exon" && kinds[1] === "exon";
  if (ins && kset.has("exon") && kset.has("intron")) terms.add("splice_region_variant");
  const exonic = [];
  xs.forEach((x, i) => { if (places[i][0] === "exon") exonic.push([x, places[i][1]]); });
  if ((exonIns && exonic.every(([x, k]) => m.edge(x, k))) || (!ins && exonic.some(([x, k]) => m.edge(x, k)))) terms.add("splice_region_variant");
  let pc = null;
  if (exonic.length && (exonIns || !ins)) {
    const tps = exonic.map(([x]) => m.tpos(x)).sort((p, q) => p - q);
    v.cdna_pos = tps[0] === tps[tps.length - 1] ? String(tps[0]) : `${tps[0]}-${tps[tps.length - 1]}`;
    if (!m.coding) terms.add("non_coding_transcript_exon_variant");
    else {
      let inCds = false;
      if (ins) {
        if (GN.cdsIntervals(t).some(([s, en]) => s < e.pos && e.pos < en)) inCds = true;
        else terms.add((m.minus ? e.pos >= t.cdsEnd : e.pos <= t.cdsStart) ? "5_prime_UTR_variant" : "3_prime_UTR_variant");
      } else {
        for (const [x] of exonic) {
          if (t.cdsStart <= x && x < t.cdsEnd) inCds = true;
          else terms.add((m.minus ? x >= t.cdsEnd : x < t.cdsStart) ? "5_prime_UTR_variant" : "3_prime_UTR_variant");
        }
      }
      if (inCds) {
        refCds = refCds || GN.cdsCodes(ref, gene, t);
        ext0 = ext0 || extCodes(ref, gene, t);
        const ce = GN.cdsEdits([e], gene, t);
        if (!ce.length) {
          const span = new Set(xs);
          const hits = (s) => [...s].some((x) => span.has(x));
          if (hits(codonBases(m, true)) && !(t.flags & GN.F_START_NF) && t.phase === 0) terms.add("start_lost");
          else if (hits(codonBases(m, false)) && !(t.flags & GN.F_END_NF)) terms.add("stop_lost");
          else terms.add("coding_sequence_variant");
        } else {
          pc = proteinChange(ref, gene, t, [e], refCds, ext0);
          const { o, dl, ins: cins } = ce[0];
          const nCod = Math.floor((refCds.length - t.phase) / 3);
          const k0 = Math.floor((o - t.phase) / 3), k1 = Math.floor((o - t.phase + Math.max(dl, 1) - 1) / 3);
          if (NEUTRAL.includes(pc.class)) {
            if (k1 >= nCod - 1 && !(t.flags & GN.F_END_NF)) terms.add("stop_retained_variant");
            else if (k0 === 0 && !(t.flags & GN.F_START_NF) && t.phase === 0) terms.add("start_retained_variant");
            else terms.add("synonymous_variant");
          } else terms.add(CODING_TERM[pc.class] || "coding_sequence_variant");
          const altCds = GN.applyCdsEdits(refCds, ce);
          [v.codons, v.amino_acids, v.protein_pos, v.cds_pos] = codons(refCds, altCds, o, dl, cins.length, t.phase, t.code);
          const altAa = v.amino_acids.split("/").pop();
          const net = cins.length - dl;
          if ((pc.class === "stop_gained" || pc.class === "stop_lost") && net && net % 3 === 0) terms.add(net > 0 ? "inframe_insertion" : "inframe_deletion");
          if (pc.class === "frameshift" && altAa.includes("*")) terms.add("stop_gained");
          if ((refCds.length - t.phase) % 3 && k1 >= nCod) terms.add("incomplete_terminal_codon_variant");
        }
      }
    }
  }
  if (terms.has("splice_donor_5th_base_variant")) terms.delete("splice_donor_region_variant");
  if (["splice_donor_variant", "splice_acceptor_variant", "splice_donor_region_variant", "splice_donor_5th_base_variant"].some((x) => terms.has(x))) terms.delete("splice_region_variant");
  const insideTx = [...terms].some((x) => x !== "upstream_gene_variant" && x !== "downstream_gene_variant");
  if (t.biotype === "nonsense_mediated_decay" && insideTx) terms.add("NMD_transcript_variant");
  if (!m.coding && insideTx) terms.add("non_coding_transcript_variant");
  v.terms = [...terms].sort((x, y) => RANK[x] - RANK[y]);
  v.impact = v.terms.length ? v.terms.map((x) => IMPACT[x]).sort((x, y) => IMPACTS.indexOf(x) - IMPACTS.indexOf(y))[0] : "MODIFIER";
  if (pc && pc.class !== "same") v.hgvs_p = pc.hgvs;
  return v;
}

// ------------------------------------------------------------------------------- many haplotypes
function merge(ivs) {
  const out = [];
  for (const [s, e] of [...ivs].sort((x, y) => x[0] - y[0] || x[1] - y[1])) {
    const last = out[out.length - 1];
    if (last && s <= last[1]) last[1] = Math.max(last[1], e); else out.push([s, e]);
  }
  return out;
}

export function regionOf(gene, t, mode = "exons", flank = REGION_FLANK) {
  if (mode === "transcript") return [[Math.max(0, t.start - flank), t.end + flank]];
  if (mode === "gene") return [[Math.max(0, Math.min(gene.start, t.start) - FLANK), Math.max(gene.end, t.end) + FLANK]];
  if (mode !== "exons") throw new CohortError(`region mode ${mode} (exons, transcript, gene)`);
  return merge(t.exons.map(([s, e]) => [Math.max(0, s - flank), e + flank]));
}

export function inside(e, ivs) {
  if (e.del === 0) return ivs.some(([x, y]) => x <= e.pos && e.pos <= y);
  return ivs.some(([x, y]) => e.pos < y && e.pos + e.del > x);
}

export function neededReads(gene, t, editLists, mode = "exons", flank = REGION_FLANK, margin = MARGIN, length = null) {
  const ivs = regionOf(gene, t, mode, flank);
  const want = ivs.map(([s, e]) => [s - margin, e + margin]).concat(t.exons.map(([s, e]) => [s - margin, e + margin]));
  for (const edits of editLists) for (const e of edits) if (inside(e, ivs)) want.push([e.pos - margin, e.pos + e.del + margin]);
  const top = length === null ? BIG : length;
  return merge(want.map(([s, e]) => [Math.max(0, s), Math.min(top, e)]));
}

export function proteinId(p) {
  if (!p) return "";
  return toHex(buildTree(normalize(p, "protein").codes, "protein").id);
}

export function shift3(seq, edits) {
  const out = [];
  edits.forEach((ed, i) => {
    let { o, dl, ins } = ed;
    const nxt = i + 1 < edits.length ? edits[i + 1].o : seq.length;
    if (dl > 0 && !ins.length) { while (o + dl < nxt && seq[o] === seq[o + dl]) o++; }
    else if (dl === 0 && ins.length) {
      let s = Uint8Array.from(ins);
      while (o < nxt && seq[o] === s[0]) { s = concat([s.subarray(1), [seq[o]]]); o++; }
      ins = s;
    }
    out.push({ o, dl, ins });
  });
  return out;
}

function hapRow(ref, gene, t, edits, ext0, refCds) {
  const c = GN.consequence(ref, edits, gene, t);
  const changes = (c.changes || []).map((z) => ({ class: z.class, hgvs: z.hgvs, pos: z.pos }));
  let hgvs = c.hgvs || "", cls = c.class;
  if (changes.length) {
    let k = 0;
    for (const grp of GN.editGroups(GN.cdsEdits(edits, gene, t), t.phase)) {
      if (k >= changes.length) break;
      const pc = GN.proteinChange(refCds, GN.applyCdsEdits(refCds, grp), t.phase, t.code, t.sec, GN.secAfter(t.sec, grp));
      if (NEUTRAL.includes(pc.class)) continue;
      const z = refine(Object.assign({}, changes[k]), refCds, ext0, grp, t);
      changes[k] = { class: z.class, hgvs: z.hgvs, pos: z.pos };
      k++;
    }
    let worst = changes[0];
    for (const z of changes.slice(1)) if ((SEVERITY[z.class] || 0) > (SEVERITY[worst.class] || 0)) worst = z;
    hgvs = changes.length === 1 ? changes[0].hgvs : "p.[" + changes.map((z) => z.hgvs.slice(2)).join(";") + "]";
    cls = c.class === "splice" ? c.class : worst.class;
  }
  const row = { class: cls, hgvs, changes, splice: c.splice || 0 };
  if (t.coding) {
    const hp = hapProtein(ref, gene, t, edits, ext0);
    row.complete = hp.complete; row.uncertain = hp.uncertain;
    row._protein = hp.protein; row._cds = hp.cds; row._ee = shift3(ext0, hp.edits);
    let cis = false;
    for (const grp of GN.editGroups(GN.cdsEdits(edits, gene, t), t.phase)) {
      if (grp.length < 2) continue;
      const together = GN.proteinChange(refCds, GN.applyCdsEdits(refCds, grp), t.phase, t.code, t.sec, GN.secAfter(t.sec, grp));
      const alone = grp.map((x) => GN.proteinChange(refCds, GN.applyCdsEdits(refCds, [x]), t.phase, t.code, t.sec, GN.secAfter(t.sec, [x])));
      if (!NEUTRAL.includes(together.class) || alone.some((a) => !NEUTRAL.includes(a.class))) cis = true;
    }
    row.in_cis = cis;
  }
  return row;
}

const editKey = (e) => `${e.pos}:${e.del}:${hexKey(e.ins)}`;

/** The cohort analysis (cohort.py analyse). haps: [{ genome, hap, edits, ploidy }]. */
export function analyse(ref, gene, t, haps, chrom, mode = "exons", flank = REGION_FLANK, uniprot = null, ids = true) {
  const m = new TxMap(gene, t);
  const ivs = regionOf(gene, t, mode, flank);
  const H = [...haps];
  const seen = new Map(), editOf = new Map(), rows = [];
  H.forEach((h, hi) => {
    const mine = h.edits.filter((e) => inside(e, ivs));
    for (const e of mine) {
      const k = editKey(e);
      if (!seen.has(k)) { seen.set(k, []); editOf.set(k, e); }
      seen.get(k).push(hi);
    }
    rows.push(mine);
  });
  const order = [...seen.keys()].sort((x, y) => {
    const a = editOf.get(x), b = editOf.get(y);
    return a.pos - b.pos || a.del - b.del || cmpBytes(a.ins, b.ins);
  });
  const genomes = [];
  for (const h of H) if (!genomes.includes(h.genome)) genomes.push(h.genome);
  const byGenome = new Map(genomes.map((g) => [g, H.map((h, i) => (h.genome === g ? i : -1)).filter((i) => i >= 0)]));
  const an = H.length;
  const refCds = t.coding ? GN.cdsCodes(ref, gene, t) : new Uint8Array(0);
  const ext0 = t.coding ? extCodes(ref, gene, t) : new Uint8Array(0);
  const outVars = [];
  for (const k of order) {
    const e = editOf.get(k);
    const v = { pos: e.pos, del: e.del, ins: letters(e.ins), ref: letters(ref.get(e.pos, e.pos + e.del)), kind: kindOf(e.del, e.ins) };
    const [vp, vr, va] = vcfAlleles(ref, e);
    v.vcf = { pos: vp, ref: vr, alt: va };
    v.hgvs_g = hgvsG(ref, chrom, e);
    Object.assign(v, annotate(ref, m, e, refCds, ext0));
    const car = [...new Set(seen.get(k))].sort((p, q) => p - q);
    const cs = new Set(car);
    v.carriers = car; v.ac = car.length; v.an = an;
    v.af = ratio(car.length, an);
    let hom = 0, het = 0, hemi = 0;
    for (const idx of byGenome.values()) {
      const n = idx.filter((i) => cs.has(i)).length;
      if (n) { if (idx.length === 1) hemi++; else if (n === idx.length) hom++; else het++; }
    }
    v.hom = hom; v.het = het; v.hemi = hemi;
    outVars.push(v);
  }
  const indexOf = new Map(order.map((k, i) => [k, i]));
  const refProt = t.coding ? readProtein(ext0, t.phase, t.code, t.sec)[0] : "";
  const cache = new Map();
  const haplos = H.map((h, hi) => {
    const key = rows[hi].map(editKey).join("|");
    if (!cache.has(key)) cache.set(key, hapRow(ref, gene, t, rows[hi], ext0, refCds));
    return Object.assign({}, cache.get(key), { genome: h.genome, hap: h.hap, ploidy: h.ploidy, variants: rows[hi].map((e) => indexOf.get(editKey(e))) });
  });
  const result = {
    chrom, region: { mode, flank, intervals: ivs.map((x) => [...x]) },
    gene: { id: gene.id, symbol: gene.symbol, biotype: gene.biotype, strand: gene.strand, start: gene.start, end: gene.end, description: gene.description },
    transcript: { id: t.id, name: t.name, biotype: t.biotype, coding: t.coding, protein_id: t.proteinId || "", exons: t.exons.length, tags: t.tags,
                  start: t.start, end: t.end, phase: t.phase, code: t.code },
    genomes: genomes.map((g) => ({ name: g, haplotypes: byGenome.get(g).map((i) => H[i].hap) })),
    haplotypes: haplos, variants: outVars, reference_protein: refProt, _ext_len: ext0.length,
  };
  if (t.coding) {
    result.proteins = distinct(refProt, haplos, uniprot, ids);
    const label = new Map(result.proteins.map((p) => [p.sequence + "|" + p.complete, p.label]));
    for (const row of haplos) row.allele = label.get(row._protein + "|" + row.complete);
    const refRead = hapProtein(ref, gene, t, [], ext0).cds;
    const counts = new Map(), bytesOf = new Map();
    for (const row of haplos) { const k = hexKey(row._cds); counts.set(k, (counts.get(k) || 0) + 1); bytesOf.set(k, row._cds); }
    const cdsLabel = new Map([[hexKey(refRead), "C0"]]);
    for (const k of [...counts.keys()].sort((x, y) => counts.get(y) - counts.get(x) || cmpBytes(bytesOf.get(x), bytesOf.get(y)))) {
      if (!cdsLabel.has(k)) cdsLabel.set(k, "C" + cdsLabel.size);
    }
    for (const row of haplos) row.cds_allele = cdsLabel.get(hexKey(row._cds));
    result.coding_sequences = counts.size;
  }
  result.summary = summary(result);
  return result;
}

function firstDiff(a, b) { let i = 0; while (i < Math.min(a.length, b.length) && a[i] === b[i]) i++; return i; }

function distinct(refProt, haplos, uniprot, ids) {
  const groups = new Map();
  haplos.forEach((r, i) => { const k = r._protein + "|" + r.complete; if (!groups.has(k)) groups.set(k, { p: r._protein, c: r.complete, mem: [] }); groups.get(k).mem.push(i); });
  const n = haplos.length;
  const refKey = groups.has(refProt + "|true") ? refProt + "|true" : groups.has(refProt + "|false") ? refProt + "|false" : null;
  const items = [...groups.entries()].sort(([ka, a], [kb, b]) =>
    (ka !== refKey) - (kb !== refKey) || b.mem.length - a.mem.length || firstDiff(refProt, a.p) - firstDiff(refProt, b.p)
    || cmpStr(a.p, b.p) || (!a.c) - (!b.c));
  const out = [];
  if (refKey === null) {
    out.push({ label: "P0", reference: true, sequence: refProt, complete: true, length: refProt.length, count: 0, af: 0, carriers: [],
               class: "same", hgvs: "p.(=)", changes: [], uncertain: 0, in_cis: 0 });
  }
  let k = 1;
  for (const [key, { p, c, mem }] of items) {
    const rep = haplos[mem[0]], isRef = key === refKey;
    out.push({ label: isRef ? "P0" : "P" + k, reference: isRef, sequence: p, complete: c, length: p.length, count: mem.length,
               af: ratio(mem.length, n), carriers: mem, class: isRef ? "same" : rep.class, hgvs: isRef ? "p.(=)" : rep.hgvs,
               changes: isRef ? [] : rep.changes, uncertain: mem.filter((i) => haplos[i].uncertain).length,
               in_cis: mem.filter((i) => haplos[i].in_cis).length });
    if (!isRef) k++;
  }
  for (const row of out) {
    if (uniprot !== null && uniprot !== undefined) row.uniprot = row.sequence === uniprot;
    if (ids) row.id = proteinId(row.sequence);
  }
  return out;
}

function summary(r) {
  const s = { genomes: r.genomes.length, haplotypes: r.haplotypes.length, variants: r.variants.length,
              by_impact: Object.fromEntries(IMPACTS.map((k) => [k, r.variants.filter((v) => v.impact === k).length])) };
  if (r.proteins) {
    s.proteins = r.proteins.filter((p) => p.count).length;
    s.coding_sequences = r.coding_sequences || 0;
    s.reference_protein_haplotypes = (r.proteins.find((p) => p.reference) || { count: 0 }).count;
    s.in_cis_haplotypes = r.haplotypes.filter((h) => h.in_cis).length;
  }
  return s;
}

// ------------------------------------------------------------------------------- the protein alignment
function baseMap(refLen, edits) {
  const out = [];
  let r = 0;
  for (const { o, dl, ins } of edits) {
    for (let x = r; x < o; x++) out.push(x);
    if (ins.length === dl) for (let x = o; x < o + dl; x++) out.push(x);
    else for (let j = 0; j < ins.length; j++) out.push(null);
    r = o + dl;
  }
  for (let x = r; x < refLen; x++) out.push(x);
  return out;
}

export function residueMap(refLen, edits, phase, altRes, refRes) {
  const bm = baseMap(refLen, edits);
  const out = [];
  let last = -1;
  for (let j = 0; j < altRes; j++) {
    const b = phase + 3 * j;
    const r = b < bm.length ? bm[b] : null;
    let i = null;
    if (r !== null && r >= phase && (r - phase) % 3 === 0) {
      i = (r - phase) / 3;
      if (i >= refRes || i <= last) i = null;
    }
    if (i !== null) last = i;
    out.push(i);
  }
  return out;
}

export function place(rmap, refRes) {
  const col = new Array(refRes).fill(null);
  const ins = new Map();
  const anchors = [];
  rmap.forEach((i, j) => { if (i !== null) anchors.push([j, i]); });
  anchors.push([rmap.length, refRes]);
  let pj = -1, pi = -1;
  for (const [aj, ai] of anchors) {
    const A = [], R = [];
    for (let x = pj + 1; x < aj; x++) A.push(x);
    for (let x = pi + 1; x < ai; x++) R.push(x);
    for (let k = 0; k < Math.min(A.length, R.length); k++) col[R[k]] = A[k];
    if (A.length > R.length) {
      const at = R.length ? R[R.length - 1] : pi;
      if (!ins.has(at)) ins.set(at, []);
      ins.get(at).push(...A.slice(R.length));
    }
    if (ai < refRes) col[ai] = aj;
    pj = aj; pi = ai;
  }
  return [col, ins];
}

export function alignment(result, uniprot = null) {
  const refp = result.reference_protein, R = refp.length, phase = result.transcript.phase || 0;
  const placed = [];
  for (const p of result.proteins || []) {
    if (p.reference || !p.count) continue;
    const rep = result.haplotypes[p.carriers[0]];
    const ee = rep._ee || [];
    const rmap = residueMap(Math.max(result._ext_len || 0, ...ee.map(({ o, dl }) => o + dl), 0), ee, phase, p.sequence.length, R);
    placed.push([p, place(rmap, R)]);
  }
  const width = new Map();
  for (let i = -1; i < R; i++) width.set(i, 0);
  for (const [, [, ins]] of placed) for (const [i, js] of ins) width.set(i, Math.max(width.get(i), js.length));
  const columns = [];
  for (let k = 0; k < width.get(-1); k++) columns.push(["ins", -1, k]);
  for (let i = 0; i < R; i++) { columns.push(["ref", i, 0]); for (let k = 0; k < width.get(i); k++) columns.push(["ins", i, k]); }
  const rows = [{ label: "P0", cells: columns.map((c) => (c[0] === "ref" ? refp[c[1]] : "-")), identity: R ? 1 : 0 }];
  if (uniprot !== null && uniprot.length === R && uniprot !== refp) {
    let same = 0;
    for (let i = 0; i < R; i++) if (uniprot[i] === refp[i]) same++;
    rows.push({ label: "UniProt", cells: columns.map((c) => (c[0] === "ref" ? uniprot[c[1]] : "-")), identity: ratio(same, R) });
  }
  for (const [p, [col, ins]] of placed) {
    const s = p.sequence;
    let same = 0;
    let cells = columns.map(([kind, i, k]) => {
      if (kind === "ref") {
        const j = col[i];
        if (j !== null && s[j] === refp[i]) same++;
        return j !== null ? s[j] : "-";
      }
      const js = ins.get(i) || [];
      return k < js.length ? s[js[k]] : "-";
    });
    let last = -1;
    cells.forEach((x, c) => { if (x !== "-") last = c; });
    cells = cells.slice(0, last + 1).concat(new Array(cells.length - last - 1).fill(""));
    rows.push({ label: p.label, cells, identity: ratio(same, R) });
  }
  return { columns, rows };
}

// ------------------------------------------------------------------------------- exports
function gts(result) {
  const pos = new Map();
  result.haplotypes.forEach((h, i) => { if (!pos.has(h.genome)) pos.set(h.genome, []); pos.get(h.genome).push(i); });
  return result.genomes.map((g) => pos.get(g.name) || []);
}
const gt = (idx, cs) => (idx.length ? idx.map((i) => (cs.has(i) ? "1" : "0")).join("|") : ".");

export function tsv(result) {
  const cols = ["chrom", "pos", "ref", "alt", "hgvs_g", "hgvs_c", "hgvs_p", "consequence", "impact", "location", "cdna_pos", "cds_pos",
    "protein_pos", "amino_acids", "codons", "ac", "an", "af", "hom", "het", "hemi"];
  const G = gts(result);
  const out = [cols.concat(result.genomes.map((g) => g.name)).join("\t")];
  for (const v of result.variants) {
    const cs = new Set(v.carriers);
    const row = [result.chrom, String(v.vcf.pos), v.vcf.ref, v.vcf.alt, v.hgvs_g, result.transcript.id + ":" + v.hgvs_c, v.hgvs_p || "",
      v.terms.join(","), v.impact, v.location, v.cdna_pos || "", v.cds_pos || "", v.protein_pos || "", v.amino_acids || "", v.codons || "",
      String(v.ac), String(v.an), num(v.af), String(v.hom), String(v.het), String(v.hemi)];
    out.push(row.concat(G.map((idx) => gt(idx, cs))).join("\t"));
  }
  return out.join("\n") + "\n";
}

const VCF_ESCAPE = { "%": "%25", ";": "%3B", "=": "%3D", ",": "%2C", " ": "%20", "\t": "%09", "\n": "%0A", "\r": "%0D" };
const enc = (s) => [...String(s)].map((c) => VCF_ESCAPE[c] || c).join("");
const vcfBases = (s) => s.replace(/[^ACGTN]/g, "N");
export const CSQ_FIELDS = "Allele|Consequence|IMPACT|SYMBOL|Feature|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|EXON_INTRON";

export function vcf(result, assembly = "", contigLen = null, source = "gl1seq") {
  const tx = result.transcript.id, pid = result.transcript.protein_id, sym = result.gene.symbol || result.gene.id;
  const lines = ["##fileformat=VCFv4.3", `##source=${source}`];
  if (assembly) lines.push(`##reference=${assembly}`);
  lines.push(`##contig=<ID=${result.chrom}${contigLen ? ",length=" + contigLen : ""}>`);
  lines.push('##INFO=<ID=AC,Number=A,Type=Integer,Description="Haplotypes that carry the allele">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Haplotypes analysed">',
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency among the haplotypes analysed">',
    `##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from gl1-seq. Format: ${CSQ_FIELDS}">`,
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype, phased: the genome\'s haplotype deltas">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + result.genomes.map((g) => g.name).join("\t"));
  const G = gts(result);
  const rows = result.variants.map((v) => {
    const refB = vcfBases(v.vcf.ref), altB = vcfBases(v.vcf.alt), hp = v.hgvs_p || "";
    const csq = [altB, v.terms.join("&"), v.impact, sym, tx, tx + ":" + v.hgvs_c, (pid && hp ? pid + ":" : "") + hp, v.cdna_pos || "",
      v.cds_pos || "", v.protein_pos || "", v.amino_acids || "", v.codons || "", v.location.replace(/ /g, "_")].map(enc).join("|");
    const cs = new Set(v.carriers);
    return [v.vcf.pos, refB, altB, `${result.chrom}\t${v.vcf.pos}\t.\t${refB}\t${altB}\t.\t.\tAC=${v.ac};AN=${v.an};AF=${num(v.af)};CSQ=${csq}\tGT\t${G.map((idx) => gt(idx, cs)).join("\t")}`];
  });
  rows.sort((a, b) => a[0] - b[0] || cmpStr(a[1], b[1]) || cmpStr(a[2], b[2]));
  return lines.concat(rows.map((r) => r[3])).join("\n") + "\n";
}

function carriersText(result, idx, limit = 12) {
  const names = idx.map((i) => `${result.haplotypes[i].genome}.${result.haplotypes[i].hap}`);
  return names.slice(0, limit).join(",") + (names.length > limit ? `,...(${names.length})` : "");
}

const wrapLines = (s, width) => { const out = []; for (let i = 0; i < s.length; i += width) out.push(s.slice(i, i + width)); return out; };

export function fasta(result, width = 60) {
  const g = result.gene, t = result.transcript, n = result.haplotypes.length;
  const out = [];
  for (const p of result.proteins || []) {
    let desc = `${p.label} ${g.symbol || g.id} ${t.id} n=${p.count}/${n} ${p.hgvs}${p.complete ? "" : " no-stop"}${p.id ? " gl1seq=" + p.id : ""}`;
    if (p.carriers.length) desc += " carriers=" + carriersText(result, p.carriers);
    out.push(">" + desc.replace(/\n/g, " "));
    out.push(...wrapLines(p.sequence, width));
  }
  return out.join("\n") + "\n";
}

export function alignedFasta(result, aln = null, width = 60) {
  aln = aln || alignment(result);
  const out = [];
  for (const r of aln.rows) { out.push(">" + r.label); out.push(...wrapLines(r.cells.map((c) => c || "-").join(""), width)); }
  return out.join("\n") + "\n";
}

const STRONG = ["STA", "NEQK", "NHQK", "NDEQ", "QHRK", "MILV", "MILF", "HY", "FYW"];
const WEAK = ["CSA", "ATV", "SAG", "STNK", "STPA", "SGND", "SNDEQK", "NDEQHK", "NEQHRK", "FVLIM", "HFY"];

export function conservation(col) {
  const s = new Set(col);
  if (s.has("-") || s.has("") || !s.size) return " ";
  if (s.size === 1) return "*";
  const within = (g) => [...s].every((x) => g.includes(x));
  if (STRONG.some(within)) return ":";
  if (WEAK.some(within)) return ".";
  return " ";
}

export function clustal(result, aln = null, width = 60) {
  aln = aln || alignment(result);
  const rows = aln.rows.map((r) => [r.label, r.cells.map((c) => c || "-").join("")]);
  const L = rows.length ? rows[0][1].length : 0;
  const pad = Math.max(...rows.map(([x]) => x.length), 4) + 4;
  const out = [`CLUSTAL W (gl1-seq ${result.gene.symbol || result.gene.id} ${result.transcript.id}) multiple sequence alignment`, "", ""];
  for (let i = 0; i < L; i += width) {
    for (const [lab, s] of rows) out.push(lab.padEnd(pad) + s.slice(i, i + width));
    let cons = "";
    for (let k = i; k < Math.min(L, i + width); k++) cons += conservation(rows.map(([, s]) => s[k]));
    out.push(" ".repeat(pad) + cons);
    out.push("");
  }
  return out.join("\n") + "\n";
}

/** The result without its private fields (those starting with an underscore). */
export function publicResult(result) {
  const clean = {};
  for (const [k, v] of Object.entries(result)) if (!k.startsWith("_")) clean[k] = v;
  clean.haplotypes = result.haplotypes.map((h) => Object.fromEntries(Object.entries(h).filter(([k]) => !k.startsWith("_"))));
  return clean;
}

function sortKeys(x) {
  if (Array.isArray(x)) return x.map(sortKeys);
  if (x && typeof x === "object") return Object.fromEntries(Object.keys(x).sort().map((k) => [k, sortKeys(x[k])]));
  return x;
}
export function toJson(result) { return JSON.stringify(sortKeys(publicResult(result)), null, 1); }
