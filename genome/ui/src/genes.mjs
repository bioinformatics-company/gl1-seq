// Genes, transcripts, translation and protein consequences: the browser's port of
// gl1seq/genome/genes.py (genome/ui/check.py compares the two on every designed and real gene).
// Coordinates are 0-based and half-open; a reference window is { codes, start }.

export class GeneError extends Error {}

export const LAYER_GENES = 3, LAYER_GENE_INDEX = 4, LAYER_PROTEINS = 5;
export const TAGS = [["basic", 1], ["MANE Select", 2], ["MANE Plus Clinical", 4], ["Ensembl canonical", 8], ["CCDS", 16],
  ["RefSeq Select", 32], ["APPRIS principal", 64], ["GENCODE primary", 128]];
export const F_START_NF = 1, F_END_NF = 2, F_STOP_FROM_SEQUENCE = 4, F_CODING = 8;
const STRAND_OF = ["+", "-", "."];

// ------------------------------------------------------------------------------- genetic codes
const BASES = "TCAG";
export const STANDARD = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
export const CODES = {
  1: ["Standard", {}], 2: ["Vertebrate mitochondrial", { AGA: "*", AGG: "*", ATA: "M", TGA: "W" }],
  3: ["Yeast mitochondrial", { ATA: "M", CTT: "T", CTC: "T", CTA: "T", CTG: "T", TGA: "W" }],
  4: ["Mold, protozoan, coelenterate mitochondrial; Mycoplasma", { TGA: "W" }],
  5: ["Invertebrate mitochondrial", { AGA: "S", AGG: "S", ATA: "M", TGA: "W" }],
  6: ["Ciliate, dasycladacean, Hexamita nuclear", { TAA: "Q", TAG: "Q" }],
  9: ["Echinoderm and flatworm mitochondrial", { AAA: "N", AGA: "S", AGG: "S", TGA: "W" }],
  10: ["Euplotid nuclear", { TGA: "C" }],
  11: ["Bacterial, archaeal and plant plastid", {}],
  12: ["Alternative yeast nuclear", { CTG: "S" }],
  13: ["Ascidian mitochondrial", { AGA: "G", AGG: "G", ATA: "M", TGA: "W" }],
  14: ["Alternative flatworm mitochondrial", { AAA: "N", AGA: "S", AGG: "S", TAA: "Y", TGA: "W" }],
  16: ["Chlorophycean mitochondrial", { TAG: "L" }],
  21: ["Trematode mitochondrial", { TGA: "W", ATA: "M", AGA: "S", AGG: "S", AAA: "N" }],
  22: ["Scenedesmus obliquus mitochondrial", { TCA: "*", TAG: "L" }],
  23: ["Thraustochytrium mitochondrial", { TTA: "*" }],
  24: ["Rhabdopleuridae mitochondrial", { AGA: "S", AGG: "K", TGA: "W" }],
  25: ["Candidate division SR1 and Gracilibacteria", { TGA: "G" }],
  26: ["Pachysolen tannophilus nuclear", { CTG: "A" }],
};
const NUC_BIT = { A: 1, C: 2, G: 4, T: 8 };

export function codeTable(table) {
  const c = CODES[table];
  if (!c) throw new GeneError(`genetic code table ${table} is not supported`);
  const aa = STANDARD.split("");
  for (const [codon, r] of Object.entries(c[1])) aa[BASES.indexOf(codon[0]) * 16 + BASES.indexOf(codon[1]) * 4 + BASES.indexOf(codon[2])] = r;
  return aa.join("");
}

const LUTS = new Map();
/** Residue letter of every triple of gl1-seq nucleotide codes (c1 << 8 | c2 << 4 | c3): the residue
 *  all IUPAC expansions share, else X; a gap code gives X. */
export function codonLut(table) {
  let lut = LUTS.get(table);
  if (lut) return lut;
  const t = codeTable(table);
  const one = new Map();
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) for (let k = 0; k < 4; k++)
    one.set((NUC_BIT[BASES[i]] << 8) | (NUC_BIT[BASES[j]] << 4) | NUC_BIT[BASES[k]], t[i * 16 + j * 4 + k]);
  const expand = (x) => [1, 2, 4, 8].filter((b) => x & b);
  lut = new Array(4096).fill("X");
  for (let c1 = 1; c1 < 16; c1++) for (let c2 = 1; c2 < 16; c2++) for (let c3 = 1; c3 < 16; c3++) {
    const seen = new Set();
    for (const x of expand(c1)) for (const y of expand(c2)) for (const z of expand(c3)) seen.add(one.get((x << 8) | (y << 4) | z));
    if (seen.size === 1) lut[(c1 << 8) | (c2 << 4) | c3] = [...seen][0];
  }
  LUTS.set(table, lut);
  return lut;
}

/** Residues of nucleotide codes read from their first base; `exceptions`: codon offsets read as U. */
export function translate(codes, table = 1, exceptions = []) {
  const lut = codonLut(table);
  const out = [];
  for (let i = 0; i + 2 < codes.length; i += 3) out.push(lut[(codes[i] << 8) | (codes[i + 1] << 4) | codes[i + 2]]);
  for (const o of exceptions) if (o % 3 === 0 && o / 3 < out.length) out[o / 3] = "U";
  return out.join("");
}

const COMPLEMENT = Uint8Array.of(0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15);
export function revcomp(codes) {
  const n = codes.length, out = new Uint8Array(n);
  for (let i = 0; i < n; i++) out[n - 1 - i] = COMPLEMENT[codes[i]];
  return out;
}

function concat(parts) {
  let n = 0;
  for (const p of parts) n += p.length;
  const out = new Uint8Array(n);
  let o = 0;
  for (const p of parts) { out.set(p, o); o += p.length; }
  return out;
}

// a reference is a window { codes, start } or pieces of a sequence { get(a, b) } (the page reads a
// gene's exons only: every slice taken here lies inside one exon)
const slice = (ref, a, b) => (ref.get ? ref.get(a, b) : ref.codes.subarray(a - ref.start, b - ref.start));

// ------------------------------------------------------------------------------- records
class Reader {
  constructor(b, i = 0) { this.b = b; this.i = i; }
  u(n) {
    if (this.i + n > this.b.length) throw new GeneError("record ends early");
    let v = 0;
    for (let k = 0; k < n; k++) v = v * 256 + this.b[this.i + k];
    this.i += n;
    return v;
  }
  s(n = 1) {
    const ln = this.u(n);
    if (this.i + ln > this.b.length) throw new GeneError("record ends early");
    const v = new TextDecoder("utf-8", { fatal: true }).decode(this.b.subarray(this.i, this.i + ln));
    this.i += ln;
    return v;
  }
  v() {
    let x = 0, mul = 1;
    for (let k = 0; k < 10; k++) {
      if (this.i >= this.b.length) throw new GeneError("truncated varint");
      const c = this.b[this.i++];
      x += (c & 0x7f) * mul;
      if (c < 0x80) {
        if (k > 0 && c === 0) throw new GeneError("non-minimal varint");
        return x;
      }
      mul *= 128;
    }
    throw new GeneError("varint too long");
  }
  end() { if (this.i !== this.b.length) throw new GeneError(`${this.b.length - this.i} bytes after a record's fields`); }
}

/** A sequence's gene layer: [{ id, symbol, biotype, description, start, end, strand, transcripts }]. */
export function parseGeneLayer(records) {
  const genes = [];
  let want = 0;
  for (const r of records) {
    if (r[0] === 1) {
      if (want) throw new GeneError(`gene ${genes[genes.length - 1].id}: ${want} transcript records missing`);
      const x = new Reader(r, 1);
      const start = x.u(5), end = x.u(5), strand = STRAND_OF[x.u(1)] || ".";
      const g = { id: x.s(), symbol: x.s(), biotype: x.s(), description: x.s(2), start, end, strand, transcripts: [] };
      if (end < start) throw new GeneError(`gene ${g.id} ends before it starts`);
      want = x.u(2);
      x.end();
      genes.push(g);
    } else if (r[0] === 2) {
      if (!want) throw new GeneError("a transcript record without its gene");
      const x = new Reader(r, 1);
      const t = { id: x.s(), name: x.s(), biotype: x.s(), tags: x.u(2), proteinId: x.s() };
      t.start = x.u(5); t.end = x.u(5); t.cdsStart = x.u(5); t.cdsEnd = x.u(5);
      t.phase = x.u(1); t.code = x.u(1); t.flags = x.u(1);
      t.exons = [];
      let prev = t.start;
      for (let k = x.u(2); k > 0; k--) {
        const gap = x.v(), ln = x.v();
        t.exons.push([prev + gap, prev + gap + ln]);
        prev += gap + ln;
      }
      t.sec = [];
      for (let k = x.u(1); k > 0; k--) t.sec.push(x.v());
      x.end();
      t.coding = t.cdsEnd > t.cdsStart;
      if (t.phase > 2 || !CODES[t.code] || prev > t.end) throw new GeneError(`transcript ${t.id}: a malformed record`);
      genes[genes.length - 1].transcripts.push(t);
      want--;
    } else throw new GeneError(`a gene layer record of kind ${r[0]}`);
  }
  if (want) throw new GeneError("the gene layer ends inside a gene");
  return genes;
}

export function parseMeta(r) {
  if (!r || r[0] !== 0) throw new GeneError("the first record is not the layer's metadata");
  return JSON.parse(new TextDecoder("utf-8", { fatal: true }).decode(r.subarray(1)));
}

export function parseIndex(records) {
  const meta = parseMeta(records[0]);
  const rows = records.slice(1).map((r) => {
    const x = new Reader(r, 1);
    const e = { symbol: x.s(), sequence: x.s(), start: x.u(5), end: x.u(5), gene: x.s(), record: x.u(4) };
    x.end();
    return e;
  });
  return { meta, rows };
}

export function parseProteins(records) {
  const meta = parseMeta(records[0]);
  const rows = records.slice(1).map((r) => {
    const x = new Reader(r, 1);
    const e = { accession: x.s(), entry: x.s(), gene: x.s(), reviewed: !!x.u(1), name: x.s(2), n: x.u(4) };
    if (x.i + 32 > r.length) throw new GeneError("record ends early");
    e.top = r.slice(x.i, x.i + 32);
    x.i += 32;
    x.end();
    return e;
  });
  return { meta, rows };
}

export function tagNames(bits) { return TAGS.filter(([, b]) => bits & b).map(([n]) => n); }

// ------------------------------------------------------------------------------- transcripts
export function cdsIntervals(t) {
  const out = [];
  for (const [s, e] of t.exons) {
    const a = Math.max(s, t.cdsStart), b = Math.min(e, t.cdsEnd);
    if (b > a) out.push([a, b]);
  }
  return out;
}

export function spliced(ref, intervals, strand) {
  const c = concat(intervals.map(([s, e]) => slice(ref, s, e)));
  return strand === "-" ? revcomp(c) : c;
}

export function cdsCodes(ref, gene, t) { return spliced(ref, cdsIntervals(t), gene.strand); }

/** The transcript's translation on the reference, from its phase (stops shown as *). */
export function protein(ref, gene, t) {
  if (!t.coding) return "";
  const c = cdsCodes(ref, gene, t);
  return translate(c.subarray(t.phase), t.code, t.sec.filter((o) => o >= t.phase).map((o) => o - t.phase));
}

/** Exonic length, CDS length (stop codon included) and the protein's length (stop excluded). */
export function lengths(t) {
  const ex = t.exons.reduce((a, [s, e]) => a + e - s, 0);
  const cds = cdsIntervals(t).reduce((a, [s, e]) => a + e - s, 0);
  return { exonic: ex, cds, aa: t.coding ? Math.floor((cds - t.phase) / 3) - (t.flags & F_END_NF ? 0 : 1) : 0 };
}

export function spliceSites(t) {
  const out = [];
  for (let k = 0; k + 1 < t.exons.length; k++) {
    const e = t.exons[k][1], s2 = t.exons[k + 1][0];
    out.push([e, Math.min(e + 2, s2)]);
    out.push([Math.max(s2 - 2, e), s2]);
  }
  return out;
}

/** The transcript's coding bases on a haplotype: { codes, splice, across } (genes.py hap_cds). */
export function hapCds(ref, edits, gene, t) {
  const ivs = cdsIntervals(t);
  const sites = spliceSites(t);
  const lo = ivs.length ? ivs[0][0] - 2 : 0, hi = ivs.length ? ivs[ivs.length - 1][1] + 2 : 0;
  const near = edits.filter((ed) => ed.pos + ed.del >= lo && ed.pos <= hi);
  let splice = 0;
  for (const ed of near) if (sites.some(([x, y]) => (ed.del === 0 ? (x <= ed.pos && ed.pos <= y) : (ed.pos < y && ed.pos + ed.del > x)))) splice++;
  let across = 0;
  const parts = [];
  for (const [s, e] of ivs) {
    const seg = [];
    let p = s;
    for (const ed of near) {
      const a = ed.pos, b = ed.pos + ed.del;
      if ((ed.del > 0 && s <= a && b <= e) || (ed.del === 0 && s < a && a < e)) {
        seg.push(slice(ref, p, a), ed.ins);
        p = b;
      } else if (ed.del > 0 && a < e && b > s) across++;
    }
    seg.push(slice(ref, p, e));
    parts.push(concat(seg));
  }
  const c = concat(parts);
  return { codes: gene.strand === "-" ? revcomp(c) : c, splice, across };
}

export const AA3 = { A: "Ala", R: "Arg", N: "Asn", D: "Asp", C: "Cys", Q: "Gln", E: "Glu", G: "Gly", H: "His", I: "Ile", L: "Leu",
  K: "Lys", M: "Met", F: "Phe", P: "Pro", S: "Ser", T: "Thr", W: "Trp", Y: "Tyr", V: "Val", U: "Sec", O: "Pyl", X: "Xaa", "*": "Ter",
  B: "Asx", Z: "Glx", J: "Xle" };
const a3 = (x) => AA3[x] || "Xaa";
const eq = (a, b) => a.length === b.length && a.every((x, i) => x === b[i]);

/** The protein-level consequence of one change of the coding bases (genes.py protein_change);
 *  `secAlt`: the selenocysteine offsets in the alternative coding sequence. */
export function proteinChange(refCds, altCds, phase, table, sec = [], secAlt = null) {
  if (eq(altCds, refCds)) return { class: "same", hgvs: "p.(=)", pos: 0 };
  const ex = sec.filter((o) => o >= phase).map((o) => o - phase);
  const exAlt = secAlt === null ? ex : secAlt.filter((o) => o >= phase).map((o) => o - phase);
  const rp = translate(refCds.subarray(phase), table, ex), ap = translate(altCds.subarray(phase), table, exAlt);
  if (rp === ap) return { class: "synonymous", hgvs: "p.(=)", pos: 0 };
  let i = 0;
  while (i < Math.min(rp.length, ap.length) && rp[i] === ap[i]) i++;
  if (i === 0 && rp[0] === "M") return { class: "start_lost", hgvs: "p.(Met1?)", pos: 1 };
  if (i >= rp.length) return { class: "protein_altering", hgvs: "p.(?)", pos: i + 1 };
  const r = rp[i];
  if ((((altCds.length - refCds.length) % 3) + 3) % 3) {
    if (i < ap.length && ap[i] === "*") return { class: "frameshift", hgvs: `p.(${a3(r)}${i + 1}Ter)`, pos: i + 1 };
    const q = ap.indexOf("*", i);
    const tail = q >= 0 ? `Ter${q - i + 1}` : "Ter?";
    return { class: "frameshift", hgvs: `p.(${a3(r)}${i + 1}${i < ap.length ? a3(ap[i]) : ""}fs${tail})`, pos: i + 1 };
  }
  if (i < ap.length && ap[i] === "*") return { class: "stop_gained", hgvs: `p.(${a3(r)}${i + 1}Ter)`, pos: i + 1 };
  if (r === "*") {
    const q = ap.indexOf("*", i);
    return { class: "stop_lost", hgvs: `p.(Ter${i + 1}${i < ap.length ? a3(ap[i]) : ""}extTer${q >= 0 ? q - i : "?"})`, pos: i + 1 };
  }
  const rs = rp.split("*")[0], as = ap.split("*")[0];
  if (rs.length === as.length) {
    const diffs = [];
    for (let k = 0; k < rs.length; k++) if (rs[k] !== as[k]) diffs.push(k);
    if (!diffs.length) return { class: "synonymous", hgvs: "p.(=)", pos: 0 };
    const k0 = diffs[0], k1 = diffs[diffs.length - 1];
    if (k0 === k1) return { class: "missense", hgvs: `p.(${a3(rs[k0])}${k0 + 1}${a3(as[k0])})`, pos: k0 + 1 };
    return { class: "missense", hgvs: `p.(${a3(rs[k0])}${k0 + 1}_${a3(rs[k1])}${k1 + 1}delins${[...as.slice(k0, k1 + 1)].map(a3).join("")})`, pos: k0 + 1 };
  }
  let j = 0;
  while (j < Math.min(rs.length, as.length) - i && rs[rs.length - 1 - j] === as[as.length - 1 - j]) j++;
  const rmid = rs.slice(i, rs.length - j), amid = as.slice(i, as.length - j);
  if (!amid.length) {
    const d = `${a3(rs[i])}${i + 1}` + (rmid.length === 1 ? "" : `_${a3(rs[i + rmid.length - 1])}${i + rmid.length}`);
    return { class: "inframe_deletion", hgvs: `p.(${d}del)`, pos: i + 1 };
  }
  if (!rmid.length) {
    const n = amid.length;
    if (i >= n && rs.slice(i - n, i) === amid) {
      const d = `${a3(rs[i - n])}${i - n + 1}` + (n === 1 ? "" : `_${a3(rs[i - 1])}${i}`);
      return { class: "inframe_insertion", hgvs: `p.(${d}dup)`, pos: i - n + 1 };
    }
    if (i === 0) return { class: "inframe_insertion", hgvs: "p.(?)", pos: 1 };
    return { class: "inframe_insertion", hgvs: `p.(${a3(rs[i - 1])}${i}_${i < rs.length ? a3(rs[i]) : "Ter"}${i + 1}ins${[...amid].map(a3).join("")})`, pos: i + 1 };
  }
  return { class: "inframe_indel", hgvs: `p.(${a3(rs[i])}${i + 1}_${a3(rs[i + rmid.length - 1])}${i + rmid.length}delins${[...amid].map(a3).join("")})`, pos: i + 1 };
}

/** The edits hapCds applies, in coding-sequence coordinates (genes.py cds_edits): [{ o, dl, ins }]. */
export function cdsEdits(edits, gene, t) {
  const ivs = cdsIntervals(t);
  const lo = ivs.length ? ivs[0][0] - 2 : 0, hi = ivs.length ? ivs[ivs.length - 1][1] + 2 : 0;
  const near = edits.filter((ed) => ed.pos + ed.del >= lo && ed.pos <= hi);
  const total = ivs.reduce((a, [s, e]) => a + e - s, 0);
  const out = [];
  let acc = 0;
  for (const [s, e] of ivs) {
    for (const ed of near) {
      const a = ed.pos, b = ed.pos + ed.del;
      if ((ed.del > 0 && s <= a && b <= e) || (ed.del === 0 && s < a && a < e)) {
        if (gene.strand === "-") out.push({ o: total - (acc + (b - s)), dl: ed.del, ins: revcomp(ed.ins) });
        else out.push({ o: acc + (a - s), dl: ed.del, ins: ed.ins });
      }
    }
    acc += e - s;
  }
  out.sort((x, y) => x.o - y.o || x.dl - y.dl);
  return out;
}

export function applyCdsEdits(cds, edits) {
  const parts = [];
  let last = 0;
  for (const { o, dl, ins } of edits) { parts.push(cds.subarray(last, o), ins); last = o + dl; }
  parts.push(cds.subarray(last));
  return concat(parts);
}

/** Changes that act together (genes.py edit_groups): an edit joins the group before it while the
 *  frame is shifted or when it touches a codon the group touches. */
export function editGroups(edits, phase) {
  const groups = [];
  let shift = 0, top = 0;
  for (const ed of edits) {
    const a = ed.o - phase;
    const lo = ed.dl === 0 ? Math.floor((a - 1) / 3) : Math.floor(a / 3);
    const hi = Math.floor((a + Math.max(ed.dl, 1) - 1) / 3);
    if (groups.length && ((((shift % 3) + 3) % 3) || lo <= top)) { groups[groups.length - 1].push(ed); top = Math.max(top, hi); }
    else { groups.push([ed]); top = hi; }
    shift += ed.ins.length - ed.dl;
  }
  return groups;
}

export function secAfter(sec, group) {
  const out = [];
  for (const o of sec) {
    if (group.some(({ o: p, dl }) => (dl > 0 && p < o + 3 && p + dl > o) || (dl === 0 && o < p && p < o + 3))) continue;
    out.push(o + group.reduce((x, { o: p, dl, ins }) => x + (p + dl <= o && (p < o || dl === 0) ? ins.length - dl : 0), 0));
  }
  return out;
}

const ENDS_PROTEIN = ["stop_gained", "frameshift", "start_lost"];

/** What a haplotype's coding edits do to the protein, change by change (genes.py protein_events). */
export function proteinEvents(refCds, edits, phase, table, sec = []) {
  if (!edits.length) return { class: "same", hgvs: "p.(=)", pos: 0, changes: [] };
  const changes = [];
  for (const grp of editGroups(edits, phase)) {
    const c = proteinChange(refCds, applyCdsEdits(refCds, grp), phase, table, sec, secAfter(sec, grp));
    if (c.class === "same" || c.class === "synonymous") continue;
    changes.push(c);
    if (ENDS_PROTEIN.includes(c.class)) break;
  }
  if (!changes.length) {
    const same = eq(applyCdsEdits(refCds, edits), refCds);
    return { class: same ? "same" : "synonymous", hgvs: "p.(=)", pos: 0, changes: [] };
  }
  let worst = changes[0];
  for (const c of changes.slice(1)) if ((SEVERITY[c.class] || 0) > (SEVERITY[worst.class] || 0)) worst = c;
  const hgvs = changes.length === 1 ? changes[0].hgvs : "p.[" + changes.map((c) => c.hgvs.slice(2)).join(";") + "]";
  return { class: worst.class, hgvs, pos: changes[0].pos, changes };
}

/** What a haplotype's edits do to one transcript (genes.py consequence). `ref` covers the
 *  transcript and two bases on each side. */
export function consequence(ref, edits, gene, t) {
  const lo = t.start - 2, hi = t.end + 2;
  const near = edits.filter((e) => e.pos + e.del >= lo && e.pos <= hi);
  const onExon = near.some((e) => t.exons.some(([xs, xe]) => e.pos < xe && e.pos + Math.max(e.del, 1) > xs));
  const sites = spliceSites(t);
  const onSite = near.some((e) => sites.some(([x, y]) => (e.del === 0 ? (x <= e.pos && e.pos <= y) : (e.pos < y && e.pos + e.del > x))));
  if (!t.coding) {
    if (onExon) return { class: "non_coding_exon", hgvs: "", pos: 0, splice: onSite ? 1 : 0 };
    return { class: onSite ? "splice" : "none", hgvs: "", pos: 0, splice: onSite ? 1 : 0 };
  }
  const h = hapCds(ref, near, gene, t);
  const pc = proteinEvents(cdsCodes(ref, gene, t), cdsEdits(near, gene, t), t.phase, t.code, t.sec);
  pc.splice = h.splice; pc.across = h.across;
  if ((pc.class === "same" || pc.class === "synonymous") && (h.splice || h.across)) pc.class = "splice";
  else if (pc.class === "same") pc.class = onExon ? "utr" : "none";
  return pc;
}

export const CLASS_TEXT = {
  none: "no change", utr: "UTR", synonymous: "synonymous", missense: "missense", stop_gained: "stop gained",
  stop_lost: "stop lost", start_lost: "start lost", frameshift: "frameshift", inframe_deletion: "in-frame deletion",
  inframe_insertion: "in-frame insertion", inframe_indel: "in-frame indel", protein_altering: "protein altering",
  splice: "splice site", non_coding_exon: "non-coding exon",
};
// how much a class changes the protein, for sorting and for the worst consequence of a gene
export const SEVERITY = { stop_gained: 9, frameshift: 9, start_lost: 8, stop_lost: 8, splice: 7, inframe_indel: 6, inframe_deletion: 6,
  inframe_insertion: 6, protein_altering: 5, missense: 5, synonymous: 2, utr: 1, non_coding_exon: 1, none: 0 };

// ------------------------------------------------------------------------------- the translator
/** Six-frame translation of nucleotide codes (ExPASy Translate's frames): forward 1-3 and
 *  reverse 1-3, each { name, strand, frame, aa, start(i) -> base offset of residue i }. */
export function sixFrames(codes, table = 1) {
  const rc = revcomp(codes), n = codes.length, out = [];
  for (let f = 0; f < 3; f++) out.push({ name: `5'3' Frame ${f + 1}`, strand: "+", frame: f, aa: translate(codes.subarray(f), table), start: (i) => f + 3 * i });
  for (let f = 0; f < 3; f++) out.push({ name: `3'5' Frame ${f + 1}`, strand: "-", frame: f, aa: translate(rc.subarray(f), table), start: (i) => n - (f + 3 * i) - 3 });
  return out;
}

/** Open reading frames of a frame's residues: Met ... stop (stop included), at least `min` residues. */
export function orfs(aa, min = 30) {
  const out = [];
  let k = 0;
  while (k < aa.length) {
    const m = aa.indexOf("M", k);
    if (m < 0) break;
    const s = aa.indexOf("*", m);
    const end = s < 0 ? aa.length : s + 1;
    if (end - m - (s < 0 ? 0 : 1) >= min) out.push({ start: m, end, complete: s >= 0 });
    k = end;
  }
  return out;
}
