// Research tools over codes (nuc codes are 4-bit base sets: A=1 C=2 G=4 T=8, IUPAC = their unions,
// N=15, gap=0): motif search on both strands, composition and k-mer statistics, exports.
import { render, complementCode } from "../../../ports/js/gsq.mjs";
import { classify } from "./genome.mjs";

const LETTERS = "-ACMGRSVTWYHKDBN";
export const CODE_OF = Object.fromEntries([...LETTERS].map((c, i) => [c, i]));

/** IUPAC pattern -> code masks (throws on other letters). */
export function patternCodes(p) {
  const out = [];
  for (const ch of p.toUpperCase().replace(/U/g, "T").replace(/\s+/g, "")) {
    const c = CODE_OF[ch];
    if (c === undefined || c === 0) throw new Error(`"${ch}" is not an IUPAC nucleotide`);
    out.push(c);
  }
  if (!out.length) throw new Error("empty pattern");
  return out;
}

/** Matches of a pattern in codes on both strands: a base matches when its set lies inside the
 *  pattern's (so N in the sequence matches only N in the pattern). [{pos, strand}], 0-based. */
export function findMotif(codes, pattern, offset = 0, limit = 100000) {
  const fwd = patternCodes(pattern);
  const rev = fwd.map(complementCode).reverse();
  const same = fwd.every((c, i) => c === rev[i]);
  const out = [];
  const m = fwd.length, n = codes.length;
  for (const [pat, strand] of same ? [[fwd, "±"]] : [[fwd, "+"], [rev, "−"]]) {
    const p0 = pat[0];
    for (let i = 0; i + m <= n; i++) {
      const c0 = codes[i];
      if ((c0 & p0) !== c0 || c0 === 0) continue;
      let ok = true;
      for (let j = 1; j < m; j++) {
        const c = codes[i + j];
        if ((c & pat[j]) !== c || c === 0) { ok = false; break; }
      }
      if (ok) {
        out.push({ pos: offset + i, strand });
        if (out.length >= limit) break;
      }
    }
  }
  out.sort((a, b) => a.pos - b.pos);
  return out;
}

export function composition(codes) {
  const c = { A: 0, C: 0, G: 0, T: 0, N: 0, other: 0, cpg: 0 };
  for (let i = 0; i < codes.length; i++) {
    const x = codes[i];
    if (x === 1) c.A++; else if (x === 2) { c.C++; if (codes[i + 1] === 4) c.cpg++; }
    else if (x === 4) c.G++; else if (x === 8) c.T++; else if (x === 15) c.N++; else c.other++;
  }
  const acgt = c.A + c.C + c.G + c.T;
  c.gc = acgt ? (c.C + c.G) / acgt : 0;
  // CpG observed/expected (Gardiner-Garden & Frommer)
  c.cpgOe = c.C && c.G ? (c.cpg * acgt) / (c.C * c.G) : 0;
  return c;
}

/** The most frequent k-mers of ACGT-only stretches (canonical: a k-mer and its reverse complement count together). */
export function topKmers(codes, k, top = 20, canonical = true) {
  const val = { 1: 0, 2: 1, 4: 2, 8: 3 };
  const counts = new Map();
  const mask = (1 << (2 * k)) - 1;
  let x = 0, rc = 0, run = 0;
  for (let i = 0; i < codes.length; i++) {
    const v = val[codes[i]];
    if (v === undefined) { run = 0; x = 0; rc = 0; continue; }
    x = ((x << 2) | v) & mask;
    rc = (rc >>> 2) | ((3 - v) << (2 * (k - 1)));
    if (++run >= k) {
      const key = canonical ? Math.min(x, rc) : x;
      counts.set(key, (counts.get(key) || 0) + 1);
    }
  }
  const dec = (key) => { let s = ""; for (let j = k - 1; j >= 0; j--) s += "ACGT"[(key >> (2 * j)) & 3]; return s; };
  return [...counts.entries()].sort((a, b) => b[1] - a[1]).slice(0, top).map(([key, n]) => ({ kmer: dec(key), n }));
}

export function fasta(name, codes, width = 70) {
  const t = render(codes, 1);
  const lines = [">" + name];
  for (let i = 0; i < t.length; i += width) lines.push(t.slice(i, i + width));
  return lines.join("\n") + "\n";
}

/** A VCF of the variants of several genomes in a window. `rows`: [{genome, haps: Map(hap -> edits)}];
 *  `refAt(pos)` gives the reference code at a 0-based position (for the anchor base of indels). */
export function vcf(chrom, rows, start, end, refAt) {
  const sites = new Map();
  rows.forEach((row, col) => {
    for (const [hap, edits] of row.haps) {
      for (const e of edits) {
        if (e.pos < start || e.pos >= end) continue;
        const key = e.pos + ":" + e.del + ":" + render(e.ins, 1);
        if (!sites.has(key)) sites.set(key, { e, gts: rows.map((r) => (r.haps.size === 1 ? ["0"] : ["0", "0"])) });
        sites.get(key).gts[col][hap - 1] = "1";
      }
    }
  });
  const out = ["##fileformat=VCFv4.2", "##source=gl1-seq genome browser (haplotype deltas read from chain state)",
               `##contig=<ID=${chrom}>`, '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype (haplotype order of the manifest)">',
               ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ...rows.map((r) => r.genome)].join("\t")];
  const list = [...sites.values()].sort((a, b) => a.e.pos - b.e.pos || a.e.del - b.e.del);
  for (const { e, gts } of list) {
    let pos = e.pos, ref = "", alt = render(e.ins, 1);
    for (let i = 0; i < e.del; i++) ref += render(Uint8Array.of(refAt(e.pos + i)), 1);
    if (!ref.length || !alt.length) {                 // indel: anchor on the base before
      const a = render(Uint8Array.of(refAt(e.pos - 1)), 1);
      pos = e.pos - 1; ref = a + ref; alt = a + alt;
    }
    out.push([chrom, pos + 1, ".", ref, alt, ".", "PASS", "TYPE=" + classify(e), "GT", ...gts.map((g) => g.join("|"))].join("\t"));
  }
  return out.join("\n") + "\n";
}

export function tsv(rows) {
  return rows.map((r) => r.map((x) => String(x).replace(/[\t\n]/g, " ")).join("\t")).join("\n") + "\n";
}
