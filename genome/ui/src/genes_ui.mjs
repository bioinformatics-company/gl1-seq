// The genes part of the page: the Genes tab (gene list, gene panel with transcripts, structure,
// protein, UniProt comparison, consequences in the shown genomes, protein lollipop) and the
// six-frame translator of the Tools tab. Pure renderers over a context the page passes in.
import { protein, consequence, cdsIntervals, lengths, tagNames, CLASS_TEXT, SEVERITY, sixFrames, orfs, CODES, AA3, revcomp,
  spliceSites } from "./genes.mjs";
import { editsIn } from "./genome.mjs";

// consequence classes, folded into three groups for the plot (three hues pass every colour check
// on both surfaces, all pairs; shapes and labels carry them too)
export const GROUPS = [
  { key: "truncating", label: "Truncating, start or stop", shape: "diamond", classes: ["stop_gained", "frameshift", "start_lost", "stop_lost"] },
  { key: "changing", label: "Missense and in-frame", shape: "circle", classes: ["missense", "inframe_deletion", "inframe_insertion", "inframe_indel", "protein_altering"] },
  { key: "splice", label: "Splice site", shape: "triangle", classes: ["splice"] },
];
export const groupOf = (cls) => GROUPS.find((g) => g.classes.includes(cls)) || null;

const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const fmt = (x) => (typeof x === "number" ? x.toLocaleString() : esc(x ?? ""));

/** The transcript a gene is shown by: MANE Select or Ensembl canonical when the annotation tags one
 *  (prepare puts it first), else the coding transcript with the longest coding sequence. */
export function primary(g) {
  const ts = g.transcripts;
  if (!ts.length) return null;
  if (ts[0].tags & (2 | 8)) return ts[0];
  let best = null, bl = -1;
  for (const t of ts) if (t.coding) { const L = lengths(t).cds; if (L > bl) { best = t; bl = L; } }
  return best || ts[0];
}

/** A group's marker as a small inline SVG (its shape; its colour from the page's --cq tokens). */
export function marker(grp, size = 12) {
  const d = grp.shape === "circle" ? '<circle r="4.6"/>' : grp.shape === "diamond" ? '<path d="M0 -5.8 l5.4 5.8 l-5.4 5.8 l-5.4 -5.8z"/>' : '<path d="M0 -5.4 l5.6 9.6 h-11.2z"/>';
  return `<svg class="mk lp-${grp.key}" width="${size}" height="${size}" viewBox="-7 -7 14 14" aria-hidden="true">${d}</svg>`;
}

export function isCodingGene(g) { return g.transcripts.some((t) => t.coding) || /protein.coding/i.test(g.biotype); }

export function biotypeText(b) { return (b || "unknown").replace(/_/g, " "); }

export function geneLocation(chrom, g) { return `${chrom}:${(g.start + 1).toLocaleString()}-${g.end.toLocaleString()} (${g.strand === "-" ? "−" : g.strand})`; }

/** External references for a gene (plain links; nothing is fetched). */
export function links(g, uniprot) {
  const out = [];
  const id = g.id.split(".")[0];
  if (/^ENSG\d+/.test(id)) out.push(["Ensembl", `https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${encodeURIComponent(id)}`]);
  if (g.symbol) {
    out.push(["NCBI Gene", `https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(g.symbol)}%5Bsym%5D+AND+human%5Borgn%5D`]);
    out.push(["HGNC", `https://www.genenames.org/tools/search/#!/?query=${encodeURIComponent(g.symbol)}`]);
  }
  if (uniprot) out.push(["UniProt", `https://www.uniprot.org/uniprotkb/${encodeURIComponent(uniprot.accession)}/entry`]);
  return out;
}

/** Residue number (1-based) of a genomic position in a transcript's CDS (the nearest CDS base). */
export function residueAt(t, strand, pos) {
  const ivs = cdsIntervals(t);
  const order = strand === "+" ? ivs : [...ivs].reverse();
  let acc = 0, best = null, bestD = Infinity;
  for (const [s, e] of order) {
    const p = Math.max(s, Math.min(e - 1, pos));
    const d = Math.abs(p - pos);
    const o = strand === "+" ? acc + (p - s) : acc + (e - 1 - p);
    if (d < bestD) { bestD = d; best = o; }
    acc += e - s;
  }
  return best === null ? 0 : Math.max(1, Math.floor((best - t.phase) / 3) + 1);
}

// ------------------------------------------------------------------------------- consequences
/** The edits of one haplotype that can change a transcript: those within three bases of an exon
 *  (splice sites lie within two), found by binary search, in order. `consequence` gives the same
 *  answer from these as from all of the haplotype's edits (genes.html checks it on every pair). */
export function editsNear(edits, t) {
  const out = [];
  for (const [s, e] of t.exons) for (const x of editsIn(edits, s - 3, e + 3)) out.push(x);
  if (t.exons.length < 2) return out;
  const seen = new Set();
  return out.filter((x) => (seen.has(x) ? false : (seen.add(x), true))).sort((a, b) => a.pos - b.pos);
}

// what `consequence` returns for a transcript no edit reaches
const NONE = (t) => (t.coding ? { class: "none", hgvs: "p.(=)", pos: 0, changes: [], splice: 0, across: 0 } : { class: "none", hgvs: "", pos: 0, splice: 0 });

/** What one haplotype does to one transcript: `consequence`'s answer, with `marks` for the plot
 *  (each change of the protein at its residue, and a splice-site change at the residue it is
 *  nearest) and `n`, its edits on the transcript's exons. */
export function hapConsequence(ref, gene, t, edits) {
  const near = editsNear(edits, t);
  const c = near.length ? consequence(ref, near, gene, t) : NONE(t);
  c.marks = (c.changes || []).filter((x) => groupOf(x.class)).map((x) => ({ pos: x.pos, cls: x.class, hgvs: x.hgvs }));
  if (t.coding && c.splice) {
    const sites = spliceSites(t);
    const hit = near.find((e) => sites.some(([x, y]) => (e.del === 0 ? (x <= e.pos && e.pos <= y) : (e.pos < y && e.pos + e.del > x))));
    if (hit) c.marks.push({ pos: residueAt(t, gene.strand, hit.pos), cls: "splice", hgvs: "splice site" });
  }
  if (c.class === "splice" && !c.pos && c.marks.length) c.pos = c.marks[c.marks.length - 1].pos;
  c.n = near.length;
  return c;
}

/** Consequences of every shown genome's haplotypes for one transcript: [{ g, hap, c, n }]. */
export function consequencesOf(ref, gene, t, shown, haps) {
  const out = [];
  for (const g of shown) {
    const hs = haps.get(g.id);
    if (!hs) continue;
    for (const [hap, { edits }] of hs) {
      const c = hapConsequence(ref, gene, t, edits);
      out.push({ g, hap, c, n: c.n });
    }
  }
  return out;
}

export function worst(rows) {
  let w = null;
  for (const r of rows) if (!w || (SEVERITY[r.c.class] || 0) > (SEVERITY[w.c.class] || 0)) w = r;
  return w;
}

// ------------------------------------------------------------------------------- the gene panel
export function transcriptTable(g, sel) {
  const rows = g.transcripts.map((t) => {
    const L = lengths(t);
    const tags = tagNames(t.tags).filter((x) => x !== "basic");
    return `<tr class="${t.id === sel.id ? "sel" : ""}" data-tx="${esc(t.id)}" tabindex="0">
      <td><span class="radio" aria-hidden="true"></span><span class="mono">${esc(t.id)}</span>${t.name && t.name !== t.id ? ` <span class="faint">${esc(t.name)}</span>` : ""}</td>
      <td style="text-align:left">${esc(biotypeText(t.biotype))}</td>
      <td class="tags">${tags.map((x) => `<span class="tag${x === "MANE Select" ? " mane" : ""}">${esc(x)}</span>`).join(" ")}</td>
      <td>${fmt(t.exons.length)}</td><td>${fmt(L.exonic)}</td><td>${t.coding ? fmt(L.cds) : "—"}</td><td>${t.coding ? fmt(L.aa) : "—"}</td></tr>`;
  }).join("");
  return `<div class="scroll" style="max-height:260px"><table class="data tx-table"><thead><tr><th style="text-align:left">Transcript</th><th style="text-align:left">Biotype</th>
    <th style="text-align:left">Tags</th><th>Exons</th><th>Bases</th><th>Coding</th><th>Residues</th></tr></thead><tbody>${rows}</tbody></table></div>`;
}

/** The exons of a transcript, introns drawn short (not to scale), CDS thick, UTR thin, and the
 *  edits of the shown genomes on its exons or splice sites as ticks above. */
export function structureSvg(g, t, marks) {
  const ex = t.exons, n = ex.length, W = 1000, INTRON = n > 1 ? Math.min(30, 300 / (n - 1)) : 0;
  const total = ex.reduce((a, [s, e]) => a + e - s, 0);
  const exW = Math.max(0, W - INTRON * (n - 1));
  const minW = 3;
  const widths = ex.map(([s, e]) => Math.max(minW, ((e - s) / total) * exW));
  const scale = exW / widths.reduce((a, b) => a + b, 0);
  const order = g.strand === "-" ? ex.map((_, i) => n - 1 - i) : ex.map((_, i) => i);      // 5' to 3', left to right
  let x = 0;
  const pos = new Map();
  const parts = [];
  const yc = 46;
  order.forEach((i, k) => {
    const [s, e] = ex[i], w = widths[i] * scale;
    pos.set(i, [x, w]);
    const cs = Math.max(s, t.cdsStart), ce = Math.min(e, t.cdsEnd);
    parts.push(`<rect x="${x.toFixed(1)}" y="${yc - 6}" width="${w.toFixed(1)}" height="12" class="ex-utr"><title>exon ${k + 1}: ${fmt(e - s)} bp</title></rect>`);
    if (t.coding && ce > cs) {
      const f = (p) => (g.strand === "-" ? (e - p) / (e - s) : (p - s) / (e - s)) * w;
      const a = Math.min(f(cs), f(ce)), b = Math.max(f(cs), f(ce));
      parts.push(`<rect x="${(x + a).toFixed(1)}" y="${yc - 11}" width="${Math.max(1, b - a).toFixed(1)}" height="22" rx="2" class="ex-cds"><title>exon ${k + 1}: ${fmt(e - s)} bp, ${fmt(ce - cs)} coding</title></rect>`);
    }
    if (n <= 40 && w > 14) parts.push(`<text x="${(x + w / 2).toFixed(1)}" y="${yc + 26}" class="ex-num">${k + 1}</text>`);
    if (k + 1 < n) {
      const x2 = x + w + INTRON;
      parts.push(`<path d="M${(x + w).toFixed(1)} ${yc} L${(x + w + INTRON / 2).toFixed(1)} ${yc - 7} L${x2.toFixed(1)} ${yc}" class="intron"/>`);
    }
    x += w + INTRON;
  });
  // the shown genomes' edits on exons and splice sites
  const ticks = [];
  for (const m of marks) {
    const i = ex.findIndex(([s, e]) => m.pos >= s - 2 && m.pos < e + 2);
    if (i < 0) continue;
    const [s, e] = ex[i], [x0, w] = pos.get(i);
    const f = Math.max(0, Math.min(1, g.strand === "-" ? (e - m.pos) / (e - s) : (m.pos - s) / (e - s)));
    ticks.push(`<g class="tick" data-tip="${esc(m.text)}"><line x1="${(x0 + f * w).toFixed(1)}" x2="${(x0 + f * w).toFixed(1)}" y1="12" y2="${yc - 13}"/><circle cx="${(x0 + f * w).toFixed(1)}" cy="10" r="4"/></g>`);
  }
  return `<div class="svg-scroll"><svg class="structure" viewBox="-4 0 ${W + 8} 80" role="img" aria-label="Exons of ${esc(t.id)}, 5' to 3'">
    <line x1="0" x2="${W}" y1="${yc}" y2="${yc}" class="axis-faint"/>${parts.join("")}${ticks.join("")}</svg></div>
    <p class="note">5′ to 3′; exons to scale with each other, introns drawn short. ${t.coding ? "Thick: coding. " : ""}Marks: variants of the shown genomes on exons and splice sites.</p>`;
}

/** The protein in blocks of ten, sixty a line, numbered; `changed`: residue numbers to mark. */
export function proteinBlock(p, changed = new Set()) {
  const lines = [];
  for (let i = 0; i < p.length; i += 60) {
    const chunk = [];
    for (let j = i; j < Math.min(p.length, i + 60); j += 10) {
      let s = "";
      for (let k = j; k < Math.min(p.length, j + 10); k++) {
        const r = p[k];
        const cls = changed.has(k + 1) ? "chg" : r === "M" && k === 0 ? "met" : r === "*" ? "stop" : r === "U" ? "sec" : "";
        s += cls ? `<span class="${cls}">${esc(r)}</span>` : esc(r);
      }
      chunk.push(s);
    }
    lines.push(`<div class="pl"><span class="pn">${(i + 1).toLocaleString()}</span><span class="ps">${chunk.join(" ")}</span></div>`);
  }
  return `<div class="protein">${lines.join("")}</div>`;
}

/** How the reference translation compares with the UniProt entry for the gene. */
export function uniprotLine(ref, up, seq) {
  if (!up) return `<p class="muted">No UniProt entry for this gene in the source.</p>`;
  const p = ref.replace(/\*$/, "");
  const name = `${esc(up.accession)} · ${esc(up.entry)} (${up.reviewed ? "Swiss-Prot, reviewed" : "TrEMBL"}): ${esc(up.name)}`;
  if (seq === null) return `<p class="muted">Reading UniProt ${name}…</p>`;
  if (p === seq) return `<p class="same-up"><span class="ok-mark" aria-hidden="true">✓</span> The translation is UniProt ${name}, ${fmt(seq.length)} residues, residue for residue.</p>`;
  if (p.length !== seq.length) return `<p class="diff-up">The translation (${fmt(p.length)} residues) is not UniProt ${name} (${fmt(seq.length)}): the reference or this transcript models another isoform.</p>`;
  const d = [];
  for (let k = 0; k < p.length; k++) if (p[k] !== seq[k]) d.push(`${seq[k]}${k + 1}${p[k]}`);
  return `<p class="diff-up">The translation differs from UniProt ${name} at ${d.length} residue${d.length === 1 ? "" : "s"}: <span class="mono">${esc(d.slice(0, 12).join(", "))}${d.length > 12 ? ", …" : ""}</span> (UniProt residue, position, this reference's).</p>`;
}

/** Residues changed in the shown genomes, on the protein: a stem per residue, as tall as the
 *  haplotypes that change it, its marker the worst group there; hover for the changes. */
export function lollipopSvg(len, rows) {
  if (!len) return "";
  const W = 1000, H = 132, base = 104, top = 18;
  const by = new Map();
  for (const r of rows) for (const m of r.c.marks || []) {
    const grp = groupOf(m.cls);
    if (!grp || !m.pos) continue;
    const k = Math.min(len, m.pos);
    if (!by.has(k)) by.set(k, []);
    by.get(k).push({ r, grp, m });
  }
  const max = Math.max(1, ...[...by.values()].map((v) => v.length));
  const X = (k) => ((k - 0.5) / len) * W;
  const step = [10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000].find((s) => len / s <= 10) || 10000;
  const axis = [];
  for (let k = step; k < len; k += step) if (k / len > 0.04 && k / len < 0.94) axis.push(`<line x1="${X(k).toFixed(1)}" x2="${X(k).toFixed(1)}" y1="${base + 9}" y2="${base + 13}" class="axis"/><text x="${X(k).toFixed(1)}" y="${base + 25}" class="axis-label">${k.toLocaleString()}</text>`);
  const marks = [...by.entries()].sort((a, b) => a[0] - b[0]).map(([k, v]) => {
    const w = v.reduce((a, b) => (GROUPS.indexOf(b.grp) < GROUPS.indexOf(a.grp) ? b : a));
    const y = base - 6 - ((base - 6 - top) * v.length) / max;
    const x = X(k).toFixed(1);
    const sh = w.grp.shape === "circle" ? `<circle cx="${x}" cy="${y.toFixed(1)}" r="5"/>`
      : w.grp.shape === "diamond" ? `<path d="M${x} ${(y - 6.5).toFixed(1)} l6 6.5 l-6 6.5 l-6 -6.5z"/>`
      : `<path d="M${x} ${(y - 6).toFixed(1)} l6 10.5 h-12z"/>`;
    const names = v.map((z) => `${z.r.g.name} h${z.r.hap}`);
    const tip = `Residue ${k}: ` + [...new Set(v.map((z) => z.m.hgvs || CLASS_TEXT[z.m.cls]))].join(", ") + `\n${v.length} haplotype${v.length === 1 ? "" : "s"}: ` +
      names.slice(0, 10).join(", ") + (names.length > 10 ? ", …" : "");
    return `<g class="lp lp-${w.grp.key}" tabindex="0" data-tip="${esc(tip)}" aria-label="${esc(tip)}"><line x1="${x}" x2="${x}" y1="${base}" y2="${(y + 5).toFixed(1)}" class="stem"/><line x1="${x}" x2="${x}" y1="${top - 8}" y2="${base + 9}" class="hit"/>${sh}</g>`;
  }).join("");
  const legend = GROUPS.map((g) => `<span class="lg">${marker(g, 14)}${esc(g.label)}</span>`).join("");
  return `<div class="legend-row">${legend}<span class="faint">Height: haplotypes changing the residue (most ${max})</span></div>
    <div class="svg-scroll"><svg class="lollipop" viewBox="-6 0 ${W + 12} ${H}" role="img" aria-label="Changed residues along the protein">
      <rect x="0" y="${base}" width="${W}" height="9" rx="2" class="backbone"/>${axis.join("")}
      <text x="0" y="${base + 25}" class="axis-label start">1</text><text x="${W}" y="${base + 25}" class="axis-label end">${len.toLocaleString()}</text>${marks}</svg></div>`;
}

export function consequenceTable(rows) {
  const changed = rows.filter((r) => r.c.class !== "none");
  if (!rows.length) return `<p class="muted">Tick genomes in the left column to see what their haplotypes do to this transcript.</p>`;
  const sorted = [...changed].sort((a, b) => (SEVERITY[b.c.class] || 0) - (SEVERITY[a.c.class] || 0) || a.g.name.localeCompare(b.g.name) || a.hap - b.hap);
  const same = rows.length - changed.length;
  return `<div class="scroll" style="max-height:320px"><table class="data cq-table"><thead><tr><th style="text-align:left">Genome</th><th>Haplotype</th>
      <th style="text-align:left">Consequence</th><th style="text-align:left">Protein</th><th>Edits here</th></tr></thead><tbody>
    ${sorted.map((r) => { const grp = groupOf(r.c.class); return `<tr><td style="text-align:left">${esc(r.g.name)}</td><td>${r.hap}</td>
      <td style="text-align:left"><span class="cq">${grp ? marker(grp) : '<span class="mk-none" aria-hidden="true"></span>'}${esc(CLASS_TEXT[r.c.class] || r.c.class)}</span>${r.c.splice && r.c.class !== "splice" ? ' <span class="tag">+ splice site</span>' : ""}</td>
      <td class="mono hgvs">${esc(r.c.hgvs || "")}</td><td>${fmt(r.n)}</td></tr>`; }).join("")}
    </tbody></table></div>${same ? `<p class="note">${same === rows.length ? "All " + fmt(same) + " shown haplotypes leave" : fmt(same) + " other haplotype" + (same === 1 ? " leaves" : "s leave")} this transcript unchanged.</p>` : ""}`;
}

// ------------------------------------------------------------------------------- the translator
export function codeOptions(sel) {
  return `<option value="0" ${sel === 0 ? "selected" : ""}>Automatic (2 on a mitochondrion, else 1)</option>` +
    Object.entries(CODES).map(([k, [name]]) => `<option value="${k}" ${Number(k) === sel ? "selected" : ""}>${k}. ${esc(name)}</option>`).join("");
}

/** Six frames as ExPASy Translate shows them: Met and stops marked, open reading frames shaded. */
export function framesHtml(codes, table, opts = {}) {
  const fr = sixFrames(codes, table);
  const three = opts.format === "3";
  const minOrf = opts.minOrf || 30;
  const all = [];
  const html = fr.map((f, fi) => {
    const o = orfs(f.aa, minOrf);
    o.forEach((x) => all.push({ frame: f.name, fi, ...x, len: x.end - x.start - (x.complete ? 1 : 0), first: f.start(x.start), last: f.start(x.end - 1) }));
    const inOrf = new Uint8Array(f.aa.length);
    for (const x of o) inOrf.fill(1, x.start, x.end);
    let s = "", run = -1;
    const cap = opts.cap || 20000;
    for (let i = 0; i < Math.min(f.aa.length, cap); i++) {
      const r = f.aa[i];
      if (inOrf[i] !== run) { if (run === 1) s += "</span>"; if (inOrf[i]) s += '<span class="orf">'; run = inOrf[i]; }
      const t = three ? (r === "*" ? "Stop" : AA3[r] || "Xaa") + (i % 20 === 19 ? " " : "") : r;
      s += r === "M" ? `<b class="met">${t}</b>` : r === "*" ? `<b class="stop">${three ? t : "-"}</b>` : esc(t);
    }
    if (run === 1) s += "</span>";
    const more = f.aa.length > cap ? `<span class="faint"> … ${fmt(f.aa.length - cap)} more</span>` : "";
    return `<div class="frame"><h5>${esc(f.name)} <span class="faint">${fmt(f.aa.length)} residues, ${fmt(o.length)} ORF${o.length === 1 ? "" : "s"} of ${minOrf}+</span></h5><div class="residues${three ? " three" : ""}">${s}${more}</div></div>`;
  }).join("");
  all.sort((a, b) => b.len - a.len);
  return { html, orfs: all, frames: fr };
}

