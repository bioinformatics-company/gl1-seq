// The gene page's "Across genomes" view: one transcript compared across the shown genomes or all of
// them (src/cohort.mjs, the port of gl1seq/genome/cohort.py): the distinct proteins with their
// carriers, the proteins aligned, every variant with its HGVS, consequence, impact and frequency, a
// genotype grid, and exports. Only the region is read: the reference's leaves there and, per
// haplotype, the delta pages that hold its edits there (Model.regionEdits, batched).
import { analyse, alignment, neededReads, regionOf, Pieces, MARGIN, REGION_FLANK, IMPACTS, RANK,
  tsv, vcf, fasta, alignedFasta, clustal, toJson } from "./cohort.mjs";
import { CLASS_TEXT } from "./genes.mjs";

const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const fmt = (x) => (typeof x === "number" ? x.toLocaleString() : esc(x ?? ""));
const pct = (x) => (x >= 0.995 || x === 0 ? (100 * x).toFixed(0) : x >= 0.1 ? (100 * x).toFixed(1) : (100 * x).toPrecision(2)) + "%";
export const TAG_KEYS = { 1: "basic", 2: "mane_select", 4: "mane_plus_clinical", 8: "ensembl_canonical", 16: "ccds", 32: "refseq_select",
  64: "appris_principal", 128: "gencode_primary" };
const TERM_TEXT = (t) => t.replace(/_variant$/, "").replace(/^5_prime_/, "5′ ").replace(/^3_prime_/, "3′ ").replace(/_/g, " ");
export const MODES = [["exons", "Exons ±20"], ["transcript", "Transcript"], ["gene", "Gene ±5 kb"]];

/** The comparison of one transcript across genomes, as gl1seq/genome/compare.py's compare() gives it
 *  (the same keys): the analysis, the assembly, the UniProt entry compared, what was read. */
export async function compareGene(model, chrom, gene, t, genomes, opts = {}) {
  const mode = opts.mode || "exons", flank = opts.flank ?? REGION_FLANK;
  const ivs = regionOf(gene, t, mode, flank);
  const lo = Math.min(...ivs.map(([s]) => s)), hi = Math.max(...ivs.map(([, e]) => e));
  const n = model.member(chrom).n;
  const t0 = performance.now();
  const { haps, batches } = await model.cohortHaplotypes(genomes, chrom, lo, hi, opts.progress);
  let up = null;
  if (t.coding) {
    const P = await model.proteins().catch(() => null);
    const rows = P ? [...(P.byGene.get(gene.symbol) || [])] : [];
    rows.sort((a, b) => (!a.reviewed) - (!b.reviewed) || (a.accession < b.accession ? -1 : a.accession > b.accession ? 1 : 0));
    if (rows.length) up = Object.assign({}, rows[0], { sequence: await model.proteinLetters(rows[0]) });
  }
  let margin = MARGIN, r, reads;
  for (;;) {
    reads = neededReads(gene, t, haps.map((h) => h.edits), mode, flank, margin, n);
    const pieces = [];
    for (const [a, b] of reads) pieces.push([a, await model.sequence(chrom, a, b)]);
    const ref = new Pieces(pieces, n);
    r = analyse(ref, gene, t, haps, chrom, mode, flank, up ? up.sequence : null);
    if (!ref.hits.length || margin > n) break;
    margin *= 8;                         // a 3' shift ran into the edge of what was read: read more
  }
  r.transcript.tag_names = Object.entries(TAG_KEYS).filter(([b]) => t.tags & Number(b)).map(([, k]) => k);
  r.assembly = { name: model.assembly.name, id: model.assembly.id };
  r.reference_length = n;
  if (up) {
    r.uniprot = { accession: up.accession, entry: up.entry, gene: up.gene, reviewed: up.reviewed, name: up.name, length: up.sequence.length,
                  equals_reference: up.sequence === r.reference_protein };
    r._uniprot_seq = up.sequence;
  }
  r.read = { reference_bases: reads.reduce((x, [a, b]) => x + b - a, 0), batches, ms: Math.round(performance.now() - t0) };
  if (t.coding) r._alignment = alignment(r, up ? up.sequence : null);
  return r;
}

// ------------------------------------------------------------------------------- the view
export function emptyState() {
  return { scope: "shown", mode: "exons", dots: true, condensed: false, impacts: new Set(IMPACTS), sort: "position", rows: 40 };
}

const impactClass = (i) => "imp-" + i.toLowerCase();

function summaryLine(r) {
  const s = r.summary;
  const bits = [`<b>${fmt(s.genomes)}</b> genome${s.genomes === 1 ? "" : "s"}`, `<b>${fmt(s.haplotypes)}</b> haplotype${s.haplotypes === 1 ? "" : "s"}`,
    `<b>${fmt(s.variants)}</b> variant${s.variants === 1 ? "" : "s"}`];
  if (r.proteins) {
    bits.push(`<b>${fmt(s.proteins)}</b> distinct protein${s.proteins === 1 ? "" : "s"} from ${fmt(s.coding_sequences)} coding sequence${s.coding_sequences === 1 ? "" : "s"}`);
    if (s.haplotypes) bits.push(`the reference's in ${fmt(s.reference_protein_haplotypes)} (${pct(s.reference_protein_haplotypes / s.haplotypes)})`);
  }
  return `<p class="ch-summary">${bits.join(" · ")}</p>`;
}

function proteinsTable(r) {
  if (!r.proteins) return `<p class="muted">A non-coding transcript: its variants are below.</p>`;
  const n = r.haplotypes.length;
  const rows = r.proteins.filter((p) => p.count || p.reference).map((p) => {
    const notes = [];
    if (!p.complete) notes.push('<span class="tag warn" title="No stop codon before the transcript ends">no stop</span>');
    if (p.uncertain) notes.push(`<span class="tag" title="Haplotypes with an edit on a splice site or across an exon's edge: how they splice is not predicted">${fmt(p.uncertain)} splice-site</span>`);
    if (p.in_cis) notes.push(`<span class="tag" title="Haplotypes whose edits act together (in one codon, or a frameshift and the edit that restores the frame): their protein is not what each variant alone makes">${fmt(p.in_cis)} in cis</span>`);
    if (p.uniprot) notes.push('<span class="tag ok" title="Residue for residue the gene\'s UniProt entry">= UniProt</span>');
    const who = p.carriers.slice(0, 6).map((i) => `${r.haplotypes[i].genome}.${r.haplotypes[i].hap}`);
    const cls = p.reference ? "reference" : CLASS_TEXT[p.class] || p.class;
    return `<tr data-prot="${esc(p.label)}"><td><b>${esc(p.label)}</b></td><td>${fmt(p.count)}</td>
      <td class="share"><span class="bar" style="--w:${(n ? (100 * p.count) / n : 0).toFixed(1)}%"></span>${n ? pct(p.count / n) : "—"}</td>
      <td>${fmt(p.length)}</td><td class="lefty">${esc(cls)}</td><td class="mono lefty hgvs">${esc(p.reference ? "" : p.hgvs)}</td>
      <td class="lefty">${notes.join(" ")}</td><td class="lefty carriers">${esc(who.join(", "))}${p.carriers.length > who.length ? ` <span class="faint">+${fmt(p.carriers.length - who.length)}</span>` : ""}</td></tr>`;
  }).join("");
  return `<div class="scroll ch-scroll"><table class="data ch-prot"><thead><tr><th>Protein</th><th>Haplotypes</th><th>Share</th><th>Residues</th>
    <th class="lefty">Change</th><th class="lefty">HGVS</th><th class="lefty">Notes</th><th class="lefty">Carriers</th></tr></thead><tbody>${rows}</tbody></table></div>`;
}

/** The alignment as text lines: per block of `width` columns, a ruler and one line per protein, runs
 *  of cells of one kind in one span (kinds: same, sub, ins, del, end). */
function alignmentView(r, st) {
  const aln = r._alignment;
  if (!aln) return "";
  const cols = aln.columns, rows = aln.rows.slice(0, 60);
  const ref = aln.rows[0].cells;
  const kind = (c, k, x) => {
    if (x === "") return "end";
    if (c[0] === "ins") return x === "-" ? "pad" : "ins";
    if (x === "-") return "del";
    return x === ref[k] ? "same" : "sub";
  };
  let keep = cols.map((_, k) => k);
  if (st.condensed) keep = keep.filter((k) => rows.some((row, ri) => ri > 0 && !["same", "pad", "end"].includes(kind(cols[k], k, row.cells[k]))));
  if (!keep.length) return `<p class="muted">Every distinct protein is the reference's in every aligned column.</p>`;
  const W = st.condensed ? 40 : 60, lab = Math.max(...rows.map((x) => x.label.length), 7) + 2;
  const blocks = [];
  for (let b = 0; b < keep.length; b += W) {
    const ks = keep.slice(b, b + W);
    // the ruler: the reference residue's number over every tenth reference column (right-aligned to
    // it), or, condensed, over the first column of each run of consecutive residues (left-aligned)
    const rule = new Array(ks.length).fill(" ");
    let free = 0;
    for (let j = 0; j < ks.length; j++) {
      const c = cols[ks[j]];
      if (c[0] !== "ref") continue;
      const prev = j ? cols[ks[j - 1]] : null;
      const mark = st.condensed ? !prev || prev[0] !== "ref" || prev[1] !== c[1] - 1 : (c[1] + 1) % 10 === 0;
      if (!mark) continue;
      const txt = String(c[1] + 1);
      const a = st.condensed ? j : j - txt.length + 1;
      if (a < free || a < 0 || a + txt.length > ks.length) continue;
      for (let q = 0; q < txt.length; q++) rule[a + q] = txt[q];
      free = a + txt.length + 1;
    }
    const ruler = rule.join("");
    const lines = [`<span class="al-ruler">${esc(" ".repeat(lab) + ruler)}</span>`];
    rows.forEach((row, ri) => {
      let s = "", run = null, buf = "";
      const flush = () => { if (buf) s += run === "same" && ri > 0 ? `<span class="k-same">${esc(buf)}</span>` : `<span class="k-${run}">${esc(buf)}</span>`; buf = ""; };
      for (const k of ks) {
        const x = row.cells[k];
        const kd = ri === 0 ? (cols[k][0] === "ins" ? "pad" : "ref") : kind(cols[k], k, x);
        const ch = x === "" ? " " : ri > 0 && kd === "same" && st.dots ? "·" : x;
        if (kd !== run) { flush(); run = kd; }
        buf += ch;
      }
      flush();
      const id = row.label === "UniProt" ? "UniProt" : row.label;
      lines.push(`<span class="al-row" data-prot="${esc(id)}"><span class="al-lab">${esc(row.label.padEnd(lab))}</span>${s}</span>`);
    });
    blocks.push(`<div class="al-block">${lines.join("")}</div>`);
  }
  const more = aln.rows.length > rows.length ? `<p class="note">${fmt(aln.rows.length - rows.length)} more proteins are in the exports.</p>` : "";
  return `<div class="al" role="figure" aria-label="The distinct proteins aligned to the reference">${blocks.join("")}</div>${more}`;
}

function variantRows(r, st) {
  let vs = r.variants.map((v, i) => Object.assign({ i }, v)).filter((v) => st.impacts.has(v.impact));
  if (st.sort === "impact") vs.sort((a, b) => IMPACTS.indexOf(a.impact) - IMPACTS.indexOf(b.impact) || (RANK[a.terms[0]] ?? 99) - (RANK[b.terms[0]] ?? 99) || a.pos - b.pos);
  return vs;
}

/** The coding variants along the protein: a stem per variant at its first residue, as tall as its
 *  frequency (square-root scale), its mark coloured by impact; hover for the change. */
function proteinPlot(r, st) {
  const L = r.reference_protein.length;
  const vs = L ? variantRows(r, st).filter((v) => v.protein_pos) : [];
  if (!vs.length) return "";
  const W = 680, H = 108, base = 80, top = 12;                 // about the width it is shown at
  const X = (k) => ((Math.min(L, Math.max(1, k)) - 0.5) / L) * W;
  const maxAf = Math.max(...vs.map((v) => v.af), 1e-9);
  const Y = (af) => base - 7 - (base - 7 - top) * Math.sqrt(af / maxAf);
  const step = [10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000].find((x) => L / x <= 8) || 10000;
  const axis = [];
  for (let k = step; k < L; k += step) if (k / L > 0.05 && k / L < 0.93) axis.push(`<line x1="${X(k).toFixed(1)}" x2="${X(k).toFixed(1)}" y1="${base + 9}" y2="${base + 13}" class="axis"/><text x="${X(k).toFixed(1)}" y="${base + 25}" class="axis-label">${k.toLocaleString()}</text>`);
  const marks = [...vs].sort((a, b) => a.af - b.af).map((v) => {
    const k = parseInt(v.protein_pos, 10), x = X(k).toFixed(1), y = Y(v.af).toFixed(1);
    const tip = `${v.hgvs_p || v.hgvs_c} (${v.hgvs_c})\n${v.terms.map(TERM_TEXT).join(", ")}, ${v.impact.toLowerCase()}\n${v.ac} of ${v.an} haplotypes (${pct(v.af)})`;
    return `<g class="cp" tabindex="0" data-tip="${esc(tip)}" aria-label="${esc(tip)}"><line x1="${x}" x2="${x}" y1="${base}" y2="${y}" class="stem"/><circle cx="${x}" cy="${y}" r="4.6" class="${impactClass(v.impact)}"/></g>`;
  }).join("");
  return `<div class="svg-scroll"><svg class="lollipop ch-plot" viewBox="-6 0 ${W + 12} ${H}" role="img" aria-label="Coding variants along the protein, by frequency">
    <rect x="0" y="${base}" width="${W}" height="9" rx="2" class="backbone"/>${axis.join("")}
    <text x="0" y="${base + 25}" class="axis-label start">1</text><text x="${W}" y="${base + 25}" class="axis-label end">${L.toLocaleString()}</text>${marks}</svg></div>
    <p class="note">A stem per coding variant at its residue, as tall as its frequency (highest ${pct(maxAf)}, square-root scale); colours are impacts.</p>`;
}

function genotypeCells(r, v, genomes) {
  const cs = new Set(v.carriers);
  return genomes.map((g) => {
    const idx = r.haplotypes.map((h, i) => (h.genome === g.name ? i : -1)).filter((i) => i >= 0);
    const on = idx.filter((i) => cs.has(i)).length;
    const t = idx.map((i) => (cs.has(i) ? "1" : "0")).join("|");
    const lvl = on === 0 ? 0 : on === idx.length ? 2 : 1;
    return `<td class="gc g${lvl}" title="${esc(g.name)}: ${t}">${idx.map((i) => (cs.has(i) ? "●" : "○")).join("")}</td>`;
  }).join("");
}

function variantsTable(r, st) {
  const vs = variantRows(r, st);
  const counts = Object.fromEntries(IMPACTS.map((k) => [k, r.variants.filter((v) => v.impact === k).length]));
  const chips = IMPACTS.map((k) => `<button class="chip imp ${impactClass(k)}" data-imp="${k}" aria-pressed="${st.impacts.has(k)}">${k.toLowerCase()} <span class="faint">${fmt(counts[k])}</span></button>`).join("");
  const grid = r.genomes.length <= 40;
  const shown = vs.slice(0, st.rows);
  const body = shown.map((v) => `<tr class="clickable" data-pos="${v.pos}" data-v="${v.i}">
      <td class="mono">${esc(r.chrom)}:${fmt(v.pos + 1)}</td><td class="mono lefty allele">${esc(v.vcf.ref)}&gt;${esc(v.vcf.alt)}</td>
      <td class="mono lefty hgvs">${esc(v.hgvs_c)}</td><td class="mono lefty hgvs">${esc(v.hgvs_p || "")}</td>
      <td class="lefty terms">${esc(TERM_TEXT(v.terms[0] || ""))}${v.terms.length > 1 ? ` <span class="faint" title="${esc(v.terms.map(TERM_TEXT).join(", "))}">+${v.terms.length - 1}</span>` : ""}</td>
      <td><span class="imp-pill ${impactClass(v.impact)}">${esc(v.impact.toLowerCase())}</span></td>
      <td class="share"><span class="bar" style="--w:${(100 * v.af).toFixed(1)}%"></span>${pct(v.af)}</td>
      <td>${fmt(v.ac)}/${fmt(v.an)}</td><td>${fmt(v.hom)}</td><td>${fmt(v.het)}</td>${r.genomes.some(() => v.hemi) ? `<td>${fmt(v.hemi)}</td>` : ""}
      ${grid ? genotypeCells(r, v, r.genomes) : ""}</tr>`).join("");
  const anyHemi = r.variants.some((v) => v.hemi);
  const head = `<tr><th>Position</th><th class="lefty">Alleles</th><th class="lefty">HGVS c.</th><th class="lefty">HGVS p.</th><th class="lefty">Consequence</th>
    <th>Impact</th><th>Frequency</th><th>AC/AN</th><th title="Genomes with the variant on every haplotype">Hom</th><th title="Genomes with it on some">Het</th>${anyHemi ? "<th title=\"Haploid genomes with it\">Hemi</th>" : ""}
    ${grid ? r.genomes.map((g) => `<th class="gc-h" title="${esc(g.name)}"><span>${esc(g.name)}</span></th>`).join("") : ""}</tr>`;
  const more = vs.length > shown.length ? `<p class="note"><button class="btn small" id="ch-more">Show ${fmt(Math.min(200, vs.length - shown.length))} more</button> of ${fmt(vs.length - shown.length)} hidden; every variant is in the exports.</p>` : "";
  const canvas = !grid && vs.length ? `<div class="gt-canvas-wrap"><canvas id="ch-gt" aria-label="Genotypes: a row per variant shown above, a column per haplotype"></canvas></div>
    <p class="note">A row per variant above, in the same order; a column per haplotype, genome by genome. Hover for who carries what.</p>` : "";
  return `<div class="ch-controls"><div class="chips" role="group" aria-label="Impact">${chips}</div>
      <div class="seg" role="group" aria-label="Order"><button data-sort="position" aria-pressed="${st.sort === "position"}">By position</button><button data-sort="impact" aria-pressed="${st.sort === "impact"}">By impact</button></div></div>
    ${proteinPlot(r, st)}
    ${vs.length ? `<div class="scroll ch-scroll"><table class="data ch-var${grid ? " with-gt" : ""}"><thead>${head}</thead><tbody>${body}</tbody></table></div>${more}${canvas}`
      : `<p class="muted">${r.variants.length ? "No variant of the chosen impacts." : "No haplotype has a variant in the region."}</p>`}`;
}

/** The whole block's content for a result (r) and the view's state (st). */
export function cohortHtml(r, st) {
  const u = r.uniprot;
  const up = u ? `<p class="note">UniProt ${esc(u.accession)} (${u.reviewed ? "reviewed" : "unreviewed"}, ${fmt(u.length)} residues) ${u.equals_reference ? "is the reference's translation residue for residue" : "differs from the reference's translation; its row is in the alignment when the lengths agree"}.</p>` : "";
  const alnCtl = r._alignment ? `<div class="ch-controls"><div class="seg" role="group" aria-label="Identical residues">
      <button data-dots="1" aria-pressed="${st.dots}">Dots for the reference's</button><button data-dots="0" aria-pressed="${!st.dots}">Every residue</button></div>
      <label class="check"><input type="checkbox" id="ch-cond" ${st.condensed ? "checked" : ""}> Only columns that differ</label></div>` : "";
  return `${summaryLine(r)}
    <h5 class="ch-h">Proteins</h5>${proteinsTable(r)}${up}
    ${r._alignment ? `<h5 class="ch-h">Aligned to the reference <span class="faint">from the edits: substitutions in place, in-frame insertions and deletions as gaps, new frames in the columns they replace</span></h5>${alnCtl}${alignmentView(r, st)}
      <p class="legend-row al-legend"><span class="lg"><span class="k-sub">A</span> substituted</span><span class="lg"><span class="k-ins">A</span> inserted</span><span class="lg"><span class="k-del">-</span> deleted</span><span class="lg"><span class="k-same">·</span> the reference's</span></p>` : ""}
    <h5 class="ch-h">Variants</h5>${variantsTable(r, st)}
    <div class="row ch-dl"><button class="btn" data-x="tsv">Variants TSV</button><button class="btn" data-x="vcf">Variants VCF</button>
      ${r.proteins ? `<button class="btn" data-x="fasta">Proteins FASTA</button><button class="btn" data-x="aln">Aligned FASTA</button><button class="btn" data-x="clustal">Clustal</button>` : ""}
      <button class="btn" data-x="json">JSON</button></div>
    <p class="note">Read ${fmt(r.read.reference_bases)} reference bases${r.read.batches ? ` and each haplotype's delta pages in the region (${fmt(r.read.batches)} batched reads)` : ""}, ${fmt(r.read.ms)} ms. HGVS descriptions and consequence terms follow HGVS and Ensembl VEP; frequencies are among the haplotypes compared.</p>`;
}

export function exportText(r, kind) {
  const base = `${r.gene.symbol || r.gene.id}_${r.transcript.id}`.replace(/[^\w.-]+/g, "_");
  if (kind === "tsv") return [`${base}.variants.tsv`, tsv(r)];
  if (kind === "vcf") return [`${base}.variants.vcf`, vcf(r, r.assembly ? r.assembly.name : "", r.reference_length || null)];
  if (kind === "fasta") return [`${base}.proteins.fa`, fasta(r)];
  if (kind === "aln") return [`${base}.proteins.aligned.fa`, alignedFasta(r, r._alignment)];
  if (kind === "clustal") return [`${base}.proteins.aln`, clustal(r, r._alignment)];
  return [`${base}.json`, toJson(Object.assign({}, r, { alignment: r._alignment ? { columns: r._alignment.columns, rows: r._alignment.rows.map((x) => ({ label: x.label, sequence: x.cells.map((c) => c || "-").join(""), identity: x.identity })) } : undefined }))];
}

/** The genotype canvas of a large cohort: a row per variant (as listed), a column per haplotype. */
export function drawGenotypes(canvas, r, st, tip) {
  const vs = variantRows(r, st).slice(0, st.rows);
  const H = r.haplotypes.length;
  const cssW = canvas.parentElement.clientWidth || 800;
  const cw = Math.max(1, Math.min(8, Math.floor(cssW / Math.max(1, H)))), ch = 12;
  const w = Math.max(cssW, cw * H), h = ch * vs.length;
  const dpr = window.devicePixelRatio || 1;
  canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
  canvas.style.width = w + "px"; canvas.style.height = h + "px";
  const g = canvas.getContext("2d");
  g.scale(dpr, dpr);
  const css = getComputedStyle(canvas);
  const col = { HIGH: css.getPropertyValue("--cq-2"), MODERATE: css.getPropertyValue("--cq-1"), LOW: css.getPropertyValue("--cq-3"), MODIFIER: css.getPropertyValue("--ink-3") };
  g.fillStyle = css.getPropertyValue("--sunk");
  g.fillRect(0, 0, w, h);
  // genome boundaries
  g.fillStyle = css.getPropertyValue("--rule");
  let prev = null;
  r.haplotypes.forEach((x, i) => { if (prev !== null && x.genome !== prev) g.fillRect(i * cw, 0, 1, h); prev = x.genome; });
  vs.forEach((v, row) => {
    g.fillStyle = col[v.impact] || "#888";
    for (const i of v.carriers) g.fillRect(i * cw, row * ch + 2, Math.max(1, cw - (cw > 2 ? 1 : 0)), ch - 4);
  });
  canvas.onpointermove = (e) => {
    const b = canvas.getBoundingClientRect();
    const i = Math.floor((e.clientX - b.left) / cw), row = Math.floor((e.clientY - b.top) / ch);
    const v = vs[row], hp = r.haplotypes[i];
    if (!v || !hp) { tip(null); return; }
    tip(`${hp.genome} haplotype ${hp.hap}: ${v.carriers.includes(i) ? "carries" : "does not carry"} ${v.hgvs_c}${v.hgvs_p ? " " + v.hgvs_p : ""}`, e.clientX, e.clientY);
  };
  canvas.onpointerleave = () => tip(null);
}
