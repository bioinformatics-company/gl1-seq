// gl1-seq Genome: a genome browser over chain state (or a local genome pack, which holds exactly
// what the contracts hold). The reference is read leaf by leaf from content-addressed objects,
// public genomes are haplotype deltas against it, and any haplotype can be rebuilt in the page and
// checked against the id its manifest records. Every object is verified against its id.
import { toHex, verifyProof, render, buildTree, normalize } from "../../../ports/js/gsq.mjs";
import { PackSource, ChainSource } from "./sources.mjs";
import { Model, applyEdits, refToHap, hapToRef, editsIn, classify, variantKey, readSpan, defaultWindow, spanCovers, setRegionRecords } from "./genome.mjs";
import { findMotif, composition, topKmers, fasta, vcf, tsv } from "./tools.mjs";
import { drawIdeogram, drawTracks, layoutTracks, tokens, posAt, rowAt, fmtBp, geneAt, GUTTER } from "./view.mjs";
import { protein, consequence, translate, hapCds, cdsIntervals, cdsCodes, spliced, lengths, tagNames, CLASS_TEXT, SEVERITY, AA3, CODES } from "./genes.mjs";
import { GROUPS, groupOf, primary, biotypeText, geneLocation, links, editsNear, hapConsequence, consequencesOf, transcriptTable,
  structureSvg, proteinBlock, uniprotLine, lollipopSvg, consequenceTable, codeOptions, framesHtml, marker } from "./genes_ui.mjs";
import { compareGene, cohortHtml, emptyState, exportText, drawGenotypes, MODES } from "./cohort_ui.mjs";

const COLORS = ["#3d6cc4", "#c25a3a", "#3c9467", "#9a6b2c", "#7d52b8", "#2b8b97", "#b23d7f", "#6f7f21", "#5160d9", "#cf7f2e", "#2f7a52", "#8f3ea3"];
const SEQ_MAX = 2_000_000, MASK_MAX = 5_000_000, MIN_SPAN = 40;
const LET = "-ACMGRSVTWYHKDBN";

const S = {
  root: null, model: null, src: null, chrom: null, start: 0, end: 0, n: 0, tab: "browse",
  shown: [], colors: new Map(), haps: new Map(), seq: null, seqStart: -1, mask: null, ov: null, pick: null,
  busy: 0, gen: 0, filter: "", compareScope: "window", variantFilter: "all", rebuild: null, worker: null,
  // genes: the current sequence's gene layer, the selected gene and transcript, the gene list's
  // filters, and what the shown genomes do to each gene (computed in the background)
  genes: null, geneIssue: null, gene: null, txSel: null, geneQuery: "", geneBiotype: "all", geneSort: "position", geneChanged: false,
  impacts: null, tr: { src: "window", code: 0, format: "1", minOrf: 30, text: "" },
  // the gene page's comparison across genomes: its scope (the shown genomes or all), region and view
  cohort: emptyState(), cohortResult: null,
};

const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const fmt = (x) => (typeof x === "number" ? x.toLocaleString() : esc(x ?? ""));   // whatever is not a number is escaped
const STATUS = ["active", "withdrawn", "superseded"];
const statusText = (x) => esc(STATUS[x] ?? "status " + x);
const short = (h) => (h ? h.slice(0, 10) + "…" + h.slice(-6) : "—");
const $ = (sel, el = S.root) => el.querySelector(sel);
const $$ = (sel, el = S.root) => [...el.querySelectorAll(sel)];
const store = {
  get(k) { try { return localStorage.getItem("gsq-genome:" + k); } catch { return null; } },
  set(k, v) { try { localStorage.setItem("gsq-genome:" + k, v); } catch { /* storage blocked */ } },
};

const MARK = `<svg width="22" height="22" viewBox="0 0 22 22" aria-hidden="true"><path d="M6 2c0 6 10 6 10 12s-10 6-10 6M16 2c0 6-10 6-10 12s10 6 10 6" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/><path d="M7.5 5.5h7M9 8.5h4M9 13.5h4M7.5 16.5h7" stroke="var(--accent)" stroke-width="1.7" stroke-linecap="round"/></svg>`;

export async function mount(el) {
  S.root = el;
  const th = store.get("theme");
  if (th) document.documentElement.dataset.theme = th;
  window.__gsq = { S, go, setTab, select, gotoGene, selectGene, findGene, compareGene, ready: windowReady, hapsOver, hapsWhole,
    setRegionRecords, lib: { editsIn, refToHap, hapToRef } };
  const q = new URLSearchParams(location.search);
  if (q.get("pack")) return open(() => PackSource.fromUrl(q.get("pack")), q);
  if (q.get("rpc") && q.get("registry")) return open(async () => new ChainSource(q.get("rpc"), q.get("registry")), q);
  renderStart();
}

// ------------------------------------------------------------------------------- start
function renderStart(error = "") {
  const rpc = store.get("rpc") || "", reg = store.get("registry") || "";
  S.root.innerHTML = `
  <div class="start"><div class="start-card">
    <div class="brand">${MARK}<span>gl1-seq Genome</span></div>
    <h1>The reference genome and public genomes, read from chain state</h1>
    <p class="lede">The reference is stored in full, leaf by leaf; every other genome is a delta against it.
      Each object is checked against its id as it arrives, and any haplotype can be rebuilt here and compared
      with the id recorded on chain.</p>
    <div class="ways">
      <div>
        <h2>Open a genome pack</h2>
        <p>What <span class="mono">gl1seq.genome.prepare</span> writes: exactly the objects and entries the contracts hold. Nothing leaves this page.</p>
        <label class="drop" id="drop"><input type="file" id="file" accept=".gsqpack" hidden><b>Choose a .gsqpack file</b><span class="faint">or drop it here</span></label>
        <div class="row"><label class="field" style="flex:1"><span>Or a URL (served with range requests)</span><input id="url" placeholder="genome.gsqpack"></label><button class="btn" id="open-url">Open</button></div>
      </div>
      <div>
        <h2>Read from chain</h2>
        <p>A JSON-RPC endpoint and the address of a GenomeRegistry. Reads only: nothing is signed or sent.</p>
        <label class="field"><span>RPC endpoint</span><input id="rpc" placeholder="https://…" value="${esc(rpc)}"></label>
        <label class="field"><span>GenomeRegistry address</span><input id="registry" class="mono" placeholder="0x…" value="${esc(reg)}"></label>
        <button class="btn primary" id="connect">Connect</button>
      </div>
    </div>
    <div class="err" role="alert">${esc(error)}</div>
    <p class="foot">Public genomes only: chain state cannot be erased, so the registry holds open-consent datasets, and personal genomic data never goes on chain.
      Links can open a source directly: <span class="mono nowrap">?pack=URL</span> or <span class="mono nowrap">?rpc=URL&amp;registry=0x…</span>.</p>
  </div></div>`;
  const file = $("#file"), drop = $("#drop");
  file.onchange = () => file.files[0] && open(() => PackSource.fromFile(file.files[0]));
  drop.ondragover = (e) => { e.preventDefault(); drop.classList.add("over"); };
  drop.ondragleave = () => drop.classList.remove("over");
  drop.ondrop = (e) => { e.preventDefault(); drop.classList.remove("over"); const f = e.dataTransfer.files[0]; if (f) open(() => PackSource.fromFile(f)); };
  $("#open-url").onclick = () => { const u = $("#url").value.trim(); if (u) open(() => PackSource.fromUrl(u)); };
  $("#connect").onclick = () => {
    const r = $("#rpc").value.trim(), g = $("#registry").value.trim();
    if (!r || !/^0x[0-9a-fA-F]{40}$/.test(g)) return renderStart("Give an RPC endpoint and a 20-byte registry address (0x followed by 40 hex digits).");
    store.set("rpc", r); store.set("registry", g);
    open(async () => new ChainSource(r, g));
  };
}

async function open(makeSource, q = new URLSearchParams()) {
  S.root.innerHTML = `<div class="start"><div class="start-card"><div class="brand">${MARK}<span>gl1-seq Genome</span></div>
    <h1>Reading the registry…</h1><p class="lede">The assembly's records, its sequences' ids and the genomes' entries, each checked as it arrives.</p><div class="busy-line"></div></div></div>`;
  try {
    const src = await makeSource();
    const qs = Number(q.get("start")), qe = Number(q.get("end"));
    const m = await new Model(src).open({ genomes: (q.get("genomes") || "").split(",").filter(Boolean), chrom: q.get("chrom"),
      window: Number.isFinite(qs) && qe > qs ? [qs, qe] : null });
    S.src = src; S.model = m;
    src.onStats(() => renderStatus());
    m.genomes.forEach((g, i) => S.colors.set(g.id, COLORS[i % COLORS.length]));
    renderApp();
    const chrom = q.get("chrom") && m.byName.has(q.get("chrom")) ? q.get("chrom") : m.members[0].name;
    const want = (q.get("genomes") || "").split(",").filter(Boolean);
    S.shown = (want.length ? m.genomes.filter((g) => want.includes(g.name)) : m.genomes.slice(0, Math.min(4, m.genomes.length))).filter((g) => g.status === 0);
    renderRail();
    const start = Number(q.get("start")), end = Number(q.get("end"));
    await useChrom(chrom, Number.isFinite(start) && end > start ? [start, end] : null);
    if (q.get("gene")) { const hit = await findGene(q.get("gene")); if (hit) await gotoGene(hit); }
    if (q.get("tab")) setTab(q.get("tab"));
  } catch (e) {
    console.error(e);
    renderStart(String(e && e.message || e));
  }
}

// ------------------------------------------------------------------------------- shell
function renderApp() {
  const d = S.model.info;
  const label = d.kind === "pack" ? `<b>Pack</b><span class="mono" title="${esc(d.name)}">${esc(d.name)}</span>`
    : `<b>Chain ${esc(d.chainId)}</b><span class="mono" title="${esc(d.registry)}">${esc(short(d.registry))}</span>`;
  S.root.innerHTML = `
  <div class="app">
    <header class="top">
      <div class="brand">${MARK}<span>gl1-seq Genome</span><small>chain-state genome browser</small></div>
      <div class="source-pill" title="Where objects come from">${label}</div>
      <div class="verified" id="status"></div>
      <div class="spacer"></div>
      <button class="icon-btn" id="theme" title="Light or dark" aria-label="Switch light or dark"><svg width="16" height="16" viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="6" fill="none" stroke="currentColor" stroke-width="1.5"/><path d="M8 2a6 6 0 0 1 0 12z" fill="currentColor"/></svg></button>
      <button class="icon-btn" id="close" title="Open another source" aria-label="Open another source"><svg width="16" height="16" viewBox="0 0 16 16" aria-hidden="true"><path d="M3 9.5L8 4l5 5.5zM3 12h10" fill="none" stroke="currentColor" stroke-width="1.5" stroke-linejoin="round" stroke-linecap="round"/></svg></button>
    </header>
    <div class="body">
      <aside class="rail" id="rail"></aside>
      <main class="main">
        <nav class="tabs" role="tablist">
          ${[["browse", "Browse"], ...(S.model.hasGenes() ? [["genes", "Genes"]] : []), ["compare", "Compare"], ["rebuild", "Rebuild"], ["tools", "Tools"], ["chain", "Chain"]].map(([k, t]) =>
            `<button role="tab" data-tab="${k}" aria-selected="${k === S.tab}">${t}</button>`).join("")}
        </nav>
        <div class="view" id="view"></div>
      </main>
    </div>
  </div>
  <div class="tip hidden" id="tip"></div>`;
  $("#theme").onclick = () => {
    const cur = document.documentElement.dataset.theme || (matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light");
    const next = cur === "dark" ? "light" : "dark";
    document.documentElement.dataset.theme = next;
    store.set("theme", next);
    redraw(true);
  };
  $("#close").onclick = () => { location.search = ""; };
  $$(".tabs button").forEach((b) => (b.onclick = () => setTab(b.dataset.tab)));
  renderStatus();
}

function renderStatus() {
  const el = $("#status");
  if (!el || !S.src) return;
  const s = S.src.stats;
  el.innerHTML = `<svg width="14" height="14" viewBox="0 0 14 14" aria-hidden="true"><path d="M3 7.5l2.6 2.6L11 4.5" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/></svg>
    <span>${fmt(s.verified)} objects verified · ${(s.bytes / 1e6).toFixed(1)} MB</span>`;
  el.title = `${fmt(s.requests)} reads from the source, ${fmt(s.hits)} answered from the page's cache; every object was hashed and compared with its id`;
}

function renderRail() {
  const m = S.model, a = m.assembly;
  const maxN = Math.max(...m.members.map((x) => x.n));
  const q = S.filter.toLowerCase();
  const gs = m.genomes.filter((g) => !q || g.name.toLowerCase().includes(q) || (g.meta || "").toLowerCase().includes(q));
  $("#rail").innerHTML = `
    <section>
      <h2>Assembly</h2>
      <div class="asm-name">${esc(a.name)}</div>
      <div class="hash" title="${esc(a.id)}">${esc(short(a.id))}</div>
      ${a.status ? `<p class="note bad">Marked ${a.status === 1 ? "withdrawn" : "superseded"} by its curator.</p>` : ""}
    </section>
    <section>
      <h2>Sequences <span class="faint">${m.members.length}</span></h2>
      <ul class="seq-list">${m.members.map((x) => `<li><button data-chrom="${esc(x.name)}" aria-current="${x.name === S.chrom}">
        <span>${esc(x.name)}</span><span class="len">${fmtBp(x.n, x.n)}</span><span class="bar"><i style="width:${(100 * x.n / maxN).toFixed(1)}%"></i></span></button></li>`).join("")}</ul>
    </section>
    <section>
      <h2>Genomes <span class="faint">${m.genomes.length}</span></h2>
      <input class="genome-filter" id="gfilter" placeholder="Filter by name or metadata" value="${esc(S.filter)}" aria-label="Filter genomes">
      <ul class="genome-list">${gs.map((g) => {
        const on = S.shown.some((x) => x.id === g.id);
        return `<li><label title="${esc(g.id)}"><input type="checkbox" data-genome="${esc(g.id)}" ${on ? "checked" : ""}>
          <span class="sw" style="background:${S.colors.get(g.id)}"></span><span class="${g.status ? "withdrawn" : ""}">${esc(g.name)}</span>
          <span class="n">${fmt(g.count)} hap</span></label></li>`;
      }).join("")}</ul>
      <p class="note">Ticked genomes are drawn in Browse and compared in Compare.</p>
    </section>`;
  $$(".seq-list button").forEach((b) => (b.onclick = () => useChrom(b.dataset.chrom)));
  $$(".genome-list input").forEach((c) => (c.onchange = () => toggleGenome(c.dataset.genome, c.checked)));
  const f = $("#gfilter");
  f.oninput = () => { S.filter = f.value; const pos = f.selectionStart; renderRail(); const g = $("#gfilter"); g.focus(); g.setSelectionRange(pos, pos); };
}

function setTab(t) {
  if (t === "genes" && !S.model.hasGenes()) t = "browse";
  S.tab = t;
  const tip = $("#tip");
  if (tip) tip.classList.add("hidden");
  $$(".tabs button").forEach((b) => b.setAttribute("aria-selected", String(b.dataset.tab === t)));
  renderView();
}

function renderView() {
  const v = $("#view");
  if (!v) return;
  ({ browse: renderBrowse, genes: renderGenes, compare: renderCompare, rebuild: renderRebuild, tools: renderTools, chain: renderChain })[S.tab](v);
}

// ------------------------------------------------------------------------------- state changes
async function useChrom(name, win = null) {
  const m = S.model.member(name);
  S.chrom = name; S.n = m.n; S.pick = null; S.seq = null; S.seqStart = -1; S.mask = null; S.ov = null;
  S.haps = new Map();
  S.genes = null; S.geneIssue = null; S.gene = null; S.txSel = null; S.impacts = null;
  if (win) { S.start = Math.max(0, win[0]); S.end = Math.min(m.n, win[1]); }
  else [S.start, S.end] = defaultWindow(m.n);
  // 5.11.16: every read this view needs starts now, side by side (the overview, the genes, the shown
  // genomes' edits, the window's bases and soft-mask); what follows waits only for what it draws.
  // 5.11.17: the shown genomes' edits of the window only (and as much again on each side), not their
  // whole deltas: the rest is read as the window moves, or when a view asks for all of it
  const ovP = S.model.overview(name);
  const genesP = m.layers.genes ? S.model.genes(name) : null;
  if (genesP) genesP.catch(() => {});
  const hapsP = loadGenomes();
  if (S.end - S.start <= SEQ_MAX) S.model.sequence(name, S.start, S.end).catch(() => {});
  if (S.end - S.start <= MASK_MAX && m.layers.mask) S.model.maskRuns(name, S.start, S.end).catch(() => {});
  S.ov = await ovP;
  if (genesP) {
    try { S.genes = await genesP; } catch (e) { console.error(e); S.geneIssue = `its gene layer is not used: ${e.message}`; }
  }
  renderRail();
  renderView();
  S.ideo = null;
  redraw(true);
  hapsP.then(() => S.model.prefetchManifests());       // 5.11.16: then the other genomes' manifests
  loadWindow();
}

async function toggleGenome(id, on) {
  const g = S.model.genomes.find((x) => x.id === id);
  if (on && !S.shown.some((x) => x.id === id)) S.shown.push(g);
  if (!on) S.shown = S.shown.filter((x) => x.id !== id);
  renderView();
  loadGenomes();
}

function select(names) {
  S.shown = S.model.genomes.filter((g) => names.includes(g.name));
  renderRail(); renderView(); return loadGenomes();
}

// 5.11.17: the shown genomes' edits are read as the views need them. S.haps maps a shown genome to its
// haplotypes of the sequence: hap -> { entry, edits, lo, hi, whole }, `edits` those that touch [lo, hi]
// (a region's, read by position: Model.hapRegion) or, once some view has read it, the whole delta.
// Browse keeps the window covered (readSpan: the window and as much again on each side); a window wider
// than REGION_RECORDS of a haplotype's records is not read until asked for (the whole delta).

/** The shown genomes' haplotypes of the sequence, with the edits of the window as it is now. */
async function loadGenomes() {
  const chrom = S.chrom, a = S.start, b = S.end;
  const tasks = S.shown.map(async (g) => {
    try {
      let haps = S.haps.get(g.id);
      if (!haps) {
        const es = await S.model.entries(g, chrom);
        if (S.chrom !== chrom) return;
        haps = S.haps.get(g.id);
        if (!haps) {
          haps = new Map(es.map((e) => [e.hap, { entry: e, edits: null, lo: 0, hi: 0, whole: false }]));
          S.haps.set(g.id, haps);
          redraw();
        }
      }
      await Promise.all([...haps.values()].map((h) => coverHap(g, h, a, b)));
    } catch (e) {
      console.error(e);
      if (S.chrom === chrom && !S.haps.has(g.id)) S.haps.set(g.id, new Map());
      toast(`${g.name}: ${e.message}`);
    }
    if (S.chrom === chrom) redraw();
  });
  await Promise.all(tasks);
  if (S.chrom !== chrom) return;
  if (S.tab === "compare") renderView();
  if (S.tab === "genes") refreshGenes();
  if (S.tab === "browse") { if (S.pick) renderDrawer(); else refreshHint(); }
}

/** One haplotype's edits over [a, b] for Browse, when they are not at hand and the window is not too
 *  wide: the span readSpan gives (a span read for a window since left is kept until one that covers the
 *  window as it is now arrives). */
async function coverHap(g, h, a, b) {
  if (!spanCovers(h, a, b)) {
    const sp = readSpan(h.entry, a, b);
    if (!sp) return;
    h.error = null;
    try {
      const r = await S.model.hapRegion(g, h.entry, sp[0], sp[1]);
      if (!h.whole && (r.whole || !spanCovers(h, S.start, S.end))) Object.assign(h, { edits: r.edits, lo: r.lo, hi: r.hi, whole: r.whole });
    } catch (e) {
      console.error(e);
      h.error = e.message;
      return;
    }
  }
  readAhead(g, h, a, b);
}

/** After the window's edits, those of four windows on each side, read after the view's reads, so that
 *  moving the window seldom waits: kept when they arrive if they cover the window as it is then. */
function readAhead(g, h, a, b) {
  if (h.whole) return;
  const sp = readSpan(h.entry, a, b, 4);
  if (!sp || (h.lo <= sp[0] && sp[1] <= h.hi) || (sp[0] >= a && sp[1] <= b)) return;   // at hand, or only the window itself
  S.model.hapRegion(g, h.entry, sp[0], sp[1], { low: true }).then((r) => {
    if (h.whole || !spanCovers(r, S.start, S.end) || r.hi - r.lo <= h.hi - h.lo) return;
    Object.assign(h, { edits: r.edits, lo: r.lo, hi: r.hi, whole: r.whole });
  }).catch(() => {});
}

/** Whether every shown haplotype's edits of the window are at hand (or the window is too wide for
 *  them to be read without asking): what Browse draws is complete. */
function windowReady() {
  if (!S.shown.every((g) => S.haps.has(g.id))) return false;
  for (const g of S.shown) {
    for (const h of S.haps.get(g.id).values()) if (!spanCovers(h, S.start, S.end) && readSpan(h.entry, S.start, S.end) && !h.error) return false;
  }
  return true;
}

/** Haplotypes too wide a window leaves unread: [count, objects to read their whole deltas]. */
function unreadInWindow() {
  let k = 0, objs = 0;
  for (const g of S.shown) for (const h of (S.haps.get(g.id) || new Map()).values()) {
    if (!spanCovers(h, S.start, S.end) && !readSpan(h.entry, S.start, S.end)) { k++; objs += deltaObjects(h.entry); }
  }
  return [k, objs];
}

/** About how many objects a whole delta is: pages of some 18 records and their nodes. */
const deltaObjects = (e) => Math.ceil(e.deltaCount / 17);

/** The shown genomes' objects that reading their whole deltas of this sequence takes (none for a delta
 *  already read). */
function wholeObjects(genomes) {
  let n = 0;
  for (const g of genomes) for (const h of (S.haps.get(g.id) || new Map()).values()) if (!h.whole) n += deltaObjects(h.entry);
  return n;
}

/** Genomes' haplotypes of the sequence with their edits over [a, b] (a map shaped as S.haps): Browse's
 *  where they cover it, the rest read by region. Browse's own are left as they are. */
async function hapsOver(genomes, a, b) {
  const chrom = S.chrom, out = new Map();
  await Promise.all(genomes.map(async (g) => {
    const es = await S.model.entries(g, chrom);
    const m = new Map(es.map((e) => [e.hap, null]));
    await Promise.all(es.map(async (e) => {
      const cur = S.haps.get(g.id) && S.haps.get(g.id).get(e.hap);
      if (spanCovers(cur, a, b)) { m.set(e.hap, cur); return; }
      const r = await S.model.hapRegion(g, e, a, b);
      m.set(e.hap, { entry: e, edits: r.edits, lo: r.lo, hi: r.hi, whole: r.whole });
    }));
    out.set(g.id, m);
  }));
  return out;
}

/** One shown haplotype with its edits over [a, b] (Browse's when they cover it). */
async function hapOver(g, hap, a, b) {
  const hs = (await hapsOver([g], a, b)).get(g.id);
  const x = hs && hs.get(hap);
  if (!x) throw new Error(`${g.name} has no haplotype ${hap} of ${S.chrom}`);
  return x;
}

/** One shown haplotype with its whole delta of the sequence (read on request), kept for Browse too. */
async function hapWhole(g, hap) {
  const chrom = S.chrom;
  const e = (await S.model.entries(g, chrom)).find((x) => x.hap === hap);
  if (!e) throw new Error(`${g.name} has no haplotype ${hap} of ${chrom}`);
  const h = { entry: e, edits: await S.model.edits(g, e), lo: 0, hi: e.baseN, whole: true };
  const cur = S.chrom === chrom && S.haps.get(g.id);
  if (cur && cur.has(hap)) Object.assign(cur.get(hap), h, { error: null });
  return h;
}

/** Genomes' haplotypes of the sequence with their whole deltas (read on request: every view that
 *  needs all of them asks here), kept in S.haps for Browse too. */
async function hapsWhole(genomes, progress = null) {
  const chrom = S.chrom, out = new Map();
  const lists = await Promise.all(genomes.map((g) => S.model.entries(g, chrom)));
  const total = lists.reduce((x, es) => x + es.length, 0);
  let done = 0;
  await Promise.all(genomes.map(async (g, i) => {
    const m = new Map(lists[i].map((e) => [e.hap, null]));
    await Promise.all(lists[i].map(async (e) => {
      const h = { entry: e, edits: await S.model.edits(g, e), lo: 0, hi: e.baseN, whole: true };
      m.set(e.hap, h);
      const cur = S.chrom === chrom && S.haps.get(g.id);
      if (cur && cur.has(e.hap)) Object.assign(cur.get(e.hap), h, { error: null });
      done++;
      if (progress) progress(done, total);
    }));
    out.set(g.id, m);
  }));
  if (S.chrom === chrom) redraw();
  return out;
}

/** Browse's note under the tracks when the window is too wide for some shown haplotype's edits to be
 *  read without asking: what reading all of them takes, and a button that does. */
function farNote() {
  const [k, objs] = unreadInWindow();
  if (!k) return "";
  return `<p class="muted far-note" id="far-note">The window is too wide to read ${k === 1 ? "one shown haplotype's" : `${fmt(k)} shown haplotypes'`} edits as you move: zoom in, or
    <button class="btn" id="far-read">Read their whole deltas of ${esc(S.chrom)}</button> <span class="faint">(about ${fmt(objs)} objects)</span></p>`;
}

function bindFarNote(d) {
  const b = $("#far-read", d);
  if (!b) return;
  b.onclick = async () => {
    b.disabled = true;
    b.textContent = "Reading…";
    try {
      const want = S.shown.filter((g) => [...(S.haps.get(g.id) || new Map()).values()].some((h) => !h.whole));
      await hapsWhole(want, (n, t) => { b.textContent = `Reading: ${fmt(n)} of ${fmt(t)} haplotypes…`; });
    } catch (e) {
      console.error(e);
      toast(e.message);
    }
    refreshHint();
  };
}

/** The drawer's hint again (no base or gene picked), with the note on too wide a window. */
function refreshHint() {
  const d = $("#drawer");
  if (!d || S.pick || S.tab !== "browse") return;
  const want = drawerHint();
  if (d.dataset.hint === want) return;
  d.dataset.hint = want;
  d.innerHTML = want;
  bindFarNote(d);
}

let windowTimer = null;
function loadWindow() {
  clearTimeout(windowTimer);
  windowTimer = setTimeout(async () => {
    const gen = ++S.gen, chrom = S.chrom, a = S.start, b = S.end;
    loadGenomes();                                    // 5.11.17: the shown genomes' edits of the new window
    try {
      busy(1);
      const wantSeq = b - a <= SEQ_MAX, wantMask = b - a <= MASK_MAX && !!S.model.member(chrom).layers.mask;
      const [codes, runs] = await Promise.all([wantSeq ? S.model.sequence(chrom, a, b) : null,      // 5.11.16: side by side
        wantMask ? S.model.maskRuns(chrom, a, b) : null]);
      if (gen !== S.gen) return;
      if (wantSeq) { S.seq = codes; S.seqStart = a; } else { S.seq = null; S.seqStart = -1; }
      S.mask = wantMask ? runs : null;
      redraw();
      if (S.pick && !S.pick.gene) renderDrawer();
    } catch (e) {
      console.error(e);
      toast(e.message);
    } finally {
      busy(-1);
    }
  }, 90);
}

function go(chrom, start, end) {
  if (chrom && chrom !== S.chrom) return useChrom(chrom, [start, end]);
  const n = S.n;
  let span = Math.max(MIN_SPAN, Math.min(n, Math.round(end - start)));
  let a = Math.round(start);
  a = Math.max(0, Math.min(n - span, a));
  S.start = a; S.end = a + span;
  const w = $("#where");
  if (w && document.activeElement !== w) w.value = locusText();
  const sp = $("#span");
  if (sp) sp.textContent = fmtBp(span, span) + " shown";
  redraw();
  loadWindow();
}

function zoom(f, center = (S.start + S.end) / 2) {
  const span = (S.end - S.start) * f;
  const t = (center - S.start) / (S.end - S.start);
  go(S.chrom, center - span * t, center - span * t + span);
}

const locusText = () => `${S.chrom}:${(S.start + 1).toLocaleString()}-${S.end.toLocaleString()}`;

function parseLocus(text) {
  const t = text.trim().replace(/,/g, "");
  let m = t.match(/^(?:([^:\s]+):)?(\d+)(?:\s*[-–]\s*(\d+))?$/);
  if (!m) return null;
  const chrom = m[1] || S.chrom;
  if (!S.model.byName.has(chrom)) return null;
  const a = Number(m[2]);
  if (m[3]) return [chrom, Math.max(0, a - 1), Number(m[3])];
  const half = Math.round((S.end - S.start) / 2);
  return [chrom, a - 1 - half, a - 1 + half];
}

function busy(d) {
  S.busy += d;
  const b = $("#busy");
  if (b) b.classList.toggle("hidden", S.busy <= 0);
}

function toast(msg) {
  const d = $(".drawer");
  if (d) { d.innerHTML = `<p class="bad">${esc(msg)}</p>`; return; }
  console.warn(msg);
}

// ------------------------------------------------------------------------------- browse
function renderBrowse(v) {
  const m = S.model.member(S.chrom);
  v.innerHTML = `
  <div class="browse">
    <div class="ideo">
      <div class="ideo-head"><h3>${esc(S.chrom)}</h3><span class="muted">${fmt(m.n)} bases · ${S.ov ? fmt(S.ov.leaves) + " content-defined leaves" : "no overview layer"}${S.model.layerIssue(S.chrom) ? ` · <span class="bad" title="the page does not use it">${esc(S.model.layerIssue(S.chrom))}</span>` : ""}</span>
        <span class="hash" title="sequence id ${esc(m.id)}">${esc(short(m.id))}</span></div>
      <canvas id="ideo" aria-label="Chromosome ideogram: bands from G+C content; click to move the window"></canvas>
    </div>
    <div class="locus">
      <input class="where" id="where" value="${esc(locusText())}" aria-label="${S.model.hasGenes() ? "Locus or gene" : "Locus"}" spellcheck="false" autocomplete="off"${S.model.hasGenes() ? ' list="gene-dl" placeholder="chr:start-end or a gene"' : ""}>
      <datalist id="gene-dl"></datalist>
      <button class="btn" id="zin" title="Zoom in (+)" aria-label="Zoom in">＋</button>
      <button class="btn" id="zout" title="Zoom out (−)" aria-label="Zoom out">－</button>
      <button class="btn" id="left" title="Move left (←)" aria-label="Move left">◀</button>
      <button class="btn" id="right" title="Move right (→)" aria-label="Move right">▶</button>
      <button class="btn" id="whole" title="The whole sequence">Whole</button>
      <span class="span" id="span">${fmtBp(S.end - S.start, S.end - S.start)} shown</span>
      <div class="legend"><span><i style="background:var(--nt-a)"></i>A</span><span><i style="background:var(--nt-c)"></i>C</span><span><i style="background:var(--nt-g)"></i>G</span><span><i style="background:var(--nt-t)"></i>T</span>
        <span><i style="background:var(--v-ins)"></i>insertion</span><span><i style="background:var(--v-del)"></i>deletion</span><span><i style="background:var(--v-cx)"></i>complex</span></div>
    </div>
    <div class="busy-line hidden" id="busy"></div>
    <div class="tracks"><canvas id="tracks" tabindex="0" aria-label="Tracks: drag to move, wheel to zoom, click a base for details"></canvas></div>
    <div class="drawer" id="drawer">${drawerHint()}</div>
  </div>`;
  const where = $("#where");
  const jump = async () => {
    const L = parseLocus(where.value);
    if (L) { where.setCustomValidity(""); go(...L); return; }
    const hit = S.model.hasGenes() ? await findGene(where.value) : null;
    if (hit) { where.setCustomValidity(""); where.blur(); await gotoGene(hit); return; }
    where.setCustomValidity(S.model.hasGenes() ? "Write chr:start-end or a gene's symbol or id" : "Write chr:start-end");
    where.reportValidity();
  };
  where.onkeydown = (e) => { if (e.key === "Enter") jump(); };
  where.oninput = async (e) => {
    where.setCustomValidity("");
    if (!S.model.hasGenes()) return;
    if (e.inputType === "insertReplacementText") {      // a suggestion was picked
      const hit = await findGene(where.value);
      if (hit && hit.symbol.toUpperCase() === where.value.trim().toUpperCase()) { jump(); return; }
    }
    suggestGenes(where.value);
  };
  $("#zin").onclick = () => zoom(0.5);
  $("#zout").onclick = () => zoom(2);
  $("#left").onclick = () => { const s = S.end - S.start; go(S.chrom, S.start - s * 0.6, S.end - s * 0.6); };
  $("#right").onclick = () => { const s = S.end - S.start; go(S.chrom, S.start + s * 0.6, S.end + s * 0.6); };
  $("#whole").onclick = () => go(S.chrom, 0, S.n);
  bindIdeogram($("#ideo"));
  bindTracks($("#tracks"));
  bindFarNote($("#drawer"));
  if (!S._resize) {
    S._resize = true;
    window.addEventListener("resize", () => { S.ideo = null; redraw(true); });
  }
  redraw(true);
  if (S.pick) renderDrawer();
}

let raf = 0;
function redraw(full = false) {
  if (raf) return;
  raf = requestAnimationFrame(() => {
    raf = 0;
    if (S.tab !== "browse") return;
    const ic = $("#ideo"), tc = $("#tracks");
    if (!ic || !tc) return;
    const T = tokens(S.root);
    if (full || !S.ideoState) S.ideoState = { ov: S.ov, n: S.n, bins: null };
    Object.assign(S.ideoState, { start: S.start, end: S.end, ov: S.ov, n: S.n });
    S.ideoGeom = drawIdeogram(ic, T, S.ideoState);
    const st = { start: S.start, end: S.end, seq: S.seq, seqStart: S.seqStart, mask: S.mask, ov: S.ov, hasMask: !!S.model.member(S.chrom).layers.mask,
                 shown: S.shown, haps: S.haps, colors: S.colors, pick: S.pick && !S.pick.gene ? S.pick : null,
                 width: tc.clientWidth, genes: S.genes, gene: S.gene, txOf, aa: aaRow() };
    S.lay = layoutTracks(st);
    S.lay.aa = st.aa;
    drawTracks(tc, T, st, S.lay);
  });
}

function bindIdeogram(c) {
  let dragging = false;
  const toBp = (e) => {
    const r = c.getBoundingClientRect(), g = S.ideoGeom || { x0: 6, W: r.width - 12 };
    return Math.max(0, Math.min(S.n, ((e.clientX - r.left - g.x0) / g.W) * S.n));
  };
  c.onpointerdown = (e) => { dragging = true; c.setPointerCapture(e.pointerId); const s = S.end - S.start, x = toBp(e); go(S.chrom, x - s / 2, x + s / 2); };
  c.onpointermove = (e) => { if (!dragging) return; const s = S.end - S.start, x = toBp(e); go(S.chrom, x - s / 2, x + s / 2); };
  c.onpointerup = () => { dragging = false; };
}

function bindTracks(c) {
  let drag = null;
  const tip = $("#tip");
  c.onpointerdown = (e) => { drag = { x: e.clientX, start: S.start, end: S.end, moved: false }; c.setPointerCapture(e.pointerId); };
  c.onpointermove = (e) => {
    if (drag) {
      const W = c.getBoundingClientRect().width - GUTTER - 12;
      const dx = e.clientX - drag.x;
      if (Math.abs(dx) > 3) { drag.moved = true; c.classList.add("dragging"); }
      if (drag.moved) {
        const shift = (-dx / W) * (drag.end - drag.start);
        go(S.chrom, drag.start + shift, drag.end + shift);
      }
      tip.classList.add("hidden");
      return;
    }
    showTip(e, c, tip);
  };
  c.onpointerup = (e) => {
    c.classList.remove("dragging");
    const was = drag;
    drag = null;
    if (was && !was.moved) {
      tip.classList.add("hidden");
      const row = S.lay && rowAt(S.lay, c, e.clientY);
      const it = row && row.key === "genes" ? geneAt(row, e.clientX - c.getBoundingClientRect().left) : null;
      if (it) { selectGene(it.g.id, it.t && it.t.id); return; }
      const pos = posAt(S, c, e.clientX);
      if (pos !== null) { S.pick = { pos }; renderDrawer(); redraw(); }
    }
  };
  c.onpointerleave = () => tip.classList.add("hidden");
  c.onwheel = (e) => {
    e.preventDefault();
    if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      const s = S.end - S.start, d = ((e.deltaX || e.deltaY) / 600) * s;
      return go(S.chrom, S.start + d, S.end + d);
    }
    const pos = posAt(S, c, e.clientX);
    zoom(e.deltaY > 0 ? 1.25 : 0.8, pos === null ? undefined : pos);
  };
  c.onkeydown = (e) => {
    const s = S.end - S.start;
    if (e.key === "ArrowLeft") go(S.chrom, S.start - s * 0.2, S.end - s * 0.2);
    else if (e.key === "ArrowRight") go(S.chrom, S.start + s * 0.2, S.end + s * 0.2);
    else if (e.key === "+" || e.key === "=") zoom(0.5);
    else if (e.key === "-") zoom(2);
    else if (e.key === "Escape" && S.pick) closeDrawer();
    else return;
    e.preventDefault();
  };
}

function refAt(pos) {
  if (S.seq && pos >= S.seqStart && pos < S.seqStart + S.seq.length) return S.seq[pos - S.seqStart];
  return null;
}

function alleleText(e) {
  const c = classify(e);
  const ins = render(e.ins, 1);
  if (c === "snv") return `${LET[refAt(e.pos)] || "?"}→${ins}`;
  if (c === "ins") return `+${e.ins.length} ${ins.length > 12 ? ins.slice(0, 12) + "…" : ins}`;
  if (c === "del") return `−${e.del}`;
  return `${e.del} → ${ins.length > 12 ? ins.slice(0, 12) + "…" : ins}`;
}

function showTip(e, c, tip) {
  const pos = posAt(S, c, e.clientX);
  const row = S.lay && rowAt(S.lay, c, e.clientY);
  if (pos === null || !row) { tip.classList.add("hidden"); return; }
  const r = refAt(pos);
  let html = `<div class="mono">${esc(S.chrom)}:${(pos + 1).toLocaleString()}${r ? " · " + LET[r] : ""}</div>`;
  const span = Math.max(1, Math.ceil((S.end - S.start) / (c.getBoundingClientRect().width - GUTTER)));
  if (row.key === "hap") {
    const { edits } = S.haps.get(row.g.id).get(row.hap);
    const near = editsIn(edits, pos - span, pos + span + 1);
    const h = refToHap(edits, pos);
    html += `<div>${esc(row.label)}: haplotype position ${(h.pos + 1).toLocaleString()}${h.deleted ? " (deleted here)" : ""}</div>`;
    for (const x of near.slice(0, 6)) html += `<div>${esc(classify(x))} at ${(x.pos + 1).toLocaleString()}: <span class="mono">${esc(alleleText(x))}</span></div>`;
    if (near.length > 6) html += `<div>… ${near.length - 6} more here</div>`;
  } else if (row.key === "leaves" && S.ov) {
    const i = Model.leafAt(S.ov, pos);
    html += `<div>Leaf ${fmt(i)} of ${fmt(S.ov.leaves)}: ${fmt(S.ov.len[i])} bases, ${S.ov.len[i] - S.ov.nn[i] ? ((100 * S.ov.gc[i]) / (S.ov.len[i] - S.ov.nn[i])).toFixed(1) + "% G+C" : "unsequenced"}</div>`;
  } else if (row.key === "mask" && S.ov) {
    const i = Model.leafAt(S.ov, pos);
    html += `<div>${((100 * S.ov.masked[i]) / S.ov.len[i]).toFixed(0)}% of this leaf is soft-masked (repeats)</div>`;
  } else if (row.key === "count") {
    let k = 0, t = 0;
    for (const g of S.shown) for (const x of (S.haps.get(g.id) || new Map()).values()) {
      if (!spanCovers(x, S.start, S.end)) continue;            // 5.11.17: haplotypes whose edits here are at hand
      t++;
      if (editsIn(x.edits, pos - span, pos + span + 1).length) k++;
    }
    html += `<div>${k} of ${t} shown haplotypes differ from the reference here</div>`;
  } else if (row.key === "genes") {
    const it = geneAt(row, e.clientX - c.getBoundingClientRect().left);
    if (!it) { tip.classList.add("hidden"); return; }
    html = geneTip(it.g, it.t);
  } else if (row.key === "genedens") {
    const k = S.genes.filter((g) => g.end > S.start && g.start < S.end).length;
    html += `<div>${fmt(k)} genes in the window: zoom in to below ${fmtBp(8e6, 1e6)} to see them</div>`;
  } else if (row.key === "aa" && S.lay.aa) {
    const r = residueUnder(S.lay.aa, pos);
    if (r) html += `<div>${esc(S.lay.aa.label)} residue ${fmt(r.k)} of ${fmt(S.lay.aa.protein.replace(/\*$/, "").length)}: ${esc(r.aa === "*" ? "stop" : (AA3[r.aa] || "Xaa") + " (" + r.aa + ")")}, codon base ${r.j + 1}</div>`;
  }
  tip.innerHTML = html;
  tip.classList.remove("hidden");
  const x = Math.min(window.innerWidth - tip.offsetWidth - 12, e.clientX + 14);
  tip.style.left = x + "px";
  tip.style.top = e.clientY + 16 + "px";
}

function drawerHint() {
  const g = S.genes && S.genes.find((x) => x.transcripts.some((t) => t.coding)) || (S.genes && S.genes[0]);
  return `<p class="muted">Click a base for the alleles of every shown genome there${S.genes ? ", or a gene for what they do to it" : ""}. Drag to move, use the wheel to zoom, or type a locus such as <span class="mono">${esc(S.chrom)}:20,000,000-20,050,000</span>${g ? ` or a gene such as <span class="mono">${esc(g.symbol)}</span>` : ""}.</p>${farNote()}`;
}

function closeDrawer() {
  if (S.pick && S.pick.gene) { S.gene = null; S.txSel = null; }
  S.pick = null;
  const d = $("#drawer");
  if (d) { d.classList.remove("picked"); delete d.dataset.hint; refreshHint(); }
  redraw();
  const c = $("#tracks");
  if (c) c.focus();
}

function renderDrawer() {
  const d = $("#drawer");
  if (!d || !S.pick) return;
  if (S.pick.gene) return renderGeneDrawer(d);
  const pos = S.pick.pos, r = refAt(pos);
  const differ = [], same = [], other = [];   // haplotypes with an edit here first, then the rest
  for (const g of S.shown) {
    const haps = S.haps.get(g.id);
    if (!haps) { other.push(`<tr><th>${esc(g.name)}</th><td colspan="2" class="faint">reading…</td></tr>`); continue; }
    if (!haps.size) { other.push(`<tr><th>${esc(g.name)}</th><td colspan="2" class="faint">no data for ${esc(S.chrom)}</td></tr>`); continue; }
    for (const [hap, x] of haps) {
      if (!spanCovers(x, pos, pos + 1)) {               // 5.11.17: its edits here not read yet (or the window too wide)
        const why = x.error ? `could not read its edits here: ${esc(x.error)}` : readSpan(x.entry, S.start, S.end) ? "reading…" : "zoom in to read its edits here";
        other.push(`<tr><th>${esc(g.name)}${haps.size > 1 ? " h" + hap : ""}</th><td colspan="2" class="faint">${why}</td></tr>`);
        continue;
      }
      const { edits } = x;
      const here = editsIn(edits, pos, pos + 1);
      const h = refToHap(edits, pos);
      const al = here.length ? here.map((x) => `${classify(x)} <span class="mono">${esc(alleleText(x))}</span>`).join(", ") : `<span class="faint">reference${r ? " " + LET[r] : ""}</span>`;
      (here.length ? differ : same).push(`<tr${here.length ? ' class="differs"' : ""}><th>${esc(g.name)}${haps.size > 1 ? " h" + hap : ""}</th><td>${al}</td><td class="mono faint">${h.deleted ? "deleted" : "at " + (h.pos + 1).toLocaleString()}</td></tr>`);
    }
  }
  const n = differ.length + same.length;
  const summary = n ? `${fmt(differ.length)} of ${fmt(n)} haplotypes differ here` : "";
  d.classList.add("picked");
  d.innerHTML = `<div class="drawer-head"><h4>${esc(S.chrom)}:${(pos + 1).toLocaleString()} <span class="muted">reference ${r ? LET[r] : "—"}${summary ? " · " + summary : ""}</span></h4>
    <button class="icon-btn" id="drawer-close" title="Close (Esc)" aria-label="Close the alleles of this base"><svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d="M2 2l8 8M10 2l-8 8" stroke="currentColor" stroke-width="1.5" stroke-linecap="round"/></svg></button></div>
    ${S.shown.length ? `<table><tbody>${differ.join("")}${same.join("")}${other.join("")}</tbody></table>` : `<p class="muted">Tick genomes in the left column to see their alleles here.</p>`}
    <p class="note">The last column is where this base lies in each haplotype's own coordinates.</p>`;
  $("#drawer-close", d).onclick = closeDrawer;
}

// ------------------------------------------------------------------------------- genes
// A sequence's genes come from its gene layer (records checked object by object, as every layer);
// what they say is the curator's annotation. Proteins are translated here from the reference's
// exons, and a haplotype's consequences from its delta against them.
const isMito = (name) => /^(chr)?(M|MT)$/i.test(name);
const geneById = (id) => (S.genes || []).find((g) => g.id === id) || null;
function txOf(g) { return (g.id === S.gene && S.txSel && g.transcripts.find((t) => t.id === S.txSel)) || primary(g); }
const kindOf = (g) => g.biotype || (g.transcripts.some((t) => t.coding) ? "coding" : "non-coding");

// a gene's exons, read once each (every slice the genes engine takes lies inside one exon)
const refs = new Map();
function geneRef(chrom, g) {
  const key = chrom + "\t" + g.id + "\t" + g.start;
  let p = refs.get(key);
  if (p) { refs.delete(key); refs.set(key, p); return p; }
  p = (async () => {
    const n = S.model.member(chrom).n, ivs = [];
    for (const t of g.transcripts) for (const [s, e] of t.exons) ivs.push([Math.max(0, s - 3), Math.min(n, e + 3)]);
    ivs.sort((a, b) => a[0] - b[0]);
    const merged = [];
    for (const [s, e] of ivs) { const last = merged[merged.length - 1]; if (last && s <= last[1]) last[1] = Math.max(last[1], e); else merged.push([s, e]); }
    const pieces = [];
    for (const [s, e] of merged) pieces.push([s, e, await S.model.sequence(chrom, s, e)]);
    return {
      pieces,
      get(a, b) {
        let lo = 0, hi = pieces.length - 1;
        while (lo < hi) { const m = (lo + hi + 1) >> 1; if (pieces[m][0] <= a) lo = m; else hi = m - 1; }
        const [s, e, c] = pieces[lo];
        if (a < s || b > e) throw new Error(`bases ${a + 1}-${b} of ${chrom} lie outside ${g.symbol}'s exons`);
        return c.subarray(a - s, b - s);
      },
    };
  })();
  refs.set(key, p);
  p.catch(() => refs.delete(key));
  while (refs.size > 64) refs.delete(refs.keys().next().value);
  return p;
}

const prots = new Map(), protWait = new Set();
const txKey = (chrom, t) => chrom + "\t" + t.id + "\t" + t.start;
async function proteinOf(chrom, g, t) {
  const k = txKey(chrom, t);
  if (prots.get(k)) return prots.get(k);
  const p = protein(await geneRef(chrom, g), g, t);
  prots.set(k, p);
  if (prots.size > 4000) prots.delete(prots.keys().next().value);
  return p;
}
/** The protein of a transcript now, or null while its exons are read (the tracks redraw then). */
function proteinNow(g, t) {
  const k = txKey(S.chrom, t);
  if (prots.has(k)) return prots.get(k);
  if (!protWait.has(k)) {
    protWait.add(k);
    proteinOf(S.chrom, g, t).catch((e) => { console.error(e); prots.set(k, null); }).finally(() => { protWait.delete(k); redraw(); });
  }
  return null;
}

/** The residue row of the tracks: the selected gene's transcript, else the first coding transcript in the window. */
function aaRow() {
  if (!S.genes || S.end - S.start > 4000) return null;
  const a = S.start, b = S.end, meets = (t) => t && t.coding && cdsIntervals(t).some(([s, e]) => s < b && e > a);
  let g = S.gene ? geneById(S.gene) : null, t = g ? txOf(g) : null;
  if (!meets(t)) {
    g = null; t = null;
    for (const x of S.genes) {
      if (x.end <= a || x.start >= b) continue;
      const y = txOf(x);
      if (meets(y)) { g = x; t = y; break; }
    }
  }
  if (!g) return null;
  const p = proteinNow(g, t);
  return p ? { t, strand: g.strand, protein: p, label: `${g.symbol} protein`, gene: g } : null;
}

function residueUnder({ t, strand, protein: p }, pos) {
  const ivs = cdsIntervals(t), order = strand === "+" ? ivs : [...ivs].reverse();
  let acc = 0;
  for (const [s, e] of order) {
    if (pos >= s && pos < e) {
      const o = (strand === "+" ? acc + (pos - s) : acc + (e - 1 - pos)) - t.phase;
      if (o < 0) return null;
      const k = Math.floor(o / 3);
      return { k: k + 1, j: o % 3, aa: p[k] || "" };
    }
    acc += e - s;
  }
  return null;
}

function geneTip(g, t) {
  const tags = t ? tagNames(t.tags).filter((x) => x !== "basic") : [];
  return `<div><b>${esc(g.symbol)}</b> · ${esc(biotypeText(kindOf(g)))}</div>${g.description ? `<div>${esc(g.description)}</div>` : ""}
    <div class="mono">${esc(geneLocation(S.chrom, g))}</div>
    ${t ? `<div>${esc(t.id)}${tags.length ? " (" + esc(tags.join(", ")) + ")" : ""}: ${fmt(t.exons.length)} exon${t.exons.length === 1 ? "" : "s"}${t.coding ? ", " + fmt(lengths(t).aa) + " residues" : ""}</div>` : ""}
    <div class="faint-tip">${fmt(g.transcripts.length)} transcript${g.transcripts.length === 1 ? "" : "s"} · click for what the shown genomes do to it</div>`;
}

function selectGene(id, txId = null) {
  const g = geneById(id);
  if (!g) return;
  S.gene = id;
  S.txSel = txId && g.transcripts.some((t) => t.id === txId) ? txId : (primary(g) || {}).id || null;
  if (S.tab === "browse") { S.pick = { gene: id }; renderDrawer(); redraw(); }
  else if (S.tab === "genes") { renderGeneList(true); revealGene(); renderGenePanel(); drawGeneMap(); }
}

// the chosen gene in view in the list (the list scrolls, not the page)
function revealGene() {
  const box = $("#gl-rows"), row = box && box.querySelector('.gl-row[aria-selected="true"]');
  if (!row) return;
  const r = row.getBoundingClientRect(), b = box.getBoundingClientRect();
  if (r.top < b.top || r.bottom > b.bottom) box.scrollTop += r.top - b.top - b.height / 3;
}

/** A gene by symbol or id: the assembly's gene index, else the current sequence's genes. */
async function findGene(text) {
  const q = String(text || "").trim();
  if (!q || !S.model.hasGenes()) return null;
  const Q = q.toUpperCase(), base = (id) => id.split(".")[0].toUpperCase();
  const ix = await S.model.geneIndex();
  const bySym = ix.rows.filter((x) => x.symbol.toUpperCase() === Q);
  const r = bySym.find((x) => x.sequence === S.chrom) || bySym[0] || ix.rows.find((x) => x.gene.toUpperCase() === Q || base(x.gene) === base(q));
  if (r && S.model.byName.has(r.sequence)) return { chrom: r.sequence, start: r.start, end: r.end, id: r.gene, symbol: r.symbol };
  for (const g of S.genes || []) if (g.symbol.toUpperCase() === Q || base(g.id) === base(q)) return { chrom: S.chrom, start: g.start, end: g.end, id: g.id, symbol: g.symbol };
  return null;
}

async function gotoGene(hit) {
  const pad = Math.max(300, Math.round((hit.end - hit.start) * 0.06));
  if (hit.chrom !== S.chrom) await useChrom(hit.chrom, [hit.start - pad, hit.end + pad]);
  else go(hit.chrom, hit.start - pad, hit.end + pad);
  const g = (S.genes || []).find((x) => x.id === hit.id) || (S.genes || []).find((x) => x.symbol === hit.symbol);
  if (g) selectGene(g.id);
  const w = $("#where");
  if (w && document.activeElement !== w) w.value = locusText();
}

let suggestTimer = 0;
function suggestGenes(text) {
  clearTimeout(suggestTimer);
  suggestTimer = setTimeout(async () => {
    const dl = $("#gene-dl");
    const q = text.trim().toUpperCase();
    if (!dl) return;
    if (!q || /^\d/.test(q) || q.includes(":")) { dl.innerHTML = ""; return; }
    const ix = await S.model.geneIndex();
    const rows = ix.rows.length ? ix.rows : (S.genes || []).map((g) => ({ symbol: g.symbol, sequence: S.chrom, start: g.start }));
    const hits = [];
    for (const r of rows) if (r.symbol.toUpperCase().startsWith(q)) { hits.push(r); if (hits.length >= 12) break; }
    dl.innerHTML = hits.map((r) => `<option value="${esc(r.symbol)}">${esc(r.sequence)}:${(r.start + 1).toLocaleString()}</option>`).join("");
  }, 60);
}

// the tooltip for marks drawn as HTML or SVG (data-tip: lines separated by newlines)
function bindTips(el) {
  const tip = $("#tip");
  const place = (x, y) => {
    tip.style.left = Math.max(8, Math.min(window.innerWidth - tip.offsetWidth - 12, x + 14)) + "px";
    tip.style.top = Math.min(window.innerHeight - tip.offsetHeight - 8, y + 16) + "px";
  };
  const show = (t, x, y) => { tip.innerHTML = esc(t.dataset.tip).replace(/\n/g, "<br>"); tip.classList.remove("hidden"); place(x, y); };
  el.addEventListener("pointerover", (e) => { const t = e.target.closest && e.target.closest("[data-tip]"); if (t) show(t, e.clientX, e.clientY); });
  el.addEventListener("pointermove", (e) => { const t = e.target.closest && e.target.closest("[data-tip]"); if (t) place(e.clientX, e.clientY); });
  el.addEventListener("pointerout", (e) => { const to = e.relatedTarget; if (!to || !to.closest || !to.closest("[data-tip]")) tip.classList.add("hidden"); });
  el.addEventListener("focusin", (e) => { const t = e.target.closest && e.target.closest("[data-tip]"); if (t) { const r = t.getBoundingClientRect(); show(t, r.left + r.width / 2, r.bottom); } });
  el.addEventListener("focusout", () => tip.classList.add("hidden"));
}

/** The span of a transcript's exons with the three bases on each side that editsNear looks at. */
function exonSpan(t) {
  let a = Infinity, b = -Infinity;
  for (const [s, e] of t.exons) { if (s < a) a = s; if (e > b) b = e; }
  return [Math.max(0, a - 3), Math.min(S.n, b + 3)];
}

/** The shown genomes' haplotypes with their edits on a transcript (5.11.17: read for its exons only,
 *  unless Browse has them at hand). */
async function shownOn(t) {
  const [a, b] = exonSpan(t);
  const haps = await hapsOver(S.shown, a, b);
  return { shown: S.shown.filter((x) => haps.has(x.id)), haps };
}

/** What every shown haplotype does to one transcript (the gene's exons read first). */
async function geneConsequences(g, t) {
  const [ref, on] = await Promise.all([t.coding ? geneRef(S.chrom, g) : null, shownOn(t)]);
  return { ref, rows: consequencesOf(ref, g, t, on.shown, on.haps) };
}

async function renderGeneDrawer(d) {
  const g = geneById(S.pick.gene);
  if (!g) { closeDrawer(); return; }
  const t = txOf(g);
  d.classList.add("picked");
  const L = t ? lengths(t) : null;
  d.innerHTML = `<div class="drawer-head"><h4>${esc(g.symbol)} <span class="muted">${esc(biotypeText(kindOf(g)))}${g.description ? " · " + esc(g.description) : ""}</span></h4>
    <button class="icon-btn" id="drawer-close" title="Close (Esc)" aria-label="Close the gene"><svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d="M2 2l8 8M10 2l-8 8" stroke="currentColor" stroke-width="1.5" stroke-linecap="round"/></svg></button></div>
    <p class="gd-line"><span class="mono">${esc(geneLocation(S.chrom, g))}</span> · ${t ? `<span class="mono">${esc(t.id)}</span>, ${fmt(t.exons.length)} exon${t.exons.length === 1 ? "" : "s"}${t.coding ? `, ${fmt(L.aa)} residues` : ""}` : ""}${g.transcripts.length > 1 ? ` · ${fmt(g.transcripts.length)} transcripts` : ""}</p>
    <div class="row gd-actions"><button class="btn primary" id="gd-open">Open in Genes</button><button class="btn" id="gd-fit">Fit the gene</button></div>
    <div id="gd-cq"><p class="muted">${S.shown.length ? "Reading its exons…" : "Tick genomes in the left column to see what their haplotypes do to it."}</p></div>`;
  $("#drawer-close", d).onclick = closeDrawer;
  $("#gd-open", d).onclick = () => setTab("genes");
  $("#gd-fit", d).onclick = () => { const pad = Math.max(300, Math.round((g.end - g.start) * 0.06)); go(S.chrom, g.start - pad, g.end + pad); };
  if (!S.shown.length || !t) return;
  try {
    const { rows } = await geneConsequences(g, t);
    if (!S.pick || S.pick.gene !== g.id) return;
    const box = $("#gd-cq", d);
    if (box) box.innerHTML = consequenceTable(rows);
  } catch (e) {
    console.error(e);
    const box = $("#gd-cq", d);
    if (box) box.innerHTML = `<p class="bad">${esc(e.message)}</p>`;
  }
}

// ---- the Genes tab
function impactKey() { return S.chrom + "|" + S.shown.map((g) => g.id).join(",") + "|" + (S.genes ? S.genes.length : 0); }
const impactsNow = () => (S.impacts && S.impacts.key === impactKey() ? S.impacts : null);

/** Whether the shown genomes' whole deltas of the sequence are at hand (5.11.17: read on request). */
const shownWhole = () => S.shown.every((g) => S.haps.has(g.id) && [...S.haps.get(g.id).values()].every((h) => h.whole));

/** 5.11.17: what the shown genomes change, asked for: their whole deltas read (with progress), then
 *  every gene's consequences in the background. */
async function findChanges() {
  if (S.finding) return;
  const chrom = S.chrom, key = impactKey();
  S.finding = { done: 0, total: 0 };
  renderGeneList(true);
  try {
    await loadGenomes();
    await hapsWhole(S.shown, (n, t) => { S.finding = { done: n, total: t }; if (S.tab === "genes") renderGeneList(true); });
  } catch (e) {
    console.error(e);
    toast(e.message);
  } finally {
    S.finding = null;
  }
  if (S.chrom === chrom && impactKey() === key) startImpacts();
  if (S.tab === "genes") renderGeneList(true);
}

/** What the shown genomes do to every gene's primary transcript, in the background: only genes
 *  with an edit within three bases of an exon have their exons read. 5.11.17: once their whole deltas
 *  are at hand (findChanges), not before. */
async function startImpacts() {
  if (!S.genes || !S.shown.length || !shownWhole()) return;
  const key = impactKey();
  if (S.impacts && S.impacts.key === key) return;
  const imp = { key, done: 0, total: S.genes.length, by: new Map(), haps: 0, changed: 0 };
  S.impacts = imp;
  const chrom = S.chrom, haps = [];
  for (const g of S.shown) for (const [hap, { edits }] of S.haps.get(g.id)) haps.push({ g, hap, edits });
  imp.haps = haps.length;
  let last = performance.now();
  for (const gene of S.genes) {
    if (S.impacts !== imp) return;
    const t = primary(gene), res = { cls: "none", n: 0, hgvs: "" };
    if (t) {
      const cand = [];
      for (const h of haps) { const near = editsNear(h.edits, t); if (near.length) cand.push(near); }
      if (cand.length) {
        let ref = null;
        try { ref = t.coding ? await geneRef(chrom, gene) : null; } catch (e) { console.error(e); res.cls = "unread"; }
        if (S.impacts !== imp) return;
        if (!t.coding || ref) for (const near of cand) {
          const c = consequence(ref, near, gene, t);
          if ((SEVERITY[c.class] || 0) > (SEVERITY[res.cls] || 0)) { res.cls = c.class; res.hgvs = c.hgvs; }
          if (groupOf(c.class)) res.n++;
        }
      }
    }
    imp.by.set(gene.id, res);
    if (res.n) imp.changed++;
    imp.done++;
    if (performance.now() - last > 150) {
      last = performance.now();
      if (S.tab === "genes") { renderGeneList(true); drawGeneMap(); }
      await new Promise((r) => setTimeout(r, 0));
    }
  }
  if (S.tab === "genes" && S.impacts === imp) { renderGeneList(true); drawGeneMap(); }
}

function refreshGenes() {
  if (S.tab !== "genes") return;
  renderGeneList(true);
  drawGeneMap();
  renderGenePanel(true);
  startImpacts();
}

function renderGenes(v) {
  if (!S.genes) {
    const withGenes = S.model.members.filter((m) => m.layers.genes);
    v.innerHTML = `<div class="pane"><h3>Genes</h3><p class="lede">${S.geneIssue ? `${esc(S.chrom)}: ${esc(S.geneIssue)}.` : `${esc(S.chrom)} has no gene layer.`}
      ${withGenes.length ? "These sequences have genes:" : ""}</p><div class="row">${withGenes.map((m) => `<button class="btn" data-chrom="${esc(m.name)}">${esc(m.name)}</button>`).join("")}</div></div>`;
    $$("[data-chrom]", v).forEach((b) => (b.onclick = () => useChrom(b.dataset.chrom).then(() => setTab("genes"))));
    return;
  }
  const kinds = new Map();
  for (const g of S.genes) kinds.set(kindOf(g), (kinds.get(kindOf(g)) || 0) + 1);
  const nTx = S.genes.reduce((a, g) => a + g.transcripts.length, 0);
  v.innerHTML = `<div class="pane genes-pane">
    <div class="genes-top">
      <div><h3>Genes of ${esc(S.chrom)}</h3>
        <p class="lede" id="genes-src">${fmt(S.genes.length)} genes and ${fmt(nTx)} transcripts from the assembly's gene layer.</p></div>
    </div>
    <div class="gene-map"><canvas id="gene-map" role="img" aria-label="Every gene of ${esc(S.chrom)}: forward strand above the line, reverse below; click one to open it"></canvas>
      <div class="gm-legend" id="gm-legend"></div></div>
    <div class="genes-layout">
      <section class="gene-list" aria-label="Genes">
        <div class="gl-controls">
          <input id="gq" type="search" placeholder="Symbol, id or words of a description" value="${esc(S.geneQuery)}" aria-label="Find a gene" autocomplete="off" spellcheck="false">
          <div class="gl-filters">
            <select id="gb" aria-label="Biotype"><option value="all">Every biotype</option>${[...kinds.entries()].sort((a, b) => b[1] - a[1]).map(([k, c]) => `<option value="${esc(k)}" ${S.geneBiotype === k ? "selected" : ""}>${esc(biotypeText(k))} (${fmt(c)})</option>`).join("")}</select>
            <select id="gs" aria-label="Order"><option value="position" ${S.geneSort === "position" ? "selected" : ""}>By position</option><option value="symbol" ${S.geneSort === "symbol" ? "selected" : ""}>By symbol</option>
              <option value="impact" ${S.geneSort === "impact" ? "selected" : ""}>By consequence</option><option value="length" ${S.geneSort === "length" ? "selected" : ""}>By protein length</option></select>
          </div>
          <label class="check"><input type="checkbox" id="gc" ${S.geneChanged ? "checked" : ""}> Only genes the shown genomes change</label>
        </div>
        <p class="gl-status" id="gl-status"></p>
        <div class="gl-rows" id="gl-rows" role="listbox" aria-label="Genes"></div>
        <div id="gl-elsewhere"></div>
      </section>
      <section class="gene-panel" id="gene-panel"></section>
    </div></div>`;
  S.model.geneIndex().then((ix) => {
    const el = $("#genes-src", v), m = ix.meta || {}, src = m.sources || {};
    if (!el) return;
    const parts = [];
    if (src.annotation) parts.push(`annotation <span class="mono">${esc(src.annotation.file)}</span>${m.release ? " (" + esc(m.release) + ")" : ""}`);
    if (src.descriptions) parts.push(`descriptions from ${esc(src.descriptions.source || src.descriptions.file)}`);
    if (src.proteins) parts.push(`proteins from ${esc(src.proteins.source || src.proteins.file)}`);
    el.innerHTML = `${fmt(S.genes.length)} genes and ${fmt(nTx)} transcripts from the assembly's gene layer${parts.length ? ": " + parts.join("; ") : ""}. Proteins are translated here from the reference's exons; consequences come from each haplotype's delta.`;
  }).catch(() => {});
  const q = $("#gq", v);
  q.oninput = () => { S.geneQuery = q.value; renderGeneList(); };
  q.onkeydown = (e) => { if (e.key === "Enter") { const first = $("#gl-rows .gl-row", v); if (first) first.click(); } };
  $("#gb", v).onchange = (e) => { S.geneBiotype = e.target.value; renderGeneList(); };
  $("#gs", v).onchange = (e) => { S.geneSort = e.target.value; renderGeneList(); };
  $("#gc", v).onchange = (e) => {
    S.geneChanged = e.target.checked;
    renderGeneList();
    if (S.geneChanged && !impactsNow() && S.shown.length) findChanges();     // 5.11.17: asked for by the filter
  };
  bindGeneMap($("#gene-map", v));
  renderGeneList();
  revealGene();
  drawGeneMap();
  renderGenePanel();
  startImpacts();
}

const posText = (p) => (S.n >= 2e6 ? (p / 1e6).toFixed(2) + " Mb" : S.n >= 2e4 ? (p / 1e3).toFixed(1) + " kb" : (p + 1).toLocaleString());

function geneListRows() {
  const q = S.geneQuery.trim().toLowerCase();
  const imp = impactsNow();
  let list = S.genes;
  if (S.geneBiotype !== "all") list = list.filter((g) => kindOf(g) === S.geneBiotype);
  if (q) list = list.filter((g) => g.symbol.toLowerCase().includes(q) || g.id.toLowerCase().includes(q) || (g.description || "").toLowerCase().includes(q) ||
    g.transcripts.some((t) => t.id.toLowerCase() === q || (t.proteinId || "").toLowerCase() === q));
  if (S.geneChanged && imp) list = list.filter((g) => (imp.by.get(g.id) || {}).n > 0);
  const sev = (g) => { const x = imp && imp.by.get(g.id); return x ? (SEVERITY[x.cls] || 0) * 1000 + x.n : -1; };
  const aa = (g) => { const t = primary(g); return t && t.coding ? lengths(t).aa : 0; };
  if (S.geneSort === "symbol") list = [...list].sort((a, b) => a.symbol.localeCompare(b.symbol));
  else if (S.geneSort === "impact") list = [...list].sort((a, b) => sev(b) - sev(a) || a.start - b.start);
  else if (S.geneSort === "length") list = [...list].sort((a, b) => aa(b) - aa(a) || a.start - b.start);
  if (q) {
    const rank = (g) => (g.symbol.toLowerCase() === q ? 0 : g.symbol.toLowerCase().startsWith(q) ? 1 : g.symbol.toLowerCase().includes(q) ? 2 : 3);
    list = [...list].sort((a, b) => rank(a) - rank(b));
  }
  return { list, imp };
}

function renderGeneList(keep = false) {
  const box = $("#gl-rows");
  if (!box) return;
  const top = box.scrollTop;
  const { list, imp } = geneListRows();
  const LIMIT = 400;
  box.innerHTML = list.slice(0, LIMIT).map((g) => {
    const t = primary(g), x = imp && imp.by.get(g.id), grp = x && groupOf(x.cls);
    const im = !S.shown.length ? "" : !imp ? "" : !x ? `<span class="imp faint">…</span>`
      : x.cls === "none" ? "" : `<span class="imp">${grp ? marker(grp) : ""}<span>${esc(CLASS_TEXT[x.cls] || x.cls)}${x.n ? ` · ${fmt(x.n)}` : ""}</span></span>`;
    return `<button class="gl-row" role="option" data-gene="${esc(g.id)}" aria-selected="${g.id === S.gene}">
      <span class="sym">${esc(g.symbol)}</span><span class="pos mono">${posText(g.start)}</span>
      <span class="bt">${esc(biotypeText(kindOf(g)))}${t && t.coding ? ` · ${fmt(lengths(t).aa)} aa` : ""}</span>${im}
      ${g.description ? `<span class="desc">${esc(g.description)}</span>` : ""}</button>`;
  }).join("") || `<p class="muted" style="padding:10px 12px">No gene matches.</p>`;
  if (keep) box.scrollTop = top;
  $$(".gl-row", box).forEach((b) => (b.onclick = () => selectGene(b.dataset.gene)));
  const st = $("#gl-status");
  if (st) {
    const shown = list.length > LIMIT ? `the first ${fmt(LIMIT)} of ${fmt(list.length)} genes; type to narrow` : `${fmt(list.length)} gene${list.length === 1 ? "" : "s"}`;
    const fd = S.finding;
    const work = !S.shown.length ? "tick genomes to see what they change"
      : fd ? `reading the shown genomes' deltas of ${esc(S.chrom)}${fd.total ? `: ${fmt(fd.done)} of ${fmt(fd.total)} haplotypes` : ""}…`
      : !imp && shownWhole() ? "the shown genomes' consequences…"
      : !imp ? `<button class="btn" id="gl-find">Find what the shown genomes change</button> <span class="faint">(reads their whole deltas of ${esc(S.chrom)}: about ${fmt(wholeObjects(S.shown))} objects)</span>`
      : imp.done < imp.total ? `the shown genomes' consequences: ${fmt(imp.done)} of ${fmt(imp.total)} genes`
      : `${fmt(imp.changed)} genes changed in their protein by the ${fmt(imp.haps)} shown haplotypes (primary transcripts)`;
    st.innerHTML = `${shown} · ${work}`;
    const fb = $("#gl-find", st);
    if (fb) fb.onclick = () => findChanges();
  }
  const els = $("#gl-elsewhere");
  const q = S.geneQuery.trim();
  if (els) {
    if (q.length < 2) { els.innerHTML = ""; return; }
    S.model.geneIndex().then((ix) => {
      const Q = q.toUpperCase();
      const hits = ix.rows.filter((r) => r.sequence !== S.chrom && (r.symbol.toUpperCase().includes(Q) || r.gene.toUpperCase() === Q)).slice(0, 24);
      const e2 = $("#gl-elsewhere");
      if (!e2) return;
      e2.innerHTML = hits.length ? `<p class="note">Elsewhere in the assembly:</p><div class="chips">${hits.map((r) => `<button class="chip" data-hit="${esc(JSON.stringify([r.sequence, r.start, r.end, r.gene, r.symbol]))}">${esc(r.symbol)} <span class="faint">${esc(r.sequence)}</span></button>`).join("")}</div>` : "";
      $$("[data-hit]", e2).forEach((b) => (b.onclick = async () => {
        const [chrom, start, end, id, symbol] = JSON.parse(b.dataset.hit);
        await useChrom(chrom, [start, end]);
        setTab("genes");
        selectGene(((S.genes || []).find((x) => x.id === id) || {}).id);
      }));
    }).catch(() => {});
  }
}

// the map of every gene of the sequence: forward strand above the line, reverse below
function drawGeneMap() {
  const c = $("#gene-map");
  if (!c || !S.genes) return;
  const T = tokens(S.root);
  const dpr = window.devicePixelRatio || 1, w = c.clientWidth, h = 96;
  c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); c.style.height = h + "px";
  const ctx = c.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  const x0 = 6, W = w - 12, n = S.n, X = (p) => x0 + (p / n) * W, mid = 44;
  const imp = impactsNow();
  const cs = getComputedStyle(S.root), cq = { truncating: cs.getPropertyValue("--cq-2").trim(), changing: cs.getPropertyValue("--cq-1").trim(), splice: cs.getPropertyValue("--cq-3").trim() };
  // the Browse window
  ctx.fillStyle = T.accentSoft;
  ctx.fillRect(X(S.start), mid - 30, Math.max(2, X(S.end) - X(S.start)), 60);
  ctx.fillStyle = T.rule;
  ctx.fillRect(x0, mid, W, 1);
  const sel = S.gene ? geneById(S.gene) : null;
  for (const g of S.genes) {
    const coding = g.transcripts.some((t) => t.coding);
    ctx.fillStyle = coding ? T.ink2 : T.ink3;
    ctx.globalAlpha = coding ? 0.9 : 0.55;
    const a = X(g.start), b = Math.max(a + 1, X(g.end));
    if (g.strand === "-") ctx.fillRect(a, mid + 3, b - a, coding ? 12 : 8);
    else ctx.fillRect(a, mid - (coding ? 14 : 10), b - a, coding ? 12 : 8);
  }
  ctx.globalAlpha = 1;
  // genes the shown genomes change: a marker per gene, shaped and coloured by the worst group
  if (imp) for (const g of S.genes) {
    const x = imp.by.get(g.id), grp = x && x.n ? groupOf(x.cls) : null;
    if (!grp) continue;
    const cx = X((g.start + g.end) / 2), cy = g.strand === "-" ? mid + 22 : mid - 22;
    ctx.fillStyle = cq[grp.key];
    ctx.strokeStyle = T.panel;
    ctx.lineWidth = 2;
    ctx.beginPath();
    if (grp.shape === "circle") ctx.arc(cx, cy, 4.5, 0, Math.PI * 2);
    else if (grp.shape === "diamond") { ctx.moveTo(cx, cy - 5.5); ctx.lineTo(cx + 5, cy); ctx.lineTo(cx, cy + 5.5); ctx.lineTo(cx - 5, cy); ctx.closePath(); }
    else { ctx.moveTo(cx, cy - 5); ctx.lineTo(cx + 5, cy + 4); ctx.lineTo(cx - 5, cy + 4); ctx.closePath(); }
    ctx.stroke();
    ctx.fill();
  }
  if (sel) {
    const a = X(sel.start), b = Math.max(a + 2, X(sel.end));
    ctx.fillStyle = T.accent;
    ctx.fillRect(a, sel.strand === "-" ? mid + 2 : mid - 17, b - a, 15);
    ctx.font = `600 11px ${T.ui}`;
    ctx.textBaseline = "middle";
    const tw = ctx.measureText(sel.symbol).width;
    const lx = Math.min(x0 + W - tw, Math.max(x0, (a + b) / 2 - tw / 2));
    ctx.fillText(sel.symbol, lx, sel.strand === "-" ? mid + 36 : mid - 36);
  }
  // scale
  ctx.fillStyle = T.ink3;
  ctx.font = `11px ${T.data}`;
  ctx.textBaseline = "top";
  const step = [1e5, 2e5, 5e5, 1e6, 2e6, 5e6, 1e7, 2e7, 5e7].find((s) => (n / s) * 70 <= W) || 1e8;
  for (let p = 0; p <= n; p += step) {
    const px = X(p);
    ctx.fillRect(px, mid + 42, 1, 3);
    const lab = fmtBp(p, step);
    const tw = ctx.measureText(lab).width;
    if (px - tw / 2 > 0 && px + tw / 2 < w) ctx.fillText(lab, px - tw / 2, mid + 43);
  }
  const lg = $("#gm-legend");
  if (lg) lg.innerHTML = `<span><i class="gm-k coding"></i>coding</span><span><i class="gm-k nc"></i>non-coding</span><span>above the line: forward strand</span>` +
    (imp ? GROUPS.map((gr) => `<span>${marker(gr)}${esc(gr.label)}</span>`).join("") : "") + `<span><i class="gm-k win"></i>the Browse window</span>`;
}

function bindGeneMap(c) {
  if (!c) return;
  const tip = $("#tip");
  const near = (e) => {
    const r = c.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
    const W = r.width - 12, p = ((x - 6) / W) * S.n, tol = (5 / W) * S.n, minus = y > 44;
    let best = null, bd = Infinity;
    for (const g of S.genes || []) {
      if ((g.strand === "-") !== minus) continue;
      const d = p < g.start ? g.start - p : p > g.end ? p - g.end : 0;
      if (d <= tol && (d < bd || (d === bd && best && g.end - g.start < best.end - best.start))) { best = g; bd = d; }
    }
    return best;
  };
  c.onpointermove = (e) => {
    const g = near(e);
    if (!g) { tip.classList.add("hidden"); c.style.cursor = "default"; return; }
    c.style.cursor = "pointer";
    tip.innerHTML = geneTip(g, primary(g));
    tip.classList.remove("hidden");
    tip.style.left = Math.min(window.innerWidth - tip.offsetWidth - 12, e.clientX + 14) + "px";
    tip.style.top = e.clientY + 16 + "px";
  };
  c.onpointerleave = () => tip.classList.add("hidden");
  c.onclick = (e) => { const g = near(e); if (g) { tip.classList.add("hidden"); selectGene(g.id); } };
}

async function renderGenePanel(onlyData = false) {
  const el = $("#gene-panel");
  if (!el) return;
  const g = S.gene ? geneById(S.gene) : null;
  if (!g) {
    delete el.dataset.sig;
    el.innerHTML = `<div class="gp-empty"><h3>Choose a gene</h3><p class="muted">Pick one in the list or on the map, search by symbol or id, or click a gene in Browse. Its transcripts, exons and protein are read from the reference here, and what each shown genome's haplotypes do to it is computed from their deltas.</p></div>`;
    return;
  }
  const t = txOf(g), chrom = S.chrom;
  const sig = chrom + "|" + g.id + "|" + (t ? t.id : "");
  const gen = (S.panelGen = (S.panelGen || 0) + 1);
  const P = await S.model.proteins().catch(() => ({ rows: [], byGene: new Map() }));
  if (gen !== S.panelGen) return;
  const ups = P.byGene.get(g.symbol) || [];
  const up = ups.find((x) => x.reviewed) || ups[0] || null;
  if (!onlyData || el.dataset.sig !== sig) {
    el.dataset.sig = sig;
    const L = t ? lengths(t) : null;
    el.innerHTML = `
      <header class="gp-head">
        <div class="gp-title"><h3>${esc(g.symbol)}</h3><span class="pill">${esc(biotypeText(kindOf(g)))}</span>${g.strand !== "." ? `<span class="pill">${g.strand === "+" ? "forward" : "reverse"} strand</span>` : ""}</div>
        ${g.description ? `<p class="gp-desc">${esc(g.description)}</p>` : ""}
        <p class="gp-loc"><span class="mono">${esc(geneLocation(chrom, g))}</span> · ${fmtBp(g.end - g.start, g.end - g.start >= 1e4 ? 1e3 : 1)}${g.end - g.start < 1e4 ? " bases" : ""} · <span class="mono">${esc(g.id)}</span></p>
        <div class="gp-actions"><button class="btn" id="gp-browse">Show in Browse</button><button class="btn" id="gp-translate" ${t ? "" : "disabled"}>Translate in Tools</button>
          ${links(g, up).map(([k, u]) => `<a class="ext" href="${esc(u)}" target="_blank" rel="noopener noreferrer">${esc(k)}</a>`).join("")}</div>
      </header>
      <div class="block"><h4>Transcripts <span class="faint">${fmt(g.transcripts.length)}</span></h4>${t ? transcriptTable(g, t) : ""}</div>
      ${t ? `<div class="block"><h4>Exons of <span class="mono">${esc(t.id)}</span> <span class="faint">${fmt(t.exons.length)} exon${t.exons.length === 1 ? "" : "s"}, ${fmt(L.exonic)} bases${t.coding ? `, ${fmt(L.cds)} coding` : ""}</span></h4><div id="gp-structure">${structureSvg(g, t, [])}</div></div>` : ""}
      ${t && t.coding ? `<div class="block"><h4>Protein <span class="faint">${fmt(L.aa)} residues${t.code !== 1 ? `, genetic code ${t.code}` : ""}${t.proteinId ? ` · <span class="mono">${esc(t.proteinId)}</span>` : ""}</span></h4><div id="gp-protein"><p class="muted">Reading the exons…</p></div></div>` : ""}
      ${t ? `<div class="block"><h4>In the shown genomes</h4><div id="gp-cq"><p class="muted">${S.shown.length ? "Computing…" : "Tick genomes in the left column to see what their haplotypes do to this transcript."}</p></div></div>` : ""}
      ${t ? `<div class="block" id="gp-cohort-block"><div class="ch-head"><h4>Across genomes</h4>
          <div class="seg" role="group" aria-label="Which genomes"><button data-scope="shown" aria-pressed="${S.cohort.scope === "shown"}">Shown <span class="faint" id="ch-n-shown">${fmt(S.shown.length)}</span></button><button data-scope="all" aria-pressed="${S.cohort.scope === "all"}">All <span class="faint">${fmt(S.model.genomes.filter((x) => x.status === 0).length)}</span></button></div>
          <div class="seg" role="group" aria-label="Region">${MODES.map(([k, l]) => `<button data-mode="${k}" aria-pressed="${S.cohort.mode === k}">${esc(l)}</button>`).join("")}</div></div>
        <div id="gp-cohort"><p class="muted">Reading…</p></div></div>` : ""}
      <div class="block"><h4>Sequences</h4><div class="row" id="gp-dl">
        ${t && t.coding ? `<button class="btn" data-dl="protein">Protein FASTA</button><button class="btn" data-dl="cds">Coding sequence FASTA</button>` : ""}
        ${t ? `<button class="btn" data-dl="cdna">Transcript FASTA</button>` : ""}<button class="btn" data-dl="genomic">Gene region FASTA</button>
        ${t && t.coding ? `<button class="btn" data-dl="haps" ${S.shown.length ? "" : "disabled"}>Proteins of the shown haplotypes</button>` : ""}</div>
        <p class="note">FASTA headers name the reference sequence id each sequence was read against.</p></div>`;
    bindTips(el);
    $$("tr[data-tx]", el).forEach((tr) => {
      const pick = () => { S.txSel = tr.dataset.tx; renderGenePanel(); drawGeneMap(); };
      tr.onclick = pick;
      tr.onkeydown = (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick(); } };
    });
    $("#gp-browse", el).onclick = () => { S.pick = { gene: g.id }; setTab("browse"); const pad = Math.max(300, Math.round((g.end - g.start) * 0.06)); go(chrom, g.start - pad, g.end + pad); };
    const tb = $("#gp-translate", el);
    if (tb) tb.onclick = () => { S.tr.src = t.coding ? "cds" : "cdna"; setTab("tools"); const b = $("#tr-block"); if (b) b.scrollIntoView({ block: "start" }); runTranslate($("#view")); };
    $$("[data-dl]", el).forEach((b) => (b.onclick = () => geneDownload(b.dataset.dl, g, t)));
    $$("#gp-cohort-block [data-scope]", el).forEach((b) => (b.onclick = () => {
      S.cohort.scope = b.dataset.scope;
      $$("#gp-cohort-block [data-scope]", el).forEach((x) => x.setAttribute("aria-pressed", String(x === b)));
      runCohort(g, t, S.panelGen);
    }));
    $$("#gp-cohort-block [data-mode]", el).forEach((b) => (b.onclick = () => {
      S.cohort.mode = b.dataset.mode;
      $$("#gp-cohort-block [data-mode]", el).forEach((x) => x.setAttribute("aria-pressed", String(x === b)));
      runCohort(g, t, S.panelGen);
    }));
  }
  if (!t) return;
  const cohortRun = runCohort(g, t, gen);
  let ref;
  try {
    ref = await geneRef(chrom, g);
  } catch (e) {
    console.error(e);
    const pe = $("#gp-protein", el);
    if (pe) pe.innerHTML = `<p class="bad">${esc(e.message)}</p>`;
    return;
  }
  if (gen !== S.panelGen) return;
  const p = t.coding ? protein(ref, g, t) : "";
  if (t.coding) prots.set(txKey(chrom, t), p);
  let on, onError = null;
  try {
    on = await shownOn(t);                    // 5.11.17: the shown genomes' edits on this transcript, read for it
  } catch (e) {
    console.error(e);
    onError = e.message;
    on = { shown: [], haps: new Map() };
  }
  if (gen !== S.panelGen) return;
  const rows = consequencesOf(ref, g, t, on.shown, on.haps);
  const changed = new Set(rows.flatMap((r) => (r.c.marks || []).filter((m) => m.cls !== "splice").map((m) => m.pos)));
  // the structure, with the shown genomes' edits on the exons
  const marks = new Map();
  for (const x of on.shown) for (const [hap, { edits }] of on.haps.get(x.id) || []) for (const e of editsNear(edits, t)) {
    const k = variantKey(e);
    if (!marks.has(k)) marks.set(k, { pos: e.pos, e, who: [] });
    marks.get(k).who.push(`${x.name} h${hap}`);
  }
  const se = $("#gp-structure", el);
  if (se) se.innerHTML = structureSvg(g, t, [...marks.values()].map((m) => ({ pos: m.pos, text: `${classify(m.e)} at ${chrom}:${(m.pos + 1).toLocaleString()}\n${m.who.length} haplotype${m.who.length === 1 ? "" : "s"}: ${m.who.slice(0, 8).join(", ")}${m.who.length > 8 ? ", …" : ""}` })));
  const pe = $("#gp-protein", el);
  if (pe && t.coding) {
    const internal = p.replace(/\*$/, "").indexOf("*");
    pe.innerHTML = `<div id="gp-up">${uniprotLine(p, up, up ? (upCache.get(up.accession) ?? null) : null)}</div>
      ${internal >= 0 ? `<p class="diff-up">The reference translation has a stop at residue ${fmt(internal + 1)}, before the annotated end.</p>` : ""}
      ${proteinBlock(p, changed)}
      <p class="note">${changed.size ? `Marked: residues a shown haplotype changes (${fmt(changed.size)}). ` : ""}Translated from the reference's exons${t.flags & 4 ? "; the stop codon is the reference's, after the annotated coding sequence" : ""}.</p>`;
    if (up && !upCache.has(up.accession)) {
      S.model.proteinLetters(up).then((s) => { upCache.set(up.accession, s); const u = $("#gp-up"); if (u && gen === S.panelGen) u.innerHTML = uniprotLine(p, up, s); })
        .catch((e) => { const u = $("#gp-up"); if (u) u.innerHTML = `<p class="bad">UniProt ${esc(up.accession)}: ${esc(e.message)}</p>`; });
    }
  }
  const ce = $("#gp-cq", el);
  if (ce) {
    ce.innerHTML = !S.shown.length ? `<p class="muted">Tick genomes in the left column to see what their haplotypes do to this transcript.</p>`
      : onError ? `<p class="bad">The shown genomes' edits here could not be read: ${esc(onError)}</p>`
      : (t.coding ? lollipopSvg(lengths(t).aa, rows) : "") + consequenceTable(rows);
  }
  await cohortRun;
}
const upCache = new Map();

// ---- the gene across genomes (src/cohort_ui.mjs): the shown genomes or all of them, read by region
const cohortCache = new Map();
const cohortGenomes = () => (S.cohort.scope === "all" ? S.model.genomes : S.shown).filter((x) => x.status === 0);

async function runCohort(g, t, gen) {
  const box = $("#gp-cohort");
  if (!box || !t) return;
  const ns = $("#ch-n-shown");
  if (ns) ns.textContent = S.shown.length.toLocaleString();
  const genomes = cohortGenomes();
  if (!genomes.length) {
    box.innerHTML = `<p class="muted">Tick genomes in the left column, or compare all ${fmt(S.model.genomes.length)} of them.</p>`;
    return;
  }
  const key = [S.chrom, g.id, t.id, S.cohort.mode, genomes.map((x) => x.id).join(",")].join("|");
  let r = cohortCache.get(key);
  if (!r) {
    box.innerHTML = `<p class="muted" id="ch-prog">Reading the region in ${fmt(genomes.length)} genome${genomes.length === 1 ? "" : "s"}…</p><div class="busy-line"></div>`;
    box.dataset.key = key;
    try {
      r = await compareGene(S.model, S.chrom, g, t, genomes, { mode: S.cohort.mode,
        progress: (d, n) => { const p = $("#ch-prog"); if (p && box.dataset.key === key) p.textContent = `Reading the region: ${d.toLocaleString()} of ${n.toLocaleString()} haplotypes…`; } });
    } catch (e) {
      console.error(e);
      if (gen === S.panelGen && box.dataset.key === key) box.innerHTML = `<p class="bad">${esc(e.message)}</p>`;
      return;
    }
    cohortCache.set(key, r);
    while (cohortCache.size > 12) cohortCache.delete(cohortCache.keys().next().value);
  }
  if (gen !== S.panelGen || !document.body.contains(box)) return;
  const want = [S.chrom, g.id, t.id, S.cohort.mode, cohortGenomes().map((x) => x.id).join(",")].join("|");
  if (want !== key) return;                        // the scope or region changed while reading
  box.dataset.key = key;
  S.cohortResult = r;
  drawCohort(box, r);
}

function drawCohort(box, r) {
  const st = S.cohort;
  box.innerHTML = cohortHtml(r, st);
  const again = () => drawCohort(box, r);
  $$("[data-imp]", box).forEach((b) => (b.onclick = () => { const k = b.dataset.imp; if (st.impacts.has(k)) st.impacts.delete(k); else st.impacts.add(k); again(); }));
  $$("[data-sort]", box).forEach((b) => (b.onclick = () => { st.sort = b.dataset.sort; again(); }));
  $$("[data-dots]", box).forEach((b) => (b.onclick = () => { st.dots = b.dataset.dots === "1"; again(); }));
  const cond = $("#ch-cond", box);
  if (cond) cond.onchange = () => { st.condensed = cond.checked; again(); };
  const more = $("#ch-more", box);
  if (more) more.onclick = () => { st.rows += 200; again(); };
  $$("[data-x]", box).forEach((b) => (b.onclick = () => download(...exportText(r, b.dataset.x))));
  $$("tr[data-pos]", box).forEach((tr) => (tr.onclick = () => { const p = Number(tr.dataset.pos); S.pick = { pos: p }; setTab("browse"); go(S.chrom, p - 60, p + 60); }));
  $$("tr[data-prot]", box).forEach((tr) => (tr.onclick = () => {
    const row = box.querySelector(`.al-row[data-prot="${CSS.escape(tr.dataset.prot)}"]`);
    $$(".al-row.hl", box).forEach((x) => x.classList.remove("hl"));
    $$(`.al-row[data-prot="${CSS.escape(tr.dataset.prot)}"]`, box).forEach((x) => x.classList.add("hl"));
    if (row) row.scrollIntoView({ block: "nearest" });
  }));
  const cv = $("#ch-gt", box);
  if (cv) {
    const tip = $("#tip");
    drawGenotypes(cv, r, st, (text, x, y) => {
      if (!text) { tip.classList.add("hidden"); return; }
      tip.textContent = text;
      tip.classList.remove("hidden");
      tip.style.left = Math.min(window.innerWidth - tip.offsetWidth - 12, x + 14) + "px";
      tip.style.top = y + 16 + "px";
    });
  }
}

async function geneDownload(kind, g, t) {
  const chrom = S.chrom, mem = S.model.member(chrom), ref = await geneRef(chrom, g);
  const where = `${chrom}:${g.start + 1}-${g.end}(${g.strand})`, against = `reference ${mem.id}`;
  const wrap = (s) => s.replace(/(.{60})/g, "$1\n").replace(/\n$/, "");
  const name = `${g.symbol}_${t ? t.id : g.id}`.replace(/[^\w.-]+/g, "_");
  if (kind === "protein") {
    const p = protein(ref, g, t).replace(/\*$/, "");
    return download(`${name}.protein.fa`, `>${t.proteinId || t.id} ${g.symbol} ${t.id} translated from ${where}, ${against}\n${wrap(p)}\n`);
  }
  if (kind === "cds") return download(`${name}.cds.fa`, fasta(`${t.id} ${g.symbol} coding sequence ${where}, ${against}`, cdsCodes(ref, g, t)));
  if (kind === "cdna") return download(`${name}.transcript.fa`, fasta(`${t.id} ${g.symbol} transcript ${where}, ${against}`, spliced(ref, t.exons, g.strand)));
  if (kind === "genomic") return download(`${g.symbol}_${chrom}_${g.start + 1}-${g.end}.fa`, fasta(`${g.symbol} ${chrom}:${g.start + 1}-${g.end} forward strand, ${against}`, await S.model.sequence(chrom, g.start, g.end)));
  if (kind === "haps") {
    let text = `>${t.proteinId || t.id} ${g.symbol} reference\n${wrap(protein(ref, g, t).replace(/\*$/, ""))}\n`;
    const on = await shownOn(t);              // 5.11.17: read for the transcript
    for (const x of on.shown) for (const [hap, { edits }] of on.haps.get(x.id) || []) {
      const near = editsNear(edits, t);
      const c = near.length ? consequence(ref, near, g, t) : { class: "none" };
      if (!groupOf(c.class) && c.class !== "synonymous") continue;
      const alt = hapCds(ref, near, g, t).codes;
      const ex = t.sec.filter((o) => o >= t.phase).map((o) => o - t.phase);
      let a = translate(alt.subarray(t.phase), t.code, ex);
      const stop = a.indexOf("*");
      if (stop >= 0) a = a.slice(0, stop);
      text += `>${x.name}_h${hap} ${g.symbol} ${t.id} ${CLASS_TEXT[c.class] || c.class} ${c.hgvs || ""}\n${wrap(a)}\n`;
    }
    return download(`${name}.haplotype_proteins.fa`, text);
  }
}

// ---- the translator (Tools)
function parsePasted(text) {
  const out = [];
  let header = false;
  for (const ln of String(text).split(/\r?\n/)) {
    if (ln.startsWith(">")) { if (header || out.length) break; header = true; continue; }   // the first record
    out.push(ln);
  }
  const s = out.join("").replace(/[\s\d]/g, "").replace(/U/g, "T").replace(/u/g, "t");
  if (!s) throw new Error("Paste a DNA or RNA sequence: plain letters, FASTA, or numbered lines.");
  return normalize(s, "dna").codes;
}

function translatorBlock() {
  const tr = S.tr, g = S.gene ? geneById(S.gene) : null, t = g ? txOf(g) : null;
  const opts = [["window", `This window of the reference (${fmtBp(S.end - S.start, S.end - S.start)})`]];
  for (const x of S.shown) for (const [h] of S.haps.get(x.id) || []) opts.push([`hap:${x.id}:${h}`, `This window in ${x.name} h${h}`]);
  if (t) { if (t.coding) opts.push(["cds", `${g.symbol} ${t.id}: coding sequence`]); opts.push(["cdna", `${g.symbol} ${t.id}: transcript`]); }
  opts.push(["paste", "A sequence I paste"]);
  if (!opts.some(([k]) => k === tr.src)) tr.src = "window";
  return `<div class="block" id="tr-block"><h4>Translate</h4>
    <p class="muted" style="margin:0 0 8px">Six-frame translation in any NCBI genetic code, as ExPASy Translate gives it: Met and stops marked, open reading frames shaded and listed.</p>
    <div class="row">
      <label class="field" style="min-width:min(100%,280px)"><span>Sequence</span><select id="tr-src">${opts.map(([k, l]) => `<option value="${esc(k)}" ${k === tr.src ? "selected" : ""}>${esc(l)}</option>`).join("")}</select></label>
      <label class="field"><span>Genetic code</span><select id="tr-code">${codeOptions(tr.code)}</select></label>
      <div class="field"><span>Residues</span><div class="seg" role="group" aria-label="Residue letters"><button data-trf="1" aria-pressed="${tr.format === "1"}">One letter</button><button data-trf="3" aria-pressed="${tr.format === "3"}">Three letters</button></div></div>
      <label class="field"><span>Shortest ORF</span><select id="tr-min">${[10, 30, 50, 100, 200, 300].map((k) => `<option value="${k}" ${k === tr.minOrf ? "selected" : ""}>${k} residues</option>`).join("")}</select></label>
      <button class="btn primary" id="tr-go">Translate</button>
    </div>
    <textarea id="tr-text" class="mono ${tr.src === "paste" ? "" : "hidden"}" rows="5" spellcheck="false" placeholder="ATGGCC… (DNA or RNA; a FASTA header, spaces and numbers are ignored)">${esc(tr.text)}</textarea>
    <div id="tr-out"></div></div>`;
}

function bindTranslator(v) {
  const tr = S.tr;
  $("#tr-src", v).onchange = (e) => { tr.src = e.target.value; $("#tr-text", v).classList.toggle("hidden", tr.src !== "paste"); };
  $("#tr-code", v).onchange = (e) => { tr.code = Number(e.target.value); };
  $("#tr-min", v).onchange = (e) => { tr.minOrf = Number(e.target.value); };
  $$("[data-trf]", v).forEach((b) => (b.onclick = () => { tr.format = b.dataset.trf; $$("[data-trf]", v).forEach((x) => x.setAttribute("aria-pressed", String(x === b))); if ($("#tr-out", v).innerHTML) runTranslate(v); }));
  $("#tr-text", v).oninput = (e) => { tr.text = e.target.value; };
  $("#tr-go", v).onclick = () => runTranslate(v);
}

async function runTranslate(v) {
  const out = $("#tr-out", v);
  if (!out) return;
  const tr = S.tr, g = S.gene ? geneById(S.gene) : null, t = g ? txOf(g) : null;
  out.innerHTML = `<p class="muted">Translating…</p>`;
  try {
    let codes, label, coord, table = tr.code, genomic = null;
    if (tr.src === "window") {
      if (S.end - S.start > SEQ_MAX) throw new Error(`The window is over ${fmtBp(SEQ_MAX, SEQ_MAX)}; zoom in.`);
      codes = await S.model.sequence(S.chrom, S.start, S.end);
      const a = S.start;
      label = `${S.chrom}:${(a + 1).toLocaleString()}-${S.end.toLocaleString()} of the reference`;
      coord = (i) => (a + i + 1).toLocaleString();
      genomic = (i, j) => [a + i, a + j];
      if (!table) table = isMito(S.chrom) ? 2 : 1;
    } else if (tr.src.startsWith("hap:")) {
      const [, gid, h] = tr.src.split(":");
      const x = S.model.genomes.find((y) => y.id === gid), hs = S.haps.get(gid);
      if (!x || !hs || !hs.get(Number(h))) throw new Error("That haplotype is not shown any more.");
      if (S.end - S.start > SEQ_MAX) throw new Error(`The window is over ${fmtBp(SEQ_MAX, SEQ_MAX)}; zoom in.`);
      const { edits } = await hapOver(x, Number(h), S.start, S.end);     // 5.11.17: its edits of the window
      const ref = await S.model.sequence(S.chrom, S.start, S.end);
      codes = Model.haplotypeWindow(ref, S.start, edits);
      const off = refToHap(edits, S.start).pos;
      label = `${x.name} h${h}, the window (haplotype coordinates)`;
      coord = (i) => (off + i + 1).toLocaleString();
      if (!table) table = isMito(S.chrom) ? 2 : 1;
    } else if (tr.src === "cds" || tr.src === "cdna") {
      if (!t) throw new Error("Select a gene first.");
      const ref = await geneRef(S.chrom, g);
      codes = tr.src === "cds" ? cdsCodes(ref, g, t) : spliced(ref, t.exons, g.strand);
      label = `${g.symbol} ${t.id}, ${tr.src === "cds" ? "coding sequence" : "transcript"}`;
      const pre = tr.src === "cds" ? "c." : "n.";
      coord = (i) => pre + (i + 1).toLocaleString();
      if (!table) table = t.code;
    } else {
      codes = parsePasted($("#tr-text", v).value);
      label = "the pasted sequence";
      coord = (i) => (i + 1).toLocaleString();
      if (!table) table = 1;
    }
    const t0 = performance.now();
    const { html, orfs, frames } = framesHtml(codes, table, { format: tr.format, minOrf: tr.minOrf, cap: 6000 });
    const ms = performance.now() - t0;
    const span = (o) => (o.fi < 3 ? [o.first, o.last + 2] : [o.first + 2, o.last]);
    const LIM = 200;
    out.innerHTML = `<p>${fmt(codes.length)} bases of ${esc(label)}, genetic code ${table} (${esc(CODES[table][0])}), in ${(ms / 1000).toFixed(2)} s.
        ${frames[0].aa.length > 6000 ? "Each frame shows its first 6,000 residues; the downloads and the ORF list cover all of them." : ""}</p>
      <div class="row" style="margin-bottom:10px"><button class="btn" id="tr-fa">Six frames FASTA</button><button class="btn" id="tr-orffa" ${orfs.length ? "" : "disabled"}>ORF proteins FASTA</button></div>
      <div class="frames">${html}</div>
      <div class="block"><h4>Open reading frames <span class="faint">${fmt(orfs.length)} of ${fmt(tr.minOrf)} residues or more, longest first</span></h4>
      ${orfs.length ? `<div class="scroll" style="max-height:280px"><table class="data"><thead><tr><th>Frame</th><th>From</th><th>To</th><th>Residues</th><th>Ends in a stop</th><th></th></tr></thead><tbody>
        ${orfs.slice(0, LIM).map((o, k) => { const [a, b] = span(o); return `<tr><td>${esc(o.frame)}</td><td class="mono">${coord(a)}</td><td class="mono">${coord(b)}</td><td>${fmt(o.len)}</td><td>${o.complete ? "yes" : "no: runs off the end"}</td>
          <td><button class="btn small" data-orf="${k}">FASTA</button>${genomic ? ` <button class="btn small" data-orfgo="${k}">Show</button>` : ""}</td></tr>`; }).join("")}</tbody></table></div>` : `<p class="muted">None of ${fmt(tr.minOrf)} residues or more.</p>`}</div>`;
    const orfText = (o, k) => `>orf${k + 1} ${o.frame} ${coord(span(o)[0])}..${coord(span(o)[1])} ${o.len} aa, ${label}, code ${table}\n${frames[o.fi].aa.slice(o.start, o.end).replace(/\*$/, "").replace(/(.{60})/g, "$1\n").replace(/\n$/, "")}\n`;
    $("#tr-fa", out).onclick = () => download("translation.fa", frames.map((f) => `>${f.name} ${label}, code ${table}\n${f.aa.replace(/(.{60})/g, "$1\n").replace(/\n$/, "")}\n`).join(""));
    const of = $("#tr-orffa", out);
    if (of) of.onclick = () => download("orfs.fa", orfs.map(orfText).join(""));
    $$("[data-orf]", out).forEach((b) => (b.onclick = () => { const k = Number(b.dataset.orf); download(`orf${k + 1}.fa`, orfText(orfs[k], k)); }));
    $$("[data-orfgo]", out).forEach((b) => (b.onclick = () => {
      const o = orfs[Number(b.dataset.orfgo)], [a, c] = span(o), [x, y] = genomic(Math.min(a, c), Math.max(a, c) + 1);
      setTab("browse"); go(S.chrom, x - 20, y + 20);
    }));
  } catch (e) {
    console.error(e);
    out.innerHTML = `<p class="bad">${esc(e.message)}</p>`;
  }
}

// ------------------------------------------------------------------------------- compare
async function compareData() {
  const whole = S.compareScope === "whole";
  const a = whole ? 0 : S.start, b = whole ? S.n : S.end;
  // 5.11.17: the window's edits (Browse's where it has them), or the whole deltas when asked for
  const haps = whole ? await hapsWhole(S.shown) : await hapsOver(S.shown, a, b);
  const out = [];
  for (const g of S.shown) {
    const hs = haps.get(g.id) || new Map();
    const cut = new Map([...hs].map(([h, x]) => [h, { entry: x.entry, edits: whole ? x.edits : editsIn(x.edits, a, b) }]));
    out.push({ g, haps: cut });
  }
  return { a, b, rows: out };
}

async function renderCompare(v) {
  if (!S.shown.length) { v.innerHTML = `<div class="pane"><h3>Compare genomes</h3><p class="lede">Tick two or more genomes in the left column to compare their haplotypes here.</p></div>`; return; }
  v.innerHTML = `<div class="pane"><h3>Compare genomes</h3><p class="lede">Reading the shown genomes' deltas…</p><div class="busy-line"></div></div>`;
  const { a, b, rows } = await compareData();
  if (S.tab !== "compare") return;
  const whole = S.compareScope === "whole";
  const full = S.model.fullRefs.get(S.chrom);
  const ref = whole ? full : (S.seq && S.seqStart === S.start ? S.seq : null);
  const sites = rows.map(({ haps }) => {
    const s = new Map();
    for (const [h, { edits }] of haps) for (const e of edits) { const k = variantKey(e); if (!s.has(k)) s.set(k, { e, haps: new Set() }); s.get(k).haps.add(h); }
    return s;
  });
  const stats = rows.map(({ haps }) => Model.stats(haps, ref, whole ? 0 : a));
  const priv = sites.map((s, i) => { let k = 0; for (const key of s.keys()) if (!sites.some((o, j) => j !== i && o.has(key))) k++; return k; });
  // Jaccard similarity of site sets
  const jac = sites.map((x) => sites.map((y) => {
    if (!x.size || !y.size) return x === y && x.size ? 1 : NaN;
    if (x === y) return 1;
    let inter = 0;
    for (const k of x.keys()) if (y.has(k)) inter++;
    return inter / (x.size + y.size - inter);
  }));
  // the variant table
  const all = new Map();
  sites.forEach((s, i) => { for (const [k, v] of s) { if (!all.has(k)) all.set(k, { e: v.e, cols: new Array(rows.length).fill(null) }); all.get(k).cols[i] = v.haps; } });
  let list = [...all.values()].sort((x, y) => x.e.pos - y.e.pos);
  const f = S.variantFilter;
  if (f === "shared") list = list.filter((x) => x.cols.every((c) => c));
  if (f === "private") list = list.filter((x) => x.cols.filter((c) => c).length === 1);
  const LIMIT = 1500;
  const gtOf = (cell, haps) => {
    if (!cell) return haps.size === 1 ? "0" : "0|0";
    if (haps.size === 1) return "1";
    return [1, 2].map((h) => (cell.has(h) ? "1" : "0")).join("|");
  };
  const scopeText = whole ? `the whole of ${esc(S.chrom)}` : `${esc(locusText())}`;
  v.innerHTML = `<div class="pane">
    <h3>Compare genomes</h3>
    <p class="lede">Variants of the shown genomes in ${scopeText}, from their deltas against the reference. A site is a distinct edit (position, deleted length, inserted bases); genotypes follow the manifest's haplotype order. Complex changes replace more than one base, including adjacent SNVs that normalization joins into one edit.</p>
    <div class="row">
      <div class="seg" role="group" aria-label="Scope"><button data-scope="window" aria-pressed="${!whole}">This window</button><button data-scope="whole" aria-pressed="${whole}">Whole sequence</button></div>
      <button class="btn" id="exp-vcf">Download VCF</button><button class="btn" id="exp-tsv">Download table</button>
      ${whole && !full ? `<button class="btn" id="load-ref">Read the whole reference for Ts/Tv</button>` : ""}
    </div>
    <div class="block"><h4>Per genome</h4>
      <table class="data"><thead><tr><th>Genome</th><th>Haplotypes</th><th>SNV</th><th>Insertions</th><th>Deletions</th><th>Complex</th><th>Sites</th><th>Heterozygous</th><th>Homozygous</th><th>Private</th><th>Ts/Tv</th></tr></thead>
      <tbody>${rows.map(({ g, haps }, i) => { const s = stats[i]; return `<tr><td><span class="gt" style="background:${S.colors.get(g.id)};color:#fff;min-width:10px">&nbsp;</span> ${esc(g.name)}</td>
        <td>${haps.size}</td><td>${fmt(s.snv)}</td><td>${fmt(s.ins)}</td><td>${fmt(s.del)}</td><td>${fmt(s.complex)}</td><td>${fmt(s.sites)}</td>
        <td>${haps.size === 2 ? fmt(s.het) : "—"}</td><td>${haps.size === 2 ? fmt(s.hom) : "—"}</td><td>${fmt(priv[i])}</td><td>${s.tv ? (s.ts / s.tv).toFixed(2) : "—"}</td></tr>`; }).join("")}</tbody></table>
    </div>
    <div>
      <div class="block"><h4>Shared sites</h4><p class="muted" style="margin:0 0 8px">Jaccard similarity of the genomes' site sets: shared sites over all sites of the two.</p>
        <table class="matrix"><tr><th></th>${rows.map(({ g }) => `<th>${esc(g.name)}</th>`).join("")}</tr>
        ${rows.map(({ g }, i) => `<tr><th style="text-align:right">${esc(g.name)}</th>${rows.map((_, j) => Number.isNaN(jac[i][j]) ? `<td class="faint" title="no sites in the scope">—</td>` : `<td style="background:color-mix(in srgb, var(--accent) ${Math.round(8 + 80 * jac[i][j])}%, transparent);color:${jac[i][j] > 0.55 ? "var(--accent-ink)" : "inherit"}">${jac[i][j].toFixed(2)}</td>`).join("")}</tr>`).join("")}</table>
      </div>
      <div class="block"><h4>Indel lengths</h4>${indelHistogram(stats, rows)}</div>
    </div>
    <div class="block"><h4>Sites <span class="faint">${fmt(list.length)}${list.length > LIMIT ? `, the first ${fmt(LIMIT)} shown` : ""}</span></h4>
      <div class="row" style="margin-bottom:8px"><div class="seg" role="group" aria-label="Which sites"><button data-vf="all" aria-pressed="${f === "all"}">All</button><button data-vf="shared" aria-pressed="${f === "shared"}">In every genome</button><button data-vf="private" aria-pressed="${f === "private"}">In one genome</button></div></div>
      <div class="scroll"><table class="data"><thead><tr><th>Position</th><th>Type</th><th>Change</th>${S.genes ? "<th style=\"text-align:left\">Gene</th>" : ""}${rows.map(({ g }) => `<th>${esc(g.name)}</th>`).join("")}</tr></thead>
      <tbody>${list.slice(0, LIMIT).map((x) => `<tr class="clickable" data-pos="${x.e.pos}"><td class="mono">${(x.e.pos + 1).toLocaleString()}</td><td>${classify(x.e)}</td><td class="mono">${esc(alleleText(x.e))}</td>${S.genes ? `<td style="text-align:left">${siteGene(x.e)}</td>` : ""}
        ${x.cols.map((c, i) => { const gt = gtOf(c, rows[i].haps); const k = (gt.match(/1/g) || []).length; return `<td><span class="gt g${Math.min(2, k)}">${gt}</span></td>`; }).join("")}</tr>`).join("")}</tbody></table></div>
    </div>
  </div>`;
  $$("[data-scope]", v).forEach((b) => (b.onclick = () => { S.compareScope = b.dataset.scope; renderCompare(v); }));
  $$("[data-vf]", v).forEach((b) => (b.onclick = () => { S.variantFilter = b.dataset.vf; renderCompare(v); }));
  $$("tr[data-pos]", v).forEach((tr) => (tr.onclick = () => { const p = Number(tr.dataset.pos); S.pick = { pos: p }; setTab("browse"); go(S.chrom, p - 60, p + 60); }));
  const lr = $("#load-ref", v);
  if (lr) lr.onclick = async () => { lr.disabled = true; lr.textContent = "Reading…"; await S.model.fullSequence(S.chrom); renderCompare(v); };
  $("#exp-vcf", v).onclick = async () => {
    const full = await S.model.fullSequence(S.chrom);
    download(`${S.chrom}_${whole ? "whole" : (a + 1) + "-" + b}.vcf`, vcf(S.chrom, rows.map(({ g, haps }) => ({ genome: g.name, haps: new Map([...haps].map(([h, x]) => [h, x.edits])) })), a, b, (p) => full[p]));
  };
  $("#exp-tsv", v).onclick = () => download(`${S.chrom}_genomes.tsv`, tsv([["genome", "haplotypes", "snv", "insertions", "deletions", "complex", "sites", "heterozygous", "homozygous", "private", "ts", "tv"],
    ...rows.map(({ g, haps }, i) => [g.name, haps.size, stats[i].snv, stats[i].ins, stats[i].del, stats[i].complex, stats[i].sites, stats[i].het, stats[i].hom, priv[i], stats[i].ts, stats[i].tv])]));
}

/** Where a site lies in the genes of the sequence (their primary transcripts): coding, UTR, splice
 *  site, intron or a non-coding exon, the genes named. */
function siteGene(e) {
  const a = e.pos, b = e.pos + Math.max(e.del, 1), out = [];
  for (const g of S.genes) {
    if (g.end + 2 <= a || g.start - 2 >= b) continue;
    const t = primary(g);
    if (!t) continue;
    const on = (s, x) => a < x && b > s;
    let where = "intron";
    if (t.exons.some(([s, x]) => on(s, x))) where = !t.coding ? "exon" : cdsIntervals(t).some(([s, x]) => on(s, x)) ? "coding" : "UTR";
    else if (t.exons.some(([s, x], i) => (i > 0 && on(s - 2, s)) || (i + 1 < t.exons.length && on(x, x + 2)))) where = "splice site";
    else if (a < t.start || b > t.end) continue;
    out.push(`<b>${esc(g.symbol)}</b> <span class="faint">${where}</span>`);
    if (out.length === 3) break;
  }
  return out.join(", ");
}

function indelHistogram(stats, rows) {
  const bins = [[-Infinity, -21, "≤−21"], [-20, -6, "−20…−6"], [-5, -2, "−5…−2"], [-1, -1, "−1"], [1, 1, "+1"], [2, 5, "+2…+5"], [6, 20, "+6…+20"], [21, Infinity, "≥+21"]];
  const counts = stats.map((s) => bins.map(([lo, hi]) => { let k = 0; for (const [l, c] of s.indelLengths) if (l >= lo && l <= hi) k += c; return k; }));
  const max = Math.max(1, ...counts.flat());
  return `<table class="data"><thead><tr><th>Genome</th>${bins.map((b) => `<th>${b[2]}</th>`).join("")}</tr></thead><tbody>
    ${rows.map(({ g }, i) => `<tr><td>${esc(g.name)}</td>${counts[i].map((c) => `<td><span style="display:inline-block;width:${Math.round(28 * c / max)}px;height:8px;background:${S.colors.get(g.id)};margin-right:4px;vertical-align:middle"></span>${fmt(c)}</td>`).join("")}</tr>`).join("")}
  </tbody></table><p class="faint" style="margin:6px 0 0">Deletions negative, insertions positive (bases).</p>`;
}

// ------------------------------------------------------------------------------- rebuild
// The tree of a whole haplotype is built in a worker started from the page's own text. A host whose
// security policy forbids that gets the same result built on the page's thread (it pauses the page).
function worker() {
  if (S.workerReady) return S.workerReady;
  S.jobs = new Map();
  S.workerReady = new Promise((ready) => {
    let w;
    try {
      const src = globalThis.__GSQ_WORKER__;
      w = src ? new Worker(URL.createObjectURL(new Blob([src], { type: "text/javascript" })))
        : new Worker(new URL("./worker.mjs", import.meta.url), { type: "module" });
    } catch (e) { ready(null); return; }
    w.onerror = (ev) => { ev.preventDefault(); w.terminate(); ready(null); };
    w.onmessage = (ev) => {
      if (ev.data.job === "probe") { ready(ev.data.ok ? w : null); return; }
      const f = S.jobs.get(ev.data.job);
      if (f) { S.jobs.delete(ev.data.job); f(ev.data); }
    };
    w.postMessage({ job: "probe", codes: Uint8Array.of(1, 2, 3, 4), profile: "dna" });
  });
  return S.workerReady;
}

function treeHere(codes) {
  const t0 = performance.now();
  try {
    const t = buildTree(codes, "dna", { objects: false });
    return { ok: true, id: toHex(t.id), top: toHex(t.top), n: t.n, leaves: t.cuts.length, depth: t.levels.length - 1, ms: performance.now() - t0, here: true };
  } catch (e) {
    return { ok: false, error: String(e && e.message || e) };
  }
}

async function treeId(codes) {
  const w = await worker();
  if (!w) { await new Promise((r) => setTimeout(r, 0)); return treeHere(codes); }
  const job = Math.random().toString(36).slice(2);
  return new Promise((res) => { S.jobs.set(job, res); w.postMessage({ job, codes, profile: "dna" }, [codes.buffer]); });
}

async function renderRebuild(v) {
  const m = S.model;
  const g = S.rebuildGenome || S.shown[0] || m.genomes[0];
  const entries = g ? await m.entries(g, S.chrom) : [];
  if (S.tab !== "rebuild") return;
  const r = S.rebuild;
  v.innerHTML = `<div class="pane">
    <h3>Rebuild and verify</h3>
    <p class="lede">Read the reference sequence and a genome's delta from the source, apply the delta here, build the haplotype's gl1-seq tree in a background thread, and compare its id with the one the genome's manifest records. Equal ids mean this page holds exactly the haplotype that was committed to.</p>
    <div class="row">
      <label class="field"><span>Genome</span><select id="rb-g">${m.genomes.map((x) => `<option value="${esc(x.id)}" ${g && x.id === g.id ? "selected" : ""}>${esc(x.name)}</option>`).join("")}</select></label>
      <label class="field"><span>Sequence</span><select id="rb-c">${m.members.map((x) => `<option ${x.name === S.chrom ? "selected" : ""}>${esc(x.name)}</option>`).join("")}</select></label>
      <label class="field"><span>Haplotype</span><select id="rb-h">${entries.map((e) => `<option value="${e.hap}">${e.hap} (${fmt(e.snv + e.ins + e.del + e.complex)} variants)</option>`).join("") || "<option disabled>none</option>"}</select></label>
      <button class="btn primary" id="rb-go" ${entries.length ? "" : "disabled"}>Rebuild and verify</button>
      <button class="btn" id="rb-all" ${g ? "" : "disabled"}>Verify every genome's haplotypes of ${esc(S.chrom)}</button>
      <button class="btn" id="rb-ref">Verify the reference</button>
    </div>
    ${entries.length ? "" : `<p class="muted">${g ? esc(g.name) + " has no haplotype of " + esc(S.chrom) + " (its source data does not cover it)." : "This source holds no genome."}</p>`}
    <div id="rb-out">${r ? r.html : ""}</div>
  </div>`;
  $("#rb-g", v).onchange = (e) => { S.rebuildGenome = m.genomes.find((x) => x.id === e.target.value); renderRebuild(v); };
  $("#rb-c", v).onchange = (e) => useChrom(e.target.value).then(() => setTab("rebuild"));
  $("#rb-go", v).onclick = () => rebuildOne(g, Number($("#rb-h", v).value));
  $("#rb-all", v).onclick = () => verifyAll();
  $("#rb-ref", v).onclick = () => verifyReference();
}

function stepList(steps) {
  return `<ol class="steps">${steps.map((s) => `<li class="${s.state || ""}"><span class="st">${s.state === "done" ? "✓" : s.state === "fail" ? "✗" : s.state === "now" ? "●" : "○"}</span><span>${s.text}</span><span class="mono faint">${s.note || ""}</span></li>`).join("")}</ol>`;
}

async function rebuildOne(g, hap) {
  const out = () => $("#rb-out");
  const m = S.model, chrom = S.chrom, mem = m.member(chrom);
  const e = (await m.entries(g, chrom)).find((x) => x.hap === hap);
  const steps = [
    { text: `Read the reference ${esc(chrom)} (${fmt(mem.n)} bases) leaf by leaf` },
    { text: `Read ${esc(g.name)}'s delta for haplotype ${hap} (${fmt(e.deltaCount)} records)` },
    { text: "Apply the delta" },
    { text: "Build the haplotype's gl1-seq tree (background thread)" },
    { text: "Compare with the id in the manifest" },
  ];
  const show = (extra = "") => { S.rebuild = { html: stepList(steps) + extra }; const o = out(); if (o) o.innerHTML = S.rebuild.html; };
  const t0 = performance.now();
  let k = 0;
  const run = async (f) => { steps[k].state = "now"; show(); const t = performance.now(); const r = await f(); steps[k].state = "done"; steps[k].note = `${((performance.now() - t) / 1000).toFixed(2)} s`; k++; show(); return r; };
  try {
    const ref = await run(() => m.fullSequence(chrom, (n, leaves) => { steps[0].note = `${fmt(leaves)} leaves`; show(`<div class="progress"><i style="width:${Math.min(100, (100 * leaves) / ((S.ov && S.ov.leaves) || 1)).toFixed(0)}%"></i></div>`); }));
    const edits = await run(() => m.edits(g, e));
    const hapCodes = await run(async () => applyEdits(ref, edits));
    const fastaText = () => fasta(`${g.name}_${chrom}_hap${hap} gl1seq ${e.resultId}`, applyEdits(ref, edits));
    const res = await run(() => treeId(hapCodes));
    if (res.here) steps[k - 1].text = "Build the haplotype's gl1-seq tree (on this page's thread: the host does not allow a background one)";
    steps[k].state = "now"; show();
    const same = res.ok && res.id === e.resultId && res.n === e.resultN;
    steps[k].state = same ? "done" : "fail";
    const verdict = `<div class="verdict ${same ? "" : "bad"}"><h4>${same ? "Identical: this is the committed haplotype" : "Different: the rebuilt haplotype is not the committed one"}</h4>
      <div class="ids"><span class="muted">Recorded id</span><span class="mono">${esc(e.resultId)}</span><span class="muted">Rebuilt id</span><span class="mono">${esc(res.id || res.error)}</span>
      <span class="muted">Length</span><span class="mono">${fmt(res.n || 0)} bases (manifest ${fmt(e.resultN)}), ${fmt(res.leaves || 0)} leaves, depth ${res.depth ?? "—"}</span>
      <span class="muted">Variants applied</span><span class="mono">${fmt(edits.length)} edits: ${fmt(e.snv)} SNV, ${fmt(e.ins)} insertions, ${fmt(e.del)} deletions, ${fmt(e.complex)} complex</span>
      <span class="muted">Time</span><span class="mono">${((performance.now() - t0) / 1000).toFixed(1)} s</span></div>
      <div class="row" style="margin-top:12px"><button class="btn" id="rb-fa">Download FASTA</button></div></div>`;
    show(verdict);
    const fa = $("#rb-fa");
    if (fa) fa.onclick = () => download(`${g.name}_${chrom}_hap${hap}.fa`, fastaText());
  } catch (err) {
    console.error(err);
    if (steps[k]) steps[k].state = "fail";
    show(`<div class="verdict bad"><h4>Stopped</h4><p>${esc(err.message)}</p></div>`);
  }
}

async function verifyAll() {
  const m = S.model, chrom = S.chrom;
  const rows = [];
  const render_ = (done) => { S.rebuild = { html: `<div class="block"><h4>Every genome's haplotypes of ${esc(chrom)} ${done ? "" : '<span class="faint">running…</span>'}</h4><table class="data"><thead><tr><th>Genome</th><th>Haplotype</th><th>Edits</th><th>Recorded id</th><th>Verdict</th><th>Time</th></tr></thead><tbody>${rows.join("")}</tbody></table></div>` }; const o = $("#rb-out"); if (o) o.innerHTML = S.rebuild.html; };
  render_(false);
  const ref = await m.fullSequence(chrom);
  let ok = 0, all = 0;
  for (const g of m.genomes) {
    for (const e of await m.entries(g, chrom)) {
      const t = performance.now();
      const edits = await m.edits(g, e);
      const res = await treeId(applyEdits(ref, edits));
      const same = res.ok && res.id === e.resultId;
      all++; ok += same;
      rows.push(`<tr><td>${esc(g.name)}</td><td>${e.hap}</td><td>${fmt(edits.length)}</td><td class="mono">${esc(short(e.resultId))}</td><td class="${same ? "ok" : "bad"}">${same ? "identical" : "different"}</td><td class="mono">${((performance.now() - t) / 1000).toFixed(2)} s</td></tr>`);
      render_(false);
    }
  }
  rows.push(`<tr><td colspan="6"><b class="${ok === all ? "ok" : "bad"}">${ok} of ${all} haplotypes identical to their recorded ids</b></td></tr>`);
  render_(true);
}

async function verifyReference() {
  const m = S.model, mem = m.member(S.chrom);
  S.rebuild = { html: `<p class="muted">Reading and hashing ${esc(S.chrom)}…</p><div class="busy-line"></div>` };
  $("#rb-out").innerHTML = S.rebuild.html;
  const t = performance.now();
  const ref = await m.fullSequence(S.chrom);
  const res = await treeId(ref.slice());
  const same = res.ok && res.id === mem.id;
  const ov = same ? await m.overviewCheck(S.chrom) : null;     // the overview's counts against these bases
  const ovText = !ov ? (m.layerIssue(S.chrom) ? esc(m.layerIssue(S.chrom)) : "no overview layer")
    : ov.differ ? `G+C or non-ACGT counts differ from the bases in ${fmt(ov.differ)} of ${fmt(ov.leaves)} leaves`
    : `G+C and non-ACGT counts equal the bases' in all ${fmt(ov.leaves)} leaves`;
  S.rebuild = { html: `<div class="verdict ${same && !(ov && ov.differ) ? "" : "bad"}"><h4>${same ? "The reference is the registered sequence" : "The reference differs from the registered sequence"}</h4>
    <div class="ids"><span class="muted">Sequence id</span><span class="mono">${esc(mem.id)}</span><span class="muted">Rebuilt id</span><span class="mono">${esc(res.id || res.error)}</span>
    <span class="muted">Overview layer</span><span>${ovText}</span>
    <span class="muted">Time</span><span class="mono">${((performance.now() - t) / 1000).toFixed(1)} s</span></div></div>` };
  $("#rb-out").innerHTML = S.rebuild.html;
}

// ------------------------------------------------------------------------------- tools
function hapOptions() {
  const out = [`<option value="ref">Reference</option>`];
  for (const g of S.shown) for (const [h] of S.haps.get(g.id) || []) out.push(`<option value="${esc(g.id)}:${h}">${esc(g.name)} h${h}</option>`);
  return out.join("");
}

function renderTools(v) {
  const span = S.end - S.start;
  const codes = S.seq && S.seqStart === S.start ? S.seq : null;
  const comp = codes ? composition(codes) : null;
  v.innerHTML = `<div class="pane">
    <h3>Tools</h3>
    <p class="lede">For the window ${esc(locusText())} (${fmtBp(span, span)}) or the whole sequence, on the reference or on a shown genome's haplotype.</p>
    <div class="split">
      <div class="block"><h4>Motif search</h4>
        <p class="muted" style="margin:0 0 8px">IUPAC letters (N, R, Y, …), both strands. An N in the sequence matches only N.</p>
        <div class="row">
          <label class="field"><span>Motif</span><input id="mt-p" class="mono" value="${esc(S.motif || "GAATTC")}" size="14"></label>
          <label class="field"><span>In</span><select id="mt-t">${hapOptions()}</select></label>
          <div class="seg" role="group" aria-label="Where"><button data-mts="window" aria-pressed="${(S.motifScope || "window") === "window"}">Window</button><button data-mts="whole" aria-pressed="${S.motifScope === "whole"}">Whole sequence</button></div>
          <button class="btn primary" id="mt-go">Search</button>
        </div>
        <div id="mt-out"></div>
      </div>
      <div class="block"><h4>Composition of the window</h4>
        ${comp ? `<table class="data"><thead><tr><th>A</th><th>C</th><th>G</th><th>T</th><th>N</th><th>G+C</th><th>CpG o/e</th></tr></thead><tbody><tr>
          <td>${fmt(comp.A)}</td><td>${fmt(comp.C)}</td><td>${fmt(comp.G)}</td><td>${fmt(comp.T)}</td><td>${fmt(comp.N)}</td><td>${(100 * comp.gc).toFixed(1)}%</td><td>${comp.cpgOe.toFixed(2)}</td></tr></tbody></table>
          <div class="row" style="margin-top:10px"><label class="field"><span>k</span><select id="km-k">${[2, 3, 4, 5, 6, 7, 8].map((k) => `<option ${k === (S.k || 4) ? "selected" : ""}>${k}</option>`).join("")}</select></label></div>
          <table class="data" style="margin-top:8px"><thead><tr><th>Most frequent ${S.k || 4}-mers (with reverse complements)</th><th>Count</th></tr></thead><tbody>
          ${topKmers(codes, S.k || 4, 10).map((x) => `<tr><td class="mono">${x.kmer}</td><td>${fmt(x.n)}</td></tr>`).join("")}</tbody></table>`
          : `<p class="muted">The window is over ${fmtBp(SEQ_MAX, SEQ_MAX)}; zoom in to read its sequence.</p>`}
      </div>
    </div>
    <div class="split">
      <div class="block"><h4>Liftover</h4>
        <p class="muted" style="margin:0 0 8px">Between reference coordinates and a haplotype's own, through its delta (1-based).</p>
        <div class="row"><label class="field"><span>Haplotype</span><select id="lo-h">${hapOptions().replace('<option value="ref">Reference</option>', "")}</select></label>
          <label class="field"><span>Reference position</span><input id="lo-r" class="mono" size="14" value="${(Math.floor((S.start + S.end) / 2) + 1)}"></label>
          <label class="field"><span>Haplotype position</span><input id="lo-q" class="mono" size="14"></label></div>
        <p id="lo-out" class="mono" style="margin-top:8px"></p>
      </div>
      <div class="block"><h4>Export the window</h4>
        <div class="row">
          <button class="btn" id="ex-ref" ${span <= SEQ_MAX ? "" : "disabled"}>Reference FASTA</button>
          <button class="btn" id="ex-hap" ${span <= SEQ_MAX && S.shown.length ? "" : "disabled"}>Haplotype FASTA</button>
          <button class="btn" id="ex-vcf" ${S.shown.length ? "" : "disabled"}>VCF of shown genomes</button>
          <button class="btn" id="ex-proof" ${span <= 1_000_000 ? "" : "disabled"}>Range proof</button>
        </div>
        <p class="muted" id="ex-out" style="margin-top:8px">A range proof (SPEC §6) lets anyone check these reference bases against the sequence id alone; it is verified here before it is saved.</p>
      </div>
    </div>
    ${translatorBlock()}
  </div>`;
  bindTranslator(v);
  $$("[data-mts]", v).forEach((b) => (b.onclick = () => { S.motifScope = b.dataset.mts; S.motif = $("#mt-p", v).value; renderTools(v); }));
  $("#mt-go", v).onclick = () => runMotif(v);
  const km = $("#km-k", v);
  if (km) km.onchange = () => { S.k = Number(km.value); renderTools(v); };
  const lift = async (from) => {
    const sel = $("#lo-h", v).value, out = $("#lo-out", v);
    if (!sel) { out.textContent = "Tick a genome to lift through its haplotypes."; return; }
    const [gid, h] = sel.split(":");
    const g = S.model.genomes.find((x) => x.id === gid);
    try {
      if (from === "r") {
        const x = Number($("#lo-r", v).value.replace(/,/g, "")) - 1;
        if (!Number.isInteger(x) || x < 0 || x >= S.n) { out.textContent = `Write a reference position from 1 to ${S.n.toLocaleString()}.`; return; }
        const { edits } = await hapOver(g, Number(h), x, x + 1);       // 5.11.17: its edits at that base
        const r = refToHap(edits, x);
        $("#lo-q", v).value = r.pos + 1;
        out.textContent = `${S.chrom}:${(x + 1).toLocaleString()} → haplotype ${(r.pos + 1).toLocaleString()}${r.deleted ? " (the reference base is deleted in this haplotype)" : ""}`;
      } else {
        const y = Number($("#lo-q", v).value.replace(/,/g, "")) - 1;
        if (!Number.isInteger(y) || y < 0) { out.textContent = "Write a haplotype position from 1."; return; }
        out.textContent = "Reading the haplotype's delta…";
        const { edits } = await hapWhole(g, Number(h));                // a haplotype position: through the whole delta
        const r = hapToRef(edits, y);
        if (r.kind === "base") { $("#lo-r", v).value = r.pos + 1; out.textContent = `haplotype ${(y + 1).toLocaleString()} → ${S.chrom}:${(r.pos + 1).toLocaleString()}`; }
        else out.textContent = `haplotype ${(y + 1).toLocaleString()} lies in a ${r.edit.ins.length}-base insertion before ${S.chrom}:${(r.refPos + 1).toLocaleString()} (offset ${r.offset})`;
      }
    } catch (e) {
      console.error(e);
      out.textContent = e.message;
    }
  };
  $("#lo-r", v).onchange = () => lift("r");
  $("#lo-q", v).onchange = () => lift("q");
  $("#lo-h", v).onchange = () => lift("r");
  if ($("#lo-h", v).value) lift("r");
  $("#ex-ref", v).onclick = async () => download(`${S.chrom}_${S.start + 1}-${S.end}.fa`, fasta(`${S.chrom}:${S.start + 1}-${S.end} reference ${S.model.member(S.chrom).id}`, await S.model.sequence(S.chrom, S.start, S.end)));
  $("#ex-hap", v).onclick = async () => {
    const [ref, haps] = await Promise.all([S.model.sequence(S.chrom, S.start, S.end), hapsOver(S.shown, S.start, S.end)]);   // 5.11.17
    let text = "";
    for (const g of S.shown) for (const [h, { edits }] of haps.get(g.id) || []) text += fasta(`${g.name}_h${h} ${S.chrom}:${S.start + 1}-${S.end}`, Model.haplotypeWindow(ref, S.start, edits));
    download(`${S.chrom}_${S.start + 1}-${S.end}_haplotypes.fa`, text);
  };
  $("#ex-vcf", v).onclick = async () => {
    const [pad, haps] = await Promise.all([S.model.sequence(S.chrom, Math.max(0, S.start - 1), S.end), hapsOver(S.shown, S.start, S.end)]);   // 5.11.17
    const off = Math.max(0, S.start - 1);
    download(`${S.chrom}_${S.start + 1}-${S.end}.vcf`, vcf(S.chrom, S.shown.map((g) => ({ genome: g.name, haps: new Map([...(haps.get(g.id) || [])].map(([h, x]) => [h, x.edits])) })),
      S.start, S.end, (p) => pad[p - off]));
  };
  $("#ex-proof", v).onclick = async () => {
    const out = $("#ex-out", v);
    out.textContent = "Collecting the objects of the range…";
    const p = await S.model.proof(S.chrom, S.start, S.end);
    const r = verifyProof(p);
    out.innerHTML = `<span class="ok">Verified</span>: ${fmt(r.codes.length)} bases against ${esc(short(p.id))} with ${p.nodes.length} nodes and ${p.leaves.length} leaves (${fmt(JSON.stringify(p).length)} bytes of JSON).`;
    download(`${S.chrom}_${S.start + 1}-${S.end}.proof.json`, JSON.stringify(p, null, 1));
  };
}

async function runMotif(v) {
  const out = $("#mt-out", v), pat = $("#mt-p", v).value.trim(), target = $("#mt-t", v).value;
  S.motif = pat;
  const whole = S.motifScope === "whole";
  try {
    out.innerHTML = `<p class="muted">Searching…</p>`;
    let codes, offset = 0, label = "the reference";
    const ref = whole ? await S.model.fullSequence(S.chrom) : await S.model.sequence(S.chrom, S.start, S.end);
    if (target === "ref") { codes = ref; offset = whole ? 0 : S.start; }
    else {
      const [gid, h] = target.split(":");
      const g = S.model.genomes.find((x) => x.id === gid);
      // 5.11.17: the window's edits, or the whole delta for the whole sequence (read on request)
      const { edits } = whole ? await hapWhole(g, Number(h)) : await hapOver(g, Number(h), S.start, S.end);
      codes = whole ? applyEdits(ref, edits) : Model.haplotypeWindow(ref, S.start, edits);
      offset = whole ? 0 : refToHap(edits, S.start).pos;
      label = `${g.name} h${h} (haplotype coordinates)`;
    }
    const t = performance.now();
    const hits = findMotif(codes, pat, offset);
    const plus = hits.filter((x) => x.strand !== "−").length;
    out.innerHTML = `<p>${fmt(hits.length)} matches in ${esc(label)} (${fmt(plus)} on the forward strand) in ${((performance.now() - t) / 1000).toFixed(2)} s.</p>
      <div class="scroll" style="max-height:240px"><table class="data"><thead><tr><th>Position</th><th>Strand</th></tr></thead><tbody>
      ${hits.slice(0, 500).map((x) => `<tr class="${target === "ref" ? "clickable" : ""}" data-pos="${x.pos}"><td class="mono">${(x.pos + 1).toLocaleString()}</td><td>${x.strand}</td></tr>`).join("")}</tbody></table></div>`;
    if (target === "ref") $$("tr[data-pos]", out).forEach((tr) => (tr.onclick = () => { const p = Number(tr.dataset.pos); setTab("browse"); go(S.chrom, p - 40, p + 40); }));
  } catch (e) {
    out.innerHTML = `<p class="bad">${esc(e.message)}</p>`;
  }
}

// ------------------------------------------------------------------------------- chain
function renderChain(v) {
  const d = S.src.describe(), s = S.src.stats, m = S.model;      // 5.11.16: as it is now (the store's counters arrive later)
  const plan = d.plan;
  const kv = (pairs) => `<dl class="kv">${pairs.filter(Boolean).map(([k, val, mono]) => `<dt>${k}</dt><dd class="${mono ? "mono" : ""}">${val}</dd>`).join("")}</dl>`;
  const meta = (t) => { try { return JSON.stringify(JSON.parse(t), null, 1); } catch { return t; } };
  v.innerHTML = `<div class="pane">
    <h3>Chain</h3>
    <p class="lede">${d.kind === "pack" ? "This pack holds exactly the state the contracts hold after its upload plan: the same objects under the same ids and the same registry entries, so the page reads it as it reads the chain." : "Read-only calls to GenomeRegistry and GenomeStore over JSON-RPC."}</p>
    <div class="split">
      <div class="block"><h4>Source</h4>${d.kind === "pack" ? kv([["File", esc(d.name)], ["Size", (d.size / 1e6).toFixed(1) + " MB"], ["Objects", fmt(d.objects)],
        ["Read by", d.ranged ? "range requests or file slices: only what is shown" : "the whole file"], ["Prepared", esc(d.created || "—") + " by " + esc(d.tool || "—")],
        ["GenomeStore", esc(d.store || "—"), true], ["GenomeRegistry", esc(d.registry || "—"), true], ["Deployer", esc(d.deployer || "—"), true], ["State digest", esc(d.stateDigest || "—"), true]])
        : kv([["RPC", esc(d.rpc), true], ["Chain id", esc(d.chainId)], ["Block", fmt(d.block)], ["GenomeRegistry", esc(d.registry), true], ["GenomeStore", esc(d.store), true],
          ["Objects stored", fmt(d.objects)], ["Bytes stored", fmt(d.storedBytes)]])}</div>
      <div class="block"><h4>What this page has checked</h4>${kv([["Objects verified", fmt(s.verified)], ["Bytes read", (s.bytes / 1e6).toFixed(2) + " MB"], ["Reads", fmt(s.requests)], ["From the page's cache", fmt(s.hits)],
        ...(s.answered !== undefined ? [["Answer time", s.answered ? `${fmt(Math.round(s.answerMs / s.answered))} ms on average, ${fmt(Math.round(s.slowestMs))} ms at most (${fmt(s.answered)} answers)` : "—"],
          ["Asked again", `${fmt(s.retries)} after a failure, ${fmt(s.hedged)} when an answer was slow`]] : []),
        ...(S.src.kept ? [["Kept in this browser", `${fmt(s.kept)} objects read back from the copies this browser keeps between visits <button class="btn" id="kept-clear" style="margin-left:6px">Clear them</button>`]] : [])])}
        <p class="muted">Every object is hashed and compared with its id before use; every sequence, assembly, layer and manifest id is recomputed from what was read; a haplotype is checked by rebuilding it (Rebuild). Layers are placed by the leaves of the sequence tree: a soft-mask layer is used only when the assembly's record names it, an overview only when its leaves are the tree's, and its G+C counts are compared with the bases when the whole sequence is read (Rebuild, Verify the reference). ${d.kind === "pack" ? "Which entries the registry holds is what the pack says; deploy.py verify compares a chain with a pack." : "Which entries the registry holds is what this endpoint reports: read through one you run or trust, or check an id against a second."}</p></div>
    </div>
    ${plan ? `<div class="block"><h4>Upload plan</h4><p class="muted" style="margin:0 0 8px">The transactions that write this pack's state, in order (estimates from the contracts' measured gas).</p>
      <table class="data"><thead><tr><th>Call</th><th>Transactions</th><th>Objects</th><th>Object bytes</th><th>Calldata</th><th>Gas (estimate)</th></tr></thead><tbody>
      ${Object.entries(plan.by_function).map(([k, x]) => `<tr><td class="mono">${esc(k)}</td><td>${fmt(x.calls)}</td><td>${fmt(x.objects)}</td><td>${fmt(x.bytes)}</td><td>${fmt(x.calldata_bytes)}</td><td>${fmt(x.gas)}</td></tr>`).join("")}
      <tr><td><b>All</b></td><td><b>${fmt(plan.calls)}</b></td><td></td><td></td><td></td><td><b>${(plan.gas / 1e9).toFixed(2)} billion</b></td></tr></tbody></table></div>` : ""}
    <div class="block"><h4>Assemblies</h4><table class="data"><thead><tr><th>Name</th><th>Id</th><th>Sequences</th><th>Curator</th><th>Status</th></tr></thead><tbody>
      ${m.allAssemblies.map((a) => `<tr><td>${esc(a.name)}</td><td class="mono" title="${esc(a.id)}">${esc(short(a.id))}</td><td>${fmt(a.count)}</td><td class="mono" title="${esc(a.curator)}">${esc(short(a.curator))}</td><td>${statusText(a.status)}</td></tr>`).join("")}</tbody></table>
      <pre class="json" style="margin-top:8px">${esc(meta(m.assembly.meta))}</pre></div>
    <div class="block"><h4>Genomes</h4><div class="scroll"><table class="data"><thead><tr><th>Sample</th><th>Manifest id</th><th>Entries</th><th>Dataset</th><th>Curator</th><th>Status</th></tr></thead><tbody>
      ${m.allGenomes.map((g) => { let ds = ""; try { const j = JSON.parse(g.meta); ds = j.dataset || ""; } catch { /* plain text */ } return `<tr class="clickable" data-meta="${esc(g.id)}"><td>${esc(g.name)}</td><td class="mono" title="${esc(g.id)}">${esc(short(g.id))}</td><td>${fmt(g.count)}</td><td style="text-align:left">${esc(ds)}</td><td class="mono" title="${esc(g.curator)}">${esc(short(g.curator))}</td><td>${statusText(g.status)}</td></tr>`; }).join("")}</tbody></table></div>
      <pre class="json" id="gmeta" style="margin-top:8px">Click a genome for its metadata.</pre></div>
  </div>`;
  $$("tr[data-meta]", v).forEach((tr) => (tr.onclick = () => { const g = m.allGenomes.find((x) => x.id === tr.dataset.meta); $("#gmeta", v).textContent = meta(g.meta); }));
  const kc = $("#kept-clear", v);
  if (kc) kc.onclick = async () => {
    kc.disabled = true;
    const store = await S.src.kept;
    const ok = store ? await store.clear() : false;
    toast(ok ? "The copies this browser kept are cleared: objects are read from the chain again." : "This browser keeps no copies.");
  };
}

// ------------------------------------------------------------------------------- downloads
function download(name, content) {
  const blob = content instanceof Blob ? content : new Blob([content], { type: "text/plain" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = name;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 2000);
}
