// Drawing: the chromosome ideogram (bands from the overview layer's G+C, as Giemsa bands follow
// AT-rich DNA) and the tracks of a window (ruler, reference, soft mask, leaves, one row per
// haplotype of each shown genome, alternate-allele counts). Colours come from the page's tokens.
import { classify, editsIn, Model, readSpan, spanCovers } from "./genome.mjs";

export const GUTTER = 136;
const NT = { 1: "--nt-a", 2: "--nt-c", 4: "--nt-g", 8: "--nt-t" };
const LET = "-ACMGRSVTWYHKDBN";

export function tokens(el) {
  const cs = getComputedStyle(el);
  const v = (k) => cs.getPropertyValue(k).trim();
  return {
    ink: v("--ink"), ink2: v("--ink-2"), ink3: v("--ink-3"), rule: v("--rule"), rule2: v("--rule-2"), panel: v("--panel"),
    paper: v("--paper"), accent: v("--accent"), accentSoft: v("--accent-soft"), ins: v("--v-ins"), del: v("--v-del"), cx: v("--v-cx"),
    bandDark: v("--band-dark"), bandLight: v("--band-light"), mask: v("--mask"), leafA: v("--leaf-a"), leafB: v("--leaf-b"),
    nt: { 1: v("--nt-a"), 2: v("--nt-c"), 4: v("--nt-g"), 8: v("--nt-t") }, ntN: v("--nt-n"), sunk: v("--sunk"), bad: v("--bad"),
    ui: v("--font-ui"), data: v("--font-data"),
  };
}

export function fit(canvas, height) {
  const dpr = window.devicePixelRatio || 1;
  const w = canvas.clientWidth;
  if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(height * dpr)) {
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(height * dpr);
  }
  canvas.style.height = height + "px";
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h: height };
}

function mix(a, b, t) {
  const p = (c) => {
    if (c.startsWith("#")) { const n = parseInt(c.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
    const m = c.match(/[\d.]+/g).map(Number); return m.slice(0, 3);
  };
  const x = p(a), y = p(b);
  return `rgb(${x.map((v, i) => Math.round(v + (y[i] - v) * t)).join(",")})`;
}

export function niceStep(span, px, minPx = 90) {
  const raw = (span * minPx) / Math.max(1, px);
  const p = Math.pow(10, Math.floor(Math.log10(raw)));
  for (const m of [1, 2, 5, 10]) if (m * p >= raw) return m * p;
  return 10 * p;
}

export function fmtBp(x, step = 1) {
  if (step >= 1e6) return (x / 1e6).toLocaleString(undefined, { maximumFractionDigits: 1 }) + " Mb";
  if (step >= 1e3) return (x / 1e3).toLocaleString(undefined, { maximumFractionDigits: 1 }) + " kb";
  return x.toLocaleString();
}

// ------------------------------------------------------------------------------- ideogram
/** Per-pixel G+C (of ACGT) and sequenced fraction of a whole sequence, from the overview layer. */
export function ideogramBins(ov, n, px) {
  const gc = new Float32Array(px), acgt = new Float32Array(px), seq = new Float32Array(px), masked = new Float32Array(px);
  const per = n / px;
  for (let i = 0; i < ov.leaves; i++) {
    const a = ov.starts[i], len = ov.len[i];
    const known = len - ov.nn[i];
    let p0 = Math.floor(a / per), p1 = Math.min(px - 1, Math.floor((a + len - 1) / per));
    const share = 1 / (p1 - p0 + 1);
    for (let p = p0; p <= p1; p++) {
      gc[p] += ov.gc[i] * share; acgt[p] += known * share; seq[p] += len * share; masked[p] += ov.masked[i] * share;
    }
  }
  const out = { gc: new Float32Array(px), cover: new Float32Array(px), rep: new Float32Array(px) };
  for (let p = 0; p < px; p++) {
    out.gc[p] = acgt[p] ? gc[p] / acgt[p] : NaN;
    out.cover[p] = seq[p] ? acgt[p] / seq[p] : 0;
    out.rep[p] = acgt[p] ? masked[p] / seq[p] : 0;
  }
  return out;
}

export function drawIdeogram(canvas, T, st) {
  const { ctx, w, h } = fit(canvas, 64);
  ctx.clearRect(0, 0, w, h);
  const x0 = 6, x1 = w - 6, W = x1 - x0, top = 8, bh = 26;
  if (!st.bins || st.bins.gc.length !== Math.round(W)) {
    st.bins = st.ov ? ideogramBins(st.ov, st.n, Math.max(1, Math.round(W))) : null;
  }
  const b = st.bins;
  // contrast stretch of G+C over the sequenced columns (bands: AT-rich dark, GC-rich light)
  let lo = 1, hi = 0;
  if (b) for (let p = 0; p < b.gc.length; p++) if (b.cover[p] > 0.5) { lo = Math.min(lo, b.gc[p]); hi = Math.max(hi, b.gc[p]); }
  const span = Math.max(0.02, hi - lo);
  ctx.save();
  // the capsule outline (a chromosome drawn as one rounded body)
  const r = bh / 2;
  ctx.beginPath();
  ctx.roundRect(x0, top, W, bh, r);
  ctx.clip();
  ctx.fillStyle = T.paper;
  ctx.fillRect(x0, top, W, bh);
  if (b) {
    for (let p = 0; p < b.gc.length; p++) {
      if (b.cover[p] < 0.5) {                  // unsequenced (gaps, centromere, acrocentric arm): hatched
        ctx.fillStyle = T.paper;
        ctx.fillRect(x0 + p, top, 1, bh);
        if ((p % 6) < 2) { ctx.fillStyle = T.rule; ctx.fillRect(x0 + p, top + 3, 1, bh - 6); }
        continue;
      }
      const t = Math.min(1, Math.max(0, (b.gc[p] - lo) / span));
      ctx.fillStyle = mix(T.bandDark, T.bandLight, t);
      ctx.fillRect(x0 + p, top, 1.05, bh);
    }
  }
  ctx.restore();
  ctx.strokeStyle = T.ink3;
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.roundRect(x0 + 0.5, top + 0.5, W - 1, bh - 1, r);
  ctx.stroke();
  // repeats strip (soft-masked fraction) under the body
  if (b) {
    for (let p = 0; p < b.rep.length; p++) {
      ctx.fillStyle = T.ink3;
      ctx.globalAlpha = Math.min(1, b.rep[p]) * 0.6;
      ctx.fillRect(x0 + p, top + bh + 4, 1, 4);
    }
    ctx.globalAlpha = 1;
  }
  // the window
  const wa = x0 + (st.start / st.n) * W, wb = x0 + (st.end / st.n) * W;
  const ww = Math.max(3, wb - wa);
  ctx.fillStyle = T.accentSoft;
  ctx.fillRect(wa, top - 5, ww, bh + 10);
  ctx.strokeStyle = T.accent;
  ctx.lineWidth = 2;
  ctx.strokeRect(wa, top - 5, ww, bh + 10);
  // scale
  ctx.fillStyle = T.ink3;
  ctx.font = `11px ${T.data}`;
  const step = niceStep(st.n, W, 110);
  ctx.textBaseline = "top";
  for (let x = 0; x <= st.n; x += step) {
    const px = x0 + (x / st.n) * W;
    ctx.fillRect(px, top + bh + 10, 1, 4);
    const label = fmtBp(x, step);
    const tw = ctx.measureText(label).width;
    if (px + tw / 2 < x1 && px - tw / 2 > 0) ctx.fillText(label, px - tw / 2, top + bh + 15);
  }
  return { x0, W };
}

// ------------------------------------------------------------------------------- tracks
export const GENE_ROWS = 6, GENE_DENSE = 8_000_000;

/** Genes in the window packed into rows, glyph and label kept apart: [[{ g, t, px0, px1, lx, right }]]. */
function packGenes(st, W) {
  const span = st.end - st.start, X = (bp) => GUTTER + ((bp - st.start) / span) * W;
  const rows = [];
  let hidden = 0;
  for (const g of st.genes) {
    if (g.end <= st.start || g.start >= st.end) continue;
    const t = st.txOf(g);
    const a = Math.max(GUTTER, X(g.start)), b = Math.min(GUTTER + W, Math.max(X(g.end), a + 1));
    const lw = 6.6 * g.symbol.length + 8;
    const right = b + 4 + lw <= GUTTER + W;
    const left = !right && a - 4 - lw >= GUTTER;
    // a gene wider than the window has its name inside, on a patch of the panel's colour
    const inside = !right && !left;
    const e0 = right || inside ? a : a - 4 - lw, e1 = right ? b + 4 + lw : b;
    let k = rows.findIndex((r) => r.end + 6 <= e0);
    if (k < 0 && rows.length < GENE_ROWS) { rows.push({ end: -Infinity, items: [] }); k = rows.length - 1; }
    if (k < 0) { hidden++; continue; }
    rows[k].items.push({ g, t, px0: a, px1: b, lx: right ? b + 4 : inside ? a + 8 : a - 4, right: right || inside, inside, lw, e0, e1 });
    rows[k].end = e1;
  }
  return { rows: rows.map((r) => r.items), hidden };
}

export function layoutTracks(st) {
  const rows = [{ key: "ruler", h: 26 }, { key: "ref", h: 26, label: "Reference" }];
  if (st.hasMask) rows.push({ key: "mask", h: 16, label: "Soft-masked" });
  if (st.ov) rows.push({ key: "leaves", h: 16, label: "Leaves" });
  if (st.genes) {
    const W = Math.max(10, (st.width || 800) - GUTTER - 12);
    if (st.end - st.start > GENE_DENSE) rows.push({ key: "genedens", h: 18, label: "Genes" });
    else {
      const { rows: gr, hidden } = packGenes(st, W);
      if (!gr.length) rows.push({ key: "genes", h: 22, items: [], label: "Genes", empty: true });
      gr.forEach((items, k) => rows.push({ key: "genes", h: 22, items, label: k === 0 ? "Genes" : "", hidden: k === gr.length - 1 ? hidden : 0 }));
      if ((st.end - st.start) * 2 <= W && st.aa) rows.push({ key: "aa", h: 18, label: st.aa.label });
    }
  }
  for (const g of st.shown) {
    const haps = st.haps.get(g.id);
    if (!haps) { rows.push({ key: "wait", h: 18, g, label: g.name }); continue; }
    if (!haps.size) { rows.push({ key: "none", h: 18, g, label: g.name }); continue; }
    for (const [hap, x] of haps) {
      const label = g.name + (haps.size > 1 ? "  h" + hap : "");
      // 5.11.17: a haplotype's edits are drawn when those of the window are at hand; a window too wide
      // to read them as it moves says so; one whose read failed says why
      const key = spanCovers(x, st.start, st.end) ? "hap" : !readSpan(x.entry, st.start, st.end) ? "far" : x.error ? "err" : "wait";
      rows.push({ key, h: 18, g, hap, label, error: x.error || null });
    }
  }
  if (st.shown.length > 1) {
    let k = 0;
    for (const g of st.shown) k += (st.haps.get(g.id) || new Map()).size;
    rows.push({ key: "count", h: 30, label: `Differing (of ${k})` });
  }
  let y = 0;
  for (const r of rows) { r.y = y; y += r.h + (r.key === "ruler" ? 0 : 3); }
  return { rows, height: y + 8 };
}

export function drawTracks(canvas, T, st, lay) {
  const { ctx, w } = fit(canvas, lay.height);
  ctx.clearRect(0, 0, w, lay.height);
  const x0 = GUTTER, W = Math.max(10, w - GUTTER - 12);
  const span = st.end - st.start;
  const bpx = span / W;                        // bases per pixel
  const X = (bp) => x0 + ((bp - st.start) / span) * W;
  const cellW = W / span;
  ctx.textBaseline = "middle";
  for (const r of lay.rows) {
    const yc = r.y + r.h / 2;
    if (r.label) {
      ctx.fillStyle = r.g ? T.ink : T.ink2;
      ctx.font = `${r.g ? 500 : 400} 12px ${T.ui}`;
      let lab = r.label;
      while (ctx.measureText(lab).width > GUTTER - 26 && lab.length > 4) lab = lab.slice(0, -2);
      if (r.g && st.colors.get(r.g.id)) {
        ctx.fillStyle = st.colors.get(r.g.id);
        ctx.fillRect(12, yc - 4, 8, 8);
        ctx.fillStyle = T.ink;
      }
      ctx.fillText(lab, r.g ? 26 : 12, yc);
    }
    ctx.fillStyle = T.rule2;
    if (r.key !== "ruler") ctx.fillRect(x0, r.y + r.h + 1, W, 1);
    if (r.key === "ruler") drawRuler(ctx, T, st, x0, W, r);
    else if (r.key === "ref") drawRef(ctx, T, st, x0, W, r, X, bpx, cellW);
    else if (r.key === "mask") {
      ctx.fillStyle = T.mask;
      for (const [a, b] of st.mask || []) ctx.fillRect(X(a), r.y + 2, Math.max(1, X(b) - X(a)), r.h - 4);
      if (!st.mask && st.ov) drawOvTrack(ctx, T, st, x0, W, r, (i) => st.ov.masked[i] / st.ov.len[i], T.ink3);
    } else if (r.key === "leaves") drawLeaves(ctx, T, st, x0, W, r, X);
    else if (r.key === "genes") drawGenes(ctx, T, st, x0, W, r, X);
    else if (r.key === "genedens") drawGeneDensity(ctx, T, st, x0, W, r);
    else if (r.key === "aa") drawAA(ctx, T, st, x0, W, r, X, cellW);
    else if (r.key === "hap") drawHap(ctx, T, st, x0, W, r, X, bpx, cellW);
    else if (r.key === "wait" || r.key === "none" || r.key === "far" || r.key === "err") {
      ctx.fillStyle = r.key === "err" ? T.bad || T.ink3 : T.ink3;
      ctx.font = `12px ${T.ui}`;
      const text = { wait: "reading its edits here…", none: "no data for this sequence",
        far: "zoom in to read its edits here (or read its whole delta: see below)", err: "could not read its edits here: " + (r.error || "") }[r.key];
      ctx.fillText(text, x0 + 6, yc);
    } else if (r.key === "count") drawCounts(ctx, T, st, x0, W, r, X, bpx);
  }
  // selection
  if (st.pick && st.pick.pos >= st.start && st.pick.pos < st.end) {
    ctx.fillStyle = T.accentSoft;
    ctx.fillRect(X(st.pick.pos), 0, Math.max(2, cellW), lay.height);
  }
  return { x0, W };
}

function drawGenes(ctx, T, st, x0, W, r, X) {
  const yc = r.y + r.h / 2;
  if (r.empty) {
    ctx.fillStyle = T.ink3;
    ctx.font = `12px ${T.ui}`;
    ctx.fillText("no gene in this window", x0 + 6, yc);
    return;
  }
  for (const it of r.items) {
    const { g, t } = it;
    const sel = st.gene === g.id;
    const coding = t && t.coding;
    const col = sel ? T.accent : coding ? T.ink : T.ink3;
    const clip = (v) => Math.max(x0, Math.min(x0 + W, v));
    ctx.fillStyle = col;
    if (t) {
      const a = clip(X(t.start)), b = clip(X(t.end));
      ctx.fillRect(a, yc - 0.5, Math.max(1, b - a), 1);
      // strand chevrons on the line, every 26 px
      if (g.strand !== "." && b - a > 30) {
        ctx.strokeStyle = col;
        ctx.lineWidth = 1;
        ctx.beginPath();
        const d = g.strand === "+" ? 1 : -1;
        for (let x = a + 13; x < b - 6; x += 26) { ctx.moveTo(x - 2 * d, yc - 3); ctx.lineTo(x + 1 * d, yc); ctx.lineTo(x - 2 * d, yc + 3); }
        ctx.stroke();
      }
      for (const [s, e] of t.exons) {
        if (e <= st.start || s >= st.end) continue;
        const xa = clip(X(s)), xb = clip(X(e));
        ctx.fillRect(xa, yc - 3.5, Math.max(1, xb - xa), 7);
        const cs = Math.max(s, t.cdsStart), ce = Math.min(e, t.cdsEnd);
        if (t.coding && ce > cs) {
          const ca = clip(X(cs)), cb = clip(X(ce));
          ctx.fillRect(ca, yc - 6.5, Math.max(1, cb - ca), 13);
        }
      }
    }
    ctx.font = `${sel ? 600 : 500} 11px ${T.ui}`;
    if (it.inside) {
      const tw = ctx.measureText(g.symbol).width;
      ctx.fillStyle = T.panel;
      ctx.fillRect(it.lx - 4, yc - 7, tw + 8, 14);
    }
    ctx.fillStyle = sel ? T.accent : coding ? T.ink2 : T.ink3;
    ctx.textAlign = it.right ? "left" : "right";
    ctx.fillText(g.symbol, it.lx, yc);
    ctx.textAlign = "left";
  }
  if (r.hidden) {
    ctx.fillStyle = T.ink3;
    ctx.font = `11px ${T.ui}`;
    ctx.textAlign = "right";
    ctx.fillText(`+${r.hidden} more: zoom in`, x0 + W, r.y + r.h - 4);
    ctx.textAlign = "left";
  }
}

function drawGeneDensity(ctx, T, st, x0, W, r) {
  const span = st.end - st.start, bins = Math.max(1, Math.floor(W / 3)), n = new Float32Array(bins);
  for (const g of st.genes) {
    if (g.end <= st.start || g.start >= st.end) continue;
    const b0 = Math.max(0, Math.floor(((g.start - st.start) / span) * bins)), b1 = Math.min(bins - 1, Math.floor(((g.end - st.start) / span) * bins));
    for (let b = b0; b <= b1; b++) n[b] += 1;
  }
  const max = Math.max(1, ...n);
  ctx.fillStyle = T.ink3;
  for (let b = 0; b < bins; b++) {
    if (!n[b]) continue;
    const h = Math.max(1.5, (n[b] / max) * (r.h - 4));
    ctx.fillRect(x0 + (b * W) / bins, r.y + r.h - 2 - h, Math.max(1, W / bins - 1), h);
  }
}

/** The residues of one transcript under its codons (st.aa: { t, strand, protein, label }). */
function drawAA(ctx, T, st, x0, W, r, X, cellW) {
  const { t, strand, protein } = st.aa;
  if (!t || !protein) return;
  const ivs = [];
  for (const [s, e] of t.exons) { const a = Math.max(s, t.cdsStart), b = Math.min(e, t.cdsEnd); if (b > a) ivs.push([a, b]); }
  const order = strand === "+" ? ivs : [...ivs].reverse();
  let acc = 0;
  const yc = r.y + r.h / 2;
  ctx.font = `600 ${Math.min(12, Math.max(9, cellW * 1.2))}px ${T.data}`;
  ctx.textAlign = "center";
  for (const [s, e] of order) {
    const a = Math.max(s, st.start), b = Math.min(e, st.end);
    for (let p = a; p < b; p++) {
      const o = (strand === "+" ? acc + (p - s) : acc + (e - 1 - p)) - t.phase;
      if (o < 0) continue;
      const k = Math.floor(o / 3), j = o % 3;
      const aa = protein[k] || "";
      ctx.fillStyle = k % 2 ? T.sunk : T.accentSoft;
      ctx.fillRect(X(p), r.y + 2, Math.max(1, cellW - (j === 2 ? 0.5 : 0)), r.h - 4);
      if (j === 1 && cellW * 3 >= 10 && aa) {
        ctx.fillStyle = aa === "*" ? T.bad : aa === "M" ? T.accent : T.ink;
        ctx.fillText(aa, X(p) + cellW / 2, yc + 0.5);
      }
    }
    acc += e - s;
  }
  ctx.textAlign = "left";
}

/** The gene under a canvas point of a genes row, or null. */
export function geneAt(row, x) {
  if (!row || row.key !== "genes") return null;
  return (row.items || []).find((it) => x >= Math.min(it.e0, it.px0) - 2 && x <= Math.max(it.e1, it.px1) + 2) || null;
}

function drawRuler(ctx, T, st, x0, W, r) {
  const span = st.end - st.start;
  const step = niceStep(span, W, 96);
  ctx.fillStyle = T.ink3;
  ctx.font = `11px ${T.data}`;
  const first = Math.ceil(st.start / step) * step;
  for (let x = first; x < st.end; x += step) {
    const px = x0 + ((x - st.start) / span) * W;
    ctx.fillRect(px, r.y + 16, 1, 8);
    const s = step < 1000 ? (x + 1).toLocaleString() : fmtBp(x, step);
    ctx.fillText(s, px + 3, r.y + 10);
  }
  ctx.fillRect(x0, r.y + 24, W, 1);
}

function drawRef(ctx, T, st, x0, W, r, X, bpx, cellW) {
  const codes = st.seq;
  if (codes && st.seqStart === st.start && codes.length === st.end - st.start) {
    if (cellW >= 1) {
      for (let i = 0; i < codes.length; i++) {
        const c = codes[i];
        ctx.fillStyle = T.nt[c] || T.ntN;
        const x = X(st.start + i);
        ctx.fillRect(x, r.y + 3, Math.max(1, cellW - (cellW > 4 ? 1 : 0)), r.h - 6);
        if (cellW >= 9) {
          ctx.fillStyle = "#fff";
          ctx.font = `600 ${Math.min(13, cellW - 1)}px ${T.data}`;
          ctx.textAlign = "center";
          ctx.fillText(LET[c], x + cellW / 2, r.y + r.h / 2 + 0.5);
          ctx.textAlign = "left";
        }
      }
      return;
    }
    // G+C per pixel column (N columns grey)
    const per = codes.length / W;
    for (let p = 0; p < W; p++) {
      const a = Math.floor(p * per), b = Math.max(a + 1, Math.floor((p + 1) * per));
      let gc = 0, at = 0;
      for (let i = a; i < b; i++) { const c = codes[i]; if (c === 2 || c === 4) gc++; else if (c === 1 || c === 8) at++; }
      if (!gc && !at) { ctx.fillStyle = T.ntN; ctx.globalAlpha = 0.35; ctx.fillRect(x0 + p, r.y + 3, 1, r.h - 6); ctx.globalAlpha = 1; continue; }
      const f = gc / (gc + at);
      const hgt = Math.max(1, f * (r.h - 6));
      ctx.fillStyle = T.ink3;
      ctx.fillRect(x0 + p, r.y + r.h - 3 - hgt, 1, hgt);
    }
    return;
  }
  if (st.ov) drawOvTrack(ctx, T, st, x0, W, r, (i) => (st.ov.len[i] - st.ov.nn[i]) ? st.ov.gc[i] / (st.ov.len[i] - st.ov.nn[i]) : NaN, T.ink3);
}

function drawOvTrack(ctx, T, st, x0, W, r, val, color) {
  const ov = st.ov, span = st.end - st.start;
  const i0 = Model.leafAt(ov, st.start), i1 = Model.leafAt(ov, st.end - 1);
  ctx.fillStyle = color;
  for (let i = i0; i <= i1; i++) {
    const v = val(i);
    const a = x0 + ((Math.max(st.start, ov.starts[i]) - st.start) / span) * W;
    const b = x0 + ((Math.min(st.end, ov.starts[i + 1]) - st.start) / span) * W;
    if (Number.isNaN(v)) { ctx.globalAlpha = 0.3; ctx.fillStyle = T.ntN; ctx.fillRect(a, r.y + 3, Math.max(1, b - a), r.h - 6); ctx.globalAlpha = 1; ctx.fillStyle = color; continue; }
    const hgt = Math.max(1, Math.min(1, v) * (r.h - 6));
    ctx.fillRect(a, r.y + r.h - 3 - hgt, Math.max(1, b - a), hgt);
  }
}

function drawLeaves(ctx, T, st, x0, W, r, X) {
  const ov = st.ov;
  const i0 = Model.leafAt(ov, st.start), i1 = Model.leafAt(ov, st.end - 1);
  if (i1 - i0 > W / 2) {                     // too many to tell apart: a band
    ctx.fillStyle = T.leafA;
    ctx.fillRect(x0, r.y + 3, W, r.h - 6);
    return;
  }
  for (let i = i0; i <= i1; i++) {
    ctx.fillStyle = i % 2 ? T.leafA : T.leafB;
    const a = X(Math.max(st.start, ov.starts[i])), b = X(Math.min(st.end, ov.starts[i + 1]));
    ctx.fillRect(a, r.y + 3, Math.max(1, b - a - 1), r.h - 6);
  }
}

function variantColor(T, e) {
  const c = classify(e);
  if (c === "snv") return T.nt[e.ins[0]] || T.ntN;
  if (c === "ins") return T.ins;
  if (c === "del") return T.del;
  return T.cx;
}

function drawHap(ctx, T, st, x0, W, r, X, bpx, cellW) {
  const { edits } = st.haps.get(r.g.id).get(r.hap);
  const es = editsIn(edits, st.start, st.end);
  const y = r.y + 2, hh = r.h - 4;
  ctx.fillStyle = T.rule2;
  ctx.fillRect(x0, r.y + r.h / 2, W, 1);
  if (bpx > 64 && es.length > W) {           // dense: a count per pixel column
    const cnt = new Uint16Array(Math.ceil(W));
    for (const e of es) { const p = Math.floor(X(e.pos) - x0); if (p >= 0 && p < cnt.length) cnt[p]++; }
    let mx = 1;
    for (const c of cnt) if (c > mx) mx = c;
    ctx.fillStyle = st.colors.get(r.g.id) || T.ink2;
    for (let p = 0; p < cnt.length; p++) if (cnt[p]) {
      const hgt = Math.max(2, (Math.log1p(cnt[p]) / Math.log1p(mx)) * hh);
      ctx.fillRect(x0 + p, y + hh - hgt, 1, hgt);
    }
    return;
  }
  for (const e of es) {
    const c = classify(e);
    const x = X(e.pos);
    if (c === "ins") {
      ctx.fillStyle = T.ins;
      ctx.beginPath();
      ctx.moveTo(x, y + hh);
      ctx.lineTo(x - 4, y);
      ctx.lineTo(x + 4, y);
      ctx.closePath();
      ctx.fill();
      if (cellW >= 9) {
        ctx.font = `10px ${T.data}`;
        ctx.fillText("+" + e.ins.length, x + 6, y + hh / 2);
      }
      continue;
    }
    const wpx = Math.max(c === "snv" ? 2 : 1.5, e.del * cellW);
    ctx.fillStyle = variantColor(T, e);
    if (c === "del") ctx.fillRect(x, y + hh / 2 - 1.5, wpx, 3);
    else ctx.fillRect(x, y, wpx, hh);
    if (c === "snv" && cellW >= 9) {
      ctx.fillStyle = "#fff";
      ctx.font = `600 ${Math.min(12, cellW - 1)}px ${T.data}`;
      ctx.textAlign = "center";
      ctx.fillText(LET[e.ins[0]], x + cellW / 2, y + hh / 2 + 0.5);
      ctx.textAlign = "left";
    }
  }
}

function drawCounts(ctx, T, st, x0, W, r, X, bpx) {
  const cols = Math.ceil(W);
  const cnt = new Uint16Array(cols);
  let total = 0;
  for (const g of st.shown) {
    const haps = st.haps.get(g.id);
    if (!haps) continue;
    for (const x of haps.values()) {
      if (!spanCovers(x, st.start, st.end)) continue;       // 5.11.17: only haplotypes whose edits here are at hand
      const { edits } = x;
      total++;
      const seen = new Set();
      for (const e of editsIn(edits, st.start, st.end)) {
        const p = Math.floor(X(e.pos) - x0);
        if (p >= 0 && p < cols && !seen.has(p)) { cnt[p]++; seen.add(p); }
      }
    }
  }
  if (!total) return;
  ctx.fillStyle = T.accent;
  for (let p = 0; p < cols; p++) if (cnt[p]) {
    const hgt = Math.max(2, (cnt[p] / total) * (r.h - 6));
    ctx.fillRect(x0 + p, r.y + r.h - 3 - hgt, 1, hgt);
  }
}

/** The base position under a canvas x (or null in the gutter). */
export function posAt(st, canvas, clientX) {
  const rect = canvas.getBoundingClientRect();
  const x = clientX - rect.left;
  const W = Math.max(10, rect.width - GUTTER - 12);
  if (x < GUTTER || x > GUTTER + W) return null;
  return Math.floor(st.start + ((x - GUTTER) / W) * (st.end - st.start));
}

export function rowAt(lay, canvas, clientY) {
  const y = clientY - canvas.getBoundingClientRect().top;
  return lay.rows.find((r) => y >= r.y && y < r.y + r.h + 3) || null;
}
