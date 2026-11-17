// gl1-seq Studio: a browser workbench for gl1-seq v3 sequences. No framework, no build step, no
// server: identifiers, deltas, commits and proofs are computed in the page by the JavaScript port of
// the protocol (ports/js, through ./protocol.mjs), so every id it shows equals the one the Python
// reference, the Go and C++ ports and the EVM contracts compute for the same content.
//
// Embedding (e.g. in an explorer page): import { mount } from "./app.mjs"; mount(element).
import * as core from "./protocol.mjs";
import { SAMPLE_DNA, SAMPLE_PROTEIN } from "./sample.mjs";

const TOOL = "gl1-seq-studio/0.1";
const ZERO_AUTHOR = "0x" + "00".repeat(20);
const WINDOW_MAX = 6000;
/** What a certificate does and does not prove, shown wherever one is. */
const INTEGRITY_NOTE = "A certificate proves integrity: that this sequence is exactly the stated piece table of the input sequences, " +
  "and that its tree is canonical. It does not prove that an edit is biologically right, or that a lifted interval is homologous.";

// ------------------------------------------------------------------ small helpers
const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const fmt = (n) => Number(n).toLocaleString("en-US");
const short = (id) => (id ? id.slice(0, 10) + "…" + id.slice(-4) : "—");
const nowSec = () => Math.floor(Date.now() / 1000);
const when = (t) => new Date(t * 1000).toISOString().replace("T", " ").slice(0, 16) + " UTC";
const b64 = {
  enc(u8) { let s = ""; for (let i = 0; i < u8.length; i += 0x8000) s += String.fromCharCode.apply(null, u8.subarray(i, i + 0x8000)); return btoa(s); },
  dec(s) { const bin = atob(s); const u8 = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) u8[i] = bin.charCodeAt(i); return u8; },
};

// ------------------------------------------------------------------ repository (kept in this browser)
// seqs: sequence id -> {profile, codes, mask}; commits: commit id -> commit; lines: one per sequence
// lineage (its branches, the branch shown). A commit's tree is the sequence id, or the view id
// (sequence + leaf-aligned soft-mask layer) when part of it is masked, as in the Python repository.
const repo = { seqs: new Map(), commits: new Map(), lines: [] };
const trees = new Map();          // sequence id -> core tree (memoized; ids are content, never stale)
const ui = {
  line: null, commit: null, tab: "view", start: 0, len: 1200, pattern: "", strands: true, hits: [],
  edits: [{ pos: "", del: "1", ins: "" }], msg: "", author: "", extra: "", preview: null,
  cmpA: null, cmpB: null, liftFrom: "", liftTo: "", proofFrom: "1", proofTo: "100", proofOut: null, verifyIn: "",
  verifyOut: null, verifyFile: "", verifyBytes: null, liftIn: { from: "1", to: "100", input: 0, loose: false }, liftOut: null,
  originIn: { from: "1", to: "100" }, originOut: null, storage: "starting",
  chainNames: null, chainError: "",       // chain file names (one per input, then the output) and the port's verdict on them
};
let shown = null;                 // what an open dialog offers to save: { name, json, binary }
let root = null;

function treeOf(sid) {
  let t = trees.get(sid);
  if (!t) {
    const s = repo.seqs.get(sid);
    t = core.build(s.codes, s.profile);
    trees.set(sid, t);
  }
  return t;
}

function addSequence(codes, profile, mask) {
  const t = core.build(codes, profile);
  trees.set(t.id, t);
  if (!repo.seqs.has(t.id)) repo.seqs.set(t.id, { profile, codes, mask: mask || [] });
  return t.id;
}

function treeIdOf(sid) {
  // the commit tree: the sequence itself, or a view with its soft-mask layer
  const s = repo.seqs.get(sid);
  if (!s.mask.length) return sid;
  const layer = core.maskLayer(treeOf(sid), s.mask);
  return layer ? core.viewId(sid, layer.id) : sid;
}

function makeCommit({ sid, parents, message, author, meta }) {
  const m = Object.assign({}, meta || {}, { message, tool: TOOL });
  const time = nowSec();
  const tree = treeIdOf(sid);
  const id = core.commitId({ tree, parents, author: author || ZERO_AUTHOR, time, meta: m });
  repo.commits.set(id, { id, tree, seq: sid, parents, author: author || ZERO_AUTHOR, time, message, meta: m });
  return id;
}

function line() { return repo.lines.find((l) => l.key === ui.line) || null; }
function headOf(l, branch) { return l.branches[branch || l.branch]; }
function commit(id) { return repo.commits.get(id) || null; }

function ancestors(id) {
  const seen = new Map([[id, 0]]);
  let frontier = [id];
  while (frontier.length) {
    const next = [];
    for (const c of frontier) for (const p of commit(c)?.parents || []) if (!seen.has(p)) { seen.set(p, seen.get(c) + 1); next.push(p); }
    frontier = next;
  }
  return seen;
}

function firstParentPath(from, to) {
  // commits after `from` up to `to` along first parents, oldest first; null if from is not an ancestor
  const out = [];
  let c = to;
  while (c && c !== from) { out.push(c); c = commit(c)?.parents[0]; }
  return c === from ? out.reverse() : null;
}

function generations(ids) {
  // generation number: 0 for a root, else 1 + the largest generation of the parents (iterative)
  const gen = new Map();
  for (const start of ids) {
    const stack = [start];
    while (stack.length) {
      const id = stack[stack.length - 1];
      if (gen.has(id)) { stack.pop(); continue; }
      const ps = (commit(id)?.parents || []).filter((p) => commit(p));
      const todo = ps.filter((p) => !gen.has(p));
      if (todo.length) { stack.push(...todo); continue; }
      gen.set(id, ps.length ? 1 + Math.max(...ps.map((p) => gen.get(p))) : 0);
      stack.pop();
    }
  }
  return gen;
}

function lineCommits(l) {
  // newest first; commits made within the same second keep parent-after-child order
  const seen = new Set(), out = [];
  for (const head of Object.values(l.branches)) for (const id of ancestors(head).keys()) if (!seen.has(id)) { seen.add(id); out.push(commit(id)); }
  const cs = out.filter(Boolean), gen = generations(cs.map((c) => c.id));
  return cs.sort((a, b) => b.time - a.time || gen.get(b.id) - gen.get(a.id) || (a.id < b.id ? -1 : 1));
}

// ------------------------------------------------------------------ persistence
const store = {
  db: null,
  async open() {
    try {
      if (typeof indexedDB === "undefined") return false;
      const opening = new Promise((res, rej) => {
        const r = indexedDB.open("gl1seq-studio", 1);
        r.onupgradeneeded = () => r.result.createObjectStore("kv");
        r.onsuccess = () => res(r.result);
        r.onerror = () => rej(r.error);
        r.onblocked = () => rej(new Error("blocked"));
      });
      const timeout = new Promise((_, rej) => setTimeout(() => rej(new Error("timeout")), 2000));
      this.db = await Promise.race([opening, timeout]);
      return true;
    } catch (e) { this.db = null; return false; }
  },
  async get(k) {
    if (!this.db) return null;
    try {
      return await new Promise((res, rej) => {
        const q = this.db.transaction("kv").objectStore("kv").get(k);
        q.onsuccess = () => res(q.result ?? null);
        q.onerror = () => rej(q.error);
      });
    } catch (e) { return null; }
  },
  async put(k, v) {
    if (!this.db) return false;
    try {
      await new Promise((res, rej) => {
        const tx = this.db.transaction("kv", "readwrite");
        tx.objectStore("kv").put(v, k);
        tx.oncomplete = () => res();
        tx.onerror = () => rej(tx.error);
      });
      return true;
    } catch (e) { return false; }
  },
};

function snapshot() {
  return {
    format: "gl1seq-studio/1",
    seqs: [...repo.seqs].map(([id, s]) => ({ id, profile: s.profile, codes: b64.enc(s.codes), mask: s.mask })),
    commits: [...repo.commits.values()].map(({ id, tree, seq, parents, author, time, message, meta, delta }) => ({ id, tree, seq, parents, author, time, message, meta, delta })),
    lines: repo.lines,
    ui: { line: ui.line, commit: ui.commit },
  };
}

function restore(snap) {
  // every id is recomputed from content: a backup that was altered is refused
  if (!snap || snap.format !== "gl1seq-studio/1") throw new Error("not a gl1-seq Studio backup");
  const seqs = new Map(), commits = new Map();
  for (const s of snap.seqs) {
    const codes = b64.dec(s.codes);
    const t = core.build(codes, s.profile);
    if (t.id !== s.id) throw new Error(`sequence ${short(s.id)} does not match its content`);
    trees.set(t.id, t);
    seqs.set(s.id, { profile: s.profile, codes, mask: s.mask || [] });
  }
  const prev = repo.seqs;
  repo.seqs = seqs;
  try {
    for (const c of snap.commits) {
      if (!seqs.has(c.seq)) throw new Error(`commit ${short(c.id)} names an unknown sequence`);
      if (treeIdOf(c.seq) !== c.tree) throw new Error(`commit ${short(c.id)}: its tree does not match its sequence`);
      const id = core.commitId({ tree: c.tree, parents: c.parents, author: c.author, time: c.time, meta: c.meta });
      if (id !== c.id) throw new Error(`commit ${short(c.id)} does not match its contents`);
      const es = c.meta && c.meta.edit_script;
      if (es) {
        // the recorded script must have the recorded id and turn the base into this commit's sequence
        const base = seqs.get(es.base);
        if (!base || !c.delta) throw new Error(`commit ${short(c.id)} lacks its edit script`);
        const eds = core.decodeDelta(c.delta, base.profile, (id) => seqs.get(id)?.codes);
        if (core.delta(eds, base.profile, (x) => core.build(x, base.profile).id).id !== es.delta) throw new Error(`commit ${short(c.id)}: its edit script does not match its id`);
        if (core.build(core.apply(base.codes, eds), base.profile).id !== c.seq) throw new Error(`commit ${short(c.id)}: its edit script does not give its sequence`);
      }
      // what the page shows comes from what the id covers: the message is the one in the metadata
      commits.set(c.id, { id: c.id, tree: c.tree, seq: c.seq, parents: c.parents, author: c.author, time: c.time,
        meta: c.meta, message: String(c.meta?.message ?? ""), delta: c.delta });
    }
  } catch (e) { repo.seqs = prev; throw e; }
  // sequences and their branches: every head must be a commit of this backup
  const lines = [];
  try {
    for (const l of Array.isArray(snap.lines) ? snap.lines : []) {
      if (!l || typeof l.key !== "string" || !/^[A-Za-z0-9_-]{1,40}$/.test(l.key) || lines.some((x) => x.key === l.key)) throw new Error("a sequence entry has a missing or repeated key");
      const branches = {};
      for (const [b, id] of Object.entries(l.branches || {})) {
        if (!commits.has(id)) throw new Error(`branch ${String(b).slice(0, 40)} points to a commit that is not in the backup`);
        branches[String(b)] = id;
      }
      const names = Object.keys(branches);
      if (!names.length) throw new Error(`sequence ${String(l.name).slice(0, 40)} has no branches`);
      const branch = names.includes(l.branch) ? l.branch : names[0];
      lines.push({ key: l.key, name: String(l.name ?? "sequence"), profile: seqs.get(commits.get(branches[branch]).seq).profile, branches, branch });
    }
  } catch (e) { repo.seqs = prev; throw e; }
  repo.commits = commits;
  repo.lines = lines;
  ui.line = lines.some((l) => l.key === snap.ui?.line) ? snap.ui.line : lines[0]?.key || null;
  ui.commit = null;                 // open the head of the shown branch
}

let saveTimer = null;
function save() {
  clearTimeout(saveTimer);
  saveTimer = setTimeout(async () => {
    const ok = await store.put("repo", snapshot());
    ui.storage = ok ? "saved" : "memory";
    const n = root?.querySelector("#storage-note");
    if (n) n.textContent = storageNote();
  }, 300);
}
const storageNote = () => ui.storage === "memory"
  ? "This browser blocks storage here, so work lasts until the page closes. Use Backup to keep it."
  : "Kept in this browser only (IndexedDB). Use Backup to move or keep it.";

// ------------------------------------------------------------------ actions
function importRecords(records, profileName) {
  const made = [];
  for (const r of records) {
    const prof = profileName === "auto" ? core.guessProfile(r.text) : core.profileOf(profileName).id;
    const { codes, mask } = core.normalize(r.text, prof);
    const sid = addSequence(codes, prof, mask);
    const key = "l" + Math.random().toString(36).slice(2, 10);
    const cid = makeCommit({ sid, parents: [], message: `Import ${r.name}`, meta: { source: r.source || "import" } });
    repo.lines.push({ key, name: r.name, profile: prof, branches: { main: cid }, branch: "main" });
    made.push(key);
  }
  if (made.length) { ui.line = made[0]; ui.commit = null; ui.start = 0; ui.hits = []; }
  save();
  return made.length;
}

function seedExamples() {
  importRecords([{ name: SAMPLE_DNA.name, text: SAMPLE_DNA.text, source: "example: GRCh38 chr21 (nf-core/test-datasets)" }], "dna");
  const l = line();
  // two example edits on main, and a branch forked from the import with an insertion
  const base = headOf(l, "main");
  const was = core.render(repo.seqs.get(commit(base).seq).codes, l.profile, 5000, 5001, []);
  commitEdits(l, "main", [{ pos: 5000, del: 1, ins: was === "T" ? "C" : "T" }], `Example: substitute base 5,001 (${was} to ${was === "T" ? "C" : "T"})`);
  l.branches["example-fork"] = base;
  commitEdits(l, "example-fork", [{ pos: 8000, del: 0, ins: "GATTACA" }], "Example: insert 7 bases at 8,001");
  l.branch = "main";
  importRecords([{ name: SAMPLE_PROTEIN.name, text: SAMPLE_PROTEIN.text, source: "example: UniProt P01308" }], "protein");
  ui.line = repo.lines[0].key;
  ui.commit = null;
  save();
}

function parseEdits(rows, s) {
  const out = [];
  for (const r of rows) {
    if (String(r.pos).trim() === "" && !String(r.ins).trim() && !Number(r.del)) continue;
    const pos = Number(r.pos) - 1, del = Number(r.del || 0);
    if (!Number.isInteger(pos) || pos < 0 || pos > s.codes.length) throw new Error(`position ${r.pos} is outside 1..${fmt(s.codes.length + 1)}`);
    if (!Number.isInteger(del) || del < 0 || pos + del > s.codes.length) throw new Error(`deleting ${r.del} at ${r.pos} runs past the end`);
    const ins = String(r.ins || "").trim() ? core.normalize(String(r.ins), s.profile).codes : new Uint8Array(0);
    out.push({ pos, del, ins });
  }
  return out;
}

function applyEdits(sid, edits) {
  const s = repo.seqs.get(sid);
  const eds = core.canonicalize(edits, s.codes.length);
  const codes = core.apply(s.codes, eds);
  const mask = s.mask.length ? core.liftRuns(s.mask, eds) : [];
  return { eds, codes, mask };
}

function commitEdits(l, branch, editsIn, message, author, extra) {
  const head = headOf(l, branch);
  const sid = commit(head).seq;
  const edits = editsIn.map((e) => ({ pos: e.pos, del: e.del, ins: e.ins instanceof Uint8Array ? e.ins : core.normalize(e.ins, l.profile).codes }));
  const { eds, codes, mask } = applyEdits(sid, edits);
  if (!eds.length) return null;
  const nsid = addSequence(codes, l.profile, mask);
  if (nsid === sid) return null;
  const d = core.delta(eds, l.profile, (c) => addSequence(c, l.profile, []));
  const meta = Object.assign({}, extra || {}, { edit_script: { member: null, base: sid, delta: d.id } });
  const cid = makeCommit({ sid: nsid, parents: [head], message, author, meta });
  repo.commits.get(cid).delta = d.hex;          // the delta's records, so the script is kept as made
  l.branches[branch] = cid;
  return cid;
}

function fork(l, from, name) {
  const n = String(name || "").trim();
  if (!/^[A-Za-z0-9._/-]{1,64}$/.test(n)) throw new Error("branch names use letters, digits and . _ / - (at most 64)");
  if (l.branches[n]) throw new Error(`branch ${n} already exists`);
  l.branches[n] = from;
  l.branch = n;
  save();
}

// ------------------------------------------------------------------ the open version
function current() {
  const l = line();
  if (!l) return null;
  const cid = ui.commit && commit(ui.commit) ? ui.commit : headOf(l);
  const c = commit(cid);
  const s = repo.seqs.get(c.seq);
  return { l, c, cid, sid: c.seq, s, t: treeOf(c.seq), detached: cid !== headOf(l) };
}

// ------------------------------------------------------------------ rendering
function render() {
  if (!root) return;
  const cur = current();
  root.innerHTML = `
    <header class="top">
      <div class="brand"><span class="mark" aria-hidden="true"><i></i><i></i><i></i></span>
        <h1>gl1-seq Studio</h1><p>Verifiable, versioned sequences, computed in your browser</p></div>
      <div class="actions">
        <button class="btn primary" data-act="import">Import FASTA</button>
        <button class="btn" data-act="backup">Backup</button>
        <button class="btn" data-act="restore">Restore</button>
      </div>
    </header>
    <div class="shell">
      <aside class="rail">${renderRail(cur)}</aside>
      <main>${cur ? renderIdentity(cur) + renderTabs() + `<section class="panel" id="panel">${renderPanel(cur)}</section>` : renderEmpty()}</main>
    </div>
    <dialog id="dlg"></dialog>`;
  if (cur) drawStrip(cur);
  // the first layout tells how many symbols fit on a line of the viewer
  if (cur && ui.tab === "view" && !render.again && seqColumns(ui.colsWidth || 6) !== ui.cols) {
    render.again = true;
    try { render(); } finally { render.again = false; }
  }
}

function renderEmpty() {
  return `<div class="card"><h2>No sequences yet</h2><p class="muted">Import a FASTA file or paste a sequence to compute its gl1-seq identifier, version it and prove ranges of it.</p>
    <div class="row"><button class="btn primary" data-act="import">Import FASTA</button><button class="btn" data-act="examples">Load the examples</button></div></div>`;
}

function renderRail(cur) {
  const lines = repo.lines.map((l) => {
    const c = commit(headOf(l));
    const n = c ? repo.seqs.get(c.seq).codes.length : 0;
    return `<li><button data-act="line" data-key="${esc(l.key)}" aria-current="${l.key === ui.line}">
      <span class="name">${esc(l.name)}</span>
      <span class="meta"><span class="chip">${core.profileOf(l.profile).name}</span><span class="tnum">${fmt(n)} ${core.profileOf(l.profile).name === "protein" ? "aa" : core.profileOf(l.profile).name === "text" ? "bytes" : "bp"}</span><span>${Object.keys(l.branches).length} branch${Object.keys(l.branches).length > 1 ? "es" : ""}</span></span>
    </button></li>`;
  }).join("");
  let branches = "";
  if (cur) {
    branches = `<section><h2>Branches <button class="btn small" data-act="fork">Fork</button></h2><ul class="list">${Object.entries(cur.l.branches).map(([b, id]) =>
      `<li><button data-act="branch" data-name="${esc(b)}" aria-current="${b === cur.l.branch && !cur.detached}">
        <span class="name">${esc(b)}</span><span class="meta mono">${short(id)}</span></button></li>`).join("")}</ul></section>`;
  }
  return `<section><h2>Sequences</h2><ul class="list">${lines || '<li class="muted small">None yet</li>'}</ul></section>${branches}
    <p class="note" id="storage-note">${storageNote()}</p>`;
}

const aliasMemo = new Map();
function aliasesOf(sid, s) {
  if (!aliasMemo.has(sid)) aliasMemo.set(sid, core.aliases(s.codes, s.profile));
  return aliasMemo.get(sid);
}

function renderIdentity(cur) {
  const { l, c, s, t, sid } = cur;
  const al = aliasesOf(sid, s);
  const masked = s.mask.reduce((a, [, n]) => a + n, 0);
  const unit = core.profileOf(s.profile).name === "protein" ? "residues" : core.profileOf(s.profile).name === "text" ? "bytes" : "bases";
  return `<section class="card">
    <div class="idhead"><h2>${esc(l.name)}</h2>
      <span class="sub">${cur.detached ? `commit <span class="mono">${short(cur.cid)}</span> (not a branch head)` : `on <b>${esc(l.branch)}</b>`} · ${esc(c.message)}</span></div>
    <dl class="ids">
      <dt>gl1-seq id</dt><dd><span>${sid}</span><button class="linkish small" data-copy="${sid}">copy</button></dd>
      ${c.tree !== sid ? `<dt>view id</dt><dd><span>${c.tree}</span><button class="linkish small" data-copy="${c.tree}">copy</button><span class="chip">sequence + soft mask</span></dd>` : ""}
      <dt>commit</dt><dd><span>${cur.cid}</span><button class="linkish small" data-copy="${cur.cid}">copy</button></dd>
      <dt>GA4GH refget</dt><dd>${al.refget ? `<span>${al.refget}</span><button class="linkish small" data-copy="${al.refget}">copy</button>` : '<span class="muted">not defined (a symbol has no letter A-Z)</span>'}</dd>
      <dt>MD5</dt><dd>${al.md5 ? `<span>${al.md5}</span>` : '<span class="muted">—</span>'}</dd>
    </dl>
    <div class="stats">
      <div class="stat"><b>${fmt(t.n)}</b><span>${unit}</span></div>
      <div class="stat"><b>${fmt(t.leaves)}</b><span>leaves</span></div>
      <div class="stat"><b>${t.depth}</b><span>tree depth</span></div>
      <div class="stat"><b>${fmt(t.objects)}</b><span>objects</span></div>
      <div class="stat"><b>${(t.bytes * 8 / Math.max(1, t.n)).toFixed(2)}</b><span>bits per symbol stored</span></div>
      <div class="stat"><b>${fmt(masked)}</b><span>soft-masked</span></div>
    </div>
    <div class="strip-wrap"><div class="label"><span>Leaves (content-defined cuts)</span><span id="strip-legend" class="muted"></span></div>
      <canvas class="strip" id="strip" aria-label="Leaf map of the sequence; click to view that region"></canvas></div>
  </section>`;
}

function renderTabs() {
  const tabs = [["view", "View"], ["edit", "Edit"], ["history", "History"], ["compare", "Compare"], ["proofs", "Proofs"]];
  return `<nav class="tabs" role="tablist">${tabs.map(([k, n]) => `<button role="tab" data-act="tab" data-tab="${k}" aria-selected="${ui.tab === k}">${n}</button>`).join("")}</nav>`;
}

function renderPanel(cur) {
  if (ui.tab === "edit") return renderEdit(cur);
  if (ui.tab === "history") return renderHistory(cur);
  if (ui.tab === "compare") return renderCompare(cur);
  if (ui.tab === "proofs") return renderProofs(cur);
  return renderView(cur);
}

// --- view
function renderView(cur) {
  const n = cur.s.codes.length;
  ui.len = Math.max(1, Math.min(WINDOW_MAX, ui.len));
  ui.start = Math.max(0, Math.min(ui.start, Math.max(0, n - 1)));
  const end = Math.min(n, ui.start + ui.len);
  const hitsIn = ui.hits.filter((x) => x.pos < end && x.pos + x.len > ui.start);
  return `<div class="row">
      <label class="field"><span>From position</span><input id="v-from" type="number" min="1" max="${n}" value="${ui.start + 1}"></label>
      <label class="field"><span>Length</span><input id="v-len" type="number" min="1" max="${WINDOW_MAX}" value="${ui.len}"></label>
      <button class="btn" data-act="go">Show</button>
      <button class="btn" data-act="prev" ${ui.start <= 0 ? "disabled" : ""}>◀ Previous</button>
      <button class="btn" data-act="next" ${end >= n ? "disabled" : ""}>Next ▶</button>
      <span class="muted small tnum">${fmt(ui.start + 1)}–${fmt(end)} of ${fmt(n)}</span>
    </div>
    <div class="row">
      <label class="field" style="flex:1 1 220px"><span>Find a motif (IUPAC codes allowed: R, Y, N …)</span><input id="v-pat" type="text" value="${esc(ui.pattern)}" placeholder="GAATTC"></label>
      ${core.profileOf(cur.s.profile).family === "nuc" ? `<label class="check"><input id="v-strands" type="checkbox" ${ui.strands ? "checked" : ""}> both strands</label>` : ""}
      <button class="btn" data-act="find">Find</button>
    </div>
    ${ui.hits.length ? `<div><div class="label">${fmt(ui.hits.length)}${ui.hits.length >= 1000 ? "+" : ""} hits · click to show</div><div class="hits">${ui.hits.slice(0, 300).map((x) =>
      `<button class="btn small tnum" data-act="jump" data-pos="${x.pos}">${fmt(x.pos + 1)} ${x.strand}</button>`).join("")}</div></div>` : ui.pattern ? '<p class="muted small">No hits.</p>' : ""}
    <div class="viewer">${renderSeq(cur, ui.start, end, hitsIn)}</div>`;
}

let monoCh = 0;
function seqColumns(width) {
  // symbols per line: the whole groups of ten (one to six) that fit the viewer at its present width
  const main = root.querySelector("main");
  if (!main || !main.clientWidth) return 60;
  if (!monoCh) {
    const probe = document.createElement("pre");
    probe.className = "seq";
    probe.style.cssText = "position:absolute;visibility:hidden;min-width:0";
    probe.textContent = "0".repeat(100);
    main.appendChild(probe);
    monoCh = probe.getBoundingClientRect().width / 100 || 8;
    probe.remove();
  }
  const avail = main.clientWidth - 2 * 12 - 2 - 14 - width * monoCh;   // viewer padding, border, position column
  return Math.max(1, Math.min(6, Math.floor((avail + monoCh) / (11 * monoCh)))) * 10;
}

function renderSeq(cur, start, end, hits) {
  const prof = core.profileOf(cur.s.profile);
  const text = core.render(cur.s.codes, cur.s.profile, start, end, cur.s.mask);
  const width = fmt(end).length;
  const mark = new Uint8Array(end - start);
  for (const x of hits) for (let i = Math.max(start, x.pos); i < Math.min(end, x.pos + x.len); i++) mark[i - start] = 1;
  const cls = (ch) => {
    if (prof.family !== "nuc") return "";
    const u = ch.toUpperCase();
    const k = u === "A" || u === "C" || u === "G" || u === "T" || u === "U" ? "b-" + u : "b-x";
    return ch !== u ? k + " m" : k;
  };
  const lines = [], per = seqColumns(width);
  ui.cols = per; ui.colsWidth = width;
  for (let r = start; r < end; r += per) {
    let row = `<span class="pos" style="width:${width}ch">${fmt(r + 1)}</span>`;
    let run = "", runCls = null;
    const flush = () => { if (run) row += runCls ? `<span class="${runCls}">${esc(run)}</span>` : esc(run); run = ""; };
    for (let i = r; i < Math.min(end, r + per); i++) {
      if (i > r && (i - r) % 10 === 0) { flush(); row += " "; }
      const ch = text[i - start];
      const k = (cls(ch) + (mark[i - start] ? " hit" : "")).trim();
      if (k !== runCls) { flush(); runCls = k; }
      run += ch;
    }
    flush();
    lines.push(row);
  }
  return `<pre class="seq">${lines.join("\n")}</pre>`;
}

// --- edit
function renderEdit(cur) {
  const p = ui.preview;
  const rows = ui.edits.map((e, i) => `<div class="row" data-row="${i}">
      <label class="field"><span>At position</span><input type="number" min="1" data-k="pos" value="${esc(e.pos)}"></label>
      <label class="field"><span>Delete</span><input type="number" min="0" data-k="del" value="${esc(e.del)}"></label>
      <label class="field" style="flex:1 1 200px"><span>Insert</span><input type="text" data-k="ins" value="${esc(e.ins)}" placeholder="letters, e.g. T"></label>
      <button class="btn small" data-act="rm-edit" data-i="${i}" ${ui.edits.length < 2 ? "disabled" : ""}>Remove</button></div>`).join("");
  let prev = '<p class="muted small">Describe one or more edits; the new version and its identifier appear here before you commit.</p>';
  if (p && p.error) prev = `<p class="msgline bad">${esc(p.error)}</p>`;
  else if (p) prev = `<div class="card"><div class="label">Preview</div>
      <dl class="ids"><dt>new gl1-seq id</dt><dd>${p.sid}</dd><dt>length</dt><dd>${fmt(p.n0)} → ${fmt(p.n)}</dd>
      <dt>edit script</dt><dd>${p.eds.map((e) => `${fmt(e.pos + 1)}: −${e.del} +${e.ins.length}`).join(" · ") || "no change"}</dd>
      <dt>delta</dt><dd>${p.delta.records} record${p.delta.records === 1 ? "" : "s"}, ${fmt(p.delta.bytes)} bytes, id ${short(p.delta.id)}</dd>
      <dt>leaves rewritten</dt><dd>${fmt(p.newLeaves)} of ${fmt(p.leaves)} (the rest are shared with the old version)</dd></dl>
      ${p.sid !== cur.sid ? `<div class="row" style="margin-top:10px"><button class="btn small" data-act="certify-preview">Certify this change</button>
        <span class="muted small">a proof, checkable from the two ids alone, that the new version is this one with these edits</span></div>` : ""}</div>`;
  const disabled = !p || p.error || p.sid === cur.sid;
  return `<p class="muted small">Positions count from 1. An edit deletes that many symbols at the position and inserts the given letters there; several edits must not overlap.</p>
    ${rows}
    <div class="row"><button class="btn small" data-act="add-edit">Add another edit</button><button class="btn small" data-act="preview">Preview</button></div>
    ${prev}
    <div class="card"><div class="label">Commit to ${cur.detached ? "a new branch (this version is not a branch head)" : esc(cur.l.branch)}</div>
      <div class="row">
        <label class="field" style="flex:2 1 260px"><span>Message</span><input id="e-msg" type="text" value="${esc(ui.msg)}" placeholder="What changed and why"></label>
        <label class="field" style="flex:1 1 200px"><span>Author address (optional)</span><input id="e-author" type="text" value="${esc(ui.author)}" placeholder="0x… (20 bytes)"></label>
      </div>
      <label class="field"><span>Provenance, one key=value per line (optional; hashed into the commit id)</span>
        <textarea id="e-extra" rows="2" placeholder="evidence=PMID:12345678">${esc(ui.extra)}</textarea></label>
      <div class="row"><button class="btn primary" data-act="commit" ${disabled ? "disabled" : ""}>Commit</button>
        <span class="muted small">The commit binds the edit script as made, so blame never has to guess it.</span></div>
    </div>`;
}

function computePreview(cur) {
  try {
    const edits = parseEdits(ui.edits, cur.s);
    if (!edits.length) return null;
    const { eds, codes } = applyEdits(cur.sid, edits);
    const t = core.build(codes, cur.s.profile);
    const old = new Set(cur.t.leafHashes);
    const fresh = new Set();
    t.leafHashes.forEach((h, i) => { if (!old.has(h)) fresh.add(i); });
    const d = core.delta(eds, cur.s.profile, (c) => core.build(c, cur.s.profile).id);
    return { eds, sid: t.id, n0: cur.s.codes.length, n: codes.length, delta: { id: d.id, records: d.records.length, bytes: d.bytes },
             leaves: t.leaves, newLeaves: fresh.size, freshIdx: fresh, tree: t };
  } catch (e) { return { error: e.message }; }
}

function parseExtra(text) {
  const out = {};
  for (const ln of String(text || "").split("\n")) {
    const s = ln.trim();
    if (!s) continue;
    const i = s.indexOf("=");
    if (i < 1) throw new Error(`provenance line "${s}" needs key=value`);
    const k = s.slice(0, i).trim(), v = s.slice(i + 1).trim();
    // keys are ASCII and distinct (SPEC §10.1); values may be text in any language
    if (!/^[!-~]+$/.test(k)) throw new Error(`provenance key "${k}" must be ASCII letters, digits or punctuation`);
    if (["message", "tool", "edit_script"].includes(k)) throw new Error(`"${k}" is set by the studio`);
    if (k in out) throw new Error(`provenance key "${k}" is given twice`);
    out[k] = v;
  }
  return out;
}

// --- history
function renderHistory(cur) {
  const l = cur.l;
  const heads = {};
  for (const [b, id] of Object.entries(l.branches)) (heads[id] = heads[id] || []).push(b);
  const items = lineCommits(l).map((c) => {
    const es = c.meta?.edit_script ? "edit" : "import";
    return `<div class="commit ${heads[c.id] ? "head" : ""}">
      <span class="dot" aria-hidden="true"></span>
      <div><div class="msg">${esc(c.message)} ${(heads[c.id] || []).map((b) => `<span class="chip accent">${esc(b)}</span>`).join(" ")}</div>
        <div class="info"><span class="mono">${short(c.id)}</span><span>${when(c.time)}</span><span>${es}</span>
          <span>sequence <span class="mono">${short(c.seq)}</span></span>${c.author !== ZERO_AUTHOR ? `<span>author <span class="mono">${short(c.author)}</span></span>` : ""}
          ${Object.keys(c.meta || {}).filter((k) => !["message", "tool", "edit_script", "source"].includes(k)).map((k) => `<span>${esc(k)}: ${esc(c.meta[k])}</span>`).join("")}</div></div>
      <div class="acts"><button class="btn small" data-act="open" data-id="${c.id}">Open</button>
        <button class="btn small" data-act="fork-at" data-id="${c.id}">Fork here</button>
        <button class="btn small" data-act="cmp-a" data-id="${c.id}">Compare</button>
        ${scriptOf(c) ? `<button class="btn small" data-act="certify" data-id="${c.id}" title="A splice certificate of this commit's edits, checkable against the two sequence ids alone">Certify this change</button>` : ""}</div>
    </div>`;
  }).join("");
  return `<p class="muted small">Every commit names its sequence, its parents, its author, its time and its provenance by hash. Reopen any version, or fork a branch from it. Certify an edit to prove it to someone who holds only the identifiers.</p>
    <div class="row"><button class="btn" data-act="export-history">Export verifiable history</button>
      <span class="muted small">of ${cur.detached ? `commit ${short(cur.cid)}` : `<b>${esc(l.branch)}</b>`}: its commits and a certificate for every change (SPEC §10.4), checkable without the sequences</span></div>
    <div class="commits">${items}</div>`;
}

// --- compare
function renderCompare(cur) {
  const cs = lineCommits(cur.l);
  const opt = (sel) => cs.map((c) => `<option value="${c.id}" ${c.id === sel ? "selected" : ""}>${esc(short(c.id))} · ${esc(c.message.slice(0, 50))}</option>`).join("");
  if (!(ui.cmpA && commit(ui.cmpA))) {
    // default A: the first commit of the open version's first-parent line (usually its import);
    // when that is the open version itself, the newest other commit of the sequence
    let root = cur.cid;
    while (commit(root)?.parents[0] && commit(commit(root).parents[0])) root = commit(root).parents[0];
    ui.cmpA = root !== cur.cid ? root : (cs.find((c) => c.id !== cur.cid) || cs[0])?.id;
  }
  ui.cmpB = ui.cmpB && commit(ui.cmpB) ? ui.cmpB : cur.cid;
  const A = commit(ui.cmpA), B = commit(ui.cmpB);
  let body = "";
  if (A && B) {
    const aa = ancestors(A.id), ab = ancestors(B.id);
    let base = null;
    for (const [id] of [...ab].sort((x, y) => x[1] - y[1])) if (aa.has(id)) { base = id; break; }
    const pa = base ? firstParentPath(base, A.id) : null, pb = base ? firstParentPath(base, B.id) : null;
    const describe = (path) => (path || []).map((id) => {
      const c = commit(id), es = scriptOf(c);
      return `<tr><td class="mono">${short(id)}</td><td>${esc(c.message)}</td><td class="tnum">${es ? es.map((e) => `${fmt(e.pos + 1)}: −${e.del} +${e.ins.length}`).join(" · ") : "—"}</td>
        <td>${es ? `<button class="btn small" data-act="certify" data-id="${id}" title="Certify this change: a splice certificate of the commit's edits">Certify</button>` : ""}</td></tr>`;
    }).join("");
    const rel = A.id === B.id ? "the same commit" : base === A.id ? "A is an ancestor of B" : base === B.id ? "B is an ancestor of A" : base ? `they diverged from ${short(base)}` : "no common history";
    body = `<p class="msgline">${rel}. Sequences: A ${short(A.seq)} (${fmt(repo.seqs.get(A.seq).codes.length)}), B ${short(B.seq)} (${fmt(repo.seqs.get(B.seq).codes.length)})${A.seq === B.seq ? " — identical content" : ""}.</p>
      <div class="grid2">
        <div><div class="label">From the common ancestor to A</div><div class="table-wrap"><table><tr><th>Commit</th><th>Message</th><th>Edits (position: −deleted +inserted)</th><th></th></tr>${describe(pa) || '<tr><td colspan="4" class="muted">none</td></tr>'}</table></div></div>
        <div><div class="label">From the common ancestor to B</div><div class="table-wrap"><table><tr><th>Commit</th><th>Message</th><th>Edits (position: −deleted +inserted)</th><th></th></tr>${describe(pb) || '<tr><td colspan="4" class="muted">none</td></tr>'}</table></div></div>
      </div>
      ${base === A.id && pb ? `<div class="card"><div class="label">Lift an interval of A into B (through the recorded edit scripts)</div>
        <div class="row"><label class="field"><span>From</span><input id="c-from" type="number" min="1" value="${esc(ui.liftFrom)}"></label>
        <label class="field"><span>To (inclusive)</span><input id="c-to" type="number" min="1" value="${esc(ui.liftTo)}"></label>
        <button class="btn" data-act="lift">Lift</button><span id="lift-out" class="mono small"></span></div></div>` : ""}`;
  }
  return `<div class="row"><label class="field" style="flex:1 1 260px"><span>A</span><select id="c-a">${opt(ui.cmpA)}</select></label>
    <label class="field" style="flex:1 1 260px"><span>B</span><select id="c-b">${opt(ui.cmpB)}</select></label></div>${body}`;
}

function scriptOf(c) {
  // the edit script a commit recorded (its delta's records, checked against the delta id on restore)
  if (!c?.meta?.edit_script || !c.delta) return null;
  const memo = scriptOf.memo || (scriptOf.memo = new Map());
  if (!memo.has(c.id)) memo.set(c.id, core.decodeDelta(c.delta, repo.seqs.get(c.meta.edit_script.base).profile, (id) => repo.seqs.get(id)?.codes));
  return memo.get(c.id);
}

// --- proofs
function renderProofs(cur) {
  const po = ui.proofOut;
  return `<div class="grid2">
    <div class="card"><div class="label">Prove a range of this version</div>
      <p class="muted small">A range proof carries the tree objects on the paths to the range; anyone can check it against the identifier alone, with no access to this page.</p>
      <div class="row"><label class="field"><span>From</span><input id="p-from" type="number" min="1" value="${esc(ui.proofFrom)}"></label>
        <label class="field"><span>To (inclusive)</span><input id="p-to" type="number" min="1" value="${esc(ui.proofTo)}"></label>
        <button class="btn primary" data-act="prove">Make proof</button></div>
      ${po ? po.error ? `<p class="msgline bad">${esc(po.error)}</p>` : `<p class="small muted">${fmt(po.bytes)} bytes of JSON · proves ${fmt(po.len)} symbols of ${short(cur.sid)}</p>
        <textarea id="p-json" rows="8" readonly>${esc(po.json)}</textarea>
        <div class="row"><button class="btn small" data-copy-el="p-json">Copy proof</button></div>` : ""}
    </div>
    <div class="card"><div class="label">Verify a proof, certificate, receipt or history</div>
      <p class="muted small">A range proof, a splice certificate, a certified receipt or a history bundle, made here, by <span class="mono">gsq</span> or by any gl1-seq implementation: paste its JSON or the 0x-hex of its binary form, or choose a file. It is checked against the identifiers alone.</p>
      <textarea id="vp-in" rows="8" placeholder='{"gsq": 3, "kind": "range", …} or 0x47535103…'>${esc(ui.verifyIn)}</textarea>
      <div class="row"><button class="btn primary" data-act="verify">Verify</button>
        <label class="btn">Choose a file<input id="vp-file" type="file" accept=".json,.gsq3,.bin,.txt" hidden></label>
        ${ui.verifyFile ? `<span class="muted small">${esc(ui.verifyFile)}</span>` : ""}</div>
      ${renderVerdict(ui.verifyOut)}
    </div></div>
    ${renderMapTools(ui.verifyOut)}`;
}

const known = (id) => (repo.seqs.has(id) ? '<span class="chip good">in this repository</span>' : "");
const plural = (n, w) => `${fmt(n)} ${w}${n === 1 ? "" : "s"}`;

function renderVerdict(vo) {
  if (!vo) return "";
  if (!vo.ok) return `<p class="msgline bad">Not valid: ${esc(vo.error)}</p>`;
  const form = vo.binary ? ` (binary form, ${fmt(vo.binary)} bytes)` : "";
  if (vo.kind === "range") {
    return `<p class="msgline good">Valid range proof${form}: symbols ${fmt(vo.start + 1)}–${fmt(vo.end)} of ${esc(short(vo.id))}${repo.seqs.has(vo.id) ? " (a sequence in this repository)" : ""}.</p>
      <pre class="viewer seq" style="white-space:pre-wrap;word-break:break-all">${esc(vo.text.slice(0, 3000))}${vo.text.length > 3000 ? "…" : ""}</pre>`;
  }
  const s = vo.summary;
  if (vo.kind === "history") {
    return `<p class="msgline good">Valid history: ${plural(s.commits, "commit")}, ${plural(s.changes, "certified change")}.</p>
      <dl class="ids"><dt>root sequence</dt><dd><span>${esc(String(s.root))}</span>${known(String(s.root).toLowerCase())}</dd>
        <dt>head commit</dt><dd><span>${s.head}</span></dd>
        <dt>head sequence</dt><dd><span>${s.sequence}</span>${known(s.sequence)}</dd>
        ${s.member !== null && s.member !== undefined ? `<dt>member</dt><dd>${esc(String(s.member))}</dd>` : ""}</dl>
      <p class="muted small">If the root is a sequence you trust, the head holds it with exactly these certified changes. Compare the head with the one you expect: authorship and times are claims unless the commits are signed.</p>
      <p class="note" id="verdict-note">${esc(INTEGRITY_NOTE)}</p>`;
  }
  const rows = [`<dt>output</dt><dd><span>${s.output}</span>${known(s.output)}<span class="chip">${fmt(s.n)} symbols</span></dd>`];
  if (vo.kind === "certified_receipt") rows.push(`<dt>receipt</dt><dd><span>${esc(String(s.receipt))}</span><span class="chip">${esc(String(s.op))}</span></dd>`);
  (s.inputs || []).forEach((id, k) => rows.push(`<dt>input ${k}</dt><dd><span>${id}</span>${known(id)}</dd>`));
  if (vo.segments) {
    rows.push(`<dt>pieces</dt><dd>${fmt(vo.pieces)}</dd>`,
      `<dt>objects</dt><dd>${plural(s.nodes, "node")}, ${plural(s.leaves, "leaf").replace("leafs", "leaves")}, ${fmt(s.bytes)} bytes</dd>`,
      `<dt>work</dt><dd>${fmt(s.symbols_compared)} symbols compared, ${plural(s.matched_subtrees, "subtree")} matched whole, ${plural(s.steps, "step")}</dd>`);
  } else {
    rows.push(`<dt>proof</dt><dd>recomputed from whole range proofs of the inputs (${fmt(s.recomputed_symbols)} symbols)</dd>`);
  }
  if (vo.kind === "certified_receipt") {
    // what the statement rests on: the receipt's inputs, and any sequence inserted by reference
    // that the bundle does not certify from its letters
    rows.push(`<dt>assumes canonical</dt><dd>${(s.assumes_canonical || []).map((id) => `<span>${esc(id)}</span>${known(id)}`).join("<br>")}</dd>`);
    if ((s.certified_inputs || []).length) rows.push(`<dt>certified from letters</dt><dd>${s.certified_inputs.map((id) => `<span>${esc(id)}</span>`).join("<br>")}</dd>`);
  }
  const what = vo.kind === "splice" ? "Valid splice certificate" : "Valid certified receipt";
  const claim = vo.kind === "splice" ? "is exactly the concatenation of its pieces" : `is the ${esc(String(s.op))} of its inputs`;
  return `<p class="msgline good">${what}${form}: ${esc(short(s.output))} ${claim}.</p><dl class="ids">${rows.join("")}</dl>
    <p class="note" id="verdict-note">${esc(INTEGRITY_NOTE)}</p>`;
}

function renderMapTools(vo) {
  if (!vo || !vo.ok || !(vo.segments || vo.kind === "history")) return "";
  const li = ui.liftIn, lo = ui.liftOut, oi = ui.originIn, oo = ui.originOut;
  const hist = vo.kind === "history";
  const inputs = hist ? [] : vo.summary.inputs;
  const inputSel = inputs.length > 1 ? `<label class="field"><span>Input</span><select id="m-input">${inputs.map((id, k) =>
    `<option value="${k}" ${k === li.input ? "selected" : ""}>${k} · ${esc(short(id))}</option>`).join("")}</select></label>` : "";
  const where = hist ? "head" : "output";
  const lift = hist || inputs.length ? `<div class="card"><div class="label">${hist ? "Lift an interval of the root into the head" : "Lift an interval of an input into the output"}</div>
      <p class="muted small">Each image holds the same symbols as the interval, proven by the ${hist ? "history's certificates" : "certificate"}: no alignment or chain file is trusted. Strict: only an interval copied whole; loose: every copied part.</p>
      <div class="row">${inputSel}<label class="field"><span>From</span><input id="m-from" type="number" min="1" value="${esc(li.from)}"></label>
        <label class="field"><span>To (inclusive)</span><input id="m-to" type="number" min="1" value="${esc(li.to)}"></label>
        <label class="check"><input id="m-loose" type="checkbox" ${li.loose ? "checked" : ""}> loose</label>
        <button class="btn" data-act="map-lift">Lift</button></div>
      ${lo ? lo.error ? `<p class="msgline bad">${esc(lo.error)}</p>` : `<p class="msgline" id="m-out">${lo.images.length
        ? lo.images.map(([a, b]) => `${fmt(a + 1)}–${fmt(b)}`).join(", ") + ` in the ${where}`
        : `No image: the interval was ${lo.loose ? "deleted" : "changed, split or deleted"}`}</p>` : ""}</div>` : "";
  const origin = vo.segments ? `<div class="card"><div class="label">Where symbols of the output come from</div>
      <div class="row"><label class="field"><span>From</span><input id="o-from" type="number" min="1" value="${esc(oi.from)}"></label>
        <label class="field"><span>To (inclusive)</span><input id="o-to" type="number" min="1" value="${esc(oi.to)}"></label>
        <button class="btn" data-act="map-origin">Trace</button></div>
      ${oo ? oo.error ? `<p class="msgline bad">${esc(oo.error)}</p>` : `<div class="table-wrap"><table id="o-out"><tr><th>Output</th><th>Comes from</th></tr>${oo.parts.map(([a, b, k, st]) =>
        `<tr><td class="tnum">${fmt(a + 1)}–${fmt(b)}</td><td>${k === null ? "new letters (a literal piece)"
          : `input ${k} <span class="mono">${esc(short(inputs[k]))}</span>, ${fmt(st + 1)}–${fmt(st + b - a)}`}</td></tr>`).join("")
        || '<tr><td colspan="2" class="muted">nothing: the interval lies past the end</td></tr>'}</table></div>` : ""}</div>` : "";
  const nIn = vo.segments ? vo.summary.inputs.length : 0, names = ui.chainNames || [];
  const chain = vo.segments ? `<div class="card"><div class="label">Chain file</div>
      <p class="muted small" id="chain-hint">liftOver and CrossMap read it, and every block in it is a piece this certificate proves.</p>
      <div class="row">${names.map((nm, k) => `<label class="field"><span>${k < nIn ? (nIn > 1 ? `Input ${k} name` : "Input name") : "Output name"}</span>
        <input type="text" class="chain-name" data-chain-name="${k}" value="${esc(nm)}" spellcheck="false" autocomplete="off"></label>`).join("")}
        <button class="btn" data-act="save-chain">Download chain file (.chain)</button></div>
      <p class="msgline bad" id="chain-error"${ui.chainError ? "" : " hidden"}>${esc(ui.chainError || "")}</p></div>` : "";
  return `<div class="grid2">${lift}${origin}</div>${chain}`;
}

// chain names hold no whitespace (Python's str.isspace, as the port and the reference check them)
const CHAIN_SPACE = new Set([0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x1c, 0x1d, 0x1e, 0x1f, 0x20, 0x85, 0xa0, 0x1680, 0x2000, 0x2001,
  0x2002, 0x2003, 0x2004, 0x2005, 0x2006, 0x2007, 0x2008, 0x2009, 0x200a, 0x2028, 0x2029, 0x202f, 0x205f, 0x3000]);

/**
 * A sequence's record name as a FASTA header gives it (the text before the first space), without a
 * region's range text: "chr21:30,000,001-30,012,000 (GRCh38)" names chr21. liftOver and CrossMap match
 * chain names against the chromosome column of the user's BED or GFF, so these are the names to use.
 */
function recordName(name) {
  const ch = Array.from(String(name));
  let i = 0;
  while (i < ch.length && CHAIN_SPACE.has(ch[i].charCodeAt(0))) i++;
  let j = i;
  while (j < ch.length && !CHAIN_SPACE.has(ch[j].charCodeAt(0))) j++;
  const tok = ch.slice(i, j).join("");
  return tok.replace(/:[0-9,]+-[0-9,]+$/, "") || tok;
}

/** The record name of the sequence this repository holds under an id (in any line's first-parent history), or null. */
function seqRecordName(id) {
  for (const l of repo.lines) {
    for (const head of Object.values(l.branches)) {
      for (let c = commit(head); c; c = c.parents.length ? commit(c.parents[0]) : null) {
        if (c.seq === id) return recordName(l.name) || null;
      }
    }
  }
  return null;
}

/** Default chain names of a verified certificate: the record names this repository knows (both sides of an edit share one), else input0, ..., output. */
const chainDefaults = (vo) => [...vo.summary.inputs.map((id, k) => seqRecordName(id) || `input${k}`), seqRecordName(vo.summary.output) || "output"];

/** Shows the port's verdict on the chain names inline, without a render (typing keeps its focus), and keeps it for the next render. */
function showChainError(msg) {
  ui.chainError = msg || "";
  const p = root.querySelector("#chain-error");
  if (p) { p.textContent = ui.chainError; p.hidden = !ui.chainError; }
}

function saveChain() {
  const vo = ui.verifyOut;
  if (!vo || !vo.ok || !vo.segments) return;
  root.querySelectorAll("[data-chain-name]").forEach((inp) => { ui.chainNames[Number(inp.dataset.chainName)] = inp.value; });
  const bad = core.chainNamesError(ui.chainNames);
  if (bad) return showChainError(bad);
  let text;
  try { text = core.chainFileOf(vo, ui.chainNames); } catch (e) { return showChainError(e.message); }
  showChainError("");
  download(`chain-${String(vo.summary.output).slice(2, 10)}.chain`, text, "text/plain");
}

function setVerified(v) {
  ui.verifyOut = v;
  ui.liftOut = ui.originOut = null;
  ui.chainNames = null;
  ui.chainError = "";
  if (!v.ok) return;
  if (v.segments) ui.chainNames = chainDefaults(v);
  const n = v.kind === "history" ? null : v.summary?.n;
  const n0 = v.inputN ? v.inputN[0] : null;
  ui.liftIn = { from: "1", to: String(Math.max(1, Math.min(100, n0 || 100))), input: 0, loose: false };
  ui.originIn = { from: "1", to: String(Math.max(1, Math.min(100, n || 100))) };
}

/** 1-based inclusive From/To fields as a half-open interval [start, end). */
function interval(fromSel, toSel) {
  const a = Number(root.querySelector(fromSel).value), b = Number(root.querySelector(toSel).value);
  if (!(Number.isInteger(a) && Number.isInteger(b) && a >= 1 && b >= a)) throw new Error("Give positions From ≤ To, counting from 1.");
  return [a - 1, b];
}

// --- leaf strip (canvas)
function drawStrip(cur) {
  const cv = root.querySelector("#strip");
  if (!cv) return;
  const dpr = window.devicePixelRatio || 1;
  const w = cv.clientWidth || 600, hgt = cv.clientHeight || 34;
  cv.width = Math.round(w * dpr); cv.height = Math.round(hgt * dpr);
  const g = cv.getContext("2d");
  g.scale(dpr, dpr);
  const css = getComputedStyle(root);
  const col = (v) => css.getPropertyValue(v).trim() || "#888";
  const n = cur.t.n || 1, x = (p) => (p / n) * w;
  const preview = ui.tab === "edit" && ui.preview && !ui.preview.error ? ui.preview : null;
  const cuts = preview ? preview.tree.cuts : cur.t.cuts;
  const nn = preview ? preview.n || 1 : n;
  const xx = (p) => (p / nn) * w;
  g.clearRect(0, 0, w, hgt);
  let prev = 0;
  cuts.forEach((e, i) => {
    const fresh = preview && preview.freshIdx.has(i);
    g.fillStyle = fresh ? col("--edit") : (i % 2 ? col("--line") : col("--surface"));
    g.fillRect(xx(prev), 4, Math.max(1, xx(e) - xx(prev)), hgt - 8);
    prev = e;
  });
  g.fillStyle = col("--mask");
  for (const [s, l] of preview ? [] : cur.s.mask) g.fillRect(x(s), hgt - 4, Math.max(1, x(s + l) - x(s)), 3);
  if (!preview) {
    g.strokeStyle = col("--accent"); g.lineWidth = 2;
    g.strokeRect(x(ui.start) + 1, 2, Math.max(2, x(Math.min(n, ui.start + ui.len)) - x(ui.start) - 2), hgt - 4);
  }
  const leg = root.querySelector("#strip-legend");
  if (leg) leg.textContent = preview ? `${preview.newLeaves} of ${preview.leaves} leaves rewritten by this edit` : `${fmt(cur.t.leaves)} leaves · grey bar: soft-masked · box: shown range`;
}

// ------------------------------------------------------------------ dialogs
function openDialog(html, onReady) {
  const d = root.querySelector("#dlg");
  d.innerHTML = html;
  if (!d.open) { try { d.showModal(); } catch (e) { d.setAttribute("open", ""); } }
  onReady && onReady(d);
}
function closeDialog() { const d = root.querySelector("#dlg"); if (d?.open) d.close(); }

function importDialog() {
  openDialog(`<h2 style="font:600 18px var(--font-display)">Import sequences</h2>
    <p class="muted small">FASTA (one or more records) or bare letters. Lowercase runs become a soft mask; whitespace is ignored; any other symbol outside the alphabet is refused.</p>
    <div class="drop" id="drop">Drop FASTA files here, or <label class="linkish"><input id="file" type="file" multiple accept=".fa,.fasta,.fna,.faa,.txt" hidden>choose files</label></div>
    <label class="field" style="margin-top:12px"><span>Or paste</span><textarea id="paste" rows="8" placeholder=">my_sequence&#10;ACGTACGTNNNNacgtacgt"></textarea></label>
    <div class="row" style="margin-top:10px"><label class="field"><span>Alphabet</span><select id="prof">
      <option value="auto">Detect</option><option value="dna">DNA</option><option value="rna">RNA</option><option value="protein">Protein</option><option value="text">Text</option></select></label>
      <label class="field" style="flex:1 1 200px"><span>Name (for bare letters)</span><input id="iname" type="text" value="pasted sequence"></label></div>
    <p id="imsg" class="small"></p>
    <div class="row"><button class="btn primary" data-act="do-import">Import</button><button class="btn" data-act="close">Cancel</button></div>`, (d) => {
    const drop = d.querySelector("#drop"), file = d.querySelector("#file");
    const readFiles = async (files) => {
      const parts = [];
      for (const f of files) parts.push(await f.text());
      d.querySelector("#paste").value = parts.join("\n");
      d.querySelector("#imsg").textContent = `${files.length} file${files.length > 1 ? "s" : ""} loaded; press Import.`;
    };
    file.addEventListener("change", () => readFiles([...file.files]));
    drop.addEventListener("dragover", (e) => { e.preventDefault(); drop.classList.add("over"); });
    drop.addEventListener("dragleave", () => drop.classList.remove("over"));
    drop.addEventListener("drop", (e) => { e.preventDefault(); drop.classList.remove("over"); readFiles([...e.dataTransfer.files]); });
  });
}

// Record names as gsq and its ports read them (gl1seq/fasta.py): the header, stripped, up to its first
// ASCII whitespace character ("seq" if empty), each byte of a non-ASCII character as U+FFFD
const ASCII_WS = /[ \t\n\v\f\r]/, ASCII_TRIM = /^[ \t\n\v\f\r]+|[ \t\n\v\f\r]+$/g;
function headerName(header) {
  const h = header.replace(ASCII_TRIM, ""), i = h.search(ASCII_WS);
  const nm = i < 0 ? h : h.slice(0, i);
  let out = "";
  for (const ch of nm) out += ch.codePointAt(0) < 0x80 ? ch : "�".repeat(new TextEncoder().encode(ch).length);
  return out || "seq";
}

function parseFasta(text, fallbackName) {
  const recs = [];
  let name = null, buf = [];
  for (const ln of text.split(/\r?\n/)) {
    if (ln.startsWith(">")) {
      if (name !== null) recs.push({ name, text: buf.join("") });
      name = headerName(ln.slice(1));
      buf = [];
    } else if (ln.trim()) buf.push(ln.trim());
  }
  if (name !== null) recs.push({ name, text: buf.join("") });
  else if (text.trim()) recs.push({ name: fallbackName || "pasted sequence", text: text.trim() });
  return recs;
}

function backupDialog() {
  const json = JSON.stringify(snapshot());
  openDialog(`<h2 style="font:600 18px var(--font-display)">Backup</h2>
    <p class="muted small">The whole repository as JSON (${fmt(json.length)} characters): sequences, commits and branches. Restoring it recomputes every identifier from the content, so a changed backup is refused.</p>
    <textarea id="bk" rows="10" readonly>${esc(json)}</textarea>
    <div class="row"><button class="btn primary" data-copy-el="bk">Copy</button><button class="btn" data-act="close">Close</button></div>`);
}

function restoreDialog() {
  openDialog(`<h2 style="font:600 18px var(--font-display)">Restore</h2>
    <p class="muted small">Paste a backup. It replaces what this browser holds now.</p>
    <textarea id="rs" rows="10"></textarea><p id="rmsg" class="small"></p>
    <div class="row"><button class="btn primary" data-act="do-restore">Restore</button><button class="btn" data-act="close">Cancel</button></div>`);
}

function forkDialog(from) {
  const l = line();
  openDialog(`<h2 style="font:600 18px var(--font-display)">Fork a branch</h2>
    <p class="muted small">From commit <span class="mono">${short(from)}</span>: “${esc(commit(from).message)}”. The branch starts there; commits on it leave the other branches untouched.</p>
    <label class="field"><span>Branch name</span><input id="fname" type="text" value="${esc(suggestName(l))}"></label><p id="fmsg" class="small"></p>
    <div class="row"><button class="btn primary" data-act="do-fork" data-id="${from}">Fork</button><button class="btn" data-act="close">Cancel</button></div>`);
}
const suggestName = (l) => { let i = 1; while (l.branches["fork-" + i]) i++; return "fork-" + i; };

// --- certificates and verifiable histories (SPEC §9.1, §10.4)
const editsText = (eds) => eds.map((e) => `${fmt(e.pos + 1)}: −${e.del} +${e.ins.length}`).join(" · ");

function artifactButtons(binary) {
  return `<div class="row"><button class="btn primary" data-act="save-json">Download JSON</button>
      ${binary ? '<button class="btn" data-act="save-bin" title="The compact binary form (SPEC 3.2, kind 0x03), which gsq verify and every gl1-seq implementation read">Download binary (.gsq3)</button>' : ""}
      <button class="btn" data-copy-el="art-json">Copy JSON</button><button class="btn" data-act="to-proofs">Verify in Proofs</button>
      <button class="btn" data-act="close">Close</button></div>`;
}

function certificateDialog(what, baseId, outId, eds, make) {
  let made;
  try { made = make(); } catch (e) {
    shown = null;
    return openDialog(`<h2 style="font:600 18px var(--font-display)">Certificate of a change</h2>
      <p class="msgline bad">Could not certify ${esc(what)}: ${esc(e.message)}</p><div class="row"><button class="btn" data-act="close">Close</button></div>`);
  }
  const s = made.summary;
  shown = { name: `certificate-${outId.slice(2, 10)}`, json: made.json, binary: made.binary };
  openDialog(`<h2 style="font:600 18px var(--font-display)">Certificate of a change</h2>
    <p class="muted small">For ${esc(what)}: a splice certificate (SPEC §9.1). It proves, to anyone who holds only the two identifiers, that the new sequence is the old one with these edits applied and that its tree is canonical. It carries only the tree objects near the edits; this page, <span class="mono">gsq verify</span> or any gl1-seq implementation checks it.</p>
    <p class="msgline good" id="cert-verdict">Verified here: ${fmt(s.symbols_compared)} symbols compared, ${plural(s.matched_subtrees, "subtree")} matched whole, ${plural(s.steps, "step")}.</p>
    <dl class="ids">
      <dt>old sequence</dt><dd><span>${baseId}</span></dd>
      <dt>new sequence</dt><dd><span>${outId}</span></dd>
      <dt>edits</dt><dd>${esc(editsText(eds))}</dd>
      <dt>pieces</dt><dd>${fmt(made.cert.pieces.length)}</dd>
      <dt>objects</dt><dd>${plural(s.nodes, "node")}, ${plural(s.leaves, "leaf").replace("leafs", "leaves")} (${fmt(made.objectBytes)} bytes)</dd>
      <dt>size</dt><dd id="cert-size">JSON ${fmt(made.json.length)} bytes · binary ${fmt(made.binary.length)} bytes compact, ${fmt(made.plainBytes)} bytes plain</dd>
    </dl>
    <p class="note" id="cert-note">${esc(INTEGRITY_NOTE)}</p>
    <textarea id="art-json" rows="4" readonly>${esc(made.json)}</textarea>
    ${artifactButtons(true)}`);
}

function certifyCommit(id) {
  const c = commit(id), es = c?.meta?.edit_script, eds = scriptOf(c);
  if (!eds) return toast("This commit records no edit script: an import has nothing to certify");
  certificateDialog(`commit ${short(c.id)} (“${c.message}”)`, es.base, c.seq, eds, () => core.certifyEdit(treeOf(es.base), eds, treeOf(c.seq)));
}

function certifyPreview(cur) {
  const p = ui.preview;
  if (!p || p.error || p.sid === cur.sid) return;
  certificateDialog("the previewed edits (not committed yet)", cur.sid, p.sid, p.eds, () => core.certifyEdit(cur.t, p.eds, p.tree));
}

/**
 * The history bundle (SPEC §10.4) of the first-parent chain ending at commit `head`: every commit's
 * fields, the view of a soft-masked version, and, for every change, a certified receipt for APPLY of
 * the delta the commit recorded (a sequence it inserts by reference is certified from its letters
 * inside the receipt, so that the receipt rests on the previous sequence alone).
 */
function historyBundleOf(head) {
  const chain = [];
  for (let id = head; id; id = commit(id).parents[0]) {
    if (!commit(id)) throw new Error(`commit ${short(id)} is not in this repository`);
    chain.push(commit(id));
  }
  chain.reverse();
  const entries = [];
  let prev = null;
  for (const c of chain) {
    const e = { commit: c.id, tree: c.tree, parents: c.parents, author: c.author, time: c.time, meta: c.meta, sequence: c.seq };
    if (c.tree !== c.seq) e.view = { seq: c.seq, layers: [[core.MASK_LAYER_KIND, core.maskLayer(treeOf(c.seq), repo.seqs.get(c.seq).mask).id]] };
    if (prev !== null && c.seq !== prev) {
      const es = c.meta?.edit_script;
      if (!es || es.base !== prev || !c.delta) throw new Error(`commit ${short(c.id)} changes the sequence without a recorded edit script`);
      const refs = [];
      core.decodeDelta(c.delta, repo.seqs.get(prev).profile, (id) => { refs.push(id); return repo.seqs.get(id)?.codes; });
      e.certified_receipt = core.certifyApply(treeOf(prev), es.delta, c.delta, treeOf(c.seq), refs.map(treeOf));
    }
    entries.push(e);
    prev = c.seq;
  }
  return { gsq: 3, kind: "history", member: null, root_sequence: entries[0].sequence, head, entries };
}

function historyDialog(cur) {
  let json, v;
  try { json = JSON.stringify(historyBundleOf(cur.cid)); v = core.verifyArtifact(json); } catch (e) { v = { ok: false, error: e.message }; }
  shown = json ? { name: `history-${cur.cid.slice(2, 10)}`, json, binary: null } : null;
  openDialog(`<h2 style="font:600 18px var(--font-display)">Verifiable history</h2>
    <p class="muted small">The first-parent history of <b>${esc(cur.l.name)}</b> up to commit <span class="mono">${short(cur.cid)}</span> as a history bundle (SPEC §10.4): every commit with the fields its id hashes, and a certified receipt for every change. Whoever trusts the first sequence can check, without any sequence, that the last one is it with exactly these changes, and who claimed each of them.</p>
    ${v.ok ? `<p class="msgline good" id="hist-verdict">Verified here: ${plural(v.summary.commits, "commit")}, ${plural(v.summary.changes, "certified change")}.</p>` : `<p class="msgline bad" id="hist-verdict">Not exported: ${esc(v.error)}</p>`}
    ${json ? `<dl class="ids"><dt>root sequence</dt><dd><span>${v.ok ? v.summary.root : "—"}</span></dd><dt>head commit</dt><dd><span>${cur.cid}</span></dd>
      <dt>size</dt><dd>${fmt(json.length)} bytes of JSON</dd></dl>
    <textarea id="art-json" rows="4" readonly>${esc(json)}</textarea>${artifactButtons(false)}` : '<div class="row"><button class="btn" data-act="close">Close</button></div>'}`);
}

// Inside a claude.ai artifact, files go through the host's `downloads` capability (the viewer
// confirms each save); opened from disk or another site, through a link to a blob.
let downloadsCap;
function hostDownloads() {
  if (downloadsCap === undefined) {
    const host = typeof window !== "undefined" ? window.claude : undefined;
    downloadsCap = host && typeof host.use === "function"
      ? Promise.resolve(host.use("downloads")).catch(() => null) : Promise.resolve(null);
  }
  return downloadsCap;
}

async function download(name, data, type) {
  const cap = await hostDownloads();
  if (cap) {
    try {
      await cap.save({ filename: name, data: new Blob([data], { type }) });
      toast(`Saved ${name}`);
    } catch (e) {
      const code = e && e.code;
      if (code === "declined") return;
      if (code === "rejected_extension" && typeof data === "string") {
        // a text file the host will not save (a chain file): the clipboard instead, while the click still counts
        (navigator.clipboard ? navigator.clipboard.writeText(data) : Promise.reject(new Error("no clipboard")))
          .then(() => toast(`This view saves only JSON: ${name} was copied to the clipboard instead`),
          () => toast(`This view saves JSON but not ${name.slice(name.lastIndexOf("."))} files: open the page from disk to save it`));
      } else if (code === "rejected_extension") toast("This view saves JSON but not .gsq3 files: open the page from disk for the binary form");
      else if (code === "rate_limited") toast("A save is already waiting for your answer");
      else toast("Saving files is not available here: use Copy JSON");
    }
    return;
  }
  // a link to a blob; hosts that block downloads (some embedded views) leave Copy
  try {
    const url = URL.createObjectURL(new Blob([data], { type }));
    const a = document.createElement("a");
    a.href = url;
    a.download = name;
    a.style.display = "none";
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 60000);
    toast(`Saving ${name}`);
  } catch (e) { toast("Saving files is blocked here: use Copy JSON"); }
}

function toast(text) {
  let t = document.querySelector(".toast");
  if (!t) { t = document.createElement("div"); t.className = "toast"; t.setAttribute("role", "status"); document.body.appendChild(t); }
  t.textContent = text;
  t.hidden = false;
  clearTimeout(toast.timer);
  toast.timer = setTimeout(() => { t.hidden = true; }, 2200);
}

function selectText(el) {
  // select the element's text so the viewer can copy it by hand; true if the old copy command worked
  if (!el) return false;
  try {
    if (el.select) { el.focus(); el.select(); }
    else { const r = document.createRange(); r.selectNodeContents(el); const s = getSelection(); s.removeAllRanges(); s.addRange(r); }
    return document.execCommand && document.execCommand("copy");
  } catch (e) { return false; }
}

async function copyText(text, el) {
  // the clipboard API first (it must run inside the click); some embedded views refuse it
  try { await navigator.clipboard.writeText(text); toast("Copied"); return; } catch (e) { /* fall through */ }
  if (selectText(el)) toast("Copied");
  else toast(el ? "Selected: press Ctrl+C (⌘C on a Mac) to copy" : "Copying is blocked here");
}

// ------------------------------------------------------------------ events
function readEditRows() {
  root.querySelectorAll("[data-row]").forEach((row) => {
    const e = ui.edits[Number(row.dataset.row)];
    row.querySelectorAll("[data-k]").forEach((inp) => { e[inp.dataset.k] = inp.value; });
  });
  const m = root.querySelector("#e-msg"), a = root.querySelector("#e-author"), x = root.querySelector("#e-extra");
  if (m) ui.msg = m.value;
  if (a) ui.author = a.value;
  if (x) ui.extra = x.value;
}

function onClick(ev) {
  const el = ev.target.closest("[data-act],[data-copy],[data-copy-el]");
  if (!el || !root.contains(el)) return;
  if (el.dataset.copy) return copyText(el.dataset.copy, el.previousElementSibling);
  if (el.dataset.copyEl) { const t = root.querySelector("#" + el.dataset.copyEl); return copyText(t ? t.value : "", t); }
  const act = el.dataset.act, cur = current();
  try {
    switch (act) {
      case "import": return importDialog();
      case "examples": seedExamples(); return render();
      case "backup": return backupDialog();
      case "restore": return restoreDialog();
      case "close": return closeDialog();
      case "line": ui.line = el.dataset.key; ui.commit = null; ui.start = 0; ui.hits = []; ui.preview = null; ui.cmpA = ui.cmpB = null; save(); return render();
      case "branch": line().branch = el.dataset.name; ui.commit = null; ui.preview = null; save(); return render();
      case "tab": if (ui.tab === "edit") readEditRows(); ui.tab = el.dataset.tab; return render();
      case "go": {
        ui.start = Math.max(0, Number(root.querySelector("#v-from").value || 1) - 1);
        ui.len = Math.max(1, Math.min(WINDOW_MAX, Number(root.querySelector("#v-len").value || 1200)));
        return render();
      }
      case "prev": ui.start = Math.max(0, ui.start - ui.len); return render();
      case "next": ui.start = Math.min(cur.s.codes.length - 1, ui.start + ui.len); return render();
      case "jump": ui.start = Math.max(0, Number(el.dataset.pos) - 30); return render();
      case "find": {
        ui.pattern = root.querySelector("#v-pat").value.trim();
        const st = root.querySelector("#v-strands");
        ui.strands = st ? st.checked : false;
        ui.hits = [];
        if (ui.pattern) {
          const pat = core.normalize(ui.pattern, cur.s.profile).codes;
          ui.hits = core.search(cur.s.codes, cur.s.profile, pat, ui.strands, 1000).map((x) => ({ ...x, len: pat.length }));
          if (ui.hits.length) ui.start = Math.max(0, ui.hits[0].pos - 30);
        }
        return render();
      }
      case "add-edit": readEditRows(); ui.edits.push({ pos: "", del: "0", ins: "" }); return render();
      case "rm-edit": readEditRows(); ui.edits.splice(Number(el.dataset.i), 1); ui.preview = computePreview(cur); return render();
      case "preview": readEditRows(); ui.preview = computePreview(cur); return render();
      case "commit": {
        readEditRows();
        if (!ui.msg.trim()) { ui.preview = { ...(ui.preview || {}), error: "Write a commit message first." }; return render(); }
        const author = ui.author.trim() || ZERO_AUTHOR;
        if (!/^0x[0-9a-fA-F]{40}$/.test(author)) { ui.preview = { ...(ui.preview || {}), error: "The author is a 20-byte address: 0x followed by 40 hex digits." }; return render(); }
        const extra = parseExtra(ui.extra);
        const l = cur.l;
        let branch = l.branch;
        if (cur.detached) { branch = suggestName(l); l.branches[branch] = cur.cid; l.branch = branch; }
        const edits = parseEdits(ui.edits, cur.s);
        const cid = commitEdits(l, branch, edits, ui.msg.trim(), author.toLowerCase(), extra);
        if (!cid) { ui.preview = { error: "These edits change nothing." }; return render(); }
        ui.commit = null; ui.preview = null; ui.edits = [{ pos: "", del: "1", ins: "" }]; ui.msg = ""; ui.extra = "";
        save(); toast(`Committed ${short(cid)} to ${branch}`);
        return render();
      }
      case "open": ui.commit = el.dataset.id; ui.tab = "view"; ui.start = 0; ui.hits = []; return render();
      case "fork": return forkDialog(cur.cid);
      case "fork-at": return forkDialog(el.dataset.id);
      case "do-fork": {
        const d = root.querySelector("#dlg");
        try { fork(line(), el.dataset.id, d.querySelector("#fname").value); ui.commit = null; closeDialog(); toast("Branch created"); return render(); }
        catch (e) { d.querySelector("#fmsg").textContent = e.message; d.querySelector("#fmsg").className = "small msgline bad"; return; }
      }
      case "cmp-a": ui.cmpA = el.dataset.id; ui.cmpB = cur.cid; ui.tab = "compare"; return render();
      case "lift": {
        const a = commit(ui.cmpA), b = commit(ui.cmpB);
        const path = firstParentPath(a.id, b.id);
        let iv = [Number(root.querySelector("#c-from").value) - 1, Number(root.querySelector("#c-to").value)];
        ui.liftFrom = String(iv[0] + 1); ui.liftTo = String(iv[1]);
        for (const id of path) { if (!iv) break; const es = scriptOf(commit(id)); iv = es ? core.lifter(es).interval(iv[0], iv[1], true) : iv; }
        root.querySelector("#lift-out").textContent = iv ? `→ ${fmt(iv[0] + 1)}–${fmt(iv[1])} in B` : "→ no exact image (the interval was edited)";
        return;
      }
      case "prove": {
        const a = Number(root.querySelector("#p-from").value) - 1, b = Number(root.querySelector("#p-to").value);
        ui.proofFrom = String(a + 1); ui.proofTo = String(b);
        if (!(a >= 0 && b > a && b <= cur.s.codes.length)) { ui.proofOut = { error: `Choose a range inside 1–${fmt(cur.s.codes.length)}.` }; return render(); }
        const json = JSON.stringify(core.prove(cur.t, a, b));
        ui.proofOut = { json, bytes: json.length, len: b - a };
        return render();
      }
      case "verify": {
        ui.verifyIn = root.querySelector("#vp-in").value;
        if (ui.verifyIn.trim()) { ui.verifyFile = ""; ui.verifyBytes = null; }
        const input = ui.verifyIn.trim() ? ui.verifyIn : ui.verifyBytes;
        setVerified(input ? core.verifyArtifact(input) : { ok: false, error: "paste a proof, certificate, receipt or history, or choose a file" });
        return render();
      }
      case "map-lift": {
        const v = ui.verifyOut, sel = root.querySelector("#m-input"), loose = root.querySelector("#m-loose").checked;
        ui.liftIn = { from: root.querySelector("#m-from").value, to: root.querySelector("#m-to").value, input: sel ? Number(sel.value) : 0, loose };
        try { ui.liftOut = { images: core.liftThrough(v, [interval("#m-from", "#m-to")], ui.liftIn.input, !loose)[0], loose }; }
        catch (e) { ui.liftOut = { error: e.message }; }
        return render();
      }
      case "map-origin": {
        ui.originIn = { from: root.querySelector("#o-from").value, to: root.querySelector("#o-to").value };
        try { ui.originOut = { parts: core.originThrough(ui.verifyOut, [interval("#o-from", "#o-to")])[0] }; }
        catch (e) { ui.originOut = { error: e.message }; }
        return render();
      }
      case "certify": return certifyCommit(el.dataset.id);
      case "certify-preview": readEditRows(); return certifyPreview(cur);
      case "export-history": return historyDialog(cur);
      case "save-json": return shown && download(shown.name + ".json", shown.json, "application/json");
      case "save-bin": return shown && shown.binary && download(shown.name + ".gsq3", shown.binary, "application/octet-stream");
      case "save-chain": return saveChain();
      case "to-proofs": {
        if (!shown) return;
        ui.verifyIn = shown.json; ui.verifyFile = ""; ui.verifyBytes = null;
        setVerified(core.verifyArtifact(shown.json));
        ui.tab = "proofs"; closeDialog();
        return render();
      }
      case "do-import": {
        const d = root.querySelector("#dlg");
        const recs = parseFasta(d.querySelector("#paste").value, d.querySelector("#iname").value.trim());
        if (!recs.length) { d.querySelector("#imsg").textContent = "Nothing to import yet."; return; }
        try { const n = importRecords(recs, d.querySelector("#prof").value); closeDialog(); toast(`Imported ${n} sequence${n > 1 ? "s" : ""}`); ui.tab = "view"; return render(); }
        catch (e) { d.querySelector("#imsg").textContent = e.message; d.querySelector("#imsg").className = "small msgline bad"; return; }
      }
      case "do-restore": {
        const d = root.querySelector("#dlg");
        try { restore(JSON.parse(d.querySelector("#rs").value)); save(); closeDialog(); toast("Restored; every identifier checked"); return render(); }
        catch (e) { d.querySelector("#rmsg").textContent = "Not restored: " + e.message; d.querySelector("#rmsg").className = "small msgline bad"; return; }
      }
    }
  } catch (e) { toast(e.message); }
}

function onChange(ev) {
  const id = ev.target.id;
  if (id === "c-a" || id === "c-b") { ui[id === "c-a" ? "cmpA" : "cmpB"] = ev.target.value; render(); }
  if (id === "vp-file") {
    // a file to verify: JSON, the hex of a binary form, or the binary form itself (.gsq3)
    const f = ev.target.files && ev.target.files[0];
    if (!f) return;
    f.arrayBuffer().then((buf) => {
      ui.verifyBytes = new Uint8Array(buf);
      ui.verifyFile = `${f.name} (${fmt(buf.byteLength)} bytes)`;
      ui.verifyIn = "";
      setVerified(core.verifyArtifact(ui.verifyBytes));
      render();
    }, (e) => toast("Could not read the file: " + e.message));
  }
}

function onStripClick(ev) {
  const cv = ev.target.closest("#strip");
  if (!cv) return;
  const cur = current();
  const r = cv.getBoundingClientRect();
  const p = Math.floor(((ev.clientX - r.left) / r.width) * cur.t.n);
  ui.start = Math.max(0, Math.min(cur.t.n - 1, p - Math.floor(ui.len / 2)));
  if (ui.tab !== "view") ui.tab = "view";
  render();
}

// ------------------------------------------------------------------ start
export async function mount(el) {
  root = el;
  root.addEventListener("click", (e) => { onStripClick(e); onClick(e); });
  root.addEventListener("change", onChange);
  root.addEventListener("input", (e) => {
    const k = e.target.dataset && e.target.dataset.chainName;
    if (k === undefined || !ui.chainNames) return;
    ui.chainNames[Number(k)] = e.target.value;
    showChainError(core.chainNamesError(ui.chainNames));
  });
  root.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && e.target.matches("#v-from,#v-len")) root.querySelector('[data-act="go"]')?.click();
    if (e.key === "Enter" && e.target.matches("#v-pat")) root.querySelector('[data-act="find"]')?.click();
  });
  let resizing = 0;
  window.addEventListener("resize", () => {
    const c = current();
    if (c) drawStrip(c);
    clearTimeout(resizing);
    // the sequence viewer wraps at whole groups of ten that fit, so a new width may need new lines
    resizing = setTimeout(() => { if (ui.tab === "view" && current() && !root.querySelector("#dlg")?.open && seqColumns(ui.colsWidth || 6) !== ui.cols) render(); }, 150);
  });
  const ok = await store.open();
  let snap = ok ? await store.get("repo") : null;
  ui.storage = ok ? "saved" : "memory";
  try { if (snap) restore(snap); } catch (e) { snap = null; }
  if (!snap) seedExamples();
  const tab = (location.hash || "").slice(1);
  if (["view", "edit", "history", "compare", "proofs"].includes(tab)) ui.tab = tab;
  render();
}

