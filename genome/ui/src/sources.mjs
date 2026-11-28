// Where genome objects come from: a local genome pack (a file, a URL, or bytes) or the chain
// (GenomeStore and GenomeRegistry over JSON-RPC). Both give the same things: the registry's
// assemblies, genomes and sequences, and objects by id. Every object is checked against its id
// before it is used (a node hashes as it is, a leaf or a page behind 0x00), so a source can be
// slow or wrong but cannot make the browser show content other than the ids name.
import { keccak256, toHex, fromHex, equalBytes, hexOf } from "../../../ports/js/gsq.mjs";
import { calldata, decode } from "./abi.mjs";

const ZERO = new Uint8Array([0]);
export const ASSEMBLY_T = "(bytes32,bytes32,uint64,bytes32,uint64,address,uint64,uint8,string,string)";
export const GENOME_T = "(bytes32,bytes32,bytes32,uint64,address,uint64,uint8,string,string)";

export class SourceError extends Error {}

/** "node" or "leaf" (a leaf or a page), or throws when the bytes do not hash to the id. */
export function verifyObject(id, data) {
  if (equalBytes(keccak256(data), id)) {
    if (data.length < 43 || data[0] !== 1 || data[1] < 1 || data.length !== 3 + 40 * data[2]) {
      throw new SourceError("object " + toHex(id) + " hashes as a node but is not one");
    }
    return "node";
  }
  if (equalBytes(keccak256(ZERO, data), id)) return "leaf";
  throw new SourceError("object " + toHex(id) + " does not hash to its id: the source is wrong");
}

class Cache {
  constructor(limit) { this.m = new Map(); this.bytes = 0; this.limit = limit; }
  get(k) {
    const v = this.m.get(k);
    if (v) { this.m.delete(k); this.m.set(k, v); }
    return v;
  }
  set(k, v) {
    if (this.m.has(k)) return;
    this.m.set(k, v);
    this.bytes += v.data.length;
    while (this.bytes > this.limit && this.m.size > 1) {
      const [k0, v0] = this.m.entries().next().value;
      this.m.delete(k0);
      this.bytes -= v0.data.length;
    }
  }
}

// 5.11.16: objects kept in the browser between visits (IndexedDB), for sources that are slow to read
// (the chain). An object is named by its content, so a kept copy never goes stale; each is checked
// against its id again when it is read back, and one that fails is read from the source again. The
// page works without it (a browser or a private window that gives no storage).
export class KeptObjects {
  static open(name = "gl1seq-objects") {
    return new Promise((resolve) => {
      try {
        if (typeof indexedDB === "undefined") return resolve(null);
        const r = indexedDB.open(name, 1);
        r.onupgradeneeded = () => r.result.createObjectStore("o");
        r.onsuccess = () => resolve(new KeptObjects(r.result));
        r.onerror = r.onblocked = () => resolve(null);
      } catch (e) { resolve(null); }
    });
  }

  constructor(db) { this.db = db; }

  /** Map hex -> bytes of the kept objects among `keys`. */
  getMany(keys) {
    return new Promise((resolve) => {
      const out = new Map();
      try {
        const tx = this.db.transaction("o", "readonly"), st = tx.objectStore("o");
        for (const k of keys) {
          const r = st.get(k);
          r.onsuccess = () => { if (r.result instanceof Uint8Array && r.result.length) out.set(k, r.result); };
        }
        tx.oncomplete = () => resolve(out);
        tx.onerror = tx.onabort = () => resolve(out);
      } catch (e) { resolve(out); }
    });
  }

  /** Keeps [[hex, bytes]] (best effort: a full disk or a closed store leaves the page as it is). */
  putMany(entries) {
    try {
      const tx = this.db.transaction("o", "readwrite"), st = tx.objectStore("o");
      for (const [k, v] of entries) st.put(v, k);
      tx.onerror = tx.onabort = (e) => { if (e && e.preventDefault) e.preventDefault(); };
    } catch (e) { /* the page works without it */ }
  }

  count() {
    return new Promise((resolve) => {
      try { const r = this.db.transaction("o", "readonly").objectStore("o").count(); r.onsuccess = () => resolve(r.result); r.onerror = () => resolve(null); }
      catch (e) { resolve(null); }
    });
  }

  clear() {
    return new Promise((resolve) => {
      try { const tx = this.db.transaction("o", "readwrite"); tx.objectStore("o").clear(); tx.oncomplete = () => resolve(true); tx.onerror = tx.onabort = () => resolve(false); }
      catch (e) { resolve(false); }
    });
  }
}

// 5.11.16: the next task (after every pending promise reaction): a MessageChannel message, which a
// browser does not slow down in a background tab as it does timers
const nextTask = (() => {
  if (typeof MessageChannel === "undefined") return (f) => setTimeout(f, 0);
  const ch = new MessageChannel(), q = [];
  ch.port1.onmessage = () => { for (const f of q.splice(0)) f(); };
  return (f) => { q.push(f); if (q.length === 1) ch.port2.postMessage(0); };
})();

class Source {
  constructor() {
    this.cache = new Cache(384 * 1024 * 1024);
    this.stats = { objects: 0, bytes: 0, requests: 0, hits: 0, verified: 0, kept: 0 };
    this.listeners = new Set();
    this.pending = new Map();      // 5.11.16: hex -> the read under way of that object (one read for every reader)
    this.queued = [new Map(), new Map()];   // 5.11.16: objects asked for in this turn, read together at its end
    this.flushing = false;
    this.kept = null;              // 5.11.16: a promise of KeptObjects (or of null), for slow sources
  }
  onStats(f) { this.listeners.add(f); }
  _emit() { for (const f of this.listeners) f(this.stats); }

  /** Map hex -> {data, kind} for every id (Uint8Array), reading only what the page lacks. 5.11.16: an
   *  object another reader is already reading is waited for, not read twice, and the objects that
   *  every reader asks for in one turn of the page are read together, in as few requests as they fit. */
  async getObjects(ids, opts = {}) {
    const low = opts.low ? 1 : 0;
    const out = new Map(), seen = new Set(), waits = [];
    for (const id of ids) {
      const k = hexOf(id);
      if (seen.has(k)) continue;
      seen.add(k);
      const c = this.cache.get(k);
      if (c) { out.set(k, c); this.stats.hits++; continue; }
      let p = this.pending.get(k);
      if (p) this.stats.hits++;
      else p = this._enqueue(k, id, low);
      waits.push(p.then((v) => { out.set(k, v); }));
    }
    if (waits.length) await Promise.all(waits);
    return out;
  }

  _enqueue(k, id, low) {
    let resolve, reject;
    const p = new Promise((res, rej) => { resolve = res; reject = rej; });
    p.catch(() => {});                            // each reader that waits on it gets the failure
    this.pending.set(k, p);
    this.queued[low].set(k, { id, resolve, reject });
    if (!this.flushing) { this.flushing = true; nextTask(() => this._flush()); }
    return p;
  }

  _flush() {
    this.flushing = false;
    for (const low of [0, 1]) {
      const q = this.queued[low];
      if (!q.size) continue;
      const batch = [...q.entries()];
      q.clear();
      const settle = (k, b, v, e) => { this.pending.delete(k); if (v) b.resolve(v); else b.reject(e); };
      this._read(batch.map(([, b]) => b.id), { low: !!low }).then(({ got, bad }) => {
        for (const [k, b] of batch) settle(k, b, got.get(k), bad.get(k) || new SourceError("object 0x" + k + " was not read"));
      }, (e) => { for (const [k, b] of batch) settle(k, b, null, e); });
    }
  }

  /** Reads objects: from the browser's kept copies where there are some, the rest from the source;
   *  each checked against its id and kept in the page (and in the browser, for slow sources). Gives
   *  { got: hex -> {data, kind}, bad: hex -> the error of an object missing or wrong }. */
  async _read(ids, opts = {}) {
    const got = new Map(), bad = new Map();
    const store = this.kept ? await this.kept : null;
    let todo = ids;
    if (store) {
      const have = await store.getMany(ids.map(hexOf));
      if (have.size) {
        todo = [];
        for (const id of ids) {
          const k = hexOf(id), data = have.get(k);
          let kind = null;
          if (data) { try { kind = verifyObject(id, data); } catch (e) { kind = null; } }
          if (!kind) { todo.push(id); continue; }
          const v = { data, kind };
          this.cache.set(k, v);
          got.set(k, v);
          this.stats.objects++;
          this.stats.verified++;
          this.stats.kept++;
        }
      }
    }
    if (todo.length) {
      const fetched = await this._fetch(todo, opts);
      const fresh = [];
      for (let i = 0; i < todo.length; i++) {
        const data = fetched[i], k = hexOf(todo[i]);
        if (!data || !data.length) { bad.set(k, new SourceError("object " + toHex(todo[i]) + " is not in the source")); continue; }
        let kind;
        try { kind = verifyObject(todo[i], data); } catch (e) { bad.set(k, e); continue; }
        const v = { data, kind };
        this.cache.set(k, v);
        got.set(k, v);
        this.stats.objects++;
        this.stats.verified++;
        this.stats.bytes += data.length;
        fresh.push([k, data]);
      }
      if (store && fresh.length) store.putMany(fresh);
    }
    this._emit();
    return { got, bad };
  }

  async getObject(id, opts = {}) {
    return (await this.getObjects([id], opts)).get(hexOf(id));
  }
}

// ------------------------------------------------------------------------------- genome packs
const ENTRY = 46;

function readers(kind, x) {
  if (kind === "buffer") {
    const b = x instanceof Uint8Array ? x : new Uint8Array(x);
    return { size: b.length, read: async (o, n) => b.subarray(o, o + n) };
  }
  if (kind === "file") {
    return { size: x.size, read: async (o, n) => new Uint8Array(await x.slice(o, o + n).arrayBuffer()) };
  }
  throw new Error("unknown reader");
}

async function urlReader(url) {
  // HTTP Range requests when the server answers them (genome/serve.py does), the whole file otherwise
  const head = await fetch(url, { headers: { Range: "bytes=0-7" } });
  if (head.status === 206) {
    const cr = head.headers.get("Content-Range") || "";
    const size = Number(cr.split("/")[1]);
    await head.arrayBuffer();
    if (Number.isFinite(size) && size > 0) {
      return {
        size, ranged: true,
        read: async (o, n) => {
          const r = await fetch(url, { headers: { Range: `bytes=${o}-${o + n - 1}` } });
          if (r.status !== 206) throw new SourceError("the server stopped answering range requests");
          return new Uint8Array(await r.arrayBuffer());
        },
      };
    }
  }
  if (!head.ok && head.status !== 206) throw new SourceError(`${url}: HTTP ${head.status}`);
  const full = await fetch(url);
  if (!full.ok) throw new SourceError(`${url}: HTTP ${full.status}`);
  return readers("buffer", await full.arrayBuffer());
}

function u64(b, o) { return Number(new DataView(b.buffer, b.byteOffset + o, 8).getBigUint64(0)); }

export class PackSource extends Source {
  constructor(reader, name) {
    super();
    this.r = reader;
    this.name = name;
    this.kind = "pack";
  }
  static fromFile(file) { return new PackSource(readers("file", file), file.name); }
  static fromBuffer(buf, name = "pack") { return new PackSource(readers("buffer", buf), name); }
  static async fromUrl(url) { return new PackSource(await urlReader(url), url.split("/").pop()); }

  async init() {
    const magic = await this.r.read(0, 8);
    if (new TextDecoder().decode(magic) !== "GSQPACK1") throw new SourceError(this.name + " is not a genome pack");
    const tr = await this.r.read(this.r.size - 40, 40);
    if (new TextDecoder().decode(tr.subarray(32)) !== "GSQPEND1") throw new SourceError(this.name + ": no pack trailer");
    const indexOff = u64(tr, 0), count = u64(tr, 8), headerOff = u64(tr, 16), headerLen = u64(tr, 24);
    const h = JSON.parse(new TextDecoder().decode(await this.r.read(headerOff, headerLen)));
    if (!h || typeof h !== "object" || h.format !== "gl1seq-genome-pack/1") throw new SourceError("not a gl1seq-genome-pack/1 header");
    // the header is data from a file: every field is checked for its type before the page uses it
    this.header = {
      format: h.format, created: text(h.created ?? "", "created"), tool: text(h.tool ?? "", "tool"),
      assemblies: list(h.assemblies, "assemblies").map(normAssembly), genomes: list(h.genomes, "genomes").map(normGenome),
      sequences: list(h.sequences, "sequences").map((x) => {
        if (!Array.isArray(x) || x.length !== 4) throw new SourceError("the pack's sequences are malformed");
        return [hex32(x[0], "sequence id"), uint(x[1], "sequence profile", 255), uint(x[2], "sequence length"), hex32(x[3], "sequence top")];
      }),
      chain: normChain(h.chain),
    };
    this.index = await this.r.read(indexOff, count * ENTRY);
    this.count = count;
    this.seqs = new Map(this.header.sequences.map(([sid, p, n, top]) => [sid, { profile: p, n, top }]));
    return this.describe();
  }

  describe() {
    const c = this.header.chain || {};
    return { kind: "pack", name: this.name, size: this.r.size, objects: this.count, created: this.header.created, tool: this.header.tool,
             store: c.store, registry: c.registry, deployer: c.deployer, plan: c.plan, stateDigest: c.state_digest, ranged: !!this.r.ranged };
  }

  _find(id) {
    let lo = 0, hi = this.count - 1;
    const ix = this.index;
    while (lo <= hi) {
      const mid = (lo + hi) >> 1, o = mid * ENTRY;
      let c = 0;
      for (let i = 0; i < 32; i++) { const d = ix[o + i] - id[i]; if (d) { c = d; break; } }
      if (c === 0) return { off: u64(ix, o + 32), len: new DataView(ix.buffer, ix.byteOffset + o + 40, 4).getUint32(0) };
      if (c < 0) lo = mid + 1; else hi = mid - 1;
    }
    return null;
  }

  async _fetch(ids) {
    this.stats.requests++;
    const out = new Array(ids.length);
    const jobs = ids.map((id, i) => [i, this._find(id)]).filter(([, e]) => e).sort((a, b) => a[1].off - b[1].off);
    // read neighbouring objects together (one slice or one range request for a run of them)
    let k = 0;
    const tasks = [];
    while (k < jobs.length) {
      let j = k;
      while (j + 1 < jobs.length && jobs[j + 1][1].off <= jobs[j][1].off + jobs[j][1].len + 4096
             && jobs[j + 1][1].off + jobs[j + 1][1].len - jobs[k][1].off < (1 << 22)) j++;
      const first = jobs[k][1].off, last = jobs[j][1].off + jobs[j][1].len, group = jobs.slice(k, j + 1);
      tasks.push(this.r.read(first, last - first).then((b) => {
        for (const [i, e] of group) out[i] = b.slice(e.off - first, e.off - first + e.len);
      }));
      k = j + 1;
    }
    for (let i = 0; i < tasks.length; i += 16) await Promise.all(tasks.slice(i, i + 16));
    return out;
  }

  assemblies() { return this.header.assemblies; }
  genomes() { return this.header.genomes; }
  async sequences(ids) {
    return ids.map((id) => this.seqs.get(id.toLowerCase()) || null);
  }
}

// ------------------------------------------------------------------------------- a pack's header, checked
function hex32(v, what) {
  const x = typeof v === "string" ? v.toLowerCase() : "";
  if (!/^0x[0-9a-f]{64}$/.test(x)) throw new SourceError(`the pack's ${what} is not a 32-byte hex id`);
  return x;
}
function address(v, what) {
  const x = typeof v === "string" ? v.toLowerCase() : "";
  if (!/^0x[0-9a-f]{40}$/.test(x)) throw new SourceError(`the pack's ${what} is not an address`);
  return x;
}
function uint(v, what, max = Number.MAX_SAFE_INTEGER) {
  if (!Number.isSafeInteger(v) || v < 0 || v > max) throw new SourceError(`the pack's ${what} is not a whole number up to ${max}`);
  return v;
}
function text(v, what) {
  if (typeof v !== "string") throw new SourceError(`the pack's ${what} is not text`);
  return v;
}
function list(v, what) {
  if (!Array.isArray(v)) throw new SourceError(`the pack's ${what} is not a list`);
  return v;
}

function normAssembly(a) {
  if (!a || typeof a !== "object") throw new SourceError("the pack's assemblies are malformed");
  return { id: hex32(a.id, "assembly id"), top: hex32(a.top, "assembly top"), count: uint(a.count, "assembly count"),
           layersTop: hex32(a.layers_top ?? a.layersTop, "layers top"), layersCount: uint(a.layers_count ?? a.layersCount, "layers count"),
           curator: address(a.curator, "curator"), time: uint(a.time, "time"), status: uint(a.status, "status", 255),
           name: text(a.name, "assembly name"), meta: text(a.meta, "assembly metadata") };
}

function normGenome(g) {
  if (!g || typeof g !== "object") throw new SourceError("the pack's genomes are malformed");
  return { id: hex32(g.id, "genome id"), assemblyId: hex32(g.assembly_id ?? g.assemblyId, "genome's assembly id"), top: hex32(g.top, "genome top"),
           count: uint(g.count, "genome count"), curator: address(g.curator, "curator"), time: uint(g.time, "time"),
           status: uint(g.status, "status", 255), name: text(g.name, "genome name"), meta: text(g.meta, "genome metadata") };
}

/** The pack's chain section: addresses, the state digest, and the plan's numbers (dropped if malformed). */
function normChain(c) {
  if (!c || typeof c !== "object") return {};
  const out = {};
  for (const k of ["deployer", "store", "registry"]) if (c[k] !== undefined) out[k] = address(c[k], k);
  if (c.state_digest !== undefined) {
    const d = typeof c.state_digest === "string" ? c.state_digest.toLowerCase() : "";
    if (!/^[0-9a-f]{64}$/.test(d)) throw new SourceError("the pack's state digest is not 32 bytes of hex");
    out.state_digest = d;
  }
  const p = c.plan;
  const num = (x) => Number.isSafeInteger(x) && x >= 0;
  if (p && typeof p === "object" && num(p.calls) && num(p.gas) && p.by_function && typeof p.by_function === "object"
      && Object.entries(p.by_function).every(([k, x]) => /^[A-Za-z]{1,40}$/.test(k) && x && typeof x === "object"
        && ["calls", "objects", "bytes", "calldata_bytes", "gas"].every((f) => num(x[f])))) {
    out.plan = { calls: p.calls, gas: p.gas, by_function: Object.fromEntries(Object.entries(p.by_function).map(([k, x]) =>
      [k, { calls: x.calls, objects: x.objects, bytes: x.bytes, calldata_bytes: x.calldata_bytes, gas: x.gas }])) };
  }
  return out;
}

// ------------------------------------------------------------------------------- the chain
// 5.11.15: how the page reads a chain. Calls go one per request, never as a JSON-RPC batch: an endpoint
// that balances its nodes spreads separate requests over them, while a batch goes to one node, which
// answers its calls in turn (and GenesisL1's balancer sends batches only to its heavy tier). Up to
// PARALLEL requests are in flight. A request not answered in four times the recent median answer time
// (HEDGE_MS at least) is sent again beside the first and the first answer is used: a node that hangs
// costs seconds, not minutes. Each try is abandoned after TIMEOUT_MS; a request that fails for a
// moment (the network, HTTP 408, 429 or 5xx, an endpoint saying it is busy) is asked again after a
// pause, and an HTTP 429 lowers PARALLEL. Reads only: asking twice is harmless, and every object is
// still checked against its id. The Chain tab shows the answer times, retries and requests sent again.
const PER_CALL = 64, PARALLEL = 6, HEDGE_MS = 2000, TIMEOUT_MS = 30000, RETRIES = 5;
// 5.11.16: reads the view waits for go first. Bulk reads (a genome's whole delta, the other genomes'
// manifests) are asked for 128 objects to a call, take at most PARALLEL - 1 of the requests in
// flight, and wait while a read the view needs is waiting. PARALLEL is 6, what a browser opens to one
// host over HTTP/1.1: more would queue in the browser, where the order of reads is no longer ours.
const PER_BULK_CALL = 128;
const BUSY = /rate limit|too many requests|try again|temporar|timed? ?out|deadline exceeded|unavailable|busy|header not found/i;
const pause = (ms) => new Promise((r) => setTimeout(r, ms));

function failure(message, transient, status = 0) {
  const e = new SourceError(message);
  e.transient = transient;
  e.status = status;
  return e;
}

export class ChainSource extends Source {
  constructor(rpc, registry, opts = {}) {
    super();
    this.rpc = rpc;
    this.registry = registry.toLowerCase();
    this.kind = "chain";
    this.kept = opts.keep === false ? null : KeptObjects.open();   // 5.11.16: objects kept between visits
    this.id = 0;
    this.batch = opts.perCall || PER_CALL;           // objects per getMany call
    this.parallel = opts.parallel || PARALLEL;
    this.hedgeMs = opts.hedgeMs ?? HEDGE_MS;
    this.timeoutMs = opts.timeoutMs || TIMEOUT_MS;
    this.retries = opts.retries ?? RETRIES;
    this.inflight = 0;
    this.inflightLow = 0;
    this.waiting = [[], []];                          // the view's reads, then bulk reads
    this.times = [];                                  // the last answer times (ms), for the hedge's delay
    this.stats.retries = 0;
    this.stats.hedged = 0;
    this.stats.answered = 0;
    this.stats.answerMs = 0;                          // their sum, and the slowest
    this.stats.slowestMs = 0;
  }

  _answered(ms) {
    this.stats.answered++;
    this.stats.answerMs += ms;
    this.stats.slowestMs = Math.max(this.stats.slowestMs, ms);
    this.times.push(ms);
    if (this.times.length > 64) this.times.shift();
  }

  /** When a request still unanswered is sent again: four times the recent median answer, HEDGE_MS at
   *  least (twice that before eight answers have been timed). */
  _hedgeAfter() {
    if (!(this.hedgeMs > 0)) return 0;
    if (this.times.length < 8) return 2 * this.hedgeMs;
    const t = [...this.times].sort((a, b) => a - b);
    return Math.max(this.hedgeMs, 4 * t[t.length >> 1]);
  }

  _lowCap() { return Math.max(1, this.parallel - 1); }     // one request always free for a read the view needs

  async _slot(low) {
    const room = this.inflight < this.parallel && (!low || (this.inflightLow < this._lowCap() && !this.waiting[0].length));
    if (room) { this.inflight++; if (low) this.inflightLow++; return; }
    await new Promise((r) => this.waiting[low ? 1 : 0].push(r));    // the slot is handed over by _free
  }

  _free(low) {
    this.inflight--;
    if (low) this.inflightLow--;
    while (this.inflight < this.parallel) {
      if (this.waiting[0].length) { this.inflight++; this.waiting[0].shift()(); continue; }
      if (this.waiting[1].length && this.inflightLow < this._lowCap()) { this.inflight++; this.inflightLow++; this.waiting[1].shift()(); continue; }
      break;
    }
  }

  /** One try of one request: sent again beside the first when it is slow, the first answer used. */
  _try(body) {
    return new Promise((resolve, reject) => {
      const ctrls = [];
      let done = false, pending = 0, hedge = null;
      const end = (ok, v) => {
        if (done) return;
        done = true;
        clearTimeout(hedge);
        for (const c of ctrls) c.abort();
        (ok ? resolve : reject)(v);
      };
      const send = () => {
        const ctrl = new AbortController();
        ctrls.push(ctrl);
        pending++;
        this.stats.requests++;
        const t0 = performance.now();
        const timer = setTimeout(() => ctrl.abort(), this.timeoutMs);
        fetch(this.rpc, { method: "POST", headers: { "Content-Type": "application/json" }, body, signal: ctrl.signal })
          .then(async (r) => {
            if (!r.ok) throw failure(`${this.rpc}: HTTP ${r.status}`, r.status === 408 || r.status === 425 || r.status === 429 || r.status >= 500, r.status);
            let j;
            try { j = await r.json(); } catch (e) { throw failure(`${this.rpc}: an answer that is not JSON`, true); }
            const err = !Array.isArray(j) && j && j.error;
            if (err && BUSY.test(String(err.message || ""))) throw failure(`${this.rpc}: ${err.message}`, true);
            return j;
          })
          .then((j) => { clearTimeout(timer); if (!done) this._answered(performance.now() - t0); end(true, j); }, (e) => {
            clearTimeout(timer);
            pending--;
            if (done) return;
            const f = e instanceof SourceError ? e
              : e && e.name === "AbortError" ? failure(`${this.rpc}: no answer in ${this.timeoutMs / 1000} s`, true)
              : failure(`${this.rpc}: ${(e && e.message) || e}`, true);
            if (!pending) end(false, f);                  // the other try, if any, has failed too
          });
      };
      send();
      const after = this._hedgeAfter();
      if (after > 0) hedge = setTimeout(() => { if (!done) { this.stats.hedged++; send(); } }, after);
    });
  }

  /** One JSON-RPC request (an object), with up to `parallel` in flight; asked again when it fails for a moment. */
  async _post(payload, low = false) {
    const body = JSON.stringify(payload);
    let wait = 500;
    for (let attempt = 0; ; attempt++) {
      await this._slot(low);
      let res = null, fail = null;
      try { res = await this._try(body); } catch (e) { fail = e; } finally { this._free(low); }
      if (!fail) return res;
      if (!fail.transient || attempt >= this.retries) throw fail;
      if (fail.status === 429) this.parallel = Math.max(2, this.parallel >> 1);
      this.stats.retries++;
      await pause(wait);
      wait = Math.min(8000, wait * 2);
    }
  }

  /** Calls [{method, params}] -> their results, each its own request, side by side (throws on the first error). */
  async _rpc(calls, low = false) {
    return Promise.all(calls.map(async (c) => {
      const x = await this._post({ jsonrpc: "2.0", id: ++this.id, method: c.method, params: c.params }, low);
      if (!x || typeof x !== "object" || Array.isArray(x)) throw new SourceError("no answer to " + c.method);
      if (x.error) throw new SourceError(`${c.method}: ${x.error.message || JSON.stringify(x.error)}`);
      return x.result;
    }));
  }

  async call(to, sig, types, ...args) {
    const [res] = await this._rpc([{ method: "eth_call", params: [{ to, data: toHex(calldata(sig, ...args)) }, "latest"] }]);
    return decode(types, fromHex(res));
  }

  async init() {
    // 5.11.16: one step of requests side by side: the first page of entries is asked for with the
    // counts (a second step only for registries of more than 50 entries); the store's counters, shown
    // in the Chain tab only, follow without being waited for
    const pages = (sig, t, asm, from, n) => Promise.all(Array.from({ length: Math.max(0, Math.ceil((n - from) / 50)) }, (_, k) =>
      this.call(this.registry, sig, [t + "[]"], from + k * 50, 50))).then((ps) => ps.flatMap(([page]) => page.map((x) => fromTuple(x, asm))));
    const [[chainId], [store], [na], [ng], a0, g0] = await Promise.all([
      this._rpc([{ method: "eth_chainId", params: [] }]),
      this.call(this.registry, "store()", ["address"]),
      this.call(this.registry, "assemblyCount()", ["uint256"]), this.call(this.registry, "genomeCount()", ["uint256"]),
      pages("assembliesPage(uint256,uint256)", ASSEMBLY_T, true, 0, 50), pages("genomesPage(uint256,uint256)", GENOME_T, false, 0, 50)]);
    this.chainId = parseInt(chainId, 16);
    this.store = store;
    this._rpc([{ method: "eth_blockNumber", params: [] }]).then(([b]) => { this.block = parseInt(b, 16); this._emit(); }, () => {});
    const [a1, g1] = await Promise.all([pages("assembliesPage(uint256,uint256)", ASSEMBLY_T, true, 50, Number(na)),
      pages("genomesPage(uint256,uint256)", GENOME_T, false, 50, Number(ng))]);
    this._assemblies = a0.concat(a1).slice(0, Number(na));
    this._genomes = g0.concat(g1).slice(0, Number(ng));
    Promise.all([this.call(store, "objectCount()", ["uint256"]), this.call(store, "storedBytes()", ["uint256"])])
      .then(([[objs], [bytes]]) => { this.objectCount = objs; this.storedBytes = bytes; this._emit(); }, () => {});
    return this.describe();
  }

  describe() {
    return { kind: "chain", rpc: this.rpc, chainId: this.chainId, block: this.block, registry: this.registry, store: this.store,
             objects: this.objectCount, storedBytes: this.storedBytes };
  }

  /** Objects by id, `batch` to a getMany call, the calls side by side. An object a node does not have
   *  yet (one behind the chain's head, just after it was written) is asked for again, twice. */
  async _fetch(ids, opts = {}) {
    const out = new Array(ids.length);
    const low = !!opts.low, per = low ? Math.max(this.batch, PER_BULK_CALL) : this.batch;
    let todo = ids.map((_, i) => i);
    for (let round = 0; round < 3 && todo.length; round++) {
      if (round) await pause(1500 * round);
      const chunks = [];
      for (let i = 0; i < todo.length; i += per) chunks.push(todo.slice(i, i + per));
      await Promise.all(chunks.map(async (c) => {
        const [res] = await this._rpc([{ method: "eth_call", params: [{ to: this.store, data: toHex(calldata("getMany(bytes32[])", c.map((i) => ids[i]))) }, "latest"] }], low);
        const got = decode(["bytes[]"], fromHex(res))[0];
        c.forEach((i, k) => { out[i] = got[k]; });
      }));
      todo = todo.filter((i) => !out[i] || !out[i].length);
    }
    return out;
  }

  assemblies() { return this._assemblies; }
  genomes() { return this._genomes; }
  async sequences(ids) {
    const parts = await Promise.all(Array.from({ length: Math.ceil(ids.length / 200) }, (_, k) =>
      this.call(this.registry, "sequencesOf(bytes32[])", ["(uint8,uint64,bytes32)[]"], ids.slice(k * 200, k * 200 + 200))));
    return parts.flatMap(([rows]) => rows.map(([profile, n, top]) => (top === "0x" + "0".repeat(64) ? null : { profile, n, top })));
  }
}

function fromTuple(t, isAssembly) {
  if (isAssembly) {
    const [id, top, count, layersTop, layersCount, curator, time, status, name, meta] = t;
    return { id, top, count, layersTop, layersCount, curator, time, status, name, meta };
  }
  const [id, assemblyId, top, count, curator, time, status, name, meta] = t;
  return { id, assemblyId, top, count, curator, time, status, name, meta };
}
