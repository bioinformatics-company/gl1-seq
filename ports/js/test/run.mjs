// Conformance runner of the JavaScript port: every group of the four vector files in
// tests/vectors (core_vectors.json, layer_vectors.json, extra_vectors.json, splice_vectors.json),
// the Python cross-check fixture, the decoder fuzz fixture, and self-tests. Used by test.html;
// runs in any engine with fetch (or pass a loader).

import * as G from "../gsq.mjs";
import { recipeCodes, stream } from "./recipes.mjs";
import { runExtra } from "./extra.mjs";
import { runFuzz } from "./fuzz.mjs";
import { runSplice } from "./splice.mjs";
import { runCertFuzz } from "./certfuzz.mjs";
import { runHistory } from "./history.mjs";

const { toHex, fromHex } = G;

// ------------------------------------------------------------------------------- helpers
const MAX_SAFE = 9007199254740991n;

/** JSON.parse that keeps integers beyond ±(2^53 - 1) exact, as decimal strings. */
export function parseJsonLossless(text, opts = {}) {
  return JSON.parse(text.replace(/"(?:[^"\\]|\\.)*"|-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?/g, (m) => {
    if (m[0] === '"') return m;
    // a number written with a fraction or an exponent is a float to Python, even 0.0: kept apart
    if (opts.markFloats && /[.eE]/.test(m)) return `{"$float":"${m}"}`;
    if (!/^-?\d{16,}$/.test(m)) return m;
    const v = BigInt(m);
    return v > MAX_SAFE || v < -MAX_SAFE ? '"' + m + '"' : m;
  }));
}

/** A JSON-comparable form: bytes -> hex, BigInt -> decimal string. */
function plain(x) {
  if (x instanceof Uint8Array) return toHex(x);
  if (typeof x === "bigint") return x.toString();
  if (Array.isArray(x)) return x.map(plain);
  if (x && typeof x === "object") {
    const o = {};
    for (const k of Object.keys(x)) o[k] = plain(x[k]);
    return o;
  }
  return x;
}

const same = (a, b) => JSON.stringify(plain(a)) === JSON.stringify(plain(b));
const edits3 = (es) => es.map((e) => [e.pos, e.del, toHex(e.ins)]);
const fromTriples = (ts) => ts.map(([p, d, i]) => ({ pos: p, del: d, ins: fromHex(i) }));

class Results {
  constructor() {
    this.groups = new Map();
    this.notes = [];
  }

  group(name) {
    if (!this.groups.has(name)) this.groups.set(name, { pass: 0, fail: 0, failures: [] });
    return this.groups.get(name);
  }

  /** One assertion: fn() returns true (pass), false, or a string (failure detail), or throws. */
  check(group, label, fn) {
    const g = this.group(group);
    let ok, detail = "";
    try {
      const r = fn();
      ok = r === true;
      if (!ok) detail = typeof r === "string" ? r : "assertion failed";
    } catch (e) {
      ok = false;
      detail = "threw " + (e && e.name ? e.name + ": " : "") + (e && e.message ? e.message : String(e));
    }
    if (ok) g.pass++;
    else {
      g.fail++;
      g.failures.push(label + ": " + detail);
    }
    return ok;
  }

  eq(group, label, actual, expected) {
    return this.check(group, label, () => {
      const a = typeof actual === "function" ? actual() : actual;
      if (same(a, expected)) return true;
      const sa = JSON.stringify(plain(a)), se = JSON.stringify(plain(expected));
      return `got ${sa.length > 160 ? sa.slice(0, 160) + "..." : sa}, want ${se.length > 160 ? se.slice(0, 160) + "..." : se}`;
    });
  }

  throws(group, label, fn, cls = G.GsqError) {
    return this.check(group, label, () => {
      try {
        fn();
      } catch (e) {
        if (e instanceof cls) return true;
        return `threw ${e && e.name} instead of ${cls.name}: ${e && e.message}`;
      }
      return "did not throw";
    });
  }

  note(s) {
    this.notes.push(s);
  }

  get failed() {
    let n = 0;
    for (const g of this.groups.values()) n += g.fail;
    return n;
  }

  get passed() {
    let n = 0;
    for (const g of this.groups.values()) n += g.pass;
    return n;
  }
}

// ------------------------------------------------------------------------------- core_vectors.json
function coreGroups(R, core) {
  for (const v of core.keccak256) R.eq("core.keccak256", v.in.slice(0, 18), toHex(G.keccak256(fromHex(v.in))), v.out);

  for (const v of core.mix64) {
    R.eq("core.mix64", "mix64(" + v.in + ")", G.mix64(BigInt(v.in)), BigInt(v.out));
    R.eq("core.mix64", "mix64 fast path(" + v.in + ")", G.mix64Fast(BigInt(v.in)), BigInt(v.out));
  }

  for (const [label, val] of Object.entries(core.seeds)) R.eq("core.seeds", label, G.seed(label), BigInt(val));
  R.eq("core.seeds", "SEG sigmas", [G.SEG.nuc.sigma, G.SEG.aa.sigma, G.SEG.byte.sigma],
    [BigInt(core.seeds["anchor/nuc"]), BigInt(core.seeds["anchor/aa"]), BigInt(core.seeds["anchor/byte"])]);

  for (const v of core.normalize.valid) {
    R.eq("core.normalize", "valid " + JSON.stringify(v.in), () => {
      const { codes, mask } = G.normalize(v.in, v.profile);
      return { codes: toHex(codes), mask };
    }, { codes: v.codes, mask: v.mask });
  }
  for (const v of core.normalize.invalid) {
    R.throws("core.normalize", "invalid " + JSON.stringify(v.in), () => G.normalize(v.in, v.profile), G.NormalizationError);
  }

  core.leaves.forEach((v, k) => {
    const fam = G.familyOf(v.profile);
    const codes = fromHex(v.codes);
    const label = `leaf ${k} (profile ${v.profile}, ${codes.length} codes)`;
    R.eq("core.leaves", label + " encode", toHex(G.encodeLeaf(fam, codes)), v.leaf);
    R.eq("core.leaves", label + " hash", toHex(G.leafHash(fromHex(v.leaf))), v.leaf_hash);
    R.eq("core.leaves", label + " strict decode", () => {
      const d = G.decodeLeaf(fromHex(v.leaf));
      return [d.family, toHex(d.codes)];
    }, [fam, v.codes]);
    R.eq("core.leaves", label + " valid as last", G.leafIsValid(codes, fam, true), v.valid_last);
    R.eq("core.leaves", label + " valid as non-last", G.leafIsValid(codes, fam, false), v.valid_nonlast);
  });

  core.reject_leaves.forEach((x, k) => {
    R.throws("core.reject_leaves", `reject ${k} (${x.slice(0, 16)}..., ${(x.length - 2) / 2} bytes)`, () => G.decodeLeaf(fromHex(x)), G.LeafError);
  });

  core.sequences.forEach((v, k) => {
    const g = "core.sequences";
    const label = `seq ${k} (profile ${v.profile}, n=${v.n})`;
    let codes, tree;
    if (!R.check(g, label + " input" + (v.pieces ? " from its recipe" : ""), () => {
      codes = v.codes !== null ? fromHex(v.codes) : recipeCodes(v.pieces, v.profile);
      return (codes.length === v.n && toHex(G.keccak256(codes)) === v.codes_keccak) || "codes_keccak differs";
    })) return;
    if (!R.check(g, label + " build", () => {
      tree = G.buildTree(codes, v.profile);
      return true;
    })) return;
    R.eq(g, label + " cuts", tree.cuts, v.cuts);
    R.eq(g, label + " leaf_hashes", tree.leaves.map((it) => toHex(it.hash)), v.leaf_hashes);
    R.eq(g, label + " nodes", tree.levels.slice(1).flatMap((lvl) => lvl.map((it) => toHex(tree.object(it.hash)))), v.nodes);
    R.eq(g, label + " top", toHex(tree.top), v.top);
    R.eq(g, label + " id", toHex(tree.id), v.id);
    R.eq(g, label + " depth", tree.depth, v.depth);
    R.check(g, label + " local validity (checkTree)", () => G.checkBuiltTree(tree) > 0);
    // range proof: verify the published one, and produce a byte-identical one
    const rp = v.range_proof;
    R.check(g, label + " range_proof verifies", () => G.equalBytes(G.verifyProof(rp).codes, codes.subarray(rp.start, rp.end)) || "wrong codes");
    R.check(g, label + " range_proof byte-identical", () => JSON.stringify(G.prove(tree, rp.start, rp.end)) === JSON.stringify(rp) || "differs");
    // path proof
    const pp = v.path_proof;
    const header = { id: v.id, profile: v.profile, n: v.n, top: v.top };
    if (v.n === 0) {
      R.eq(g, label + " path_proof (empty sequence: the lone empty leaf)",
        { nodes: [], leaf: toHex(tree.object(tree.top)), leaf_offset: 0 }, { nodes: pp.nodes, leaf: pp.leaf, leaf_offset: pp.leaf_offset });
      R.throws(g, label + " path_proof has no position to verify", () => G.verifyPath(header, pp), G.ProofError);
    } else {
      R.eq(g, label + " path_proof verifies (symbol)", () => G.verifyPath(header, pp).code, pp.symbol);
      R.eq(g, label + " path_proof byte-identical", () => G.pathProof(tree, pp.pos), { pos: pp.pos, nodes: pp.nodes, leaf: pp.leaf, leaf_offset: pp.leaf_offset });
    }
    if (rp.leaves.length) {
      R.throws(g, label + " tampered range_proof rejected", () => {
        const bad = JSON.parse(JSON.stringify(rp));
        const leaf = fromHex(bad.leaves[0]);
        leaf[leaf.length - 1] ^= 0x01;
        bad.leaves[0] = toHex(leaf);
        G.verifyProof(bad);
      });
    }
  });
}

// ------------------------------------------------------------------------------- layer_vectors.json
function layerGroups(R, layer) {
  for (const v of layer.record_flags) R.eq("layers.record_flags", v.record.slice(0, 18), G.recordFlag(fromHex(v.record)), v.flag);

  {
    const g = "layers.list_tree", v = layer.list_tree;
    const recs = v.records.map(fromHex);
    const rt = G.buildRtree(G.KIND_LIST, recs);
    R.eq(g, "page_ends", rt.pageEnds, v.page_ends);
    R.eq(g, "pages", rt.levels[0].map((it) => toHex(rt.object(it.hash))), v.pages);
    R.eq(g, "nodes", rt.levels.slice(1).flatMap((l) => l.map((it) => toHex(rt.object(it.hash)))), v.nodes);
    R.eq(g, "top", toHex(rt.top), v.top);
    R.eq(g, "id", toHex(rt.id), v.id);
    R.check(g, "proof_17 byte-identical", () => JSON.stringify(G.proveIndex(rt, 17)) === JSON.stringify(v.proof_17) || "differs");
    R.eq(g, "proof_17 verifies", () => toHex(G.verifyIndex(v.proof_17)), v.records[17]);
    R.check(g, "pages valid (inner and last)", () => {
      let s = 0;
      return rt.pageEnds.every((e, i) => {
        const ok = G.pageIsValid(recs.slice(s, e), i === rt.pageEnds.length - 1);
        s = e;
        return ok;
      }) || "a page failed pageIsValid";
    });
    // the same path and page also prove the other records of that page, and nothing else
    R.eq(g, "proof_17 path proves record 18 of the same page", () => toHex(G.verifyIndex({ ...v.proof_17, index: 18 })), v.records[18]);
    R.throws(g, "proof_17 path does not prove record 0 (another page)", () => G.verifyIndex({ ...v.proof_17, index: 0 }), G.RecordError);
    R.throws(g, "an inclusion proof of index -1 is refused", () => G.verifyIndex({ ...v.proof_17, index: -1 }), G.RecordError);
    R.throws(g, "an inclusion proof of index 300 (= count) is refused", () => G.verifyIndex({ ...v.proof_17, index: 300 }), G.RecordError);
  }

  {
    const g = "layers.map_tree", v = layer.map_tree;
    const recs = v.keys.map((k) => G.mapRecord(k, G.asciiBytes([...k].reverse().join(""))));
    const mp = G.buildRtree(G.KIND_MAP, recs);
    R.eq(g, "id", toHex(mp.id), v.id);
    R.eq(g, "top", toHex(mp.top), v.top);
    R.check(g, "absent_lookup byte-identical", () => JSON.stringify(G.lookup(mp, "K00000x")) === JSON.stringify(v.absent_lookup) || "differs");
    R.eq(g, "absent_lookup verifies as absent", () => G.verifyLookup(v.absent_lookup, "K00000x", v.id), null);
    R.eq(g, "present key found and verified", () => toHex(G.verifyLookup(G.lookup(mp, v.keys[100]), v.keys[100], mp.id)), toHex(recs[100]));
    R.throws(g, "absence proof does not prove another key absent", () => G.verifyLookup(v.absent_lookup, v.keys[0]), G.RecordError);
  }

  {
    const g = "layers.assembly_tree", v = layer.assembly_tree;
    const r1 = G.assemblyRecord("chr1", new Uint8Array(32).fill(0x11), 1000);
    const r2 = G.assemblyRecord("chrM", new Uint8Array(32).fill(0x22), 16569, new Uint8Array(32).fill(0x33));
    R.eq(g, "records", [toHex(r1), toHex(r2)], v.records);
    R.eq(g, "id", toHex(G.buildRtree(G.KIND_ASSEMBLY, [r1, r2]).id), v.id);
    R.eq(g, "parse", () => {
      const p = G.parseAssemblyRecord(fromHex(v.records[1]));
      return [p.name, toHex(p.id), p.n, toHex(p.mask)];
    }, ["chrM", toHex(new Uint8Array(32).fill(0x22)), 16569, toHex(new Uint8Array(32).fill(0x33))]);
  }

  for (const [name, id] of Object.entries(layer.empty_trees)) {
    const kind = Number(Object.keys(G.KIND_NAMES).find((k) => G.KIND_NAMES[k] === name));
    R.eq("layers.empty_trees", name, toHex(G.buildRtree(kind, []).id), id);
  }

  {
    const g = "layers.list_tree_bcap", v = layer.list_tree_bcap;
    const recs = v.records.map(([b, n]) => new Uint8Array(n).fill(b));
    R.eq(g, "page_ends, top and id (B_CAP cuts)", () => {
      const rt = G.buildRtree(G.KIND_LIST, recs);
      return [rt.pageEnds, toHex(rt.top), toHex(rt.id)];
    }, [v.page_ends, v.top, v.id]);
  }

  for (const p of layer.page_reject) R.throws("layers.page_reject", p.why, () => G.decodePage(fromHex(p.page)), G.RecordError);
  for (const a of layer.assembly_reject) R.throws("layers.assembly_reject", a.why, () => G.parseAssemblyRecord(fromHex(a.record)), G.RecordError);

  for (const v of layer.varints) {
    R.eq("layers.varints", "uvarint(" + v.value + ")", toHex(G.uvarint(BigInt(v.value))), v.uvarint);
    R.eq("layers.varints", "read(" + v.uvarint + ")", () => G.readUvarint(fromHex(v.uvarint), 0), [BigInt(v.value), (v.uvarint.length - 2) / 2]);
  }

  for (const v of layer.zigzag) {
    R.eq("layers.zigzag", "zigzag(" + v.shift + ")", G.zigzag(v.shift), BigInt(v.zigzag));
    R.eq("layers.zigzag", "unzigzag(" + v.zigzag + ")", G.unzigzag(v.zigzag), BigInt(v.shift));
  }

  {
    const g = "layers.delta", v = layer.delta;
    let base;
    if (R.check(g, "base from its recipe", () => {
      base = recipeCodes(v.base_pieces, G.DNA);
      return toHex(G.keccak256(base)) === v.base_keccak_codes || "base_keccak_codes differs";
    })) {
      const edits = v.edits.map((e) => ({ pos: e.pos, del: e.del, ins: fromHex(e.ins) }));
      R.eq(g, "records", G.toRecords(edits, "nuc").map(toHex), v.records);
      R.eq(g, "id", toHex(G.buildDelta(edits, "nuc").id), v.id);
      R.eq(g, "records decode to the script", () => edits3(G.fromRecords(v.records.map(fromHex), { family: "nuc" })), edits3(edits));
      R.eq(g, "result_id (apply the decoded records)", () =>
        toHex(G.buildTree(G.applyDelta(base, v.records.map(fromHex), { family: "nuc" }), G.DNA).id), v.result_id);
    }
  }

  layer.delta_reject.forEach((x, k) => {
    R.throws("layers.delta_reject", `reject ${k} (${x})`, () => G.fromRecords([fromHex(x)], { family: "nuc" }), G.DeltaError);
  });

  for (const v of layer.delta_families) {
    const g = "layers.delta_families", fam = G.familyOf(v.profile);
    const base = fromHex(v.base);
    const edits = v.edits.map((e) => ({ pos: e.pos, del: e.del, ins: fromHex(e.ins) }));
    R.eq(g, `${fam} records`, () => G.toRecords(edits, fam).map(toHex), v.records);
    R.eq(g, `${fam} id`, () => toHex(G.buildDelta(edits, fam).id), v.id);
    R.eq(g, `${fam} records decode to the script`, () => edits3(G.fromRecords(v.records.map(fromHex), { family: fam })), edits3(edits));
    R.eq(g, `${fam} result_id`, () => toHex(G.buildTree(G.applyDelta(base, v.records.map(fromHex), { family: fam }), v.profile).id), v.result_id);
  }

  {
    const v = layer.normalize_edit;
    const base = fromHex(v.base);
    for (const c of v.cases) {
      R.eq("layers.normalize_edit", JSON.stringify(c.in), () => {
        const e = G.normalizeEdit(base, { pos: c.in[0], del: c.in[1], ins: fromHex(c.in[2]) });
        return [e.pos, e.del, toHex(e.ins)];
      }, c.out);
    }
  }

  {
    const v = layer.merge3;
    const base = fromHex(v.base);
    v.cases.forEach((c, k) => {
      R.eq("layers.merge3", `case ${k}${c.prefer ? " prefer " + c.prefer : ""}`, () => {
        const { merged, conflicts } = G.merge3(base, fromTriples(c.ours), fromTriples(c.theirs), c.prefer || null);
        return { merged: merged === null ? null : edits3(merged), conflicts: conflicts.length };
      }, { merged: c.merged, conflicts: c.conflicts });
    });
  }

  {
    const v = layer.liftover;
    const lf = new G.Lifter(fromTriples(v.edits));
    for (const c of v.cases) {
      R.eq("layers.liftover", `strict ${JSON.stringify(c.in)}`, lf.interval(c.in[0], c.in[1], true), c.strict);
      R.eq("layers.liftover", `loose ${JSON.stringify(c.in)}`, lf.interval(c.in[0], c.in[1], false), c.loose);
    }
  }

  const x = fromHex(layer.receipts.input_codes);
  const xid = G.buildTree(x, G.DNA).id;
  {
    const g = "layers.receipts";
    for (const c of layer.receipts.cases) {
      const records = c.delta_records ? c.delta_records.map(fromHex) : null;
      R.eq(g, c.op + " input id", toHex(xid), c.inputs[0]);
      if (records) R.eq(g, c.op + " params are the DELTA record tree's id", toHex(G.buildRtree(G.KIND_DELTA, records).id), c.params);
      R.eq(g, c.op + " output", () => {
        const out = G.runOp(c.op, [{ profile: G.DNA, codes: x }], fromHex(c.params), { resolveDelta: () => records });
        return toHex(G.buildTree(out.codes, out.profile).id);
      }, c.output);
      R.eq(g, c.op + " receipt", toHex(G.receiptId(c.op, [xid], fromHex(c.params), fromHex(c.output))), c.receipt);
    }
    for (const r of layer.receipts.reject) {
      R.throws(g, `refused: ${r.op}, ${r.why}`, () =>
        G.runOp(r.op, Array.from({ length: r.n_inputs }, () => ({ profile: G.DNA, codes: x })), fromHex(r.params)), G.GsqError);
    }
  }

  {
    const g = "layers.commits", v = layer.commits;
    const meta = { agent: "vector-gen", message: "first", tool: "gl1seq/3.0.0", n: 7 };
    R.eq(g, "canonical JSON", G.canonicalJson(meta), v.meta_json);
    const md = G.metaDigest(meta);
    R.eq(g, "meta digest", toHex(md), v.meta_digest);
    const c1 = G.commitId(xid, [], new Uint8Array(20).fill(1), 1700000000, md);
    R.eq(g, "c1", toHex(c1), v.c1);
    R.eq(g, "c2", toHex(G.commitId(xid, [c1, new Uint8Array(32).fill(7)], new Uint8Array(20).fill(2), 1700000100, md)), v.c2);
    R.eq(g, "c8 (8 parents)", () => toHex(G.commitId(xid, v.c8_parents.map(fromHex), new Uint8Array(20).fill(3), 1700000200, md)), v.c8);
    R.throws(g, `${v.reject_parents} parents refused`, () =>
      G.commitId(xid, Array.from({ length: v.reject_parents }, (_, i) => new Uint8Array(32).fill(i + 1)), new Uint8Array(20).fill(3), 1700000200, md));
  }

  {
    const g = "layers.canonical_json", v = layer.canonical_json;
    v.accept.forEach((c, k) => {
      R.eq(g, `accept ${k}`, () => [G.canonicalJson(c.meta), toHex(G.metaDigest(c.meta))], [c.json, c.digest]);
      // the canonical text read back as metadata text gives itself
      R.eq(g, `accept ${k}: its canonical text reads back`, () => [G.canonicalJsonText(c.json), toHex(G.metaDigestText(c.json))], [c.json, c.digest]);
    });
    for (const c of v.reject) R.throws(g, `refused: ${c.why}`, () => G.parseMetadataJson(c.json), G.GsqError);
    for (const c of v.reject_bytes) R.throws(g, `refused bytes: ${c.why}`, () => G.parseMetadataJson(fromHex(c.hex)), G.GsqError);
    v.text_accept.forEach((c, k) => {
      R.eq(g, `text accept ${k}`, () => [G.canonicalJsonText(c.text), toHex(G.metaDigestText(c.text))], [c.json, c.digest]);
      R.eq(g, `text accept ${k} as UTF-8 bytes`, () => G.canonicalJsonText(new TextEncoder().encode(c.text)), c.json);
    });
  }

  R.eq("layers.views", "view id", toHex(G.viewId(fromHex(layer.views.seq), [[G.KIND_MASK, fromHex(layer.views.mask)]])), layer.views.id);
  R.eq("layers.views", "receipt input is the view's sequence", toHex(xid), layer.views.seq);

  for (const v of layer.aliases) {
    const codes = G.normalize(v.letters, v.profile).codes;
    R.eq("layers.aliases", `refget ${v.letters} (profile ${v.profile})`, G.refgetId(codes, v.profile), v.refget);
    R.eq("layers.aliases", `md5 ${v.letters} (profile ${v.profile})`, G.md5Id(codes, v.profile), v.md5);
  }

  {
    const g = "layers.mask_layer", v = layer.mask_layer;
    let ms;
    if (R.check(g, "sequence from its recipe", () => {
      ms = recipeCodes(v.pieces, G.DNA);
      return toHex(G.keccak256(ms)) === v.codes_keccak || "codes_keccak differs";
    })) {
      const t = G.buildTree(ms, G.DNA);
      R.eq(g, "seq_id", toHex(t.id), v.seq_id);
      R.eq(g, "cuts", t.cuts, v.cuts);
      const recs = G.maskTrack(t.cuts, v.runs);
      R.eq(g, "records", recs.map(toHex), v.records);
      R.eq(g, "id", toHex(G.buildRtree(G.KIND_MASK, recs).id), v.id);
      R.eq(g, "runs read back", G.maskTrackRuns(t.cuts, v.records.map(fromHex)), G.mergeRuns(v.runs));
      R.eq(g, "buildMaskLayer", toHex(G.buildMaskLayer(t, v.runs).id), v.id);
    }
  }

  {
    const g = "layers.mask_bitmap", v = layer.mask_bitmap;
    const { codes, mask } = G.normalize("nN".repeat(8192), G.DNA);
    const t = G.buildTree(codes, G.DNA);
    R.eq(g, "seq_id", toHex(t.id), v.seq_id);
    R.eq(g, "cuts", t.cuts, v.cuts);
    R.eq(g, "runs", mask.length, v.runs);
    const recs = G.maskTrack(t.cuts, mask);
    R.eq(g, "record_bytes", recs[0].length, v.record_bytes);
    R.eq(g, "record_keccak", toHex(G.keccak256(recs[0])), v.record_keccak);
    R.eq(g, "id", toHex(G.buildRtree(G.KIND_MASK, recs).id), v.id);
    R.eq(g, "bitmap parses back to the runs", () => G.parseMaskRecord(recs[0], 16384).length, 8192);
  }

  {
    const g = "layers.mask_records", v = layer.mask_records;
    v.accept.forEach((a, k) => {
      R.eq(g, `accept ${k} parse`, () => G.parseMaskRecord(fromHex(a.record), a.leaf_len), a.runs);
      R.eq(g, `accept ${k} encode`, toHex(G.maskRecord(a.runs, a.leaf_len)), a.record);
    });
    v.reject.forEach((r, k) => {
      R.throws(g, `reject ${k} (${r.why})`, () => G.parseMaskRecord(fromHex(r.record), r.leaf_len), G.RecordError);
    });
  }
}

// ------------------------------------------------------------------------------- cross-check with Python
function crosscheck(R, exp, files) {
  const g = "crosscheck";
  for (const f of exp.files) {
    const res = G.fastaIds(files[f.file], f.profile, { trees: true });
    R.eq(g, `${f.file}: assembly id`, res.assemblyId, f.assembly_id);
    R.eq(g, `${f.file}: record names`, res.records.map((r) => r.name), f.records.map((r) => r.name));
    f.records.forEach((e, k) => {
      const r = res.records[k];
      if (!r) return;
      const L = `${f.file}:${e.name}`;
      R.eq(g, `${L} id, n, leaves, depth`, [r.id, r.n, r.leaves, r.depth], [e.id, e.n, e.leaves, e.depth]);
      R.eq(g, `${L} soft-mask and view ids`, [r.maskId, r.viewId, r.maskRuns], [e.mask_id, e.view_id, e.mask_runs]);
      R.eq(g, `${L} refget and md5`, [r.refget, r.md5], [e.refget, e.md5]);
      R.eq(g, `${L} cuts`, r.tree.cuts, e.cuts);
      const topObj = r.tree.object(r.tree.top);
      R.eq(g, `${L} CID of the top object`, r.tree.depth === 0 ? G.leafCid(topObj) : G.nodeCid(topObj), e.top_cid);
      if (e.proof) {
        R.check(g, `${L} range proof byte-identical`, () => JSON.stringify(G.prove(r.tree, e.proof.start, e.proof.end)) === JSON.stringify(e.proof) || "differs");
        R.eq(g, `${L} Python range proof verifies`, () => toHex(G.verifyProof(e.proof).codes), toHex(r.codes.subarray(e.proof.start, e.proof.end)));
      }
    });
  }
  const dna = G.fastaIds(files[exp.files[0].file], G.DNA, { trees: true });
  const byId = {};
  for (const r of dna.records) byId[r.id] = r;
  for (const d of exp.derivations) {
    R.eq(g, `derivation ${d.op} ${d.params}`, () => {
      const src = byId[d.input];
      const out = G.derive(d.op, [{ profile: G.DNA, codes: src.codes, id: fromHex(d.input) }], fromHex(d.params));
      return [toHex(out.output), toHex(out.receipt)];
    }, [d.output, d.receipt]);
  }
  const dl = exp.delta;
  const base = byId[dl.base].codes;
  const edits = dl.edits.map(([p, dd, s]) => ({ pos: p, del: dd, ins: G.normalize(s, G.DNA).codes }));
  R.eq(g, "delta records", G.toRecords(edits, "nuc").map(toHex), dl.records);
  R.eq(g, "delta id", toHex(G.buildDelta(edits, "nuc").id), dl.id);
  R.eq(g, "delta result id and APPLY receipt", () => {
    const out = G.derive("apply", [{ profile: G.DNA, codes: base, id: fromHex(dl.base) }], fromHex(dl.id),
      { resolveDelta: () => dl.records.map(fromHex) });
    return [toHex(out.output), toHex(out.receipt)];
  }, [dl.result_id, dl.receipt]);
  R.eq(g, "normalized script", () => G.normalizeEdits(base, edits).map((e) => [e.pos, e.del, G.render(e.ins, G.DNA)]), dl.normalized);
}

// ------------------------------------------------------------------------------- self-tests
// Known answers computed with Python's hashlib and pycryptodome for messages of byte i = 7i + 3,
// at every padding boundary of the three hashes.
const HASH_KAT = [
  [0, "c5d2460186f7233c927e7db2dcc703c0e500b653ca82273b7bfad8045d85a470", "cf83e1357eefb8bdf1542850d66d8007d620e4050b5715dc83f4a921d36ce9ce47d0d13c5d85f2b0ff8318d2877eec2f63b931bd47417a81a538327af927da3e", "d41d8cd98f00b204e9800998ecf8427e"],
  [1, "69c322e3248a5dfc29d73c5b0553b0185a35cd5bb6386747517ef7e53b15e287", "e45bf5817ddf94aa2f7a407071f0eedc6beb98f768b4cd33d1176d44d1563a45a5d7212290eb7670c6786b13591aedac86478993895e8b24e612014abaa6ba04", "8666683506aacd900bbd5a74ac4edf68"],
  [3, "7d228cdb40e661b0731cd20c876de675137701233a19b450a36e53a053407a22", "8853167ab14c043919981a6409307ef68b5b726f4b80dcab259daa24b7cabcb8b4bbfd3e2e36ed98465059661f672e6529cdcc673e7eabfa78dd3186745b112a", "c9aee4810523ef8658121b8d492c6b41"],
  [55, "152cc5298108a3ec3a26e0c5aead9c2770c184a6bdf87eb087716b185c8e2238", "14fd424b1fcadee624da946ab03f7e1def7c0d6e00f689594319881a26ff30b875ba4c622ac13100c8cc784c9c2eb23159aecbb4a02e3999062f551193e2b256", "52c0e574e1198de5fe3f8f11440dcb1b"],
  [56, "515efa1a7d43f655443dff20ec3f7e75e2af9ec2415ca813d21d0918a0e70fa2", "480fa85be41ef55a41208ca28ffc8743c91cf7d24758defe6f95bfb16de614fc86b701034896b047dd571de4318853d80e0809df162f1752cb26da6ddb94a0dd", "46c9907fc908ee68b1e7b8e71286a518"],
  [63, "48d8e506b57c81c8257a8e1da7f04610191ef05bf96fa9dc4fb9bca39bbed2c6", "ecd42a703a4e93e163d60d55e3785b1a763838b0351bc2e6f7c94b4bfb24f9aa15da5d744ebcebe11f0fc4315d45ba3a047b6e60e07448357f2795bf34b73502", "a62f6d59e837867693f042f5b8f5a236"],
  [64, "0251cf13aa5b18f1cbda7cddbe85f3dc536fc93df590c2d20ca9b28af1ed2c39", "8f3cc30b3fb5bf963688a46488249248ac2c67f0f85a145233c6c1e3c16dcd1df634c07d1d31da02576f65b9cf64e1c3fdb318b689b8a14e2e9552bcf30fb133", "7160b8fb5e9e4023d549c3971fbaeead"],
  [65, "b3ee368701a0d7056be60b0a489e173d9dc8621640d734693858e846d30c3f65", "22050d1b2c5bd016c4b04c3e84f513ffbbbc057f83dc9ab196fee6684e5ee19d98b84c6538b3c5e1fc67dbc484e9d0a198254e41d0fa0cf5106991e106632419", "70bd662e7aefbda85a0f7244167b7897"],
  [111, "ef899f7c886f8346795773c2d1e3a84de067fc6e2b672cc7a02fcf83b34458c0", "68cffa6d0d76f309c9ce0d35280939f8e25990c43b7b086ccdf709be35b07d4ddba599541ff2b1c19d34ea49aeafb9659adb7ac3c0b078bb30a22d57fc6687ef", "13f00cb15f0c3fe588d1c17cde14b38f"],
  [112, "15e68db0e4bef8617614d7fab5b43f98e4a55c08d7735b7bcd45cd6e9c9d6abc", "d0865c524d1dddf7c23b799c413f5adcd7caefd3f66a9b49750ec81066012c25a8bcf94ddea6dc525691673097ca40e0101e897fc97218cfdb0704084e2bef4b", "5fe6a9f76b541ec645559589da9a088a"],
  [119, "6bd3dba8f28ba838e19fdee3665bd85c803c09083865f1a6819593d399eb8239", "236bdd7f38a611b5014b239245c381ae5d20a96f1e5b3178227c00056b7fa8c44ef54880085d82b7e20cd65f2bfda1326696c3f94a6a5bad0cb5ce289aa46167", "e84905d4214f4d1ca56c2cdcc152b143"],
  [120, "cc8611360eac70a3fb46383305cb0c4896daadba8605f33f12f224d8c31073c2", "4bd16fefaa35cc2df9fbb8ff379ec04a4070ffd5d4992574af239fa175534df87cbedceeb96be08e15090a78b83a328a2900c5411683ab47bab914591048548f", "e3eb5a6c8669ea01a8c185b8abc8a5dc"],
  [127, "fa3cd4a949bae0f7690ff5c8cbc6dc0332d192d790ab4d80dc97ba37b6569deb", "e0b6a20f1c0c88970a9340152cd5a1c1ecf3d3b8de55102741879438079473540133b812706e5dbec322c8c9523b6fc8c6d16ee626e87ad5fe3d2916afedc369", "acce2474d6cc8302120d09c818d17ef7"],
  [128, "1c51c71b758998e7b841d7abde03b6f2b3e76b0313ed687269c30e16bb3aa488", "99b16f17aa0b969a5b8f08f367719d516e330ccd2660b6f0688ec031dbc783de50a1cd185a2568dba75070a2403d17d4741d163578515dfd2ff756ddfe4d47b1", "10b2da1a82f16d99a81a7203fe9f02cb"],
  [135, "00ef96af9cf4b24c7f269d922294444a197d0a33638c2e56634c57e892103a8f", "92ea4f33027b1f30cdd832cdbbc95bb7b7e0fbb66286963e1c9e385c6bfcafd644feff931a7e9732f2f13e8ce025760175fd8cfb3a090c63e097c2a4c04874c7", "3f60e7e290ce1e941cfa3fd7fc031695"],
  [136, "742061bcad767ed4c4f5883b1dcb1aad11afdcc140dc469d953759b127b9f9ed", "feda015161b3191cd3e722e2b201d8929c8f8d069ffdd457b5576c8203b672ef724adaa1528ea1e79ed7d8e59f6f3e53c48aea75ddbdbe909ffe2963dd6f1b37", "cd62db9573f2e9e2dc335b7b91f4ccfa"],
  [137, "e3371f61e770abf254c34239c3b0099ad90594507415bc81dd0a10b9692bbf2a", "9845dde5baca2e2eba4ddec6e2609c99d2da206b61aaf425f09e2063373e9567690b770aa93af31a4c32a68519272a33e245511350c5f99b15c0f91708a2317c", "0014c7743d2ebc2cf8539344087678fb"],
  [200, "66d2cdf3ab4c5bd3c75add9b60b14ac5b7789534fa2da3f348853b847359a3a0", "cca3c0276046ef9f2897bdfc3ec330f77f4959914b1462bd581b232ddb3e9aa98acf5f5a2b21c7f49d2e43721daa61a2b5cee6af6052dfeb766e66ddb0d1719c", "4c79b81ac94bad7a875519ce6b964c66"],
  [271, "4401c4afbe16ff911bdbf2d38e556e5b861f3fdf0f9d4306b1c46f6ae4f73584", "5a7a71185688dd4c3b10b2eec1443a1819bdf895762226f0bf6b9176cb4a03ac41cf1cb66e7f984372a3ff4755d1ce4731ebd5153568d2290acfa1ae6876e779", "0fb4c169a56e0c85014a47785f49fc9c"],
  [272, "ac141fd7b0a0ffcd2e967254d508da3ec616596493c36fa304425647d90e6de5", "bff35287da9c1a310c82b0ad0a844d3332757cdf0213e3015c29587a1c76f9903716b9f58ec9939ed8a31983a89b03d5f481d663d03232640feff996c0aebd42", "2b1a8899ef2cd96d0828887f1cbb2571"],
  [1000, "80cdc8dd52cbb3dbaea8f383209893fa2bb52efbd5aedbb4b26dcfe307fcdc9b", "00e36fccf193e59697a92b5ab24666ce6326d7fa16bf10832d0991ddc591112e9dfa6a636950ed9c4d67344a760654c2ff7785e1d60094d651038735b5dccabd", "10046f077f2082ac19676b8079f1cb1a"],
  [5000, "824a5ee6f1075dbe1500a4f8696fbfe69a13d0fa0310692c5271547474dfaea8", "a7875d841eb26ba90ecce80cc9b5add3a7c3ea2574fb6a948eec3983862c0b653682fa1cd70220a4cee488f40e8d9ee124715075eae3426c7638efe40bed45a4", "33d9712cc5eb0bf18a41ed54a908e412"],
];

function selfTests(R) {
  const g = "self";
  for (const [len, k, s, m] of HASH_KAT) {
    const msg = new Uint8Array(len);
    for (let i = 0; i < len; i++) msg[i] = (7 * i + 3) & 255;
    R.check(g, `hash KAT ${len} bytes`, () => {
      const inc = new G.Keccak256();
      for (let i = 0; i < len; i += 37) inc.update(msg.subarray(i, i + 37));
      const got = [G.hexOf(G.keccak256(msg)), G.hexOf(inc.digest()), G.hexOf(G.sha512(msg)), G.hexOf(G.md5(msg))];
      return same(got, [k, k, s, m]) || `got ${got.join(" ")}`;
    });
  }
  // leaf codec round trips on segments of every family, drawn from the vectors' byte stream
  const rnd = stream(2024, 30 * 700);
  for (let t = 0; t < 30; t++) {
    const fam = ["nuc", "aa", "byte"][t % 3];
    const src = rnd.subarray(700 * t, 700 * t + 700);
    const n = ((src[0] << 8) | src[1]) % 601;
    const codes = new Uint8Array(n);
    for (let i = 0; i < n; i++) {
      const b = src[2 + i];
      codes[i] = fam === "nuc" ? (b < 230 ? [1, 2, 4, 8][b & 3] : b & 15) : fam === "aa" ? b % 28 : 33 + (b % 94);
    }
    R.check(g, `leaf round trip ${t} (${fam}, ${n})`, () => {
      const leaf = G.encodeLeaf(fam, codes);
      const d = G.decodeLeaf(leaf);
      if (d.family !== fam || !G.equalBytes(d.codes, codes)) return "decode(encode(x)) != x";
      for (let i = 0; i < n; i += 7) if (G.leafSymbol(leaf, i) !== codes[i]) return "leafSymbol mismatch at " + i;
      return true;
    });
  }
  // canonical JSON (reference output from Python's json.dumps)
  R.eq(g, "canonical JSON escapes, nesting and integers at ±(2^53 - 1)",
    G.canonicalJson({ b: [1, true, null, 'x"y\\z\n\u0001\u007f'], a: { d: 9007199254740991n, c: -9007199254740991 } }),
    '{"a":{"c":-9007199254740991,"d":9007199254740991},"b":[1,true,null,"x\\"y\\\\z\\n\\u0001\\u007f"]}');
  R.eq(g, "canonical JSON escapes non-ASCII per UTF-16 code unit", G.canonicalJson({ s: "café \u{1f9ec}" }), '{"s":"caf\\u00e9 \\ud83e\\uddec"}');
  R.throws(g, "canonical JSON refuses floats", () => G.canonicalJson({ a: 1.5 }));
  R.throws(g, "canonical JSON refuses BigInts beyond 2^53 - 1", () => G.canonicalJson({ a: 2n ** 53n }));
  R.throws(g, "canonical JSON refuses a non-ASCII key", () => G.canonicalJson({ "é": 1 }));
  R.throws(g, "canonical JSON refuses an unpaired surrogate", () => G.canonicalJson(["a\ud800"]));
  R.throws(g, "canonical JSON refuses undefined and functions", () => G.canonicalJson({ a: undefined }));
  R.throws(g, "canonical JSON text refuses an integral float (1.0), as the reference does", () => G.canonicalJsonText('{"a": 1.0}'));
  R.throws(g, "canonical JSON text refuses an exponent (1e2), as the reference does", () => G.canonicalJsonText("[1e2]"));
  R.eq(g, "canonical JSON text keeps -0 as 0 and digits inside strings", () => G.canonicalJsonText('{"b": "1.5e3", "a": -0}'), '{"a":0,"b":"1.5e3"}');
  R.throws(g, "canonical JSON refuses an array hole", () => G.canonicalJson([1, , 2]), G.GsqError);    // eslint-disable-line no-sparse-arrays
  R.throws(g, "canonical JSON refuses a cycle with a GsqError", () => { const a = []; a.push(a); return G.canonicalJson(a); }, G.GsqError);
  R.throws(g, "canonical JSON text refuses nesting deeper than the stack with a GsqError",
    () => G.canonicalJsonText("[".repeat(300000) + "]".repeat(300000)), G.GsqError);
  R.throws(g, "canonical JSON text refuses an unterminated string", () => G.canonicalJsonText('"' + '\\"'.repeat(50000)), G.GsqError);
  R.eq(g, "canonical JSON text: true, false and escapes next to digits are not floats",
    () => G.canonicalJsonText('[true,false,"1.5\\"e2\\\\",-7,{"e":"E."}]'), '[true,false,"1.5\\"e2\\\\",-7,{"e":"E."}]');
  // §10.1 nesting: at most 32 deep, for values and texts alike
  const nest = (d) => (d === 0 ? 1 : [nest(d - 1)]);
  const nestObj = (d) => (d === 0 ? 1 : { a: nestObj(d - 1) });
  R.eq(g, "canonical JSON takes arrays 32 deep", () => G.canonicalJson(nest(32)), "[".repeat(32) + "1" + "]".repeat(32));
  R.throws(g, "canonical JSON refuses arrays 33 deep", () => G.canonicalJson(nest(33)), G.GsqError);
  R.eq(g, "canonical JSON takes objects 32 deep", () => G.canonicalJson(nestObj(32)).length, 32 * 6 + 1);
  R.throws(g, "canonical JSON refuses objects 33 deep", () => G.canonicalJson(nestObj(33)), G.GsqError);
  R.throws(g, "canonical JSON text refuses objects 33 deep", () => G.canonicalJsonText(JSON.stringify(nestObj(33))), G.GsqError);
  R.throws(g, "canonical JSON text refuses mixed nesting 33 deep", () => G.canonicalJsonText('{"a":' + "[".repeat(32) + "]".repeat(32) + "}"), G.GsqError);
  // §10.1 readers: repeated keys (compared after unescaping), byte-order marks, UTF-8
  R.throws(g, "metadata text refuses a key repeated through an escape", () => G.parseMetadataJson('{"\\u0041": 1, "A": 2}'), G.GsqError);
  R.throws(g, "metadata text refuses a key repeated in a nested object", () => G.parseMetadataJson('[{"a": {"b": 1, "c": [], "b": 2}}]'), G.GsqError);
  R.eq(g, "metadata text takes one key in sibling objects and a key equal to a value",
    () => G.canonicalJsonText('[{"a": "a", "b": "a"}, {"a": {"a": 1}}, {"a": 2}]'), '[{"a":"a","b":"a"},{"a":{"a":1}},{"a":2}]');
  R.throws(g, "metadata text refuses a leading byte-order mark (string)", () => G.parseMetadataJson("﻿{}"), G.GsqError);
  R.throws(g, "metadata text refuses a leading byte-order mark (bytes)", () => G.parseMetadataJson(Uint8Array.of(0xef, 0xbb, 0xbf, 0x31)), G.GsqError);
  R.eq(g, "metadata text takes U+FEFF inside a string", () => G.canonicalJsonText('["﻿"]'), '["\\ufeff"]');
  R.eq(g, "metadata text takes UTF-8 bytes", () => G.canonicalJsonText(new TextEncoder().encode('{"k": "café 😀"}')), '{"k":"caf\\u00e9 \\ud83d\\ude00"}');
  R.throws(g, "metadata text refuses an encoded surrogate (bytes)", () => G.parseMetadataJson(Uint8Array.of(0x22, 0xed, 0xa0, 0x80, 0x22)), G.GsqError);
  R.throws(g, "metadata text refuses a value that is not text", () => G.parseMetadataJson(42), G.GsqError);
  R.check(g, "metadata text reads -0 as the integer 0", () => Object.is(G.parseMetadataJson("[-0]")[0], 0));
  R.eq(g, "metadata text: comments, trailing commas, NaN, single quotes and leading zeros refused",
    () => ["[1]//", "/*x*/[1]", "[1,]", "{\"a\":1,}", "[NaN]", "['a']", "[00]", "[-01]", "[+1]", "[.5]", "[1.]", "[0x1]"].filter((t) => {
      try { G.parseMetadataJson(t); return true; } catch (e) { return !(e instanceof G.GsqError); }
    }), []);
  // §9, §11 rules (the reference applies them too)
  R.eq(g, "refget of TEXT with lowercase letters is undefined (§11)", G.refgetId(G.normalize("HelloWorld", G.TEXT).codes, G.TEXT), null);
  R.throws(g, "CONVERT DNA -> DNA refused (§9)", () => G.runOp("convert", [{ profile: G.DNA, codes: Uint8Array.of(1, 2) }], Uint8Array.of(1)));
  // malformed verifier input is a verdict (a GsqError), never a crash of another kind
  R.throws(g, "verifyProof({}) is a GsqError", () => G.verifyProof({}), G.GsqError);
  R.throws(g, "verifyProof(null) is a GsqError", () => G.verifyProof(null), G.GsqError);
  R.throws(g, "verifyPath with garbage is a GsqError", () => G.verifyPath({ id: 1 }, { nodes: 5 }), G.GsqError);
  R.throws(g, "verifyIndex({}) is a GsqError", () => G.verifyIndex({}), G.GsqError);
  R.throws(g, "verifyLookup({}) is a GsqError", () => G.verifyLookup({}, "k"), G.GsqError);
  {
    const t = G.buildTree(G.normalize("N".repeat(5 * 16384), "dna").codes, "dna");
    const pr = G.prove(t, 0, t.n);
    const distinctNodes = new Set(t.levels.slice(1).flatMap((l) => l.map((it) => G.hkey(it.hash)))).size;
    R.eq(g, "a proof of identical leaves carries each object once", [pr.leaves.length, pr.nodes.length], [1, distinctNodes]);
    R.throws(g, "maxRange caps the claimed range", () => G.verifyProof(pr, { maxRange: 1000 }), G.ProofError);
    R.eq(g, "the same proof verifies without the cap", () => G.verifyProof(pr).codes.length, 5 * 16384);
    R.eq(g, "and under the browser app's cap (20,000,000)", () => G.verifyProof(pr, { maxRange: 20000000 }).codes.length, 5 * 16384);
    R.throws(g, "a maxRange that is not an integer is refused, not ignored", () => G.verifyProof(pr, { maxRange: "lots" }), G.GsqError);
    const pp = G.pathProof(t, 12345);
    R.eq(g, "verifyPath takes the seven-field form of proof_reject in one object", () =>
      G.verifyPath({ id: toHex(t.id), profile: t.profile, n: t.n, top: toHex(t.top), ...pp }).code, 15);
  }
  {
    // anyone can make a valid id for any n: a header claiming 2^52 symbols with no objects must be
    // refused without first allocating anything sized by the claim
    const top = new Uint8Array(32).fill(7), n = 2 ** 52;
    const forged = { gsq: 3, kind: "range", id: toHex(G.seqId(G.DNA, n, top)), profile: 1, n, top: toHex(top), start: 0, end: n, nodes: [], leaves: [] };
    R.throws(g, "a forged header with a huge range and no objects is refused cheaply", () => G.verifyProof(forged), G.ProofError);
  }
  // FASTA parsing edge cases (gl1seq/fasta.py semantics)
  R.eq(g, "FASTA: preamble ignored, names, CRLF, empty record, unnamed header", () =>
    G.parseFasta("junk\n>a desc here\r\nAC\r\n\r\nGT \n>\nN\n>b\n").map((r) => [r.name, r.description, G.bytesToAscii(r.seq)]),
  [["a", "desc here", "ACGT"], ["seq", "", "N"], ["b", "", ""]]);
  R.eq(g, "FASTA: a name ends at the first ASCII whitespace byte (space, tab, VT, FF, CR), as samtools reads it", () =>
    G.parseFasta(">chr1  AC:1\nA\n>t1\tdesc\r\nA\n>t2\x0bx\nC\n>t3\x0cy\nG\n>t4\rz\nT\n>t5\x1cno\nA\n").map((r) => [r.name, r.description]),
  [["chr1", " AC:1"], ["t1", "desc"], ["t2", "x"], ["t3", "y"], ["t4", "z"], ["t5\x1cno", ""]]);
  R.eq(g, "FASTA: headers stripped first; each byte >= 0x80 one U+FFFD (a UTF-8 no-break space does not end a name)", () =>
    G.parseFasta(new Uint8Array([...">  \tlead d \nA\n>chr"].map((c) => c.charCodeAt(0)).concat(
      [0xc3, 0xa9], [..." x\nC\n>u"].map((c) => c.charCodeAt(0)), [0xc2, 0xa0], [..."v\nG\n> \t \r\nT\n"].map((c) => c.charCodeAt(0)))))
      .map((r) => [r.name, r.description]),
  [["lead", "d"], ["chr��", "x"], ["u��v", ""], ["seq", ""]]);
  R.eq(g, "FASTA ids: duplicate names refuse the assembly", () => {
    const r = G.fastaIds(">x\nACGT\n>x\nACGT\n", "dna");
    return [r.assemblyId, !!r.assemblyError, !!r.records[1].error];
  }, [null, true, true]);
  // varint and record edge cases
  R.throws(g, "varint of 2^64 refused", () => G.uvarint(2n ** 64n), G.DeltaError);
  R.throws(g, "11-byte varint refused", () => G.readUvarint(fromHex("0xffffffffffffffffff7f"), 0), G.DeltaError);
  R.throws(g, "varint above 2^64 - 1 refused", () => G.readUvarint(fromHex("0xffffffffffffffffff02"), 0), G.DeltaError);
  R.eq(g, "a delta record deleting 2^64 - 1 codes decodes exactly", () =>
    String(G.decodeRecord(G.encodeRecord(7, 2n ** 64n - 1n, -5, 0, new Uint8Array(0))).del), String(2n ** 64n - 1n));
  R.throws(g, "and fits no script", () => G.fromRecords([G.encodeRecord(7, 2n ** 64n - 1n, 0, 0, new Uint8Array(0))]), G.DeltaError);
  R.throws(g, "edit beyond the base refused by apply", () => G.apply(Uint8Array.of(1, 2, 3), [{ pos: 2, del: 2, ins: new Uint8Array(0) }]), G.DeltaError);
  R.throws(g, "overlapping edits refused", () => G.canonicalize([{ pos: 1, del: 3 }, { pos: 2, del: 1 }]), G.DeltaError);
  R.eq(g, "touching edits merged", () => edits3(G.canonicalize([{ pos: 3, del: 0, ins: Uint8Array.of(2) }, { pos: 1, del: 2, ins: Uint8Array.of(1) }])), [[1, 2, "0x0102"]]);
}

// ------------------------------------------------------------------------------- driver
const FILES = [["core_vectors.json", "core."], ["layer_vectors.json", "layers."], ["extra_vectors.json", "extra."],
  ["splice_vectors.json", "splice."]];

/**
 * Runs everything. `load(path)` returns the text of a file relative to the repository root
 * (default: fetch relative to this module). Returns the Results.
 */
export async function runAll(load) {
  const root = new URL("../../../", import.meta.url);
  load = load || (async (p) => {
    const r = await fetch(new URL(p, root));
    if (!r.ok) throw new Error(`cannot load ${p}: HTTP ${r.status}`);
    return r.text();
  });
  const R = new Results();
  const t0 = performance.now();
  coreGroups(R, parseJsonLossless(await load("tests/vectors/core_vectors.json")));
  layerGroups(R, parseJsonLossless(await load("tests/vectors/layer_vectors.json")));
  runExtra(R, parseJsonLossless(await load("tests/vectors/extra_vectors.json")));
  const splice = parseJsonLossless(await load("tests/vectors/splice_vectors.json"));
  const spliceInputs = runSplice(R, splice);
  const exp = JSON.parse(await load("ports/js/fixtures/crosscheck_expected.json"));
  const files = {};
  for (const f of exp.files) files[f.file] = new TextEncoder().encode(await load("ports/js/fixtures/" + f.file));
  crosscheck(R, exp, files);
  runFuzz(R, parseJsonLossless(await load("ports/js/fixtures/fuzz_expected.json")));
  let t1 = performance.now();
  runCertFuzz(R, parseJsonLossless(await load("ports/js/fixtures/cert_fuzz_expected.json"), { markFloats: true }), splice, spliceInputs);
  const tFuzz = performance.now() - t1;
  t1 = performance.now();
  runHistory(R, parseJsonLossless(await load("ports/js/fixtures/history_expected.json")), splice);
  R.note(`certificate fuzz ${Math.round(tFuzz)} ms; history fixture ${Math.round(performance.now() - t1)} ms`);
  selfTests(R);
  R.note(`the suite ran in ${Math.round(performance.now() - t0)} ms`);
  return R;
}

/** Text report: one line per group, a total per vector file, then ALL PASS or FAIL <n>. */
export function report(R) {
  const lines = [];
  for (const [name, g] of R.groups) lines.push(`${name} ${g.pass}/${g.pass + g.fail}${g.fail ? " FAIL" : ""}`);
  for (const [file, prefix] of FILES) {
    let p = 0, n = 0;
    for (const [name, g] of R.groups) if (name.startsWith(prefix)) { p += g.pass; n += g.pass + g.fail; }
    lines.push(`= ${file} ${p}/${n}`);
  }
  for (const [name, g] of R.groups) for (const f of g.failures) lines.push(`  ! ${name}: ${f}`);
  for (const n of R.notes) lines.push(`# ${n}`);
  lines.push(`# ${R.passed} checks passed, ${R.failed} failed`);
  lines.push(R.failed ? `FAIL ${R.failed}` : "ALL PASS");
  return lines.join("\n");
}
