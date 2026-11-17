// Every group of tests/vectors/extra_vectors.json (generator: tests/make_extra_vectors.py).

import * as G from "../gsq.mjs";
import { recipeCodes, stream } from "./recipes.mjs";

const { toHex, fromHex } = G;
const triples = (es) => es.map((e) => [e.pos, e.del, toHex(e.ins)]);
const fromTriples = (ts) => ts.map(([p, d, i]) => ({ pos: p, del: d, ins: fromHex(i) }));
const FAMILY = { 1: "nuc", 2: "nuc", 3: "aa", 4: "byte" };

/** The tree summary of make_extra_vectors.py, with its key order. */
export function treeSummary(t) {
  const nodes = t.levels.slice(1).flatMap((l) => l.map((it) => t.object(it.hash)));
  let maxChildren = 0;
  for (const x of nodes) maxChildren = Math.max(maxChildren, x[2]);
  return {
    n: t.n, id: toHex(t.id), top: toHex(t.top), depth: t.depth, leaves: t.leaves.length, cuts: t.cuts,
    leaf_hashes_keccak: toHex(G.keccak256(...t.leaves.map((it) => it.hash))),
    nodes_keccak: toHex(G.keccak256(...nodes)), node_count: nodes.length, max_children: maxChildren,
  };
}

function segmentation(R, cases) {
  const g = "extra.segmentation";
  for (const c of cases) {
    const fam = FAMILY[c.profile];
    const codes = recipeCodes(c.pieces, c.profile);
    const L = `profile ${c.profile}`;
    R.eq(g, `${L} tree`, () => treeSummary(G.buildTree(codes, c.profile)), c.tree);
    R.check(g, `${L} anchors at ${c.anchors.join(", ")}`, () => {
      const a = new Set(G.anchors(codes, fam));
      return c.anchors.every((p) => a.has(p)) || "missing anchor";
    });
    for (const s of c.segments) {
      R.eq(g, `${L} segment [${s.start}, ${s.end})`, () => {
        const seg = codes.subarray(s.start, s.end);
        return [G.leafIsValid(seg, fam, true), G.leafIsValid(seg, fam, false)];
      }, [s.valid_last, s.valid_nonlast]);
    }
  }
}

function bigTrees(R, cases) {
  const g = "extra.big_trees";
  for (const c of cases) {
    const L = `profile ${c.profile}, n=${c.tree.n}`;
    let codes, tree;
    if (!R.check(g, `${L} input and tree`, () => {
      codes = recipeCodes(c.pieces, c.profile);
      tree = G.buildTree(codes, c.profile);
      return true;
    })) continue;
    R.eq(g, `${L} tree summary`, treeSummary(tree), c.tree);
    R.check(g, `${L} local validity (checkTree)`, () => G.checkBuiltTree(tree) > 0);
    for (const p of c.range_proofs) {
      R.check(g, `${L} range proof [${p.start}, ${p.end}) verifies`, () =>
        G.equalBytes(G.verifyProof(p).codes, codes.subarray(p.start, p.end)) || "wrong codes");
      R.check(g, `${L} range proof [${p.start}, ${p.end}) byte-identical`, () =>
        JSON.stringify(G.prove(tree, p.start, p.end)) === JSON.stringify(p) || "differs");
    }
    const header = { id: c.tree.id, profile: c.profile, n: c.tree.n, top: c.tree.top };
    for (const pp of c.path_proofs) {
      R.eq(g, `${L} path proof ${pp.pos} verifies`, () => G.verifyPath(header, pp).code, pp.symbol);
      R.eq(g, `${L} path proof ${pp.pos} byte-identical`, () => G.pathProof(tree, pp.pos),
        { pos: pp.pos, nodes: pp.nodes, leaf: pp.leaf, leaf_offset: pp.leaf_offset });
    }
  }
}

function pages(R, cases) {
  const g = "extra.pages";
  cases.forEach((c, k) => {
    const L = `case ${k} (kind ${c.kind}, ${c.valid ? c.sizes.length + " records" : "invalid"})`;
    if (!c.valid) {
      R.throws(g, `${L} refused`, () => G.buildRtree(c.kind, c.records.map(fromHex)), G.GsqError);
      return;
    }
    // records are consecutive slices of stream(seed, sum(sizes)), sorted when the case says so
    const data = stream(c.seed, c.sizes.reduce((a, b) => a + b, 0));
    let o = 0;
    const recs = c.sizes.map((sz) => data.slice(o, (o += sz)));
    if (c.sorted ?? c.kind === G.KIND_SET) recs.sort(G.compareBytes);
    R.eq(g, L, () => {
      const rt = G.buildRtree(c.kind, recs);
      return [rt.pageEnds, toHex(rt.id)];
    }, [c.page_ends, c.id]);
  });
}

function leafDecode(R, cases) {
  cases.forEach((c, k) => {
    const L = `leaf ${k} (${c.leaf.slice(0, 18)}...)`;
    if (!c.ok) {
      R.throws("extra.leaf_decode", L + " rejected", () => G.decodeLeaf(fromHex(c.leaf)), G.LeafError);
    } else {
      R.eq("extra.leaf_decode", L, () => {
        const d = G.decodeLeaf(fromHex(c.leaf));
        return [d.family, toHex(d.codes)];
      }, [c.family, c.codes]);
    }
  });
}

function maskParse(R, cases, forms) {
  cases.forEach((c, k) => {
    const L = `record ${k} (${c.record.slice(0, 18)}, leaf_len ${c.leaf_len})`;
    if (!c.ok) R.throws("extra.mask_parse", L + " rejected", () => G.parseMaskRecord(fromHex(c.record), c.leaf_len), G.RecordError);
    else R.eq("extra.mask_parse", L, () => G.parseMaskRecord(fromHex(c.record), c.leaf_len), c.runs);
  });
  forms.forEach((f, k) => {
    R.eq("extra.mask_forms", `form ${k} (leaf_len ${f.leaf_len}, ${f.runs.length} runs) encode`, () => toHex(G.maskRecord(f.runs, f.leaf_len)), f.record);
    R.eq("extra.mask_forms", `form ${k} parse`, () => G.parseMaskRecord(fromHex(f.record), f.leaf_len), f.runs);
  });
}

// exact integers: the expected value may be a number or (beyond 2^53) a decimal string
const big = (x) => BigInt(x);

function deltaRecords(R, cases, varints) {
  cases.forEach((c, k) => {
    const L = `record ${k} (${c.record.slice(0, 18)}...)`;
    if (!c.ok) {
      R.throws("extra.delta_records", L + " rejected", () => G.decodeRecord(fromHex(c.record), { family: "nuc" }), G.DeltaError);
    } else {
      R.eq("extra.delta_records", L, () => {
        const d = G.decodeRecord(fromHex(c.record), { family: "nuc" });
        return [String(d.pos), String(big(d.del)), String(big(d.shift)), toHex(d.ins)];
      }, [String(c.pos), String(big(c.del)), String(big(c.shift)), c.ins]);
    }
  });
  varints.forEach((v, k) => {
    const L = `varint ${k} (${v.bytes})`;
    if (!v.ok) R.throws("extra.uvarint_decode", L + " rejected", () => G.readUvarint(fromHex(v.bytes), 0), G.DeltaError);
    else R.eq("extra.uvarint_decode", L, () => {
      const [val, end] = G.readUvarint(fromHex(v.bytes), 0);
      return [val.toString(), end];
    }, [v.value, v.end]);
  });
}

function normalizeEdits(R, cases) {
  cases.forEach((c, k) => {
    const base = fromHex(c.base);
    const es = fromTriples(c.edits);
    R.eq("extra.normalize_edits", `case ${k} script`, () => triples(G.normalizeEdits(base, es)), c.normalized);
    R.eq("extra.normalize_edits", `case ${k} single edits`, () =>
      c.single.map((_, i) => triples([G.normalizeEdit(base, es[i], [0, 3, 7, 100][i])])), c.single);
  });
}

function liftover(R, cases) {
  cases.forEach((c, k) => {
    const lf = new G.Lifter(fromTriples(c.edits));
    R.eq("extra.liftover", `case ${k} intervals`, () =>
      c.intervals.map((q) => [lf.interval(q.in[0], q.in[1], true), lf.interval(q.in[0], q.in[1], false)]),
    c.intervals.map((q) => [q.strict, q.loose]));
    R.eq("extra.liftover", `case ${k} points`, () => c.points.map(([x]) => [x, lf.point(x)]), c.points);
  });
}

function merges(R, cases) {
  cases.forEach((c, k) => {
    const base = fromHex(c.base);
    for (const [name, want] of Object.entries(c.results)) {
      R.eq("extra.merge3", `case ${k} prefer ${name}`, () => {
        const m = G.merge3(base, fromTriples(c.ours), fromTriples(c.theirs), name === "none" ? null : name);
        return { merged: m.merged === null ? null : triples(m.merged), conflicts: m.conflicts.length };
      }, want);
    }
  });
}

function derivations(R, d) {
  const g = "extra.derivations";
  R.eq(g, "codon table (4,096 IUPAC codons)", () => {
    const t = new Uint8Array(4096);
    for (let i = 0; i < 4096; i++) t[i] = G.translateCodon(i >> 8, (i >> 4) & 15, i & 15);
    return G.render(t, G.PROTEIN);
  }, d.codon_table);
  const codes = { x: G.normalize(d.x, G.DNA).codes, y: G.normalize(d.y, G.DNA).codes };
  const edits = fromTriples(d.delta_edits);
  const records = G.toRecords(edits, "nuc");
  R.eq(g, "delta id", toHex(G.buildDelta(edits, "nuc").id), d.delta_id);
  for (const c of d.cases) {
    const L = `${G.OP_NAMES[c.op]} ${c.inputs.map((x) => x.join("/")).join(" ")} ${c.params.slice(0, 20)}`;
    R.eq(g, L, () => {
      const inputs = c.inputs.map(([nm, p]) => ({ profile: p, codes: codes[nm] }));
      const ids = inputs.map((x) => toHex(G.buildTree(x.codes, x.profile).id));
      const out = G.runOp(c.op, inputs, fromHex(c.params), { resolveDelta: () => records });
      const oid = G.buildTree(out.codes, out.profile).id;
      return { input_ids: ids, output_profile: out.profile, output_codes_keccak: toHex(G.keccak256(out.codes)),
        output: toHex(oid), receipt: toHex(G.receiptId(c.op, ids.map(fromHex), fromHex(c.params), oid)) };
    }, { input_ids: c.input_ids, output_profile: c.output_profile, output_codes_keccak: c.output_codes_keccak,
      output: c.output, receipt: c.receipt });
  }
}

function metadata(R, m) {
  const g = "extra.metadata";
  m.canonical.forEach((c, k) => {
    R.eq(g, `canonical ${k}`, () => {
      const v = JSON.parse(c.input);
      return [G.canonicalJson(v), toHex(G.metaDigest(v)), G.canonicalJsonText(c.input), toHex(G.metaDigestText(c.input))];
    }, [c.canonical, c.digest, c.canonical, c.digest]);
  });
  for (const t of m.rejects) R.throws(g, `refused ${JSON.stringify(t).slice(0, 60)}`, () => G.parseMetadataJson(t), G.GsqError);
  for (const h of m.rejects_utf8) R.throws(g, `refused bytes ${h}`, () => G.parseMetadataJson(fromHex(h)), G.GsqError);
  m.text_accept.forEach((c, k) => {
    R.eq(g, `text accept ${k} ${JSON.stringify(c.text).slice(0, 40)}`, () =>
      [G.canonicalJsonText(c.text), toHex(G.metaDigestText(c.text)), G.canonicalJsonText(new TextEncoder().encode(c.text))],
    [c.canonical, c.digest, c.canonical]);
  });
  m.commits.forEach((c, k) => {
    R.eq(g, `commit with ${k} parents`, () =>
      toHex(G.commitId(fromHex(c.tree), c.parents.map(fromHex), fromHex(c.author), c.time, fromHex(c.meta))), c.id);
  });
  m.views.forEach((v, k) => {
    R.eq(g, `view with ${k} layers`, () => toHex(G.viewId(fromHex(v.seq), v.layers.map(([kd, id]) => [kd, fromHex(id)]))), v.id);
  });
}

function aliasesCids(R, aliases, cids) {
  for (const a of aliases) {
    R.eq("extra.aliases", `${JSON.stringify(a.letters)} profile ${a.profile}`, () => {
      const codes = G.normalize(a.letters, a.profile).codes;
      return [G.refgetId(codes, a.profile), G.md5Id(codes, a.profile)];
    }, [a.refget, a.md5]);
  }
  cids.forEach((c, k) => {
    R.eq("extra.cids", `${c.leaf ? "leaf" : "node"} ${k}`, () => (c.leaf ? G.leafCid(fromHex(c.object)) : G.nodeCid(fromHex(c.object))), c.cid);
  });
}

/** proof_reject: proofs every verifier must refuse (SPEC §6, §7). */
function proofReject(R, p) {
  const g = "extra.proof_reject";
  for (const c of p.range) {
    R.throws(g, `range: ${c.why}`, () => G.verifyProof(c.proof), G.GsqError);
    R.throws(g, `range: ${c.why} (with maxRange)`, () => G.verifyProof(c.proof, { maxRange: 20000000 }), G.GsqError);
  }
  for (const c of p.path) R.throws(g, `path: ${c.why}`, () => G.verifyPath(c), G.GsqError);
  for (const c of p.record) R.throws(g, `record: ${c.why}`, () => G.verifyIndex(c.proof), G.GsqError);
  for (const c of p.lookup) R.throws(g, `lookup: ${c.why}`, () => G.verifyLookup(c.result, fromHex(c.key)), G.GsqError);
}

/** Runs every group of extra_vectors.json into the Results object R. */
export function runExtra(R, x) {
  segmentation(R, x.segmentation);
  bigTrees(R, x.big_trees);
  pages(R, x.pages);
  leafDecode(R, x.leaf_decode);
  maskParse(R, x.mask_parse, x.mask_forms);
  deltaRecords(R, x.delta_records, x.uvarint_decode);
  normalizeEdits(R, x.normalize_edits);
  liftover(R, x.liftover);
  merges(R, x.merge3);
  derivations(R, x.derivations);
  metadata(R, x.metadata);
  aliasesCids(R, x.aliases, x.cids);
  proofReject(R, x.proof_reject);
}
