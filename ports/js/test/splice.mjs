// Every group of tests/vectors/splice_vectors.json (SPEC 3.1; generator: tests/make_splice_vectors.py):
// the inputs from their recipes, the id of every piece table (built as the concatenation),
// certificate and receipt verdicts, the binary encodings (exact bytes, round trips, refusals), the
// generators (certify, certifyReceipt, certifyRecompute) reproducing the vectors' certificates
// and bundles, the coordinate maps (segments, strict and loose lifts, origins) and the history
// bundles (summary, lifts, refusals). Also the self-tests of certify.mjs (group "self.certify").

import * as G from "../gsq.mjs";
import { recipeCodes, stream } from "./recipes.mjs";

const { toHex, fromHex } = G;

/** JSON text with object keys sorted (the vector file is written with sort_keys); BigInts as decimal strings. */
export function sortedJson(x) {
  return JSON.stringify(x, (k, v) => {
    if (typeof v === "bigint") return v.toString();
    if (v && typeof v === "object" && !Array.isArray(v)) {
      const o = {};
      for (const key of Object.keys(v).sort()) o[key] = v[key];
      return o;
    }
    return v;
  });
}

/** Where two certificates (or bundles) first differ, for failure messages. */
function firstDiff(a, b, path = "") {
  if (sortedJson(a) === sortedJson(b)) return null;
  if (a && b && typeof a === "object" && typeof b === "object") {
    if (Array.isArray(a) && Array.isArray(b) && a.length !== b.length) return `${path}: ${a.length} entries, want ${b.length}`;
    for (const k of new Set([...Object.keys(a), ...Object.keys(b)])) {
      const d = firstDiff(a[k], b[k], `${path}.${k}`);
      if (d) return d;
    }
  }
  const s = (x) => (x === undefined ? "undefined" : sortedJson(x).slice(0, 80));
  return `${path}: ${s(a)}, want ${s(b)}`;
}

const sameJson = (a, b) => firstDiff(a, b) === null || "differs at " + firstDiff(a, b);
const ms = (t) => `${Math.round(t)} ms`;

/** The codes of a piece table (pieces { tree, start, end } over `codesOf(tree)`, or { codes }). */
export function concatenation(pieces, codesOf) {
  let n = 0;
  for (const p of pieces) n += p.codes ? p.codes.length : p.end - p.start;
  const out = new Uint8Array(n);
  let o = 0;
  for (const p of pieces) {
    const src = p.codes || codesOf(p.tree).subarray(p.start, p.end);
    out.set(src, o);
    o += src.length;
  }
  return out;
}

/**
 * Runs every group of splice_vectors.json (groups "splice.*") and the self-tests ("self.certify").
 * Returns { inputs: name -> { codes, tree }, store: Map of every input object } for the fuzz cases.
 */
export function runSplice(R, v) {
  const t0 = performance.now();
  // ---------------------------------------------------------------- inputs, from their recipes
  const inputs = {};            // name -> { codes, tree }
  const store = new Map();      // every input object, by hkey
  const byTree = new Map();     // SeqTree -> codes
  for (const [name, inp] of Object.entries(v.inputs)) {
    const g = "splice.inputs";
    if (!R.check(g, `${name} from its recipe`, () => {
      const codes = recipeCodes(inp.recipe, inp.profile);
      const tree = G.buildTree(codes, inp.profile);
      for (const [k, x] of tree.objects) store.set(k, x);
      inputs[name] = { codes, tree };
      byTree.set(tree, codes);
      return true;
    })) continue;
    R.eq(g, `${name} id`, toHex(inputs[name].tree.id), v.input_ids[name]);
    R.eq(g, `${name} depth`, inputs[name].tree.depth, v.input_depths[name]);
  }
  const t1 = performance.now();
  const codesOf = (t) => byTree.get(t);

  // ---------------------------------------------------------------- piece tables, and the generator
  const accepted = new Map(v.certificates.accept.map((c) => [c.name, c.certificate]));
  let outSymbols = 0, tCertify = 0;
  for (const c of v.splice) {
    const g = "splice.splice";
    let pieces, tree;
    if (!R.check(g, `${c.name}: the concatenation of its pieces`, () => {
      pieces = c.pieces.map((p) => ("codes" in p ? { codes: fromHex(p.codes) } : { tree: inputs[p.input].tree, start: p.start, end: p.end }));
      tree = G.buildTree(concatenation(pieces, codesOf), c.profile);
      outSymbols += tree.n;
      return true;
    })) continue;
    R.eq(g, `${c.name} output n, top and id`, [tree.n, toHex(tree.top), toHex(tree.id)], [c.output.n, c.output.top, c.output.id]);
    const ta = performance.now();
    R.check("splice.certify", `${c.name}: certify writes the vector's certificate`, () => sameJson(G.certify(store, pieces, tree), accepted.get(c.name)));
    tCertify += performance.now() - ta;
  }
  const t2 = performance.now();

  // ---------------------------------------------------------------- certificates
  let tVerify = 0;
  for (const c of v.certificates.accept) {
    const g = "splice.certificates";
    const ta = performance.now();
    let s;
    if (!R.check(g, `accept ${c.name}`, () => {
      s = G.verifyCertificate(c.certificate);
      return (s.output === c.certificate.output.id && s.n === c.certificate.output.n) || "wrong output in the summary";
    })) continue;
    tVerify += performance.now() - ta;
    if (c.walk) {
      // the reference's counts of the walk, and the step budget at its edge (SPEC §9.1 "Work bounds")
      R.eq(g, `${c.name}: the walk takes the reference's steps and compares its symbols`, [s.steps, s.symbols_compared],
        [c.walk.steps, c.walk.symbols_compared]);
      R.check(g, `accept ${c.name} under maxSteps = the ${c.walk.steps} steps it takes`, () =>
        G.verifyCertificate(c.certificate, { maxSteps: c.walk.steps }).steps === c.walk.steps);
      if (c.walk.steps > 0) {
        R.throws(g, `refuse ${c.name} under maxSteps = ${c.walk.steps - 1}`, () =>
          G.verifyCertificate(c.certificate, { maxSteps: c.walk.steps - 1 }), G.CertError);
      }
    }
    R.check(g, `accept ${c.name} under maxSymbols = the ${s.symbols_compared} symbols it compares`, () =>
      G.verifyCertificate(c.certificate, { maxSymbols: s.symbols_compared }).symbols_compared === s.symbols_compared);
    if (s.symbols_compared > 0) {
      R.throws(g, `refuse ${c.name} under maxSymbols = ${s.symbols_compared - 1}`, () =>
        G.verifyCertificate(c.certificate, { maxSymbols: s.symbols_compared - 1 }), G.CertError);
    }
  }
  for (const c of v.certificates.reject) {
    R.throws("splice.certificates", `reject ${c.name} (${c.why})`, () => G.verifyCertificate(c.certificate), G.CertError);
    // the encoder refuses what the verifier refuses at parsing (SPEC §6.1): it never accepts one the verifier refuses there
    R.check("splice.certificates", `${c.name}: the binary encoder refuses it, or the decoded form is refused too`, () => {
      let b;
      try {
        b = G.encodeCertificate(c.certificate);
      } catch (e) {
        return e instanceof G.BinaryError || `threw ${e && e.name}`;
      }
      try {
        G.verifyCertificate(b);
      } catch (e) {
        return e instanceof G.CertError || `threw ${e && e.name}`;
      }
      return "encoded, and the binary form verifies";
    });
  }

  // ---------------------------------------------------------------- certified receipts
  for (const c of v.receipts.accept) {
    R.check("splice.receipts", `accept ${c.name}`, () => {
      const s = G.verifyReceiptBundle(c.bundle);
      if (s.receipt !== c.bundle.receipt) return "wrong receipt";
      return c.assumes_canonical === undefined || JSON.stringify(s.assumes_canonical) === JSON.stringify(c.assumes_canonical) ||
        `assumes ${JSON.stringify(s.assumes_canonical)}, want ${JSON.stringify(c.assumes_canonical)}`;
    });
  }
  for (const c of v.receipts.reject) {
    R.throws("splice.receipts", `reject ${c.name} (${c.why})`, () => G.verifyReceiptBundle(c.bundle), G.CertError);
  }
  // the receipt generators reproduce the vectors' bundles
  const bundles = new Map(v.receipts.accept.map((c) => [c.name, c.bundle]));
  const T = (name) => inputs[name].tree;
  const receiptOutput = (op, ins, params, opts = {}) =>
    G.buildTree(concatenation(G.receiptPieces(op, ins, params, opts.deltaRecords, opts.refs), (t) => {
      for (const [k, x] of Object.entries(inputs)) if (G.equalBytes(x.tree.top, t.top) && x.tree.n === t.n) return inputs[k].codes;
      throw new Error("unknown input");
    }), ins[0].profile);
  R.check("splice.certify", "certifyReceipt writes the vector's slice bundle", () => {
    const params = G.sliceParams(1000, 120000);
    return sameJson(G.certifyReceipt(store, "slice", [T("dna_small")], params, { output: receiptOutput("slice", [T("dna_small")], params) }), bundles.get("slice"));
  });
  R.check("splice.certify", "certifyReceipt writes the vector's concat bundle", () => {
    const ins = [T("dna_small"), T("dna_runs")];
    return sameJson(G.certifyReceipt(store, "concat", ins, new Uint8Array(0), { output: receiptOutput("concat", ins, new Uint8Array(0)) }), bundles.get("concat"));
  });
  R.check("splice.certify", "certifyReceipt writes the vector's apply bundle (raw, inline-leaf and by-reference insertions)", () => {
    const b = bundles.get("apply_raw_inline_and_by_reference");
    const opts = { deltaRecords: b.delta_records.map(fromHex), refs: [T("dna_insert")] };
    const output = receiptOutput("apply", [T("dna_small")], b.params, opts);
    return sameJson(G.certifyReceipt(store, "apply", [T("dna_small")], b.params, { ...opts, output }), b);
  });
  R.check("splice.certify", "certifyRecompute writes the vector's translate bundle", () => {
    const b = bundles.get("translate_by_recomputation");
    return sameJson(G.certifyRecompute(store, "translate", [T("cds")], b.params), b);
  });

  // ---------------------------------------------------------------- binary encodings
  {
    const g = "splice.binary";
    v.binary.proofs.forEach((d, k) => {
      R.eq(g, `proof ${k} encodes to the vector's bytes`, () => toHex(G.encodeProof(d.json)), d.hex);
      R.check(g, `proof ${k} decodes to its JSON form`, () => sameJson(G.decodeProof(fromHex(d.hex)), d.json));
      R.check(g, `proof ${k} decoded (decodeBinary) verifies`, () =>
        G.equalBytes(G.verifyProof(G.decodeBinary(fromHex(d.hex))).codes, inputs.dna_small.codes.subarray(d.json.start, d.json.end)) || "wrong codes");
    });
    v.binary.certificates.forEach((d, k) => {
      R.eq(g, `certificate ${k} encodes to the vector's bytes`, () => toHex(G.encodeCertificate(d.json)), d.hex);
      R.check(g, `certificate ${k} decodes to its JSON form`, () => sameJson(G.decodeCertificate(fromHex(d.hex)), d.json));
      R.check(g, `certificate ${k} decoded (decodeBinary) verifies`, () => G.verifyCertificate(G.decodeBinary(fromHex(d.hex))).output === d.json.output.id);
      R.check(g, `certificate ${k} verifies from its bytes`, () => G.verifyCertificate(fromHex(d.hex)).output === d.json.output.id);
    });
    for (const d of v.binary.reject) R.throws(g, `refused: ${d.name}`, () => G.decodeBinary(fromHex(d.hex)), G.BinaryError);
    // every accepted certificate survives the binary round trip, and each decoder takes only its kind
    for (const c of v.certificates.accept) {
      R.check(g, `round trip of certificate ${c.name}`, () => {
        const b = G.encodeCertificate(c.certificate);
        const back = G.decodeBinary(b);
        if (!G.equalBytes(G.encodeBinary(back, false), b)) return "re-encoding differs";
        return sameJson(back, c.certificate);
      });
    }
    R.throws(g, "decodeProof refuses a certificate", () => G.decodeProof(fromHex(v.binary.certificates[0].hex)), G.BinaryError);
    R.throws(g, "decodeCertificate refuses a proof", () => G.decodeCertificate(fromHex(v.binary.proofs[0].hex)), G.BinaryError);

    // compact certificates (3.2, kind 0x03): exact decodings, the reference encoder's bytes, refusals
    for (const d of v.binary.compact || []) {
      const cert = accepted.get(d.name), raw = fromHex(d.hex);
      R.check(g, `compact ${d.name} decodes to the accepted certificate ${d.name}`, () => sameJson(G.decodeCertificateCompact(raw), cert));
      R.check(g, `compact ${d.name} decoded by decodeBinary verifies`, () => G.verifyCertificate(G.decodeBinary(raw)).output === cert.output.id);
      R.check(g, `compact ${d.name} verifies from its bytes`, () => G.verifyCertificate(raw).output === cert.output.id);
      R.eq(g, `compact ${d.name}: encodeCertificateCompact writes the vector's bytes`, () => toHex(G.encodeCertificateCompact(cert)), d.hex);
      R.eq(g, `compact ${d.name}: ${d.bytes} bytes, and ${d.plain_bytes} in kind 0x02`, () =>
        [G.encodeCertificateCompact(cert).length, G.encodeCertificate(cert).length], [d.bytes, d.plain_bytes]);
    }
    for (const d of v.binary.compact_reject || []) {
      R.check(g, `compact refused: ${d.name}, with the reference's message`, () => {
        try {
          G.decodeBinary(fromHex(d.hex));
        } catch (e) {
          if (!(e instanceof G.BinaryError)) return `threw ${e && e.name}`;
          return e.message === d.error || `refused with "${e.message}", the reference says "${d.error}"`;
        }
        return "accepted";
      });
    }
    // every accepted certificate survives the compact round trip; each object written as is costs one
    // tag byte more than in kind 0x02, so the compact form is shorter only where something is derived
    for (const c of v.certificates.accept) {
      R.check(g, `compact round trip of certificate ${c.name}`, () => {
        const b = G.encodeCertificateCompact(c.certificate);
        if (b[4] !== G.BIN_SPLICE_COMPACT) return "not kind 0x03";
        const plain = G.encodeCertificate(c.certificate).length;
        if (b.length > plain + c.certificate.nodes.length + c.certificate.leaves.length) return `${b.length} bytes, ${plain} in kind 0x02`;
        return sameJson(G.decodeBinary(b), c.certificate);
      });
    }
    if (v.binary.compact && v.binary.compact.length) {
      const d = v.binary.compact[0];
      R.throws(g, "decodeCertificate refuses a compact certificate", () => G.decodeCertificate(fromHex(d.hex)), G.BinaryError);
      R.throws(g, "decodeCertificateCompact refuses a kind 0x02 certificate", () => G.decodeCertificateCompact(fromHex(v.binary.certificates[0].hex)), G.BinaryError);
      R.throws(g, "decodeCertificateCompact refuses a proof", () => G.decodeCertificateCompact(fromHex(v.binary.proofs[0].hex)), G.BinaryError);
      R.check(g, `the coordinate map of compact ${d.name} from its bytes is that of its JSON form`, () =>
        sameJson(G.coordinateMap(fromHex(d.hex)).segments, G.coordinateMap(accepted.get(d.name)).segments));
    }
  }

  // ---------------------------------------------------------------- coordinate maps (§9.1, informative)
  for (const m of v.maps || []) {
    const g = "splice.maps";
    let segs;
    if (!R.check(g, `${m.certificate}: the segments of its coordinate map`, () => {
      segs = G.coordinateMap(accepted.get(m.certificate)).segments;
      return sameJson(segs, m.segments);
    })) continue;
    for (const q of m.lift) {
      R.check(g, `${m.certificate}: strict lift of input ${q.input}`, () => sameJson(G.lift(segs, q.intervals, q.input, true), q.strict));
      R.check(g, `${m.certificate}: loose lift of input ${q.input}`, () => sameJson(G.lift(segs, q.intervals, q.input, false), q.loose));
    }
    R.check(g, `${m.certificate}: origin of output intervals`, () => sameJson(G.origin(segs, m.origin.intervals), m.origin.parts));
  }

  // ---------------------------------------------------------------- verifiable histories (§10.4)
  const hv = v.histories || { accept: [], reject: [] };
  for (const hb of hv.accept) {
    const g = "splice.histories";
    const opts = { trustedRoot: hb.trusted_root };
    R.check(g, `accept ${hb.name}: the summary of verify_history`, () => sameJson(G.verifyHistory(hb.bundle, opts), hb.summary));
    for (const [strict, key] of [[true, "strict"], [false, "loose"]]) {
      R.check(g, `${hb.name}: ${key} lift of the root into the head`, () =>
        sameJson(G.liftHistory(hb.bundle, hb.lift.intervals, { ...opts, strict }).lifted, hb.lift[key]));
    }
  }
  for (const hb of hv.reject) {
    R.check("splice.histories", `reject ${hb.name} (${hb.why}), with the reference's message`, () => {
      try {
        G.verifyHistory(hb.bundle, { trustedRoot: hb.trusted_root });
      } catch (e) {
        if (!(e instanceof G.HistoryError)) return `threw ${e && e.name} instead of HistoryError: ${e && e.message}`;
        return e.message === hb.error || `refused with "${e.message}", the reference says "${hb.error}"`;
      }
      return "accepted";
    });
  }
  const t3 = performance.now();
  R.note(`splice vectors: inputs from recipes ${ms(t1 - t0)}; ${v.splice.length} piece tables (${outSymbols.toLocaleString("en-US")} symbols) built in ${ms(t2 - t1 - tCertify)} and certified in ${ms(tCertify)}; ` +
    `${v.certificates.accept.length} certificates verified in ${ms(tVerify)}; whole file ${ms(t3 - t0)}`);
  selfTests(R, inputs, store, accepted, bundles);
  return { inputs, store };
}

// ------------------------------------------------------------------------------- self-tests
/** A minimal reader of the UCSC chain format (comments, headers, blocks, final block), as the reference's tests read it. */
export function parseChains(text) {
  const chains = [];
  let cur = null, t = 0, q = 0;
  for (const line of text.split("\n")) {
    if (!line.trim() || line.startsWith("#")) continue;
    const f = line.split(/\s+/);
    if (f[0] === "chain") {
      if (f.length !== 13) throw new Error("a chain header has 13 fields: " + line);
      cur = { score: +f[1], t: f[2], tsize: +f[3], tstrand: f[4], tstart: +f[5], tend: +f[6], q: f[7], qsize: +f[8],
              qstrand: f[9], qstart: +f[10], qend: +f[11], id: +f[12], blocks: [], open: true };
      chains.push(cur);
      t = cur.tstart;
      q = cur.qstart;
      continue;
    }
    if (!cur || !cur.open) throw new Error("a block outside a chain: " + line);
    const size = +f[0];
    cur.blocks.push([t, q, size]);
    if (f.length === 3) {
      if (+f[1] < 0 || +f[2] < 0) throw new Error("a gap that goes back: " + line);
      t += size + +f[1];
      q += size + +f[2];
    } else {
      if (f.length !== 1) throw new Error("a block line has 1 or 3 fields: " + line);
      t += size;
      q += size;
      if (t !== cur.tend || q !== cur.qend) throw new Error("a chain's end does not match its blocks");
      cur.open = false;
    }
  }
  if (chains.some((c) => c.open)) throw new Error("a chain without its final block");
  return chains;
}

/**
 * Chain files (the reference's chain_file, and its service's certified chain): format, identity of
 * every block, lifting through the parsed chains equal to the certified strict lift, names, newlines.
 */
function chainSelfTests(R, small, edits, cert, accepted, bundles) {
  const g = "self.certify";
  const outCodes = G.apply(small.codes, edits);
  const { segments } = G.coordinateMap(cert);
  let chains;
  R.check(g, "chain file of an edit certified here: one chain, every block the same symbols in the input and the output", () => {
    chains = parseChains(G.chainFile(segments, [small.tree.n], outCodes.length, ["old"], "new"));
    if (chains.length !== 1) return `${chains.length} chains`;
    const c = chains[0];
    if ([c.t, c.q, c.tstrand, c.qstrand, c.tsize, c.qsize, c.id].join() !== ["old", "new", "+", "+", small.tree.n, outCodes.length, 1].join()) return "header " + JSON.stringify(c);
    if (c.score !== c.blocks.reduce((a, b) => a + b[2], 0)) return "score";
    for (const [t0, q0, size] of c.blocks) if (!G.equalBytes(small.codes.subarray(t0, t0 + size), outCodes.subarray(q0, q0 + size))) return `block ${t0}`;
    return c.blocks.reduce((a, b) => a + b[2], 0) === small.tree.n - 3 || "copied symbols";
  });
  // liftOver's rule for an interval inside one block, through the parsed chains, against the certificate's strict lift
  const liftAgrees = (segs, n, text) => {
    const cs = parseChains(text), rnd = stream(91, 4 * 400);
    const ivs = [[0, 0], [n, n]];
    for (let k = 0; k < 400; k++) {
      const a = ((rnd[4 * k] << 16) | (rnd[4 * k + 1] << 8) | rnd[4 * k + 2]) % n;
      ivs.push([a, Math.min(n, a + [1, 10, 100, 1000, 30000][rnd[4 * k + 3] % 5])]);
    }
    const want = G.lift(segs, ivs, 0, true);
    for (let k = 0; k < ivs.length; k++) {
      const [a, b] = ivs[k];
      const got = new Set();
      for (const c of cs) for (const [t0, q0, size] of c.blocks) if (t0 <= a && b <= t0 + size && (a < b || size)) got.add(`${q0 + a - t0},${q0 + b - t0}`);
      const exp = new Set(want[k].map(([x, y]) => `${x},${y}`));
      if (got.size !== exp.size || [...got].some((x) => !exp.has(x))) return `[${a}, ${b}): ${[...got]} through the chains, ${[...exp]} certified`;
    }
    return true;
  };
  R.check(g, "chain file of an edit: lifting through it as liftOver does gives the certified strict images", () =>
    liftAgrees(segments, small.tree.n, G.chainFile(segments, [small.tree.n], outCodes.length)));
  for (const name of ["duplication", "translocation"]) {
    const c = accepted.get(name);
    if (!c) continue;
    R.check(g, `chain file of the ${name} certificate: chains as the reference makes them, lifting as certified`, () => {
      const m = G.coordinateMap(c);
      const text = G.certifiedChain(c).chain, cs = parseChains(text);
      if (cs.map((x) => x.id).join() !== cs.map((_, k) => k + 1).join()) return "chain ids";
      if (cs.some((x) => x.score !== x.blocks.reduce((a, b) => a + b[2], 0))) return "scores";
      return cs.length === 2 && liftAgrees(m.segments, c.inputs[0].n, text);
    });
  }
  // names: non-empty, no whitespace as Python's str.isspace has it
  const py = [0x9, 0xa, 0xb, 0xc, 0xd, 0x1c, 0x1d, 0x1e, 0x1f, 0x20, 0x85, 0xa0, 0x1680, 0x2000, 0x2001, 0x2002, 0x2003, 0x2004, 0x2005,
    0x2006, 0x2007, 0x2008, 0x2009, 0x200a, 0x2028, 0x2029, 0x202f, 0x205f, 0x3000];
  R.check(g, "chain names: the 29 whitespace characters of Python's str.isspace are refused, U+FEFF and U+200B are not", () => {
    for (const cp of py) {
      try {
        G.chainFile(segments, [small.tree.n], outCodes.length, ["a" + String.fromCharCode(cp) + "b"], "new");
        return `U+${cp.toString(16)} accepted`;
      } catch (e) {
        if (!(e instanceof G.CertError) || e.message !== "chain names are non-empty and contain no whitespace") return `${e.name}: ${e.message}`;
      }
    }
    const bom = String.fromCharCode(0xfeff), zwsp = String.fromCharCode(0x200b);
    return G.chainFile(segments, [small.tree.n], outCodes.length, ["a" + bom + "b"], "n" + zwsp + "ew").includes(`chain 149997 a${bom}b `) || "U+FEFF refused";
  });
  R.eq(g, "chain file: pieces adjacent on both sides make one block; a step back on either side starts a chain", () =>
    G.chainFile([[0, 10, 0, 100], [10, 30, 0, 110], [30, 35, null, 0], [35, 40, 0, 135], [40, 50, 0, 115]], [200], 50, ["t"], "q"),
  "chain 35 t 200 + 100 140 q 50 + 0 40 1\n30\t5\t5\n5\n\nchain 10 t 200 + 115 125 q 50 + 40 50 2\n10\n");   // the reference's text
  R.throws(g, "chain names: one per input", () => G.chainFile(segments, [small.tree.n], outCodes.length, ["a", "b"], "new"), G.CertError);
  R.throws(g, "chain names: an empty output name is refused", () => G.chainFile(segments, [small.tree.n], outCodes.length, ["a"], ""), G.CertError);
  R.eq(g, "chain file: no chains and no comments is empty; comments alone end with a newline", () =>
    [G.chainFile([], [], 0), G.chainFile([], [], 0, [], "output", ["a", "b"])], ["", "#a\n#b\n"]);
  R.check(g, "chain file: each chain ends with its last block's size and a blank line, the file with one newline", () => {
    const text = G.chainFile(segments, [small.tree.n], outCodes.length, null, "output", ["c"]);
    return (text.startsWith("#c\nchain ") && text.endsWith("\n50000\n") && !text.endsWith("\n\n")) || JSON.stringify(text.slice(-40));
  });
  // the service's chain file: from JSON, compact bytes and 0x-hex alike; receipts through their certificate
  R.check(g, "certified chain: the same text from the JSON form, the compact bytes and their 0x-hex, with the service's comments", () => {
    const a = G.certifiedChain(cert, { names: ["old", "new"] }), b = G.certifiedChain(G.encodeCertificateCompact(cert), { names: ["old", "new"] });
    const h = G.certifiedChain(G.toHex(G.encodeCertificateCompact(cert)), { names: ["old", "new"] });
    const head = ["#gl1-seq certified chain: every block is a copied piece of a verified splice certificate between these sequence ids",
      `#output new ${cert.output.id}`, `#input old ${cert.inputs[0].id}`].join("\n") + "\n";
    return (a.chain === b.chain && a.chain === h.chain && a.chain.startsWith(head) && a.summary.output === cert.output.id) || a.chain.slice(0, 300);
  });
  R.check(g, "certified chain: default names input0 and output", () => G.certifiedChain(cert).chain.includes(" input0 150000 + 0 150000 output 150004 + ") ||
    G.certifiedChain(cert).chain.split("\n")[3]);
  if (bundles.has("concat")) {
    R.check(g, "certified chain of a certified receipt: its certificate's map", () =>
      G.certifiedChain(bundles.get("concat")).chain === G.certifiedChain(bundles.get("concat").certificate).chain);
  }
  if (bundles.has("translate_by_recomputation")) {
    R.check(g, "certified chain: none for a receipt certified by recomputation, with the reference's message", () => {
      try {
        G.certifiedChain(bundles.get("translate_by_recomputation"));
      } catch (e) {
        return (e instanceof G.CertError && e.message === "a receipt certified by recomputation has no coordinate map") || e.message;
      }
      return "written";
    });
  }
  R.throws(g, "certified chain: none for a history", () => G.certifiedChain({ gsq: 3, kind: "history", entries: [] }), G.CertError);
  R.throws(g, "certified chain: none for a certificate that does not verify", () => G.certifiedChain({ ...cert, nodes: cert.nodes.slice(1) }), G.CertError);
}

/** The compact form (kind 0x03) beyond the vectors: certificates made here, encodings decoders must accept, refusals. */
function compactSelfTests(R, cert, small) {
  const g = "self.certify";
  const MAGIC3 = Uint8Array.of(0x47, 0x53, 0x51, 0x03, G.BIN_SPLICE_COMPACT);
  if (cert) {
    R.check(g, "compact: an edit certified here decodes back, verifies from its bytes, and is smaller than kind 0x02", () => {
      const b = G.encodeCertificateCompact(cert);
      if (G.verifyCertificate(b).output !== cert.output.id) return "does not verify";
      if (b.length >= G.encodeCertificate(cert).length) return `${b.length} bytes, ${G.encodeCertificate(cert).length} in kind 0x02`;
      return sameJson(G.decodeBinary(b), cert);
    });
    R.check(g, "compact: encodeBinary(cert) writes kind 0x03 (SPEC 3.2), encodeBinary(cert, false) kind 0x02", () =>
      (G.equalBytes(G.encodeBinary(cert), G.encodeCertificateCompact(cert)) && G.equalBytes(G.encodeBinary(cert, false), G.encodeCertificate(cert))) || "other bytes");
    for (const letters of ["c", "C G", "UU"]) {
      R.throws(g, `compact: encodeCertificateCompact refuses letters ${JSON.stringify(letters)}, as encodeCertificate does`, () => {
        const bad = JSON.parse(JSON.stringify(cert));
        bad.pieces[1] = { letters };
        G.encodeCertificateCompact(bad);
      }, G.BinaryError);
    }
    R.throws(g, "compact: encodeCertificateCompact(null) is a BinaryError", () => G.encodeCertificateCompact(null), G.BinaryError);
  }
  if (small) {
    // letters may be written plain (tag 0x01) where the encoder packs them (tag 0x02): decoders accept both
    const codes = small.codes.subarray(1000, 21000);
    const out = G.buildTree(codes, "dna");
    const c = G.certify(new Map(), [{ codes }], out);
    R.check(g, "compact: 20,000 letters packed (tag 0x02) and written plain (tag 0x01) decode to the same certificate", () => {
      const b = G.encodeCertificateCompact(c);
      const at = 4 + 1 + 1 + 1 + 1;                    // magic, kind, profile, no inputs, one piece
      if (b[at] !== 0x02) return "not packed";
      let len = 1 + G.uvarint(codes.length).length;
      for (let i = 0; i < codes.length; i += 16384) {
        const leaf = G.encodeLeaf("nuc", codes.subarray(i, i + 16384));
        len += G.uvarint(leaf.length).length + leaf.length;
      }
      const plain = G.concatBytes(b.subarray(0, at), Uint8Array.of(0x01), G.uvarint(codes.length), codes, b.subarray(at + len));
      if (plain.length <= b.length) return "plain is not longer";
      return sameJson(G.decodeBinary(plain), c) === true && sameJson(G.decodeBinary(b), c);
    });
  }
  // copy ops are counted before children are copied: 300,000 ops (900 kB) naming 64 children each
  // are refused as a node of too many children without holding 19.2 million of them
  {
    const kids = [];
    for (let i = 0; i < 64; i++) kids.push({ hash: new Uint8Array(32).fill(i), len: 1 });
    const base = G.encodeNode(1, kids);
    const ops = new Uint8Array(3 * 300000);
    for (let i = 0; i < ops.length; i += 3) ops[i + 2] = 64;      // 0x00 | uvarint(0) | uvarint(64)
    const b = G.concatBytes(MAGIC3, Uint8Array.of(1, 0, 0), G.u64(64), G.keccak256(base), Uint8Array.of(2, 0), G.uvarint(base.length), base,
      Uint8Array.of(1, 0, 1), G.uvarint(300000), ops, Uint8Array.of(0));
    const t = performance.now();
    R.check(g, "compact: 300,000 copy ops of 64 children each are refused as a bad node shape, children counted not copied", () => {
      try {
        G.decodeBinary(b);
      } catch (e) {
        return (e instanceof G.BinaryError && e.message === "derived node: bad node shape") || `${e.name}: ${e.message}`;
      }
      return "accepted";
    });
    R.note(`compact: ${b.length.toLocaleString("en-US")} bytes of copy ops refused in ${Math.round(performance.now() - t)} ms`);
  }
  // the bound on decoded bytes: 300 derived leaves of a packed 16,384-letter piece take a few kB and
  // decode to about 1.2 MB (as the reference's test_decoder_honours_a_bound builds them)
  {
    const codes = recipeCodes([["rnd", 9, "ACGT", 16384]], "dna");
    const leaf = G.encodeLeaf("nuc", codes);
    const dleaf = G.concatBytes(Uint8Array.of(1, 1, 1, 0, 0), G.uvarint(codes.length));      // all codes of letters piece 0
    const raw = G.concatBytes(MAGIC3, Uint8Array.of(1, 0, 1, 2), G.uvarint(codes.length), G.uvarint(leaf.length), leaf, G.u64(0),
      new Uint8Array(32), Uint8Array.of(0), G.uvarint(300), ...Array(300).fill(dleaf));
    const built = codes.length + 300 * leaf.length;
    const refusedWith = (fn, Err, msg) => {
      try {
        fn();
      } catch (e) {
        return (e instanceof Err && e.message === msg) || `${e.name}: ${e.message}`;
      }
      return "accepted";
    };
    R.check(g, `compact: ${raw.length.toLocaleString("en-US")} bytes of derived leaves decode to 300 leaves without a bound`, () =>
      G.decodeBinary(raw).leaves.length === 300);
    R.check(g, "compact: and are refused under maxBytes 1,000,000, with the reference's message", () =>
      refusedWith(() => G.decodeBinary(raw, { maxBytes: 1000000 }), G.BinaryError, "decoded certificate larger than the bound of 1000000 bytes"));
    R.check(g, `compact: accepted under maxBytes ${built.toLocaleString("en-US")} (letters, then leaves: exactly what is built), refused one below`, () =>
      G.decodeCertificateCompact(raw, { maxBytes: built }).leaves.length === 300 &&
      refusedWith(() => G.decodeCertificateCompact(raw, { maxBytes: built - 1 }), G.BinaryError, `decoded certificate larger than the bound of ${built - 1} bytes`));
    R.check(g, "compact: verifyCertificate decodes bytes under its maxSymbols, as the reference's service does", () =>
      refusedWith(() => G.verifyCertificate(raw, { maxSymbols: 1000000 }), G.CertError, "decoded certificate larger than the bound of 1000000 bytes"));
    R.throws(g, "compact: a maxBytes that is not an integer is refused, not ignored", () => G.decodeBinary(raw, { maxBytes: "lots" }), G.BinaryError);
    R.throws(g, "compact: a negative maxBytes is refused", () => G.decodeBinary(raw, { maxBytes: -1 }), G.BinaryError);
  }
  const rnd = stream(78, 256);
  R.check(g, "compact: random bytes after the magic and kind 0x03 are refused without a crash", () => {
    for (let k = 0; k < 32; k++) {
      try {
        G.decodeBinary(G.concatBytes(MAGIC3, rnd.subarray(8 * k, 8 * k + 8)));
        return "accepted random bytes";
      } catch (e) {
        if (!(e instanceof G.BinaryError)) return "threw " + e.name;
      }
    }
    return true;
  });
}

function selfTests(R, inputs, store, accepted = new Map(), bundles = new Map()) {
  const g = "self.certify";
  const small = inputs.dna_small;
  // editPieces, as gl1seq.splice.edit_pieces
  R.eq(g, "editPieces: ranges between the edits and the insertions", () =>
    G.editPieces({ profile: 1, n: 10, top: new Uint8Array(32) }, [{ pos: 0, del: 0, ins: [1] }, { pos: 2, del: 1, ins: [4] }, { pos: 5, del: 2 }, [9, 1, []]])
      .map((p) => (p.codes ? toHex(p.codes) : [p.start, p.end])),
  ["0x01", [0, 2], "0x04", [3, 5], [7, 9]]);
  R.throws(g, "editPieces refuses unsorted edits", () => G.editPieces({ n: 10 }, [{ pos: 5, del: 1 }, { pos: 2, del: 1 }]), G.CertError);
  R.throws(g, "editPieces refuses an edit past the end", () => G.editPieces({ n: 10 }, [{ pos: 9, del: 2 }]), G.CertError);
  if (!small) return;
  // an edit made in the browser: certify it, verify it, refuse a tampered version
  const edits = [{ pos: 40000, del: 3, ins: [8, 8] }, { pos: 100000, del: 0, ins: G.normalize("ACGTN", "dna").codes }];
  const out = G.buildTree(G.apply(small.codes, edits), "dna");
  let cert;
  R.check(g, "certify an edit script (editPieces) against SeqTree objects", () => {
    cert = G.certify(small.tree.objects, G.editPieces(small.tree, edits), out);
    return G.verifyCertificate(cert).output === toHex(out.id) || "wrong output";
  });
  if (cert) {
    R.eq(g, "the certificate names the base as its one input", () => cert.inputs.map((x) => x.id), [toHex(small.tree.id)]);
    R.check(g, "certify takes a store function and new objects as a Map", () =>
      sameJson(G.certify((h) => store.get(G.hkey(h)), G.editPieces(small.tree, edits), { profile: 1, n: out.n, top: toHex(out.top) }, out.objects), cert));
    R.check(g, "the binary form verifies, and is smaller than the JSON form", () => {
      const b = G.encodeCertificate(cert);
      return (G.verifyCertificate(b).output === toHex(out.id) && b.length < JSON.stringify(cert).length / 1.8) || "too large";
    });
    R.throws(g, "a certificate whose output object is altered is refused", () => {
      const bad = JSON.parse(JSON.stringify(cert));
      const leaf = fromHex(bad.leaves[bad.leaves.length - 1]);
      leaf[leaf.length - 1] ^= 1;
      bad.leaves[bad.leaves.length - 1] = toHex(leaf);
      G.verifyCertificate(bad);
    }, G.CertError);
    R.throws(g, "a certificate with an object dropped is refused", () => G.verifyCertificate({ ...cert, nodes: cert.nodes.slice(1) }), G.CertError);
    R.throws(g, "maxSymbols that is not an integer is refused, not ignored", () => G.verifyCertificate(cert, { maxSymbols: "lots" }), G.CertError);
    R.throws(g, "verifyCertificate(null) is a CertError", () => G.verifyCertificate(null), G.CertError);
    R.throws(g, "verifyCertificate of garbage bytes is a CertError", () => G.verifyCertificate(Uint8Array.of(1, 2, 3)), G.CertError);
  }
  if (cert) {
    // JSON forms carry integers (the u64 rule) and "0x" hex, read as strictly as the reference reads them
    const withTop = (top) => ({ ...cert, output: { n: cert.output.n, top } });
    R.check(g, "hex without the 0x prefix and in uppercase is read, as the reference reads it", () =>
      G.verifyCertificate(withTop(cert.output.top.slice(2).toUpperCase())).output === cert.output.id);
    R.throws(g, "a 0X prefix is refused, as the reference refuses it", () => G.verifyCertificate(withTop("0X" + cert.output.top.slice(2))), G.CertError);
    R.throws(g, "a piece position given as a float is refused, as the reference refuses it", () => {
      const bad = JSON.parse(JSON.stringify(cert));
      bad.pieces[bad.pieces.length - 1].start += 0.5;
      G.verifyCertificate(bad);
    }, G.CertError);
    R.throws(g, "a piece position given as a signed decimal string (\"-0\") is refused, as the reference refuses it", () => {
      const bad = JSON.parse(JSON.stringify(cert));
      bad.pieces[0].start = "-0";
      G.verifyCertificate(bad);
    }, G.CertError);
    R.throws(g, "a profile given as a boolean is refused", () => G.verifyCertificate({ ...cert, profile: true }), G.CertError);
    // the encoder refuses the letters the JSON verifier refuses, as the reference's encoder does;
    // letters are spelled as the profile renders their codes (T, never U, in DNA)
    for (const letters of ["c", "C G", "C\n", "UU"]) {
      R.throws(g, `encodeCertificate refuses letters ${JSON.stringify(letters)}`, () => {
        const bad = JSON.parse(JSON.stringify(cert));
        bad.pieces[1] = { letters };
        G.encodeCertificate(bad);
      }, G.BinaryError);
    }
    R.throws(g, "the verifier refuses TT spelled UU in a DNA certificate (the same codes)", () => {
      const bad = JSON.parse(JSON.stringify(cert));
      bad.pieces[1] = { letters: "UU" };
      G.verifyCertificate(bad);
    }, G.CertError);
    R.throws(g, "an integer of 21 digits, though below 2^64 in value, is refused (the u64 rule)", () => {
      const bad = JSON.parse(JSON.stringify(cert));
      bad.pieces[0].start = "000000000000000000000";
      G.verifyCertificate(bad);
    }, G.CertError);
    R.throws(g, "an integer of 2^64 is refused", () => {
      const bad = JSON.parse(JSON.stringify(cert));
      bad.pieces[0].start = "18446744073709551616";
      G.verifyCertificate(bad);
    }, G.CertError);
    R.throws(g, "an input header that does not hash to its id is refused by the encoder", () =>
      G.encodeCertificate({ ...cert, inputs: [{ ...cert.inputs[0], n: cert.inputs[0].n + 1 }] }), G.BinaryError);
    // JSON text read as the reference's loads reads it
    R.check(g, "parseJson reads a certificate's text, which then verifies", () =>
      G.verifyCertificate(G.parseJson(JSON.stringify(cert))).output === cert.output.id);
    R.check(g, "parseJson reads UTF-8 bytes", () => G.verifyCertificate(G.parseJson(G.asciiBytes(JSON.stringify(cert)))).output === cert.output.id);
    for (const [text, why] of [['{"a":1,"a":2}', "a repeated key"], ['{"a":1,"\\u0061":2}', "a key repeated through an escape"],
      ["[NaN]", "NaN"], ["[Infinity]", "Infinity"], ["[-Infinity]", "-Infinity"], ['{"n":1.0}', "an integer written with a fraction"],
      ['{"n":1e3}', "a number with an exponent"], ["[-0.0]", "-0.0"], ["[1,]", "a trailing comma"], ["{'a':1}", "single quotes"],
      ["[01]", "a leading zero"], ['["a' + String.fromCharCode(1) + '"]', "a raw control character"], ["[1] [2]", "two documents"],
      ["", "an empty text"], ["// c\n[1]", "a comment"], [String.fromCharCode(0xfeff) + "[1]", "a byte-order mark"]]) {
      R.throws(g, `parseJson refuses ${why}`, () => G.parseJson(text), G.CertError);
    }
    R.throws(g, "parseJson refuses UTF-8 bytes that start with a byte-order mark", () => G.parseJson(Uint8Array.of(0xef, 0xbb, 0xbf, 0x5b, 0x5d)), G.CertError);
    R.throws(g, "parseJson refuses bytes that are not UTF-8", () => G.parseJson(Uint8Array.of(0x22, 0xff, 0x22)), G.CertError);
    R.eq(g, "parseJson reads -0 as 0 and integers past 2^53 exactly, as BigInts", () => {
      const v = G.parseJson('[-0, 18446744073709551615, 9007199254740993, "\\ud83d\\ude00"]');
      return [Object.is(v[0], 0), v[1] === 18446744073709551615n, v[2] === 9007199254740993n, v[3] === "\u{1f600}"];
    }, [true, true, true, true]);
    // the coordinate map of the edit: the base's symbols outside the edits, at the offsets the pieces give
    R.check(g, "coordinateMap of an edit: lift and origin as the piece table states them", () => {
      const { summary, segments } = G.coordinateMap(cert);
      if (summary.output !== cert.output.id) return "summary";
      // pieces: [0, 40000) of the base, 2 letters, [40003, 100000), 5 letters, [100000, 150000)
      const want = [[0, 40000, 0, 0], [40000, 40002, null, 0], [40002, 99999, 0, 40003], [99999, 100004, null, 0], [100004, 150004, 0, 100000]];
      if (JSON.stringify(segments) !== JSON.stringify(want)) return "segments " + JSON.stringify(segments);
      // an empty interval at a seam has an image at the end of one piece and at the start of the next
      const l = G.lift(segments, [[10, 20], [39990, 40010], [40003, 40003], [100000, 100000]]);
      if (JSON.stringify(l) !== JSON.stringify([[[10, 20]], [], [[40002, 40002]], [[99999, 99999], [100004, 100004]]])) return "lift " + JSON.stringify(l);
      const o = G.origin(segments, [[39998, 40004]]);
      return JSON.stringify(o) === JSON.stringify([[[39998, 40000, 0, 39998], [40000, 40002, null, 0], [40002, 40004, 0, 40003]]]) || "origin " + JSON.stringify(o);
    });
    R.throws(g, "lift refuses an interval with start > end", () => G.lift([], [[5, 3]]), G.CertError);
  }
  if (inputs.cds) {
    const tr = G.certifyRecompute(store, "translate", [inputs.cds.tree], G.translateParams(0, 1, false));
    R.throws(g, "a receipt certified by recomputation has no coordinate map", () => G.coordinateMap(tr), G.CertError);
  }
  if (cert) {
    const records = G.toRecords(edits, "nuc");
    const bundle = G.certifyReceipt(small.tree.objects, "apply", [small.tree], G.buildRtree(G.KIND_DELTA, records).id, { deltaRecords: records, output: out });
    R.check(g, "coordinateMap of a certified receipt gives the map of its certificate", () =>
      JSON.stringify(G.coordinateMap(bundle).segments) === JSON.stringify(G.coordinateMap(bundle.certificate).segments));
    R.check(g, "a piece position given as a decimal string is read, as the reference reads it", () => {
      const c2 = JSON.parse(JSON.stringify(cert));
      c2.pieces[0].end = String(c2.pieces[0].end);
      return G.verifyCertificate(c2).output === cert.output.id;
    });
  }
  R.throws(g, "certify refuses a false statement (the unedited output)", () => G.certify(small.tree.objects, G.editPieces(small.tree, edits), small.tree), G.CertError);
  R.throws(g, "certify refuses pieces of another profile", () =>
    G.certify(store, [{ tree: inputs.protein.tree, start: 0, end: 10 }], G.buildTree(small.codes.subarray(0, 10), "dna")), G.CertError);
  R.throws(g, "certify refuses when an object is missing from the store", () => G.certify(new Map(), G.editPieces(small.tree, edits), out, new Map()), G.CertError);
  // a receipt's inputs are listed in its certificate even when no piece uses them
  R.check(g, "an APPLY that replaces the whole base: the certificate lists the base, and the receipt verifies", () => {
    const eds = [{ pos: 0, del: small.tree.n, ins: G.normalize("ACGTACGT", "dna").codes }];
    const recs = G.toRecords(eds, "nuc");
    const outT = G.buildTree(G.apply(small.codes, eds), "dna");
    const b = G.certifyReceipt(small.tree.objects, "apply", [small.tree], G.buildRtree(G.KIND_DELTA, recs).id, { deltaRecords: recs, output: outT });
    if (b.certificate.inputs.length !== 1 || b.certificate.inputs[0].id !== toHex(small.tree.id)) return "inputs " + JSON.stringify(b.certificate.inputs);
    return JSON.stringify(G.verifyReceiptBundle(b).assumes_canonical) === JSON.stringify([toHex(small.tree.id)]) || "assumes";
  });
  // assembly member names are distinct (SPEC §7): a writer refuses a repeated one
  R.throws(g, "an assembly that repeats a member name is refused", () => G.buildRtree(G.KIND_ASSEMBLY,
    [G.assemblyRecord("chr1", new Uint8Array(32).fill(1), 10), G.assemblyRecord("chr2", new Uint8Array(32).fill(2), 20),
      G.assemblyRecord("chr1", new Uint8Array(32).fill(3), 30)]), G.RecordError);
  R.throws(g, "a view layer kind above 255 is refused, not wrapped", () => G.viewId(small.tree.id, [[257, new Uint8Array(32)]]), G.GsqError);
  // the step budget (SPEC §9.1 "Work bounds", THEORY Prop 8.1): in a run of identical leaves two
  // segmentations out of step never meet again, so the walk matches the run item by item
  {
    const L = 16384, all = new Uint8Array(512 * L).fill(G.normalize("A", "dna").codes[0]);
    const whole = G.buildTree(all, "dna"), sliced = G.buildTree(all.subarray(L), "dna");
    let run;
    R.check(g, "a slice of A^(512 x 16384) without its first leaf: 0 symbols compared and at least 511 walk steps", () => {
      run = G.certify(whole.objects, [{ tree: whole, start: L, end: whole.n }], sliced);
      const s = G.verifyCertificate(run);
      return (s.output === toHex(sliced.id) && s.symbols_compared === 0 && s.steps >= 511) || `${s.symbols_compared} symbols compared, ${s.steps} steps`;
    });
    if (run) R.throws(g, "the same certificate is refused under maxSteps = 256", () => G.verifyCertificate(run, { maxSteps: 256 }), G.CertError);
  }
  // an empty output: its pieces must contribute no symbols (SPEC §9.1), as the reference reads it
  const empty = G.buildTree(new Uint8Array(0), "dna");
  const emptyCert = (pieces, inputsList = []) => ({
    gsq: 3, kind: "splice", profile: 1, inputs: inputsList, pieces,
    output: { id: toHex(empty.id), n: 0, top: toHex(empty.top) }, nodes: [], leaves: [],
  });
  R.check(g, "n = 0 with an empty literal is accepted, as the reference does", () => G.verifyCertificate(emptyCert([{ letters: "" }])).n === 0);
  R.check(g, "n = 0 with an empty range of an input whose objects are absent is accepted, as the reference does", () =>
    G.verifyCertificate(emptyCert([{ input: 0, start: 7, end: 7 }], [{ n: small.tree.n, top: toHex(small.tree.top) }])).n === 0);
  R.throws(g, "n = 0 with a non-empty literal is refused", () => G.verifyCertificate(emptyCert([{ letters: "A" }])), G.CertError);
  R.throws(g, "an empty range outside its input is refused", () =>
    G.verifyCertificate(emptyCert([{ input: 0, start: small.tree.n + 1, end: small.tree.n + 1 }], [{ n: small.tree.n, top: toHex(small.tree.top) }])), G.CertError);
  // receipts: an APPLY bundle by recomputation cannot be checked (it carries no records); the reference fails on it too
  if (inputs.cds) {
    const tr = G.certifyRecompute(store, "revcomp", [inputs.cds.tree], new Uint8Array(0));
    R.check(g, "certifyRecompute: a REVCOMP bundle verifies", () => G.verifyReceiptBundle(tr).op === "revcomp");
    R.throws(g, "a recomputation bundle relabelled APPLY is refused", () =>
      G.verifyReceiptBundle({ ...tr, op: "apply", params: toHex(new Uint8Array(32).fill(5)) }), G.CertError);
    R.throws(g, "an op given by number is refused (bundles name ops)", () => G.verifyReceiptBundle({ ...tr, op: 3 }), G.CertError);
    R.throws(g, "certifyRecompute refuses APPLY", () => G.certifyRecompute(store, "apply", [inputs.cds.tree], new Uint8Array(32)), G.CertError);
    // maxSymbols is one budget for all the proofs of a recomputation together
    const cc = G.certifyRecompute(store, "concat", [inputs.cds.tree, inputs.cds.tree], new Uint8Array(0));
    const both = 2 * inputs.cds.tree.n;
    R.check(g, `a CONCAT by recomputation of two inputs verifies under maxSymbols = ${both}, their total`, () =>
      G.verifyReceiptBundle(cc, { maxSymbols: both }).recomputed_symbols === both);
    R.throws(g, `and is refused under maxSymbols = ${both - 1}, though each proof alone fits`, () =>
      G.verifyReceiptBundle(cc, { maxSymbols: both - 1 }), G.CertError);
  }
  R.throws(g, "receiptPieces refuses APPLY records that do not rebuild the delta id", () =>
    G.receiptPieces("apply", [small.tree], new Uint8Array(32), [G.encodeRecord(5, 1, 0, 0, new Uint8Array(0))]), G.CertError);
  R.eq(g, "receiptPieces of an APPLY: base ranges and the literal", () => {
    const recs = G.toRecords([{ pos: 5, del: 1, ins: [2] }], "nuc");
    return G.receiptPieces("apply", [small.tree], G.buildRtree(G.KIND_DELTA, recs).id, recs).map((p) => (p.codes ? toHex(p.codes) : [p.start, p.end]));
  }, [[0, 5], "0x02", [6, 150000]]);
  // binary: strictness at the edges, as the reference's decoder
  const p = G.prove(small.tree, 5, 6);
  const head = G.encodeProof({ ...p, nodes: [], leaves: [] }).subarray(0, -2);    // without the two empty counts
  R.check(g, "binary: one empty node entry decodes (2 bytes left for one entry of at least 2)", () => sameJson(G.decodeBinary(G.concatBytes(head, Uint8Array.of(1, 0, 0))).nodes, ["0x"]));
  R.throws(g, "binary: two empty node entries are refused, as the reference counts 2 bytes per object", () =>
    G.decodeBinary(G.concatBytes(head, Uint8Array.of(2, 0, 0, 0))), G.BinaryError);
  R.throws(g, "binary: an unknown profile byte is refused", () => {
    const b = G.encodeProof(p);
    b[5] = 9;
    G.decodeBinary(b);
  }, G.BinaryError);
  const { id: _pid, ...pNoId } = p;
  R.check(g, "binary: n of 2^64 - 1 encodes and decodes exactly (as a BigInt), and verifyProof refuses it", () => {
    const b = G.encodeProof({ ...pNoId, n: 2n ** 64n - 1n, start: 0, end: 0, nodes: [], leaves: [] });
    const d = G.decodeProof(b);
    if (d.n !== 2n ** 64n - 1n) return "n not exact";
    try {
      G.verifyProof(d);
    } catch (e) {
      return e instanceof G.GsqError;
    }
    return "verified";
  });
  R.throws(g, "binary: the encoder refuses a 31-byte top", () => G.encodeProof({ ...p, top: "0x" + "00".repeat(31) }), G.BinaryError);
  R.throws(g, "binary: the encoder refuses a header that does not hash to the proof's id", () => G.encodeProof({ ...p, n: p.n + 1 }), G.BinaryError);
  R.throws(g, "binary: the encoder refuses a proof that is not gsq 3", () => G.encodeProof({ ...p, gsq: 2 }), G.BinaryError);
  R.throws(g, "binary: the encoder refuses an integer given as a padded string", () => G.encodeProof({ ...p, start: " 1" }), G.BinaryError);
  R.throws(g, "binary: the encoder refuses a node larger than any valid node (its decoder would refuse it)", () =>
    G.encodeProof({ ...p, nodes: ["0x01" + "00".repeat(2563)] }), G.BinaryError);
  R.throws(g, "a range proof carrying a node larger than any valid node is refused by its JSON reader", () =>
    G.verifyProof({ ...p, nodes: [...p.nodes, "0x01" + "00".repeat(2563)] }), G.ProofError);
  if (cert) {
    R.throws(g, "a certificate carrying a leaf larger than any valid leaf is refused by its JSON reader", () =>
      G.verifyCertificate({ ...cert, leaves: [...cert.leaves, "0x" + "00".repeat(16390)] }), G.CertError);
    R.check(g, "encodeCertificate accepts a certificate with no pieces field (zero pieces)", () => {
      const empty = G.buildTree(new Uint8Array(0), "dna");
      const c0 = { gsq: 3, kind: "splice", profile: 1, output: { id: toHex(empty.id), n: 0, top: toHex(empty.top) } };
      const back = G.decodeCertificate(G.encodeCertificate(c0));
      return (back.pieces.length === 0 && G.verifyCertificate(back).n === 0) || "round trip";
    });
  }
  R.throws(g, "binary: a varint of 11 bytes is refused", () => G.decodeBinary(G.concatBytes(head, fromHex("0x" + "80".repeat(10) + "01"))), G.BinaryError);
  R.throws(g, "binary: a varint of 2^64 is refused", () => G.decodeBinary(G.concatBytes(head, fromHex("0x80808080808080808002"))), G.BinaryError);
  R.throws(g, "binary: a varint above 2^64 - 1 (ff..ff 7f) is refused", () => G.decodeBinary(G.concatBytes(head, fromHex("0xffffffffffffffffff7f"))), G.BinaryError);
  R.throws(g, "binary: a leaf larger than any valid leaf is refused", () =>
    G.decodeBinary(G.concatBytes(head, Uint8Array.of(0, 1), fromHex("0x868001"), new Uint8Array(16390))), G.BinaryError);
  R.eq(g, "binary: a literal of every TEXT byte survives the round trip", () => {
    const letters = G.render(Uint8Array.from({ length: 94 }, (_, i) => 0x21 + i), "text");
    const c = { gsq: 3, kind: "splice", profile: 4, inputs: [], pieces: [{ letters }], output: { n: 0, top: toHex(new Uint8Array(32)) }, nodes: [], leaves: [] };
    return G.decodeCertificate(G.encodeCertificate(c)).pieces[0].letters;
  }, G.render(Uint8Array.from({ length: 94 }, (_, i) => 0x21 + i), "text"));
  compactSelfTests(R, cert, small);
  if (cert) chainSelfTests(R, small, edits, cert, accepted, bundles);
  const rnd = stream(77, 64);
  R.check(g, "binary: random bytes after the magic are refused without a crash", () => {
    for (let k = 0; k < 8; k++) {
      const b = G.concatBytes(Uint8Array.of(0x47, 0x53, 0x51, 0x03, 1 + (k & 1)), rnd.subarray(8 * k, 8 * k + 8));
      try {
        G.decodeBinary(b);
        return "accepted random bytes";
      } catch (e) {
        if (!(e instanceof G.BinaryError)) return "threw " + e.name;
      }
    }
    return true;
  });
}
