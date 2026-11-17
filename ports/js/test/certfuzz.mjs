// Certificate, receipt and binary-form fuzz (fixtures/make_cert_fuzz.py): edits of the objects of
// tests/vectors/splice_vectors.json, each with the Python reference's verdict. Certificates and
// receipt bundles must be accepted or refused as the reference does (accepted certificates with
// the same counts of the §9.1 walk: symbols compared, subtrees matched, objects expanded on each
// side, steps; bounds on symbols and on steps; accepted receipts with the ids they assume
// canonical); edited certificates must be refused by the binary encoders (kind 0x02 and the
// compact kind 0x03) exactly when the reference's refuse them, and otherwise encode to their bytes
// (by keccak), the compact ones decoding as they do for the reference; edited binary forms of both
// kinds must be refused (compact ones with the reference's message), or decode to the same JSON
// (compared by the keccak of its canonical text) and then verify or fail as they do for the
// reference. Random piece tables over the vector inputs must give the reference's output id,
// certificate and compact form (by keccak). The fixture is read with the numbers its JSON writes
// as floats kept apart (an integer with a fraction, such as 0.0, is no integer to the reference),
// as { $float: text }.

import * as G from "../gsq.mjs";
import { recipeCodes } from "./recipes.mjs";
import { concatenation } from "./splice.mjs";

const { toHex, fromHex } = G;
const clone = (x) => (x === undefined ? x : JSON.parse(JSON.stringify(x)));

function at(obj, path) {
  for (let i = 0; i < path.length - 1; i++) obj = obj[path[i]];
  return [obj, path[path.length - 1]];
}

/** The JSON edits of make_cert_fuzz.py (apply_json), on a copy. */
export function applyJson(obj, ops) {
  obj = clone(obj);
  for (const op of ops) {
    const [p, k] = at(obj, op[1]);
    if (op[0] === "del") {
      if (Array.isArray(p)) p.splice(k, 1);
      else delete p[k];
    } else if (op[0] === "set") {
      p[k] = clone(op[2]);
    } else if (op[0] === "add") {
      p[k] = p[k] + op[2];
    } else if (op[0] === "insert") {
      p.splice(k, 0, clone(op[2]));
    } else if (op[0] === "flip") {
      const b = fromHex(p[k]);
      b[op[2]] ^= op[3];
      p[k] = toHex(b);
    } else if (op[0] === "trunc") {
      const b = fromHex(p[k]);
      p[k] = toHex(b.subarray(0, Math.max(0, b.length - op[2])));
    } else if (op[0] === "move" || op[0] === "copy") {
      const x = op[0] === "move" ? p.splice(k, 1)[0] : clone(p[k]);
      const [q, j] = at(obj, op[2]);
      q.splice(j, 0, x);
    } else if (op[0] === "reverse") {
      p[k] = p[k].slice().reverse();
    } else if (op[0] === "split") {
      const pc = p[k];
      const parts = "letters" in pc
        ? [{ letters: pc.letters.slice(0, op[2]) }, { letters: pc.letters.slice(op[2]) }]
        : [{ ...pc, end: pc.start + op[2] }, { ...pc, start: pc.start + op[2] }];
      p.splice(k, 1, ...parts);
    } else {
      throw new Error("unknown edit " + op[0]);
    }
  }
  return obj;
}

/** The byte edits of make_cert_fuzz.py (apply_bytes). */
export function applyBytes(b, ops) {
  const x = Array.from(b);
  for (const op of ops) {
    if (op[0] === "flip") x[op[1]] ^= op[2];
    else if (op[0] === "set") x[op[1]] = op[2];
    else if (op[0] === "del") x.splice(op[1], op[2]);
    else if (op[0] === "ins") x.splice(op[1], 0, ...fromHex(op[2]));
    else if (op[0] === "trunc") x.length = Math.min(x.length, op[1]);
    else if (op[0] === "app") x.push(...fromHex(op[1]));
    else throw new Error("unknown edit " + op[0]);
  }
  return Uint8Array.from(x);
}

/** json.dumps(x, sort_keys=True, separators=(",", ":")) for the values the decoders return. */
function canonical(x) {
  if (typeof x === "bigint") return x.toString();
  if (x === null || typeof x === "number" || typeof x === "boolean") return String(x);
  if (typeof x === "string") return JSON.stringify(x);
  if (Array.isArray(x)) return "[" + x.map(canonical).join(",") + "]";
  return "{" + Object.keys(x).sort().map((k) => JSON.stringify(k) + ":" + canonical(x[k])).join(",") + "}";
}

const SUMMARY = ["output", "n", "symbols_compared", "matched_subtrees", "expanded_output", "expanded_input", "steps"];

/**
 * A verdict of ours against the reference's: true, or a string saying how they differ. With
 * `sameMessage`, a refusal must also carry the reference's message (as its fixture keeps it: the
 * exception's type, ": ", its message, at most 100 characters).
 */
function compare(c, fn, Err, accepted, sameMessage = false) {
  let got;
  try {
    got = fn();
  } catch (e) {
    if (!(e instanceof Err)) return `crashed with ${e && e.name}: ${e && e.message}`;
    if (c.ok) return `refused (${e.message}); the reference accepts it`;
    const mine = `${e.name}: ${e.message}`.slice(0, 100);
    return !sameMessage || mine === c.error || `refused with "${mine}", the reference with "${c.error}"`;
  }
  if (!c.ok) return `accepted; the reference refuses it with ${c.error}`;
  return accepted(got);
}

/** What decoding a compact form gives, in the fixture's terms: "same" (the certificate back), "other", or the refusal. */
function backOf(b, cert) {
  try {
    return canonical(G.decodeBinary(b)) === canonical(cert) ? "same" : "other";
  } catch (e) {
    return `${e.name}: ${e.message}`.slice(0, 100);
  }
}

/** One random piece table: the reference's output id, certificate and compact form (by the keccak of its canonical JSON and of its bytes). */
function genCase(c, ctx) {
  const pieces = c.pieces.map((p) => ("input" in p ? { tree: ctx.inputs[p.input].tree, start: p.start, end: p.end }
    : { codes: "recipe" in p ? recipeCodes(p.recipe, c.profile) : fromHex(p.codes) }));
  const byTree = new Map(Object.values(ctx.inputs).map((x) => [x.tree, x.codes]));
  const tree = G.buildTree(concatenation(pieces, (t) => byTree.get(t)), c.profile);
  if (toHex(tree.id) !== c.output) return `output ${toHex(tree.id)}, want ${c.output}`;
  const cert = G.certify(ctx.store, pieces, tree);
  if (toHex(G.keccak256(G.asciiBytes(canonical(cert)))) !== c.digest) {
    return `another certificate (${cert.nodes.length} nodes, ${cert.leaves.length} leaves; the reference's has ${c.objects.join(" and ")})`;
  }
  if (G.verifyCertificate(cert).output !== c.output) return "the certificate does not verify";
  if (c.compact !== undefined) {
    const b = G.encodeCertificateCompact(cert);
    if (toHex(G.keccak256(b)) !== c.compact) return `another compact form (${b.length} bytes)`;
    if (backOf(b, cert) !== "same") return "the compact form does not decode to the certificate";
    if (G.verifyCertificate(b).output !== c.output) return "the compact form does not verify";
  }
  if (c.chain !== undefined) {
    const text = G.certifiedChain(cert, ctx.chainBounds).chain;
    if (text !== c.chain) return "another chain file: " + firstLineDiff(text, c.chain);
  }
  return true;
}

/** The first line where two texts differ, for failure messages. */
function firstLineDiff(a, b) {
  const x = a.split("\n"), y = b.split("\n");
  for (let i = 0; i < Math.max(x.length, y.length); i++) {
    if (x[i] !== y[i]) return `line ${i + 1}: ${JSON.stringify(x[i])}, the reference's ${JSON.stringify(y[i])}`;
  }
  return "same lines";
}

/**
 * Runs the fixture's cases into the Results object R (group "fuzz.splice"). `ctx` is what runSplice
 * returns (the vector inputs and their objects), for the random piece tables.
 */
export function runCertFuzz(R, fx, vectors, ctx) {
  const g = "fuzz.splice";
  const certs = new Map(vectors.certificates.accept.map((c) => [c.name, c.certificate]));
  const bundles = new Map(vectors.receipts.accept.map((c) => [c.name, c.bundle]));
  // the bounds of the reference's service, under which its chain files were written
  const chainBounds = fx.chain_bounds ? { maxSymbols: fx.chain_bounds.max_symbols, maxSteps: fx.chain_bounds.max_steps } : {};
  ctx = { ...ctx, chainBounds };
  const bases = new Map();
  for (const [name, digest] of Object.entries(fx.binary_bases)) {
    const [kind, key] = name.split(":");
    R.check(g, `binary form of ${name} as the reference encodes it`, () => {
      const b = kind === "cert" ? G.encodeCertificate(certs.get(key)) : kind === "ccert" ? G.encodeCertificateCompact(certs.get(key))
        : G.encodeProof(vectors.binary.proofs[Number(key)].json);
      bases.set(name, b);
      return toHex(G.keccak256(b)) === digest || "different bytes";
    });
  }
  fx.cases.forEach((c, k) => {
    if (c.kind === "gen") {
      R.check(g, `case ${k} (piece table, profile ${c.profile}: ${JSON.stringify(c.pieces).slice(0, 80)})`, () => genCase(c, ctx));
      return;
    }
    const bound = c.max_symbols !== undefined ? ", maxSymbols " + c.max_symbols : c.max_steps !== undefined ? ", maxSteps " + c.max_steps
      : c.max_bytes !== undefined ? ", maxBytes " + c.max_bytes : "";
    const label = c.why ? `case ${k} (${c.kind}${bound}: ${c.why})` : `case ${k} (${c.kind} ${c.base}${bound}: ${JSON.stringify(c.ops).slice(0, 70)})`;
    if (c.kind === "cert") {
      R.check(g, label, () => compare(c, () => G.verifyCertificate(applyJson(certs.get(c.base), c.ops),
        { maxSymbols: c.max_symbols === undefined ? null : c.max_symbols, maxSteps: c.max_steps === undefined ? null : c.max_steps }), G.CertError, (s) => {
        const mine = SUMMARY.map((f) => s[f]), want = SUMMARY.map((f) => c.summary[f]);
        return JSON.stringify(mine) === JSON.stringify(want) || `summary ${JSON.stringify(mine)}, want ${JSON.stringify(want)}`;
      }));
    } else if (c.kind === "receipt") {
      R.check(g, label, () => compare(c, () => G.verifyReceiptBundle(applyJson(bundles.get(c.base), c.ops)), G.CertError,
        (s) => (s.receipt === c.receipt && s.output === c.output && JSON.stringify(s.assumes_canonical) === JSON.stringify(c.assumes_canonical)) ||
          `receipt ${s.receipt}, output ${s.output}, assumes ${JSON.stringify(s.assumes_canonical)}`));
    } else if (c.kind === "encode") {
      // the encoder refuses what the JSON verifier refuses, and otherwise writes the reference's bytes
      R.check(g, label, () => compare(c, () => G.encodeCertificate(applyJson(certs.get(c.base), c.ops)), G.BinaryError,
        (b) => toHex(G.keccak256(b)) === c.keccak || "other bytes than the reference's"));
    } else if (c.kind === "chain") {
      // the chain file the reference's service writes, text for text, or its refusal with its message
      R.check(g, c.names !== undefined && c.names !== null ? `${label} names ${JSON.stringify(c.names)}${c.as ? " as " + c.as : ""}` : label + (c.as ? " as " + c.as : ""), () => {
        let obj = c.of === "receipt" ? clone(bundles.get(c.base)) : c.of === "history" ? clone(vectors.histories.accept[Number(c.base)].bundle)
          : applyJson(certs.get(c.base), c.ops);
        if (c.as === "compact") obj = toHex(G.encodeCertificateCompact(obj));
        let text;
        try {
          text = G.certifiedChain(obj, { ...chainBounds, names: c.names }).chain;
        } catch (e) {
          if (!(e instanceof G.CertError)) return `crashed with ${e && e.name}: ${e && e.message}`;
          if (c.ok) return `refused (${e.message}); the reference writes a chain file`;
          return e.message === c.error || `refused with "${e.message}", the reference with "${c.error}"`;
        }
        if (!c.ok) return `wrote a chain file; the reference refuses with "${c.error}"`;
        return text === c.chain || "another chain file: " + firstLineDiff(text, c.chain);
      });
    } else if (c.kind === "cencode") {
      // the compact encoder refuses where the reference's fails (with a BinaryError here, whatever the
      // reference raised), and otherwise writes its bytes, which decode as they do for the reference
      R.check(g, label, () => {
        const cert = applyJson(certs.get(c.base), c.ops);
        return compare(c, () => G.encodeCertificateCompact(cert), G.BinaryError, (b) => {
          if (toHex(G.keccak256(b)) !== c.keccak) return "other bytes than the reference's";
          const back = backOf(b, cert);
          return back === c.back || `decoding it gives ${back}; for the reference ${c.back}`;
        });
      });
    } else {
      const compact = c.base.startsWith("ccert:");
      R.check(g, label, () => {
        const base = bases.get(c.base);
        if (!base) return "no base";
        const opts = c.max_bytes === undefined ? {} : { maxBytes: c.max_bytes };
        return compare(c, () => G.decodeBinary(applyBytes(base, c.ops), opts), G.BinaryError, (d) => {
          const digest = toHex(G.keccak256(G.asciiBytes(canonical(d))));
          if (digest !== c.digest) return "decodes to another JSON form";
          let verified = true;
          try {
            if (d.kind === "range") G.verifyProof(d, { maxRange: fx.max });
            else G.verifyCertificate(d, { maxSymbols: fx.max });
          } catch (e) {
            if (!(e instanceof G.GsqError)) return `verification crashed with ${e && e.name}`;
            verified = false;
          }
          return verified === c.verified || `the decoded object ${verified ? "verifies" : "fails"}; for the reference it ${c.verified ? "verifies" : "fails"}`;
        }, compact);
      });
    }
  });
}
