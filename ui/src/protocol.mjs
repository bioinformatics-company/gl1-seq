// The gl1-seq v3 protocol as gl1-seq Studio uses it: a thin layer over the JavaScript port
// (ports/js), which reproduces every conformance vector of the specification. Ids cross this
// boundary as "0x"-prefixed lowercase hex strings, sequences as Uint8Array codes.
import * as gsq from "../../ports/js/gsq.mjs";

const hex = (b) => gsq.toHex(b);
const bytes = (h) => gsq.fromHex(h);

export function profileOf(p) {
  const x = gsq.getProfile(p);
  return { id: x.id, name: x.name, family: x.family };
}

const DNA_SET = new Set("-ACMGRSVTWYHKDBN");
const RNA_SET = new Set("-ACMGRSVUWYHKDBN");
const AA_SET = new Set(gsq.AA_LETTERS);

/** A profile for pasted letters: DNA, then RNA, then protein, else text. Users can override it. */
export function guessProfile(text) {
  const s = String(text).replace(/\s+/g, "").toUpperCase();
  const all = (set) => { for (const c of s) if (!set.has(c)) return false; return true; };
  if (s && all(DNA_SET)) return gsq.DNA;
  if (s && all(RNA_SET)) return gsq.RNA;
  if (s && all(AA_SET)) return gsq.PROTEIN;
  return gsq.TEXT;
}

/** { codes, mask } of letters (whitespace dropped, lowercase runs recorded as the soft mask). */
export function normalize(text, profile) {
  return gsq.normalize(text, profile);
}

/** Letters of codes [start, end), lowercase inside soft-masked runs. */
export function render(codes, profile, start, end, mask) {
  const txt = gsq.render(codes.subarray(start, end), profile);
  if (!mask || !mask.length || profileOf(profile).family === gsq.FAMILY_BYTE) return txt;
  const out = txt.split("");
  let lo = 0, hi = mask.length;
  while (lo < hi) { const m = (lo + hi) >> 1; if (mask[m][0] + mask[m][1] <= start) lo = m + 1; else hi = m; }
  for (let k = lo; k < mask.length && mask[k][0] < end; k++) {
    const a = Math.max(start, mask[k][0]), b = Math.min(end, mask[k][0] + mask[k][1]);
    for (let i = a; i < b; i++) out[i - start] = out[i - start].toLowerCase();
  }
  return out.join("");
}

/** The canonical tree, with what the studio shows of it. */
export function build(codes, profile) {
  const t = gsq.buildTree(codes, profile);
  let size = 0;
  for (const v of t.objects.values()) size += v.length;
  return {
    id: hex(t.id), n: t.n, depth: t.depth, leaves: t.leaves.length, cuts: t.cuts,
    leafHashes: t.leaves.map((x) => gsq.hexOf(x.hash)), objects: t.objects.size, bytes: size, raw: t,
  };
}

export function aliases(codes, profile) {
  return { refget: gsq.refgetId(codes, profile), md5: gsq.md5Id(codes, profile) };
}

export const canonicalize = (edits, n) => gsq.canonicalize(edits, n);
export const apply = (codes, edits) => gsq.apply(codes, edits);
export const liftRuns = (runs, edits) => gsq.liftRuns(runs, edits);
export const lifter = (edits) => new gsq.Lifter(edits);

/** The DELTA record tree of a canonical script; `register(codes)` names a long insertion (hex id). */
export function delta(edits, profile, register) {
  const fam = profileOf(profile).family;
  const recs = gsq.toRecords(edits, fam, register ? { byRef: (c) => bytes(register(c)) } : {});
  const rt = gsq.buildRtree(gsq.KIND_DELTA, recs);
  return { id: hex(rt.id), records: recs, hex: recs.map(hex), bytes: recs.reduce((a, r) => a + r.length, 0) };
}

/** The script stored as delta records; `lookup(hexId)` returns the codes of a long insertion. */
export function decodeDelta(hexRecords, profile, lookup) {
  return gsq.fromRecords(hexRecords.map(bytes), {
    family: profileOf(profile).family,
    resolve: lookup ? (id) => { const c = lookup(hex(id)); if (!c) throw new Error("unknown inserted sequence " + hex(id)); return c; } : undefined,
  });
}

/** The leaf-aligned soft-mask layer (a record tree), or null when nothing is masked. */
export function maskLayer(tree, runs) {
  const rt = gsq.buildMaskLayer(tree.raw, runs);
  return rt ? { id: hex(rt.id) } : null;
}

export const viewId = (sid, maskId) => hex(gsq.viewId(bytes(sid), [[gsq.KIND_MASK, bytes(maskId)]]));

/** Commit id of SPEC §10.1: tree, parents, author (20 bytes), time (seconds) and canonical-JSON metadata. */
export function commitId({ tree, parents, author, time, meta }) {
  return hex(gsq.commitId(bytes(tree), parents.map(bytes), bytes(author), time, gsq.metaDigest(meta)));
}

export const prove = (tree, start, end) => gsq.prove(tree.raw, start, end);

const MAX_PROOF_RANGE = 20_000_000;   // a small proof can claim a huge range (SPEC §6): refuse longer claims

export function verifyProof(obj) {
  try {
    const p = obj && obj.proof && !("top" in obj) ? obj.proof : obj;
    const r = gsq.verifyProof(p, { maxRange: MAX_PROOF_RANGE });
    return { ok: true, id: String(p.id).toLowerCase(), start: Number(p.start), end: Number(p.end), text: r.text };
  } catch (e) {
    return { ok: false, error: e.message };
  }
}

// ------------------------------------------------------------------ certificates, receipts, histories (SPEC 3.2)
// The work an untrusted certificate may ask for (SPEC §9.1 "Work bounds"): its size does not bound
// it, so a verifier bounds both the symbols compared and the walk's steps; these are the bounds the
// reference's services and CLI use (a few seconds at most). The symbol budget also bounds the bytes
// a compact binary certificate may decode to, as the reference's service does: decoding counts as work.
const BOUNDS = Object.freeze({ maxSymbols: 50_000_000, maxSteps: 4_000_000 });
export const MASK_LAYER_KIND = gsq.KIND_MASK;

/** A certificate with what the studio shows and saves of it: its JSON, its compact binary form (kind 0x03, SPEC 3.2) and the size of the plain one (kind 0x02). */
function packCertificate(cert) {
  const json = JSON.stringify(cert);
  return { cert, json, binary: gsq.encodeCertificateCompact(cert), plainBytes: gsq.encodeCertificate(cert).length,
           objectBytes: gsq.certificateSize(cert), summary: gsq.verifyCertificate(cert, BOUNDS) };
}

/** The splice certificate (SPEC §9.1) that `next` is `base` with the canonical script `edits` applied (trees from build()). */
export function certifyEdit(base, edits, next) {
  return packCertificate(gsq.certify(base.raw.objects, gsq.editPieces(base.raw, edits), next.raw));
}

/**
 * A certified receipt for APPLY of delta records (hex) to `base`, giving `next`; `refs` are the
 * trees its by-reference records insert, each of which the bundle certifies from its letters
 * (`input_certificates`), so that the receipt rests on `base` alone.
 */
export function certifyApply(base, deltaId, recordsHex, next, refs) {
  const stores = [base, next, ...refs].map((t) => t.raw.objects);
  const get = (h) => { const k = gsq.hkey(h); for (const m of stores) { const x = m.get(k); if (x) return x; } return null; };
  return gsq.certifyReceipt(get, "apply", [base.raw], deltaId, { deltaRecords: recordsHex, refs: refs.map((t) => t.raw), output: next.raw });
}

const MAGIC = [0x47, 0x53, 0x51, 0x03];       // "GSQ" | 3: the binary forms (SPEC §6.1)
const isBinary = (b) => b.length >= 4 && MAGIC.every((x, i) => b[i] === x);
/** The JSON form of a binary object; a compact certificate may decode to no more than the symbol budget in bytes. */
const decodeBinary = (b) => gsq.decodeBinary(b, { maxBytes: BOUNDS.maxSymbols });

/**
 * What the verifier was given (pasted text: JSON or the 0x-hex of a binary form; or a file's
 * bytes): { obj, binary }. JSON text is read as strictly as the reference reads it (gsq.parseJson:
 * UTF-8, no byte-order mark, no repeated key, no NaN, no number with a fraction or an exponent).
 */
export function readArtifact(input) {
  let text;
  if (input instanceof Uint8Array) {
    if (isBinary(input)) return { obj: decodeBinary(input), binary: input.length };
    if (input.length >= 3 && input[0] === 0xef && input[1] === 0xbb && input[2] === 0xbf) throw new Error("the file starts with a byte-order mark, which gl1-seq JSON may not");
    try { text = new TextDecoder("utf-8", { fatal: true }).decode(input); } catch (e) { throw new Error("the file is neither a binary gl1-seq object nor UTF-8 text"); }
  } else {
    text = String(input);
    if (text.charCodeAt(0) === 0xfeff) throw new Error("the text starts with a byte-order mark, which gl1-seq JSON may not");
  }
  const s = text.trim();
  const hex = s.replace(/\s+/g, "");
  if (/^(0[xX])?[0-9a-fA-F]+$/.test(hex)) {
    const b = gsq.fromHex(hex.startsWith("0X") ? "0x" + hex.slice(2) : hex);
    if (!isBinary(b)) throw new Error("hex text that is not a binary gl1-seq object (they start with 0x47535103)");
    return { obj: decodeBinary(b), binary: b.length };
  }
  let obj;
  try { obj = gsq.parseJson(s); } catch (e) { throw new Error(/^not JSON/.test(e.message) ? "not JSON, and not the hex of a binary form" : e.message); }
  if (obj && typeof obj === "object" && obj.proof && typeof obj.proof === "object" && !("top" in obj)) obj = obj.proof;   // a gsq_get result
  return { obj, binary: 0 };
}

/**
 * Verifies a range proof, splice certificate, certified receipt or history bundle against the
 * identifiers alone. Returns { ok: true, kind, binary, ... } (with the coordinate map of a
 * certificate or receipt, and the bundle of a history, for lifting) or { ok: false, error }.
 */
export function verifyArtifact(input) {
  try {
    const { obj, binary } = readArtifact(input);
    const kind = obj && typeof obj === "object" ? obj.kind : undefined;
    if (kind === "range") {
      const r = gsq.verifyProof(obj, { maxRange: MAX_PROOF_RANGE });
      return { ok: true, kind, binary, id: String(obj.id).toLowerCase(), n: Number(obj.n), start: Number(obj.start), end: Number(obj.end), text: r.text };
    }
    if (kind === "splice" || (kind === "certified_receipt" && obj.certificate)) {
      const m = gsq.coordinateMap(obj, BOUNDS);
      const cert = kind === "splice" ? obj : obj.certificate;
      return { ok: true, kind, binary, summary: m.summary, segments: m.segments, inputN: cert.inputs.map((t) => Number(t.n)),
               pieces: cert.pieces.length, objectBytes: gsq.certificateSize(cert), obj };
    }
    if (kind === "certified_receipt") {
      return { ok: true, kind, binary, summary: gsq.verifyReceiptBundle(obj, BOUNDS), segments: null };
    }
    if (kind === "history") {
      return { ok: true, kind, binary, summary: gsq.verifyHistory(obj, BOUNDS), bundle: obj };
    }
    return { ok: false, error: "not a range proof, splice certificate, certified receipt or history bundle" };
  } catch (e) {
    return { ok: false, error: e.message };
  }
}

/** Images of intervals [start, end) through a verified certificate or receipt (of input `input`) or history (of its root). */
export function liftThrough(v, intervals, input, strict) {
  if (v.kind === "history") return gsq.liftHistory(v.bundle, intervals, { strict, ...BOUNDS }).lifted;
  return gsq.lift(v.segments, intervals, input, strict);
}

/** Where output intervals [start, end) come from through a verified certificate or receipt: [start, end, input | null, input start]. */
export function originThrough(v, intervals) {
  return gsq.origin(v.segments, intervals);
}

/**
 * The coordinate map of a verified certificate or receipt as a UCSC chain file (liftOver, CrossMap
 * read it), exactly as gsq's service writes it: verified again, every block a copied piece the
 * certificate proves, comment lines naming the sequence ids. `names`: one per input, then the output's.
 */
export function chainFileOf(v, names) {
  return gsq.certifiedChain(v.obj, { ...BOUNDS, names }).chain;
}

/** Why the port would refuse these chain names (one per input, then the output's), or null: the check alone, without the certificate. */
export function chainNamesError(names) {
  try {
    gsq.chainFile([], names.slice(0, -1).map(() => 0), 0, names.slice(0, -1), names[names.length - 1]);
    return null;
  } catch (e) {
    return e.message;
  }
}

/** Occurrences of a pattern of codes, overlaps included, with the reference's matching rules:
 *  a nucleotide pattern code matches any non-empty subset of its bases (N matches any base; a
 *  sequence N matches only N); protein X matches any residue, B = D/N, Z = E/Q, J = I/L; text exact.
 *  Both strands for nucleotides (a palindrome once). */
export function search(codes, profile, pattern, bothStrands, max = 1000) {
  const fam = profileOf(profile).family;
  const allowed = (c) => {
    const t = new Uint8Array(256);
    if (fam === gsq.FAMILY_NUC) { if (c === 0) t[0] = 1; else for (let x = 1; x < 16; x++) if ((x & ~c) === 0) t[x] = 1; }
    else if (fam === gsq.FAMILY_AA) {
      const g = { 26: Array.from({ length: 26 }, (_, i) => i + 1), 21: [3, 12, 21], 22: [4, 14, 22], 23: [8, 10, 23] }[c] || [c];
      for (const x of g) t[x] = 1;
    } else t[c] = 1;
    return t;
  };
  const scan = (pat, strand, out) => {
    const tabs = Array.from(pat, allowed), m = pat.length;
    for (let i = 0; i + m <= codes.length && out.length < max; i++) {
      let ok = true;
      for (let j = 0; j < m; j++) if (!tabs[j][codes[i + j]]) { ok = false; break; }
      if (ok) out.push({ pos: i, strand });
    }
    return out;
  };
  const hits = scan(pattern, "+", []);
  if (bothStrands && fam === gsq.FAMILY_NUC) {
    const rc = gsq.revcomp(pattern);
    if (!gsq.equalBytes(rc, pattern)) scan(rc, "−", hits);
    hits.sort((a, b) => a.pos - b.pos);
  }
  return hits.slice(0, max);
}
