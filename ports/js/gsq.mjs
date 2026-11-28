// gl1-seq v3, JavaScript port: entry module.
//
//   import * as gsq from "./gsq.mjs";
//   const { codes } = gsq.normalize("ACGTNNNN", "dna");
//   gsq.toHex(gsq.buildTree(codes, "dna").id);           // the sequence id
//   gsq.verifyProof(proofJson);                          // { codes, text } or throws
//   gsq.verifyCertificate(certJsonOrBytes);              // splice certificates (SPEC §9.1)
//
// Everything is synchronous and dependency-free; see README.md for the API and its coverage.

import { getProfile, normalize, buildTree, toHex, bytesArg } from "./core.mjs";
import {
  KIND_ASSEMBLY, KIND_MASK, assemblyRecord, buildMaskLayer, buildRtree, md5Id, mergeRuns, refgetId, viewId,
} from "./layers.mjs";

export * from "./core.mjs";
export * from "./layers.mjs";
export * from "./certify.mjs";
export * from "./history.mjs";
export { sha512, md5 } from "./hash.mjs";

export const VERSION = "3.3.0-js";

// ------------------------------------------------------------------------------- FASTA
const isSpace = (b) => b === 0x20 || b === 0x09 || b === 0x0a || b === 0x0d || b === 0x0b || b === 0x0c;

function strip(b) {
  let s = 0, e = b.length;
  while (s < e && isSpace(b[s])) s++;
  while (e > s && isSpace(b[e - 1])) e--;
  return b.subarray(s, e);
}

function headerText(b) {
  let s = "";
  for (let i = 0; i < b.length; i++) s += b[i] < 0x80 ? String.fromCharCode(b[i]) : "\ufffd";
  return s;
}

/**
 * FASTA records [{ name, description, seq }] with the semantics of gl1seq/fasta.py: lines split
 * at "\n" and stripped; a header's name is the text before its first ASCII whitespace byte
 * (space, \t, \n, \v, \f, \r, as samtools and minimap2 read it; "seq" if empty);
 * sequence bytes are returned raw (case and IUPAC kept; normalize() turns them into codes and a
 * soft mask); lines before the first header are ignored. `input` is a string or bytes.
 */
export function parseFasta(input) {
  const bytes = typeof input === "string" ? new TextEncoder().encode(input) : bytesArg(input, "FASTA");
  const records = [];
  let name = null, desc = "", parts = [];
  const finish = () => {
    let n = 0;
    for (const p of parts) n += p.length;
    const seq = new Uint8Array(n);
    let o = 0;
    for (const p of parts) {
      seq.set(p, o);
      o += p.length;
    }
    records.push({ name, description: desc, seq });
  };
  let i = 0;
  while (i < bytes.length) {
    let j = bytes.indexOf(0x0a, i);
    if (j < 0) j = bytes.length;
    const line = bytes.subarray(i, j);
    i = j + 1;
    if (line.length && line[0] === 0x3e) {
      if (name !== null) finish();
      const header = headerText(strip(line.subarray(1)));
      const sp = header.search(/[ \t\n\v\f\r]/);
      name = sp < 0 ? header : header.slice(0, sp);
      desc = sp < 0 ? "" : header.slice(sp + 1);
      if (!name) name = "seq";
      parts = [];
    } else {
      const s = strip(line);
      if (s.length) parts.push(s);
    }
  }
  if (name !== null) finish();
  return records;
}

/**
 * Ids of one FASTA record as repo.add_fasta computes them: { name, description, n, id, leaves,
 * depth, cuts, maskId, viewId, maskRuns, runs (merged soft-mask runs), refget, md5,
 * assemblyRecord } or { name, description, error }. `opts.trees` also keeps { tree, codes, mask }
 * (for proofs); `opts.aliases === false` skips refget and MD5.
 */
export function recordIds(record, profile, opts = {}) {
  const prof = getProfile(profile);
  const row = { name: record.name, description: record.description || "" };
  try {
    const { codes, mask } = normalize(record.seq, prof);
    const tree = buildTree(codes, prof, { objects: !!opts.trees });
    const layer = mask.length ? buildMaskLayer(tree, mask) : null;
    const runs = mergeRuns(mask);
    Object.assign(row, {
      n: tree.n, id: toHex(tree.id), leaves: tree.leaves.length, depth: tree.depth, cuts: tree.cuts,
      maskId: layer ? toHex(layer.id) : null,
      viewId: layer ? toHex(viewId(tree.id, [[KIND_MASK, layer.id]])) : null,
      maskRuns: runs.length, runs,
    });
    if (opts.aliases !== false) {
      row.refget = refgetId(codes, prof);
      row.md5 = md5Id(codes, prof);
    }
    if (opts.trees) Object.assign(row, { tree, codes, mask });
    row.assemblyRecord = assemblyRecord(record.name, tree.id, tree.n, layer ? layer.id : null);
  } catch (e) {
    if (!(e instanceof Error)) throw e;
    row.error = e.message;
  }
  return row;
}

/** The id ("0x..") of the ASSEMBLY record tree over assembly records, in file order. */
export function assemblyId(assemblyRecords) {
  return toHex(buildRtree(KIND_ASSEMBLY, assemblyRecords).id);
}

/**
 * What the Python reference's repo.add_fasta computes for a FASTA file, without a repository:
 * the recordIds() of every record and the id of the ASSEMBLY record tree over all of them. A
 * record that fails (bad letters, duplicate or invalid name) leaves assemblyId null with
 * assemblyError set, as add_fasta would refuse the whole file.
 */
export function fastaIds(input, profile, opts = {}) {
  const prof = getProfile(profile);
  const seen = new Set();
  const records = [];
  let assemblyError = null;
  for (const r of parseFasta(input)) {
    const row = seen.has(r.name)
      ? { name: r.name, description: r.description, error: `duplicate sequence name '${r.name}'` }
      : recordIds(r, prof, opts);
    seen.add(r.name);
    if (row.error && !assemblyError) assemblyError = `record '${r.name}': ${row.error}`;
    records.push(row);
  }
  let id = null;
  if (!assemblyError) {
    try {
      id = assemblyId(records.map((r) => r.assemblyRecord));
    } catch (e) {
      assemblyError = e.message;
    }
  }
  return { profile: prof.id, records, assemblyId: id, assemblyError };
}

/** The gl1-seq id ("0x..") of letters in a profile. */
export function sequenceId(text, profile) {
  const { codes } = normalize(text, profile);
  return toHex(buildTree(codes, profile, { objects: false }).id);
}
