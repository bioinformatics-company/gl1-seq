// gl1-seq v3.1, JavaScript port: verifiable histories (SPEC.md §10.4).
//
//   verifyHistory(bundle, { trustedRoot, maxSymbols, maxSteps }): a history bundle is a branch's
//     first-parent chain of commits for one sequence. Every commit id must hash from its fields
//     (tree, parents, author, time, canonical metadata), each commit's first parent must be the
//     previous commit, the stated sequence must be the commit's (a record proof of the assembly
//     member, the view id, or the tree itself), and every change of the sequence must be certified:
//     a commit whose metadata records its edit script carries a certified receipt for APPLY of that
//     script to the previous sequence (inserted sequences certified from their letters inside it);
//     any other change carries a splice certificate whose first input is the previous sequence
//     (other inputs certified from their letters). The bundle's root_sequence and head, when
//     present, must be its first sequence and its last commit. If the root is canonical (trusted),
//     every sequence of the chain is then the canonical tree of the root with the certified changes
//     applied in order.
//   liftHistory(bundle, intervals, { strict, trustedRoot, maxSymbols, maxSteps }): the same check,
//     then intervals of the root carried through every certified change to the head (THEORY Cor 6.2).
//
// Mirrors gl1seq/history.py (verify_history, lift_history), messages included. Plain ES2020
// module, no dependencies.

import { GsqError, equalBytes, fromHex, toHex, toSafeInt } from "./core.mjs";
import { KIND_ASSEMBLY, commitId, metaDigest, parseAssemblyRecord, pyRepr, verifyIndex, viewId } from "./layers.mjs";
import { CertError, coordinateMap, lift, verifyCertificate } from "./certify.mjs";

export class HistoryError extends GsqError {}

const MAX_SAFE = 9007199254740991n;
const TWO64 = 1n << 64n;

/** What the reference reports as "malformed history bundle: <type> <message>" (a Python KeyError, TypeError, ...). */
class Malformed extends Error {
  constructor(type, message) {
    super(message);
    this.pyType = type;
  }
}

const isObject = (x) => !!x && typeof x === "object" && !Array.isArray(x) && !(x instanceof Uint8Array);
const has = (o, k) => isObject(o) && Object.prototype.hasOwnProperty.call(o, k);
/** o.get(k, d) of a JSON object. */
const get = (o, k, d = null) => (has(o, k) ? o[k] : d);
/** o[k] of a JSON object, or the KeyError (TypeError when o is no object) Python raises. */
function need(o, k) {
  if (!isObject(o)) throw new Malformed("TypeError", `${o === null ? "'NoneType'" : `'${Array.isArray(o) ? "list" : typeof o}'`} object is not subscriptable`);
  if (!Object.prototype.hasOwnProperty.call(o, k)) throw new Malformed("KeyError", pyRepr(k));
  return o[k];
}
/** Python's truthiness of a JSON value. */
const falsy = (x) => x === null || x === undefined || x === false || x === 0 || x === "" ||
  (Array.isArray(x) && !x.length) || (isObject(x) && !Object.keys(x).length);

/** Bytes of a hex string, strictly (the reference's _b: an optional "0x", an even number of hex digits), of a fixed size if given. */
function hb(x, size = null) {
  let b;
  if (x instanceof Uint8Array) b = x;
  else if (typeof x !== "string") throw new HistoryError("expected a hex string");
  else {
    const t = x.startsWith("0x") ? x.slice(2) : x;
    if (t.length % 2 || !/^[0-9a-fA-F]*$/.test(t)) throw new HistoryError("malformed hex string");
    b = fromHex(t);
  }
  if (size !== null && b.length !== size) throw new HistoryError(`expected ${size} bytes, got ${b.length}`);
  return b;
}

/** A u64 by the rule of every integer of a history (the reference's _uint), as a CertError like it raises. */
function uint(v, what) {
  let x;
  if (typeof v === "boolean") throw new CertError(`${what} must be an integer`);
  if (typeof v === "bigint") x = v;
  else if (typeof v === "number" && Number.isInteger(v)) x = BigInt(v);
  else if (typeof v === "string" && /^[0-9]{1,20}$/.test(v)) x = BigInt(v);
  else throw new CertError(`${what} must be an integer below 2^64`);
  if (x < 0n) throw new CertError(`${what} must not be negative`);
  if (x >= TWO64) throw new CertError(`${what} must be below 2^64`);
  return x <= MAX_SAFE ? Number(x) : x;
}

/** Whether commit metadata records the edit script of `member` from the sequence `prev` (the reference's _records_script). */
function recordsScript(meta, member, prev) {
  const es = isObject(meta) ? get(meta, "edit_script") : null;
  if (!isObject(es) || get(es, "member") !== member || prev === null) return false;
  try {
    return equalBytes(hb(get(es, "base")), prev);
  } catch (e) {
    return false;
  }
}

/** Ids of a JSON list as the reference iterates it (a string iterates its characters). */
function idsOf(x) {
  if (Array.isArray(x)) return x.map((v) => hb(v, 32));
  if (typeof x === "string") return [...x].map((v) => hb(v, 32));
  if (isObject(x)) return Object.keys(x).map((v) => hb(v, 32));
  throw new Malformed("TypeError", `'${x === null ? "NoneType" : typeof x}' object is not iterable`);
}

/** A nested check of entry k (a certificate's or a receipt's verification), its refusal naming the entry (the reference's _entry). */
function entry(k, fn) {
  try {
    return fn();
  } catch (x) {
    if (x instanceof CertError) throw new HistoryError(`entry ${k}: ${x.message}`);
    throw x;
  }
}

/** The bounds both certificate verifiers take. */
function boundsOf(opts) {
  const one = (k) => (opts[k] === undefined || opts[k] === null ? null : toSafeInt(opts[k], k));
  return { maxSymbols: one("maxSymbols"), maxSteps: one("maxSteps") };
}

/** The checks of verifyHistory (the reference's _verify_history); also, per change, the map that certifies it. */
function verifyChain(bundle, opts) {
  const bounds = boundsOf(opts);
  const member = get(bundle, "member");
  if (member !== null && typeof member !== "string") throw new HistoryError("member must be a name or null");
  const entries = get(bundle, "entries");
  if (!Array.isArray(entries) || !entries.length) throw new HistoryError("empty history");
  let prevCommit = null, prevSid = null, changes = 0;
  const maps = [];                             // per change, in order: { k, prev, segments, inputs }
  entries.forEach((e, k) => {
    if (!isObject(e)) throw new HistoryError(`entry ${k} is not an object`);
    let cid;
    try {
      if (need(e, "meta") === null) throw new HistoryError("commit without metadata");
      const md = metaDigest(e.meta);
      if (!Array.isArray(need(e, "parents"))) throw new HistoryError("parents must be a list");
      const tree = hb(need(e, "tree"), 32), parents = e.parents.map((p) => hb(p, 32)), author = hb(need(e, "author"), 20);
      const time = uint(need(e, "time"), "commit time");
      if (parents.length > 8) throw new HistoryError("a commit has at most 8 parents");
      cid = commitId(tree, parents, author, time, md);
    } catch (x) {
      throw new HistoryError(`entry ${k}: ${x.message}`);
    }
    if (!equalBytes(cid, hb(need(e, "commit"), 32))) throw new HistoryError(`entry ${k}: commit id does not hash from its fields`);
    if (prevCommit !== null && (!e.parents.length || !equalBytes(hb(e.parents[0], 32), prevCommit))) {
      throw new HistoryError(`entry ${k}: first parent is not the previous commit`);
    }
    const tree = hb(e.tree, 32);
    let sid;
    if (has(e, "member_proof")) {
      const p = e.member_proof;
      if (!equalBytes(hb(need(p, "rtree"), 32), tree) || get(p, "rkind") !== KIND_ASSEMBLY) {
        throw new HistoryError(`entry ${k}: the member proof is not for the commit's assembly`);
      }
      let rec;
      try {
        rec = parseAssemblyRecord(verifyIndex(p));
      } catch (x) {
        throw new HistoryError(`entry ${k}: member proof: ${x.message}`);
      }
      if (rec.name !== member) throw new HistoryError(`entry ${k}: the proof shows member ${pyRepr(rec.name)}`);
      sid = rec.id;
    } else if (has(e, "view")) {
      const v = e.view;
      sid = hb(need(v, "seq"), 32);
      const raw = need(v, "layers");
      if (!Array.isArray(raw)) throw new Malformed("TypeError", "the view's layers are not a list");
      const layers = raw.map((item) => {
        if (!Array.isArray(item) || item.length !== 2) {
          throw new Malformed("ValueError", Array.isArray(item) && item.length > 2 ? "too many values to unpack (expected 2)"
            : `not enough values to unpack (expected 2, got ${Array.isArray(item) ? item.length : 0})`);
        }
        return [uint(item[0], "layer kind"), hb(item[1], 32)];
      });
      // view_id writes the count and each kind as one byte
      if (layers.length > 255 || layers.some(([kind]) => typeof kind !== "number" || kind > 255)) {
        throw new Malformed("ValueError", "bytes must be in range(0, 256)");
      }
      if (!equalBytes(viewId(sid, layers), tree)) throw new HistoryError(`entry ${k}: view id mismatch`);
    } else {
      if (member !== null) throw new HistoryError(`entry ${k}: a member history needs a member proof`);
      sid = tree;
    }
    if (!equalBytes(hb(need(e, "sequence"), 32), sid)) throw new HistoryError(`entry ${k}: stated sequence differs from the tree's`);
    if (prevSid !== null && !equalBytes(sid, prevSid)) {
      changes++;
      let extraCerts = get(e, "input_certificates");
      if (falsy(extraCerts)) extraCerts = {};
      if (!isObject(extraCerts)) throw new HistoryError(`entry ${k}: input_certificates must be an object`);
      // keys name sequences: compared as bytes, as the reference does (_b(key, 32))
      const extraById = new Map(Object.keys(extraCerts).map((key) => [toHex(hb(key, 32)), extraCerts[key]]));
      if (has(e, "certified_receipt") && has(e, "certificate")) {
        throw new HistoryError(`entry ${k}: a change carries one proof, a certified receipt or a certificate`);
      }
      let m;
      const script = recordsScript(e.meta, member, prevSid);
      if (script) {
        // the commit names its edit script: only a certified receipt for exactly that script
        // certifies it (a plain certificate would prove some piece table, not this one)
        let b = get(e, "certified_receipt");
        if (!isObject(b)) throw new HistoryError(`entry ${k}: the commit records an edit script but carries no certified receipt`);
        const es = e.meta.edit_script;
        if (get(b, "op") !== "apply") throw new HistoryError(`entry ${k}: the receipt does not apply a delta to the previous sequence`);
        const ins = idsOf(get(b, "inputs", []));
        if (ins.length !== 1 || !equalBytes(ins[0], prevSid)) throw new HistoryError(`entry ${k}: the receipt does not apply a delta to the previous sequence`);
        if (!equalBytes(hb(get(es, "delta"), 32), hb(get(b, "params"), 32))) throw new HistoryError(`entry ${k}: the receipt is not the edit the commit records`);
        if (!falsy(extraCerts) && !has(b, "input_certificates")) b = { ...b, input_certificates: extraCerts };   // bundles of v3.1.0 kept them on the entry
        m = entry(k, () => {
          if (b.gsq !== 3 || b.kind !== "certified_receipt") throw new CertError("not a certified receipt");
          return coordinateMap(b, bounds);
        });
        if (!equalBytes(hb(m.summary.output, 32), sid)) throw new HistoryError(`entry ${k}: the receipt's output is not the commit's sequence`);
        const unproven = m.summary.assumes_canonical.filter((x) => !equalBytes(hb(x, 32), prevSid));
        if (unproven.length) throw new HistoryError(`entry ${k}: inserted sequence ${unproven[0]} is not certified from its letters`);
      } else if (has(e, "certificate")) {
        const c = e.certificate;
        m = entry(k, () => {
          if (!isObject(c) || c.gsq !== 3 || c.kind !== "splice") throw new CertError("not a gl1-seq splice certificate");
          return coordinateMap(c, bounds);
        });
        if (!equalBytes(hb(m.summary.output, 32), sid)) throw new HistoryError(`entry ${k}: the certificate's output is not the commit's sequence`);
        const ins = m.summary.inputs.map((x) => hb(x, 32));
        if (!ins.length || !equalBytes(ins[0], prevSid)) throw new HistoryError(`entry ${k}: the certificate's first input must be the previous sequence`);
        const seen = new Set();
        for (const extra of ins.slice(1)) {
          const key = toHex(extra);
          if (seen.has(key)) continue;
          seen.add(key);
          if (equalBytes(extra, prevSid)) continue;
          const ic = extraById.has(key) ? extraById.get(key) : null;
          if (ic === null) throw new HistoryError(`entry ${k}: input ${key} is neither the previous sequence nor certified`);
          const si = entry(k, () => verifyCertificate(ic, bounds));
          if (!equalBytes(hb(si.output, 32), extra) || si.inputs.length) throw new HistoryError(`entry ${k}: inserted sequence must be built from letters alone`);
        }
      } else if (has(e, "certified_receipt")) {
        throw new HistoryError(`entry ${k}: a certified receipt for an edit script the commit does not record`);
      } else {
        throw new HistoryError(`entry ${k}: an uncertified change`);
      }
      // an entry carries exactly one proof (refused above otherwise), so the map is the verified one
      maps.push({ k, prev: prevSid, segments: m.segments, inputs: m.summary.inputs });
    }
    prevCommit = cid;
    prevSid = sid;
  });
  const root = need(entries[0], "sequence");
  if (has(bundle, "root_sequence") && !equalBytes(hb(bundle.root_sequence, 32), hb(root, 32))) {
    throw new HistoryError("root_sequence is not the first entry's sequence");
  }
  if (has(bundle, "head") && !equalBytes(hb(bundle.head, 32), prevCommit)) throw new HistoryError("head is not the last entry's commit");
  if (opts.trustedRoot !== undefined && opts.trustedRoot !== null && !equalBytes(hb(root, 32), hb(opts.trustedRoot, 32))) {
    throw new HistoryError("the history does not start at the trusted root");
  }
  return {
    summary: { head: toHex(prevCommit), root: toHex(hb(root, 32)), sequence: toHex(prevSid), commits: entries.length, changes, member },
    maps,
  };
}

/** Runs fn so that every failure is a HistoryError worded as the reference words it. */
function historyVerdict(fn) {
  try {
    return fn();
  } catch (e) {
    if (e instanceof HistoryError) throw e;
    const w = new HistoryError(e instanceof Malformed ? `malformed history bundle: ${e.pyType} ${e.message}` : e && e.message ? e.message : String(e));
    w.cause = e;
    throw w;
  }
}

function verified(bundle, opts) {
  if (!isObject(bundle) || bundle.gsq !== 3 || bundle.kind !== "history") throw new HistoryError("not a gl1-seq history bundle");
  return verifyChain(bundle, opts);
}

/**
 * Verifies a history bundle (SPEC §10.4). Returns { head, root, sequence, commits, changes, member }:
 * the head commit and the sequence it holds, both computed from the chain, and the root sequence;
 * throws a HistoryError. `opts.trustedRoot` (an id) requires the history to start there;
 * `opts.maxSymbols` and `opts.maxSteps` bound the work of each certificate, as for
 * verifyCertificate. What it cannot show: that an assembly has no other member of the same name (a
 * member proof shows one record), and who wrote a commit (authorship is a claim unless signed).
 */
export function verifyHistory(bundle, opts = {}) {
  return historyVerdict(() => verified(bundle, opts).summary);
}

/** Intervals [start, end) of the root (the reference's _check_intervals, its refusals as HistoryErrors). */
function checkIntervals(intervals) {
  if (!Array.isArray(intervals)) throw new HistoryError("intervals are a list of [start, end) pairs");
  return intervals.map((iv) => {
    if (!Array.isArray(iv) || iv.length !== 2) throw new HistoryError("intervals are [start, end) pairs");
    const a = uint(iv[0], "interval start"), b = uint(iv[1], "interval end");
    if (typeof a !== "number" || typeof b !== "number") throw new HistoryError("interval positions of 2^53 or more are beyond what this port handles");
    if (a > b) throw new HistoryError("intervals are [start, end) with start <= end");
    return [a, b];
  });
}

/**
 * Verifies a history bundle, then carries intervals [start, end) of the root sequence through every
 * certified change to the head. Returns the verifyHistory summary with `lifted`: per interval, its
 * images in the head's coordinates, in order (none if no change copies it whole, strictly, or at
 * all, loosely), each image holding the root's symbols; as the reference's lift_history. No image
 * is not a proof that the symbols are absent from the head. `opts.strict` defaults to true.
 */
export function liftHistory(bundle, intervals, opts = {}) {
  return historyVerdict(() => {
    const strict = opts.strict === undefined ? true : !!opts.strict;
    const { summary, maps } = verified(bundle, opts);
    let cur = checkIntervals(intervals).map((iv) => [iv]);
    for (const m of maps) {
      // the previous sequence is an input of every change (the first input of a certificate)
      const k = m.inputs.indexOf(toHex(m.prev));
      cur = cur.map((imgs) => (k < 0 ? [] : imgs.flatMap((iv) => lift(m.segments, [iv], k, strict)[0])
        .sort((p, q) => p[0] - q[0] || p[1] - q[1])));
    }
    summary.lifted = cur;
    return summary;
  });
}
