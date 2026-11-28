// History and coordinate-map fixture (fixtures/make_history_fixture.py): history bundles made by
// the Python reference's service layer, with its verify_history and lift_history results; tampered
// bundles (some re-chained, so that every commit id still holds) with its verdicts; and the
// coordinate maps of certificates and receipts: segments, lift (strict and loose, per input) and
// origin, which must equal the reference's exactly, order included.

import * as G from "../gsq.mjs";
import { applyJson } from "./certfuzz.mjs";

const json = (x) => JSON.stringify(x);

/** Runs the fixture into the Results object R (group "history"). */
export function runHistory(R, fx, vectors) {
  const g = "history";
  // ours against the reference's { ok, result } or { ok: false, error }
  const check = (label, want, fn) => R.check(g, label, () => {
    let got;
    try {
      got = fn();
    } catch (e) {
      if (!(e instanceof G.GsqError)) return `crashed with ${e && e.name}: ${e && e.message}`;
      return !want.ok || `refused (${e.message}); the reference accepts it`;
    }
    if (!want.ok) return `accepted; the reference refuses it with ${want.error}`;
    return json(got) === json(want.result) || `got ${json(got).slice(0, 240)}, want ${json(want.result).slice(0, 240)}`;
  });
  for (const h of fx.histories) {
    check(`${h.name}: verifyHistory`, h.verify, () => G.verifyHistory(h.bundle));
    check(`${h.name}: verifyHistory against its root as the trusted root`, h.verify_trusted,
      () => G.verifyHistory(h.bundle, { trustedRoot: h.bundle.root_sequence }));
    check(`${h.name}: refused against another trusted root`, h.verify_wrong_root,
      () => G.verifyHistory(h.bundle, { trustedRoot: "0x" + "11".repeat(32) }));
    check(`${h.name}: liftHistory of ${h.intervals.length} intervals, strict`, h.lift_strict, () => G.liftHistory(h.bundle, h.intervals).lifted);
    check(`${h.name}: liftHistory, loose`, h.lift_loose, () => G.liftHistory(h.bundle, h.intervals, { strict: false }).lifted);
  }
  fx.tampered.forEach((c, k) => {
    const h = fx.histories[c.history];
    const label = `tampering ${k} (${h.name}${c.rechained ? ", re-chained" : ""}${c.max_symbols !== undefined ? ", maxSymbols " + c.max_symbols : ""}: ${json(c.ops).slice(0, 90)})`;
    const t = applyJson(h.bundle, c.ops);
    check(label, c, () => G.verifyHistory(t, c.max_symbols === undefined ? {} : { maxSymbols: c.max_symbols }));
    if (c.ok && c.lift) check(label + ": lifted", c.lift, () => G.liftHistory(t, c.intervals).lifted);
  });
  const certs = new Map(vectors.certificates.accept.map((c) => [c.name, c.certificate]));
  fx.maps.forEach((m, k) => {
    const cert = m.ref.vector !== undefined ? certs.get(m.ref.vector)
      : m.ref.field.reduce((o, f) => o[f], fx.histories[m.ref.history].bundle.entries[m.ref.entry]);
    const label = `map ${k} (${m.ref.vector !== undefined ? "vector " + m.ref.vector : `${fx.histories[m.ref.history].name}, entry ${m.ref.entry}, ${m.ref.field.join(" ").slice(0, 30)}`})`;
    let map;
    if (!R.check(g, `${label}: coordinateMap`, () => {
      map = G.coordinateMap(cert);
      return (map.summary.output === m.output && json(map.segments) === json(m.segments)) || `segments ${json(map.segments).slice(0, 200)}, want ${json(m.segments).slice(0, 200)}`;
    })) return;
    for (const l of m.lift) {
      for (const mode of ["strict", "loose"]) {
        R.check(g, `${label}: lift of ${l.intervals.length} intervals of input ${l.input}, ${mode}`, () => {
          const got = G.lift(map.segments, l.intervals, l.input, mode === "strict");
          return json(got) === json(l[mode]) || `got ${json(got).slice(0, 200)}, want ${json(l[mode]).slice(0, 200)}`;
        });
      }
    }
    R.check(g, `${label}: origin of ${m.origin.intervals.length} intervals`, () => {
      const got = G.origin(map.segments, m.origin.intervals);
      return json(got) === json(m.origin.result) || `got ${json(got).slice(0, 200)}, want ${json(m.origin.result).slice(0, 200)}`;
    });
  });
}
