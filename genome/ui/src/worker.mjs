// The heavy step of a reconstruction, off the page's thread: the gl1-seq tree of a whole haplotype
// (about 20 Mb/s in a browser). The page sends codes (transferred) and gets the id back.
import { buildTree, toHex } from "../../../ports/js/core.mjs";

self.onmessage = (ev) => {
  const { job, codes, profile } = ev.data;
  try {
    const t0 = Date.now();
    const t = buildTree(codes, profile || "dna", { objects: false });
    self.postMessage({ job, ok: true, id: toHex(t.id), top: toHex(t.top), n: t.n, leaves: t.cuts.length, depth: t.levels.length - 1, ms: Date.now() - t0 });
  } catch (e) {
    self.postMessage({ job, ok: false, error: String(e && e.message || e) });
  }
};
