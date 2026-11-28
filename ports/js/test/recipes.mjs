// Test helper: the input recipes of the conformance vectors (SPEC.md §13).
//
//   ["rnd", seed, alphabet, n]   n letters: letter i = alphabet[b_i mod len(alphabet)], where
//                                b_0 b_1 ... is K("gl1-seq vectors" | u64(seed) | u64(j)), j = 0, 1, ...
//   ["lit", letters]             the letters themselves
//   ["rep", letter, n]           one letter n times

import { asciiBytes, concatBytes, keccak256, normalize, writeU64 } from "../gsq.mjs";

const LABEL = asciiBytes("gl1-seq vectors");

/** n bytes of the vector stream for `seed` (one message buffer, its counter rewritten per block). */
export function stream(seed, n) {
  const out = new Uint8Array(n);
  const msg = new Uint8Array(LABEL.length + 16);
  msg.set(LABEL);
  writeU64(msg, LABEL.length, seed);
  for (let j = 0, o = 0; o < n; j++, o += 32) {
    writeU64(msg, LABEL.length + 8, j);
    const block = keccak256(msg);
    out.set(n - o >= 32 ? block : block.subarray(0, n - o), o);
  }
  return out;
}

/** The letters of a recipe, as ASCII bytes. */
export function recipeBytes(pieces) {
  const parts = pieces.map((p) => {
    if (p[0] === "rnd") {
      const alpha = asciiBytes(p[2]);
      const b = stream(p[1], p[3]);
      for (let i = 0; i < b.length; i++) b[i] = alpha[b[i] % alpha.length];
      return b;
    }
    if (p[0] === "lit") return asciiBytes(p[1]);
    if (p[0] === "rep") return new Uint8Array(p[2]).fill(p[1].charCodeAt(0));
    throw new Error("unknown recipe piece " + JSON.stringify(p));
  });
  return concatBytes(...parts);
}

/** The codes of a recipe in a profile. */
export function recipeCodes(pieces, profile) {
  return normalize(recipeBytes(pieces), profile).codes;
}
