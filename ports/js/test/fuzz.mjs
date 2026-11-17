// Decoder fuzz: every strict decoder must accept and reject exactly what the Python reference
// does (fixtures/make_fuzz.py), and decode accepted bytes to the same values; metadata JSON texts,
// as strings and as UTF-8 bytes, must get the verdict of the reference's reader,
// canonical_json(parse_metadata_json(text)). The one expected difference: a node
// whose child length is 2^53 or more is refused with a GsqError, as this port documents (such a
// node can only sit under a sequence of 2^53 symbols or more).

import * as G from "../gsq.mjs";

const { toHex, fromHex } = G;
const MAX = 9007199254740991n;

// expected numbers come back as strings from the lossless JSON parse when beyond 2^53 - 1
const exact = (x) => String(BigInt(x));

function decode(kind, b, c) {
  if (kind === "leaf") {
    const d = G.decodeLeaf(b);
    return [d.family, toHex(d.codes)];
  }
  if (kind === "node") {
    const d = G.decodeNode(b);
    return [d.level, d.children.map((x) => [exact(x.len), toHex(x.hash)])];
  }
  if (kind === "page") return G.decodePage(b).map(toHex);
  if (kind === "mask") return G.parseMaskRecord(b, c.leaf_len);
  if (kind === "delta") {
    const d = G.decodeRecord(b, { family: "nuc" });
    return [exact(d.pos), exact(d.del), exact(d.shift), toHex(d.ins)];
  }
  if (kind === "varint") {
    const [v, next] = G.readUvarint(b, 0);
    return [v.toString(), next];
  }
  if (kind === "meta") return G.canonicalJsonText(c.text);
  if (kind === "meta_bytes") return G.canonicalJsonText(b);
  throw new Error("unknown kind " + kind);
}

function expected(c) {
  if (c.kind === "node") return [c.out[0], c.out[1].map(([ln, h]) => [exact(ln), h])];
  if (c.kind === "delta") return [exact(c.out[0]), exact(c.out[1]), exact(c.out[2]), c.out[3]];
  return c.out;
}

const hugeNodeChild = (c) => c.ok && c.kind === "node" && c.out[1].some(([ln]) => BigInt(ln) > MAX);

/** Runs the fuzz cases into the Results object R (group "fuzz"). */
export function runFuzz(R, exp) {
  exp.cases.forEach((c, k) => {
    const shown = c.kind === "meta" ? JSON.stringify(c.text) : c.bytes;
    R.check("fuzz", `case ${k} (${c.kind} ${shown.length > 40 ? shown.slice(0, 40) + "..." : shown})`, () => {
      let out;
      try {
        out = decode(c.kind, c.kind === "meta" ? null : fromHex(c.bytes), c);
      } catch (e) {
        if (!(e instanceof G.GsqError)) return `crashed with ${e && e.name}: ${e && e.message}`;
        if (!c.ok) return true;
        if (hugeNodeChild(c)) return true;     // documented: node child lengths of 2^53 or more
        return `rejected (${e.message}); the reference accepts it`;
      }
      if (!c.ok) return `accepted; the reference rejects it with ${c.error}`;
      const want = expected(c);
      return JSON.stringify(out) === JSON.stringify(want) || `decoded ${JSON.stringify(out).slice(0, 120)}, want ${JSON.stringify(want).slice(0, 120)}`;
    });
  });
}
