# gl1-seq v3 in JavaScript

An independent JavaScript port of the normative core of gl1-seq v3 (`SPEC.md`, version 3.3, whose
normative core is that of 3.2), for web apps, wallets and dapps that compute sequence ids and
verify proofs locally. It reproduces
every value of the four conformance files in `tests/vectors` (`core_vectors.json`,
`layer_vectors.json`, `extra_vectors.json`, `splice_vectors.json`) byte for byte and refuses every
case they mark as rejected, merge3 included. It also matches the Python reference on a FASTA
cross-check, on 2,931 fuzz cases for the strict decoders and the metadata reader, on 2,147
checks of splice certificates, certified receipts, binary forms and the binary encoders derived from
the splice vectors (edited objects with the reference's verdicts and walk counts, compact forms
edited byte by byte, and random piece tables certified and encoded as the reference does them), and
on 334 checks of coordinate maps and
history bundles (§10.4) that the reference's repository wrote, tampered ones included.

Plain ES modules (ES2020), no dependencies, no build step, no `crypto.subtle`: everything is
synchronous and runs unchanged in browsers. Keccak-256 (original Keccak padding), SHA-512 and
MD5 are implemented here. The only host APIs the library uses are `TextEncoder` and
`TextDecoder`, so the same files load in any modern JavaScript runtime. The tests run in a
browser.

## Conformance status

Every case of the four vector files passes in headless Chromium (last run 2026-10-24; a check
is one comparison, and some cases make several):

| Vector file | Checks | Result |
|---|---|---|
| `tests/vectors/core_vectors.json` | 185 | all pass |
| `tests/vectors/layer_vectors.json` | 224 | all pass |
| `tests/vectors/extra_vectors.json` | 2,703 | all pass |
| `tests/vectors/splice_vectors.json` (3.2) | 457 | all pass |

With the Python cross-check (90), the three fixtures of Python verdicts (2,931, 2,147 and 334) and
the self-tests (110 and 120), the suite makes 9,301 checks. Commands, from the repository root (no
Node.js; Python 3 serves the files):

```sh
ports/js/run_tests.sh                                # everything; exit status 0 on ALL PASS
ports/js/run_tests.sh --bench                        # also real-time timings
python3 ports/js/fixtures/make_crosscheck.py --check # the stored fixtures still match gl1seq
python3 ports/js/fixtures/make_fuzz.py --check
python3 ports/js/fixtures/make_cert_fuzz.py --check
python3 ports/js/fixtures/make_history_fixture.py --check
```

## Files

| File | What it is |
|---|---|
| `gsq.mjs` | Entry module: re-exports everything, plus FASTA reading and `add_fasta`-style ids |
| `core.mjs` | SPEC §1-§6: integers, mix64, seeds, profiles, normalization, leaves, segmentation, nodes, ids, trees, range and path proofs, local validity |
| `layers.mjs` | SPEC §7-§11: record trees and proofs, record formats, soft masks, edit scripts, delta records, liftover, merge3, receipts, metadata, commits, views, refget/MD5/CID aliases |
| `certify.mjs` | SPEC 3.2: binary forms of range proofs and splice certificates, plain and compact (§6.1), splice certificates (verification and generation), certified receipts and coordinate maps (§9.1), piece tables of edits and derivations |
| `history.mjs` | SPEC §10.4: history bundles (verification against a trusted root, lifting intervals of the root into the head) |
| `hash.mjs` | Keccak-256, SHA-512, MD5 |
| `demo.html` | Paste or drop a FASTA file to get each record's ids; paste a range proof to verify it |
| `test.html`, `test/` | Conformance runner: the four vector files (`test/run.mjs`, `test/extra.mjs`, `test/splice.mjs`), their input recipes (`test/recipes.mjs`), the Python cross-check, the decoder fuzz (`test/fuzz.mjs`), the certificate fuzz (`test/certfuzz.mjs`), the history fixture (`test/history.mjs`), self-tests |
| `run_tests.sh` | Runs `test.html` in headless Chromium and prints the summary |
| `bench.html` | Real-time timings in the browser |
| `fixtures/` | Python-made fixtures and the scripts that make them (`make_crosscheck.py`, `make_fuzz.py`, `make_cert_fuzz.py`, `make_history_fixture.py`) |

## Use it in a browser

ES modules do not load from `file://` URLs, so serve the files over HTTP (any static server;
for this repository, `python3 -m http.server` in its root).

```html
<script type="module">
  import * as gsq from "./gsq.mjs";

  // the id of a sequence: normalize letters (soft-masked lowercase runs come back separately)
  const { codes, mask } = gsq.normalize("ACGTNNNNacgt", "dna");
  const tree = gsq.buildTree(codes, "dna");
  console.log(gsq.toHex(tree.id), tree.n, tree.cuts, tree.depth);
  console.log(gsq.sequenceId("ACGTNNNNacgt", "dna"));       // the same id in one call

  // a range proof, byte for byte what the Python prove() writes, and its verification
  const proof = gsq.prove(tree, 2, 9);
  const { codes: got, text } = gsq.verifyProof(proof);     // throws a GsqError if it does not check out
  // a proof only says which letters belong to proof.id: compare that id with the one you trust

  // the EVM form (GsqCodec.verify_symbol): ordered nodes from the top and the leaf holding pos
  const pp = gsq.pathProof(tree, 5);
  const { code } = gsq.verifyPath({ id: tree.id, profile: 1, n: tree.n, top: tree.top }, pp);
  // or one object with the seven fields { id, profile, n, top, nodes, leaf, pos }: verifyPath(proof)
</script>
```

FASTA follows `gl1seq/fasta.py` and `repo.add_fasta`: per record the sequence id, the
leaf-aligned soft-mask layer and view ids when there are lowercase letters, refget and MD5, and
the assembly id of the file.

```js
const res = gsq.fastaIds(fileBytesOrText, "dna");
// { records: [{ name, n, id, maskId, viewId, refget, md5, leaves, depth, ... }], assemblyId }
```

Deltas, receipts and commits:

```js
const edits = [{ pos: 5, del: 1, ins: gsq.normalize("T", "dna").codes }];
const records = gsq.toRecords(edits, "nuc");               // delta records (SPEC §8.1)
const deltaId = gsq.buildDelta(edits, "nuc").id;           // DELTA record tree id
const result = gsq.applyDelta(codes, records, { family: "nuc" });
const { output, receipt } = gsq.derive("apply", [{ profile: "dna", codes }], deltaId,
                                       { resolveDelta: () => records });
const md = gsq.metaDigest({ agent: "my-dapp", message: "fix" });
const cid = gsq.commitId(output, [], authorAddress20, 1700000000, md);
```

Splice certificates (SPEC §9.1) prove that a sequence is a piece table of others (an edit, a
slice, a concatenation, a rearrangement) from the objects near the seams alone, whatever the
length; certified receipts bind a derivation's receipt id to such a proof:

```js
// certify an edit made in the browser: the base and the edited version are SeqTrees with objects
const base = gsq.buildTree(codes, "dna");
const edits = [{ pos: 40000, del: 3, ins: gsq.normalize("TT", "dna").codes }];
const next = gsq.buildTree(gsq.apply(codes, edits), "dna");
const cert = gsq.certify(base.objects, gsq.editPieces(base, edits), next);   // the JSON form
const bytes = gsq.encodeCertificateCompact(cert);                             // the compact binary form (§6.1, 3.2)

// anyone checks it against the ids alone (JSON or bytes). A certificate's size does not bound the
// work it asks for (SPEC §9.1 "Work bounds"): for untrusted input bound both symbols and walk steps
const bounds = { maxSymbols: 50_000_000, maxSteps: 4_000_000 };                // what services use
const s = gsq.verifyCertificate(bytes, bounds);                               // throws a CertError
// s.output === gsq.toHex(next.id), s.inputs = [gsq.toHex(base.id)]: next is base with the edits applied

// certificate text from elsewhere: read it as strictly as the reference does (no repeated keys,
// NaN or numbers with a fraction; integers past 2^53 exactly, as BigInts)
gsq.verifyCertificate(gsq.parseJson(text), bounds);

// the same edit as an APPLY receipt, its delta records included, and its verification
const records = gsq.toRecords(edits, "nuc");
const deltaId = gsq.buildRtree(gsq.KIND_DELTA, records).id;
const bundle = gsq.certifyReceipt(base.objects, "apply", [base], deltaId, { deltaRecords: records, output: next });
gsq.verifyReceiptBundle(bundle, bounds);   // { receipt, op, output, assumes_canonical: [base id], ... }
```

A certified receipt states what it rests on: `assumes_canonical` lists the receipt's inputs and any
sequence an APPLY delta inserts by reference (tag 129) that the bundle does not certify from its
letters; `certifyReceipt` certifies each such sequence from its letters in `input_certificates`
unless told not to (`inputCertificates: false`), so the receipt's own inputs are all it assumes.

A verified certificate (or a certified receipt in certificate form) is also a coordinate map
(SPEC §9.1, THEORY Cor 6.2): it proves where every symbol of the output comes from, so intervals
move between versions with no alignment or chain file to trust:

```js
const { summary, segments } = gsq.coordinateMap(cert, bounds);   // or bytes, or a receipt
// segments, in output order: [outStart, outEnd, input index (null for literal letters), inputStart]
// here, with n = base.n: [[0, 40000, 0, 0], [40000, 40002, null, 0], [40002, n - 1, 0, 40003]]
gsq.lift(segments, [[100, 200], [39990, 40010]]);           // [[[100, 200]], []]: strict, copied whole only
gsq.lift(segments, [[39990, 40010]], 0, false);             // [[[39990, 40000], [40002, 40009]]]: loose
gsq.origin(segments, [[39998, 40004]]);
// [[[39998, 40000, 0, 39998], [40000, 40002, null, 0], [40002, 40004, 0, 40003]]]
```

Only the positive statements are proven: an image holds the input's symbols, and an origin in an
input is a copy. An interval without an image is not proven absent from the output, and a literal
piece does not prove that its symbols are new (the same symbols may be restated as letters).

A history bundle (SPEC §10.4, what `gsq history` writes) chains commits from a root sequence to
a head, each change with its certified receipt or certificate. Whoever trusts the root checks
the head without any sequence, and lifts intervals of the root into it:

```js
const h = gsq.verifyHistory(bundle, { trustedRoot: rootId, ...bounds });  // throws a HistoryError
// { head, root, sequence, commits, changes, member }: sequence is the head commit's sequence id
gsq.liftHistory(bundle, [[10, 20]], { trustedRoot: rootId }).lifted;
// [[[10, 20]]] when no change touched symbols 10-19 of the root: the images in the head
```

Bytes are `Uint8Array` everywhere; where bytes are expected, a `"0x"` hex string is accepted too.
Ids come back as bytes; `toHex` gives the `"0x.."` form used in JSON.

## API

`core.mjs` (SPEC §1-§6)

* Hashing and integers: `keccak256(...parts)`, `Keccak256` (incremental), `mix64` (BigInt),
  `seed(label)`, `be64`, `u8/u16/u32/u64`, `readU16/readU32/readU64`, `toHex`, `fromHex`,
  `toSafeInt`, domain tags `D_LEAF` ... `D_ALIAS`, `SPEC_VERSION`.
* Profiles: `DNA, RNA, PROTEIN, TEXT`, `PROFILES`, `getProfile(id | name)`, `normalize(text |
  bytes, profile)` -> `{ codes, mask }`, `render`, `renderBytes`, `complementCode`.
* Leaves: `encodeLeaf(family, codes)`, `decodeLeaf(leaf)` (strict) -> `{ family, codes }`,
  `leafHash`, `leafSymbol`, `nucRuns`.
* Segmentation and grouping: `SEG`, `anchors`, `segment`, `cutsFromAnchors`,
  `leafIsValid(codes, family, isLast)`, `groupFlag`, `groupEnds`, `nodeIsValid`.
* Trees and ids: `encodeNode`, `decodeNode`, `seqId(profile, n, top)`, `buildTree(codes,
  profile, { objects })` -> `SeqTree { profile, n, cuts, levels, objects, top, id, depth }`,
  `checkTree(profile, n, top, get)` (local validity, what GsqStore checks on write).
* Proofs: `prove`, `verifyProof(proof, { maxRange })` (read as the reference reads proofs:
  integers by the u64 rule, strict hex, a 32-byte top, no empty object, the empty leaf as the
  top of an empty sequence), `proofSize`, `pathProof`, `verifyPath(header, path)` or
  `verifyPath(proof)` (every MUST check of SPEC §6).

`layers.mjs` (SPEC §7-§11)

* Record trees: `buildRtree(kind, records)` -> `RTree { kind, count, pageEnds, levels, top, id }`,
  `rtreeId`, `recordFlag`, `pageEnds`, `pageIsValid`, `encodePage`, `decodePage`, `sortKey`,
  `checkRecords` (kind rules; an assembly may not repeat a member name, SPEC §7), `proveIndex`,
  `verifyIndex`, `lookup(tree, key)` (inclusion or absence), `verifyLookup(result, key, rtreeId)`,
  kinds `KIND_ASSEMBLY` ... `KIND_LIST`.
* Record formats: `assemblyRecord`, `parseAssemblyRecord`, `mapRecord`, `maskRecord`,
  `parseMaskRecord(record, leafLen)`, `maskTrack(cuts, runs)`, `maskTrackRuns`, `mergeRuns`,
  `buildMaskLayer(tree, runs)`, `liftRuns`.
* Edits and deltas: `canonicalize`, `apply`, `resultLength`, `normalizeEdit`, `normalizeEdits`,
  `uvarint`, `readUvarint`, `zigzag`, `unzigzag`, `encodeRecord`, `decodeRecord(record, { family,
  resolve })`, `toRecords(edits, family, { byRef })`, `fromRecords`, `buildDelta`, `applyDelta`,
  `mapPosition`, `Lifter` (`point`, `interval(start, end, strict)`), `merge3(base, ours, theirs,
  prefer)`, `interacts`.
* Derivations: `runOp(op, inputs, params, { resolveDelta })` (the parameter checks of GsqOps:
  TRANSLATE frames 0-2 and `to_stop` 0 or 1, so that one derivation has one receipt id), `derive`,
  `receiptId`, `translate`, `translateCodon`, `revcomp`, `sliceParams`, `translateParams`,
  `convertParams`, `OP_SLICE` ... `OP_CONVERT`.
* Metadata, commits, views: `canonicalJson(value)`, `metaDigest(value)`, the §10.1 reader
  `parseMetadataJson(text | bytes)`, `canonicalJsonText`, `metaDigestText`, `MAX_META_DEPTH`,
  `commitId`, `viewId` (layer kinds are bytes: 0-255).
* Aliases: `refgetId`, `md5Id`, `refgetText`, `sha512t24u`, `cidRawKeccak`, `leafCid`, `nodeCid`.

`certify.mjs` (SPEC 3.2: §6.1 and §9.1). Trees are `{ profile, n, top }` (a `SeqTree` works, `top`
may be hex); pieces are `{ tree, start, end }` (codes `[start, end)` of a tree) or `{ codes }`;
object stores are a function `(hash) -> bytes | null` or a `Map` keyed by `hkey(hash)`, like
`SeqTree.objects`.

* JSON text: `parseJson(text | bytes)`, the reference's `certify.loads`: a certificate, receipt,
  history or proof from text, refusing a byte-order mark, invalid UTF-8, anything outside RFC 8259,
  a repeated key, NaN and infinities, and numbers with a fraction or an exponent; integers past
  ±(2^53 - 1) come back exactly, as BigInts. Use it rather than `JSON.parse` for documents from
  elsewhere (`JSON.parse` keeps the last of repeated keys and reads `5.0` as `5`).
* Binary forms: `encodeProof(proof)`, `decodeProof(bytes)`, `encodeCertificate(cert)`,
  `decodeCertificate(bytes)`, `encodeBinary(obj)`, `decodeBinary(bytes)` (by the kind byte).
  Decoders return the JSON form with ids recomputed and refuse, with a `BinaryError`, everything
  §6.1 refuses: magic, version and kind, non-minimal or overlong varints, counts and lengths past
  the end (at least 2 bytes per object or piece entry, 40 per input), objects over 2,563 (node) or
  16,389 (leaf) bytes, unknown piece tags, literal codes outside the family, trailing bytes,
  unknown profiles. Lengths of 2^53 or more decode exactly, as BigInts. The encoders refuse what
  the JSON verifier refuses at parsing, as the reference's encoder does (`encodeCertificate` reads
  the certificate with the verifier's own parser; `encodeProof` checks gsq 3, the u64 rule, a
  32-byte top and an `id` that hashes from the header), and never write what the decoder refuses
  (an empty object, or one larger than the largest valid node or leaf). Constants `BIN_RANGE`, `BIN_SPLICE`,
  `BIN_SPLICE_COMPACT`, `MAX_NODE_BYTES`, `MAX_LEAF_BYTES`.
* Compact certificates (3.2, kind 0x03): `encodeCertificateCompact(cert)` writes, byte for byte, what
  the reference's `encode_certificate_compact` writes (letters packed as canonical leaves of Lmax
  codes where that is shorter; output leaves and nodes written as derivations from the input objects
  and letters where that is shorter), reading the certificate with the verifier's parser as
  `encodeCertificate` does. `decodeCertificateCompact(bytes)` returns exactly the JSON certificate,
  derived objects rebuilt in their list positions, and refuses with the reference's messages what
  §6.1 refuses (unknown object tags and node ops, derivations from missing or derived entries, empty,
  reversed or outside ranges, nodes of 0 or more than 64 children or at level 0, children of length
  0, leaves over Lmax, segments of pieces without letters, letters chunks that are not the canonical
  leaves of Lmax codes of the family). Leaves are derived only when the pieces are well formed and
  add up to the output's length, from input leaves whose claimed span is their real length, and only
  by segments the decoder accepts; any other certificate the parser accepts is written with its
  objects as they are, so decoding always gives it back. Derivations make the decoded form larger
  than the encoding (a few bytes can stand for a 16-kB leaf), so the decoders take a bound on the
  bytes they build: `decodeCertificateCompact(bytes, { maxBytes })` and `decodeBinary(bytes, {
  maxBytes })` count the letters as their pieces are read, then every node and leaf in list order,
  and refuse past it ("decoded certificate larger than the bound of N bytes"); a derived node's
  children and a derived leaf's codes are counted before anything is copied. `verifyCertificate`
  and `coordinateMap` read both kinds from bytes and decode them under their `maxSymbols`, as the
  reference's service does; pass `maxBytes` to `decodeBinary` for untrusted bytes.
  `encodeBinary(obj, compact = true)` writes certificates in kind 0x03, as SPEC 3.2 recommends and
  the reference's `binary.encode` does, and in kind 0x02 when `compact` is false; kind 0x02 stays
  valid. The compact form of an edit takes about
  half the bytes; each object written as is costs one byte more than in kind 0x02, so a certificate
  with little to derive (a slice of whole subtrees) can come out a few bytes longer.
* Certificates: `verifyCertificate(cert | bytes, { maxSymbols, maxSteps })` -> `{ output, n,
  inputs, pieces, nodes, leaves, bytes, symbols_compared, matched_subtrees, expanded_output,
  expanded_input, steps }` (the reference's summary) or a `CertError`. `maxSteps` bounds the walk's
  steps, counted exactly as the reference's `_Walk._step` counts them (one per iteration of the
  main loop, one per input node opened for the frontier); with `maxSymbols` it is what SPEC §9.1
  asks of a verifier of untrusted certificates (services use 4,000,000 steps and 50,000,000
  symbols; no bound by default). `certify(getObject, pieces, output, newObjects?, inputs?)` -> the
  certificate the reference writes, object for object (`newObjects` defaults to
  `output.objects`; `inputs` are listed first, even if no piece uses them); `editPieces(tree,
  edits)`; `certificateSize(cert)`.
* Certified receipts: `verifyReceiptBundle(bundle, { maxSymbols, maxSteps })` (certificate and
  recompute forms) -> the certificate's summary (or `{ output, n, recomputed_symbols }`) with `{
  receipt, op, assumes_canonical, certified_inputs }`. The certificate's inputs must be exactly the
  receipt's inputs plus the sequences the APPLY delta inserts by reference; `input_certificates`
  may certify those from their letters (letters only, output id equal to the key; a key for any
  other sequence is refused). `assumes_canonical` is the receipt's inputs (without repeats, in
  order) and then every by-reference id without an input certificate (sorted by id);
  `certified_inputs` the ones certified from letters (sorted). `receiptPieces(op, inputs, params,
  deltaRecords?, refs?)`; `certifyReceipt(getObject, op, inputs, params, { output, newObjects,
  deltaRecords, refs, inputCertificates = true })` for SLICE, CONCAT and APPLY;
  `certifyRecompute(getObject, op, inputs, params, { maxSymbols })` for the other ops (APPLY is
  refused: it is certified by its piece table).
* Coordinate maps (the reference's `coordinate_map`, `lift`, `origin`): `coordinateMap(cert |
  bytes | receiptBundle, { maxSymbols, maxSteps })` -> `{ summary, segments }` after verifying it (a receipt
  certified by recomputation has no map: `CertError`); segments are `[outStart, outEnd, input |
  null, inputStart]` for the non-empty pieces in output order. `lift(segments, intervals, input =
  0, strict = true)` -> for each `[start, end)` of that input its images in the output, sorted:
  strict, the interval must lie inside one copied piece (one image per copy, so a duplication
  gives two); loose, every non-empty part copied. An empty interval has an image in every
  non-empty piece whose closed range holds it when strict, and none when loose. `origin(segments,
  intervals)` -> for each output interval its parts `[outStart, outEnd, input | null,
  inputStart]` (`null`, 0 for literal letters). Intervals are `[start, end)` pairs with `start <=
  end`, integers by the u64 rule. Only the positive answers are proven (see above).
* Chain files (the reference's `chain_file` and its service's `verify_certificate(chain=True,
  names)`): `chainFile(segments, inputSizes, outputSize, inputNames = null, outputName = "output",
  comments = [])` -> the coordinate map as a UCSC chain file for liftOver and CrossMap (target: an
  input; query: the output): every block a copied piece the certificate proves, pieces adjacent on
  both sides merged into one block, a new chain whenever a block steps back on either side, chain
  ids from 1 across the inputs, score the total size of the blocks, `#` comment lines first, block
  lines tab-separated, a blank line after each chain; names non-empty without whitespace (Python's
  `str.isspace`). `certifiedChain(cert | bytes | hex | receipt, { names, maxSymbols, maxSteps })`
  -> `{ kind, summary, segments, chain }`: verifies, then writes the service's text, with its
  comment lines (`gl1-seq certified chain: ...`, `output <name> <id>`, `input <name> <id>` per input,
  ids recomputed from profile, n and top) and default names `input0`, ..., `output`; a history, or a
  receipt certified by recomputation, has none (`CertError`, with the service's message).

`history.mjs` (SPEC §10.4)

* `verifyHistory(bundle, { trustedRoot, maxSymbols, maxSteps })` -> `{ head, root, sequence,
  commits, changes, member }` or a `HistoryError`, the reference's `verify_history`: every commit
  id recomputed from its fields and canonical metadata, the first-parent chain, the assembly record
  proof of a member (a member history needs one in every entry) or the view id of a soft-masked
  version, and every change certified. A commit whose metadata records its `edit_script` (this
  member, base the previous sequence) must carry a certified receipt for APPLY of exactly that
  delta to the previous sequence whose `assumes_canonical` holds nothing but the previous sequence
  (inserted sequences certified inside it; an entry-level `input_certificates`, as v3.1.0 wrote, is
  merged in when the receipt has none); any other change must carry a plain certificate whose
  first input is the previous sequence (other inputs certified from their letters in the entry's
  `input_certificates`). The bundle's `root_sequence` and `head`, when present, must be its first
  sequence and last commit; ids are 32 bytes and authors 20, in strict hex; `trustedRoot` (bytes
  or hex) must be the root's sequence id. Messages are the reference's.
* `liftHistory(bundle, intervals, { strict = true, trustedRoot, maxSymbols, maxSteps })` -> the
  same summary with `lifted`: for each interval of the root, its images in the head, composed
  change by change with `lift` (the previous sequence is the first input of each certificate) and
  sorted.

Every verifier (`verifyProof`, `verifyPath`, `verifyIndex`, `verifyLookup`, `verifyCertificate`,
`verifyReceiptBundle`, `coordinateMap`, `verifyHistory`, `liftHistory`) reports any failure,
malformed input included, as a `GsqError` subclass (`ProofError`, `RecordError`, `CertError`,
`HistoryError`, ...); the binary decoders throw `BinaryError`.

## Test

```sh
ports/js/run_tests.sh
```

The script checks that the stored Python fixtures still match the Python reference (when
`gl1seq` is importable), starts a small Python server for the repository root on the first free
port from 18900, opens `ports/js/test.html` in a headless Chrome or Chromium (its own temporary
profile), waits for the page to post its report back to the server, stops the browser and the
server, prints one line per group and ends with `ALL PASS` or `FAIL <n>` (exit status 0 on
`ALL PASS`). It finds `chrome-headless-shell`, `chromium`, `google-chrome` or the macOS app on its
own; `CHROME`, `GSQ_TEST_PORT` and `GSQ_PIDFILE` override the browser binary, the first port and
the PID file. By hand, in any browser:

```sh
cd /path/to/gl1-seq-v3 && python3 -m http.server 18900 --bind 127.0.0.1
# then open http://127.0.0.1:18900/ports/js/test.html (and demo.html, bench.html)
```

What the suite checks (last run: 9,301 checks, all passing):

| Source | Checks | Content |
|---|---|---|
| `core_vectors.json` | 185 | Keccak-256, both mix64 paths (BigInt and 32-bit halves), seeds, normalization, leaves (encode, strict decode, hash, validity), 13 leaves every decoder must reject (3 of them one symbol over Lmax), and six whole sequences from their recipes: cuts, leaf hashes, nodes, top, id, depth, local validity, the published range and path proofs verified and reproduced byte for byte |
| `layer_vectors.json` | 224 | every group: record flags, list, map, assembly and empty trees, B_CAP page cuts, rejected pages and assembly records, record and absence proofs, varints, zigzag, deltas over all three families, rejected delta records, variant normalization, merge3 (with both `prefer` modes), liftover, receipts (APPLY included) and refused derivations (`to_stop` 2 among them), commits (8 parents; 9 refused), canonical JSON (values accepted and read back as text; texts and bytes refused; texts accepted, also as UTF-8 bytes), views, aliases (TEXT included), the leaf-aligned soft mask, mask records |
| `extra_vectors.json` | 2,703 | every group: segmentation boundaries, big trees (over 1.1 million symbols, 64-child nodes) with their proofs, pages, 700 strict leaf decodes, 320 mask records and the form tie, 300 delta records and 214 varints, 200 normalizations, liftover, 150 merges in three modes, derivations (the 4,096-codon table), canonical metadata (values and texts), 28 refused texts and 7 refused byte strings, accepted texts, commits, views, aliases, CIDs, and `proof_reject`: 19 range (empty objects, an object longer than any valid leaf and a second top for the empty sequence among them), 8 path, 7 record and 6 lookup proofs every verifier must refuse |
| `splice_vectors.json` | 457 | the eight inputs from their recipes (9.2 million symbols: ids and depths); every piece table (edits, slices, concatenations, a translocation, a duplication, seams at leaf and node boundaries and inside a run of N, protein, text, literal-only, empty): the id of the concatenation, built in full; the 21 certificates accepted, with the reference's walk counts (steps from 0 to 137 and symbols compared), accepted under `maxSteps` and `maxSymbols` equal to them and refused one below, and the 16 refused (among them T spelled U, an empty input whose top is not the empty leaf, an empty object and one larger than any valid object), none of which the binary encoder turns into a certificate that verifies; the 5 certified receipts accepted, with the ids each assumes canonical (an APPLY with a by-reference insertion certified from its letters, and the same without that certificate), and the 8 refused (input certificates not from letters or for another sequence, a certificate with an input the derivation does not use, ...); the binary forms: exact bytes of the 2 proofs and 2 certificates, their decoding to the JSON form and its verification, the 8 byte strings every decoder must refuse, and the binary round trip of all 21 certificates; the generators: `certify` writes all 21 vector certificates object for object (equal JSON, so equal binary forms), `certifyReceipt` the slice, concat and apply bundles (input certificates included) and `certifyRecompute` the translate bundle; the coordinate maps of six certificates (a substitution, a duplication, a translocation, a concatenation of three, an insertion at a leaf boundary, three edits): segments, strict and loose lifts (empty intervals at seams included) and origins; and the history bundles: the summary of the accepted one (an assembly member: a substitution, a by-reference insertion of 5 kb certified inside its receipt, and the merge of a branch that deleted 30 bases) under its trusted root, its strict and loose lifts, and the 12 tampered ones refused (an uncertified recorded script, a change from letters only, a misstated head or root_sequence, ...), each with the reference's message; and (3.2) the compact forms: the 12 compact certificates of `binary.compact` decoded to their accepted certificates exactly, verified from their bytes and written byte for byte by `encodeCertificateCompact` (sizes included), the 24 byte strings of `binary.compact_reject` refused with the reference's messages, the compact round trip of all 21 accepted certificates, each decoder refusing the other kinds, and a coordinate map read from compact bytes |
| `crosscheck` | 90 | three FASTA files built from the vectors (soft masks, N runs, IUPAC, gaps, an empty record, U, a name that ends at a tab, CRLF, protein, text): ids, mask, view and assembly ids, aliases, cuts, top CIDs, Python range proofs (verified and reproduced byte for byte), receipts, a delta and its normalized script, as `repo.add_fasta` and friends compute them |
| `fuzz` | 2,931 | mutated leaves, nodes, pages, soft-mask records, delta records and varints: every strict decoder accepts and rejects exactly what the Python reference does, and decodes to the same values; and 305 metadata JSON texts plus 276 byte strings (integral floats, the ±(2^53 - 1) bounds, escaped, raw and half-escaped surrogates, control characters, non-ASCII and repeated keys, byte-order marks, comments, nesting around 32 deep, invalid, overlong and truncated UTF-8, random metadata as typed and mutated), where `canonicalJsonText` gives the verdict of the reference's `canonical_json(parse_metadata_json(text))` |
| `fuzz.splice` | 2,147 | edits of the splice vectors' objects with the Python reference's verdicts (`fixtures/make_cert_fuzz.py`): 488 certificates (objects dropped, moved, duplicated, reordered, flipped or truncated; pieces shifted, split, swapped, dropped or duplicated; letters substituted, inserted, deleted, lowercased, with whitespace or foreign characters; headers, ids and profiles changed; empty pieces added; 72 `maxSymbols` and 80 `maxSteps` bounds) accepted or refused as the reference does, the 137 accepted with the same counts of the §9.1 walk (symbols compared, subtrees matched, objects expanded on each side, steps); 228 edited certificates given to the binary encoder, refused exactly when the reference's encoder refuses them (floats such as `0.0`, booleans, padded strings, gsq 2, ids that do not hash from their headers, bad letters) and otherwise encoded to its bytes (112, by keccak); 90 certified receipts (ops, parameters, inputs, delta records, certificates and recomputation proofs edited), the accepted ones with the ids they assume canonical; 500 binary forms with bytes flipped, set, deleted, inserted, truncated or appended, refused or decoded to the same JSON (by the keccak of its canonical text) that then verifies or fails as it does for the reference; the binary forms of all 21 vector certificates and both vector proofs, byte for byte; and 40 random piece tables over the smaller vector inputs (edits with seams at random points and at leaf boundaries, literals from 1 to 40,000 symbols, runs of N, slices and mixtures of inputs, empty ranges), whose concatenation has the id of the reference's splice and whose certificate from `certify` is the reference's (by keccak); and (3.2) the compact form: the compact bytes of all 21 vector certificates (by keccak) and of the 46 piece tables' certificates made here (4 fixed ones with letters past Lmax in protein, text and DNA, and 2 for chain files: pieces adjacent on both sides, two inputs interleaved), decoded back and verified, with their certified chain files, text for text; 133 edited certificates given to `encodeCertificateCompact`, refused where the reference's refuses them and otherwise encoded to its bytes and decoded as for the reference, 7 of them made to reach the encoder's corners (misstated pieces and node lengths: written without derivations) and decision boundaries (a derivation as long as its leaf, a tie between input nodes); 504 compact forms edited byte by byte (random edits, and edits aimed at derived nodes and leaves and packed letters: bits, bytes, indices, entries moved) and 27 made by hand (2^53-and-more lengths, exactly 64 children or Lmax codes and one more, forward references, plain or empty packed letters, the order of refusals, the bound on decoded bytes), refused with the reference's message or decoded to the same JSON that verifies or fails as for the reference; and each vector certificate's compact form decoded under a bound of exactly the bytes it builds (accepted) and one byte less (refused, with the reference's message); and 46 certified chain files, text for text as the reference's service writes them (`verify_certificate` with `chain` and `names`): every vector certificate with the default names, four with names of their own (one holding U+FEFF, which `str.isspace` does not count) and two as compact 0x-hex, an empty list of names (the defaults), the certified receipts, and the refusals with the service's messages (names with whitespace as Python's `str.isspace` has it, U+0085 and U+001C included, a wrong count, an empty name, a number; tampered certificates; a receipt certified by recomputation; a history) |
| `history` | 334 | five history bundles written by the reference's repository (`gl1seq.api.Service` in a temporary directory, `fixtures/make_history_fixture.py`): two members of an assembly (a substitution with provenance, a branch, a by-reference insertion of 5,000 bases, a deletion, a merge certified by a plain certificate), a single sequence (an insertion at the start, a cut, an N run near the end), a soft-masked version (views; edits inside the mask; a by-reference insertion) and a protein: each verified with no root, with its root trusted and with a wrong root, and lifted strictly and loosely; 150 tamperings (30 per bundle: metadata, times, authors, commit ids, parents, trees, sequences, member proofs, views, certificates and receipts edited as in `fuzz.splice`, edit scripts, entries dropped, moved or duplicated, proofs set to null, bundle fields; 63 of them re-chained so that every commit id still holds, 16 still valid) and 10 `maxSymbols` bounds, with the reference's verdict, summary and lifted intervals; and the coordinate maps of the 21 vector certificates and of 13 certificates and receipts from those histories: segments, strict and loose lifts of every input, origins |
| `self` | 110 | hash known answers at every padding boundary, leaf round trips, canonical JSON and metadata reader edge cases (holes, cycles, the 32-deep limit for values and texts, keys repeated through escapes, byte-order marks, UTF-8 bytes), malformed and forged verifier input, FASTA edge cases, varint and delta edge cases |
| `self.certify` | 120 | `editPieces`; an edit certified against `SeqTree` objects, from a store function or a `Map`, verified as JSON and as bytes, and refused when altered or short of an object; malformed input as a `CertError`; false statements, foreign profiles and missing objects refused by `certify`; integers and hex as the reference reads them (decimal strings and hex without `0x` read; `0X`, floats, booleans, `"-0"`, 21 digits and 2^64 refused); letters the encoder and the verifier refuse (`c`, `C G`, a newline, `UU` for TT in DNA); an input header that does not hash to its id refused by the encoder; `parseJson` (a certificate's text and bytes read; 16 texts and 2 byte strings refused: repeated keys, also through escapes, NaN, infinities, fractions, exponents, trailing commas, single quotes, leading zeros, raw control characters, comments, two documents, byte-order marks, invalid UTF-8; -0 and integers past 2^53 read exactly); empty outputs with empty pieces; an APPLY that replaces the whole base (the certificate still lists it); an assembly that repeats a name and a view layer kind above 255 refused; the step budget on A^(512 x 16384) sliced past its first leaf (0 symbols compared, at least 511 steps; refused under 256); receipts by recomputation (APPLY refused, no coordinate map, one `maxSymbols` budget for all proofs together); the coordinate map of a two-edit certificate (segments, strict and loose lifts, empty intervals at seams, origins, a reversed interval refused) and of its certified receipt (the same map); binary edge cases (the per-entry byte count, unknown profiles, 64-bit lengths encoded and decoded as BigInts, the encoder's header checks, oversized objects refused by the encoders and the JSON readers, a certificate without a pieces field encoded, varint limits, every TEXT byte as a literal, random bytes); compact forms (3.2) of an edit certified here (decoded back, verified from its bytes, smaller than kind 0x02), `encodeBinary`'s default (compact) and its plain form, letters the compact encoder refuses, 20,000 letters packed and written plain decoding alike, 300,000 copy ops of 64 children refused without copying them, the bound on decoded bytes (300 derived leaves of a 16,384-letter piece: refused under 1,000,000 bytes with the reference's message, accepted at exactly what they build and refused one byte below, refused by `verifyCertificate` under its `maxSymbols`, a bound that is not a non-negative integer refused), random bytes after kind 0x03; chain files (a reader of the UCSC format: an edit certified here gives one chain whose blocks hold the same symbols in the input and the output, and lifting through the parsed chains as liftOver does gives the certified strict images, also for the duplication and translocation vectors; merged blocks and chains that step back; the 29 whitespace characters of Python's `str.isspace` refused in names, U+FEFF and U+200B accepted; the newline rules; `certifiedChain` from JSON, compact bytes and 0x-hex alike, with the service's comment lines and default names; receipts through their certificate; none for recomputation, histories or a certificate that does not verify) |

Long inputs come as recipes (`["rnd", seed, alphabet, n]` over the stream
`K("gl1-seq vectors" | u64(seed) | u64(j))`, `["lit", ...]`, `["rep", ...]`, SPEC §13), which
`test/recipes.mjs` expands. The four fixtures are made by `fixtures/make_crosscheck.py`,
`fixtures/make_fuzz.py`, `fixtures/make_cert_fuzz.py` and `fixtures/make_history_fixture.py` from
the Python reference; run any with `--check` to compare the stored file with a fresh run
(`run_tests.sh` does; each check takes a few seconds, the history fixture's included, which
rebuilds its repositories in a temporary directory).
`bench.html` measures real time: open it, or run `ports/js/run_tests.sh --bench`, which also
dumps it with headless Chromium (without virtual time, which would stop the clock). On the
development machine the 150,000-symbol vector sequence builds in 7-15 ms, 1,000,000 random DNA
symbols in 42-65 ms, and Keccak-256 hashes 44-50 MB/s. The page reports its own times. On the
two-core development machine, with a load average of 1.5 to 2.6 from other jobs, the whole suite
ran in 10.5-11.5 s, of which the splice vectors took 5.3-5.9 s (3.0-3.1 s to expand the inputs'
recipes, 9.2 million symbols, mostly the stream's Keccak; 1.7-2.1 s to build the 20 piece tables,
38.9 million symbols; about 60 ms to certify them and 40-80 ms to verify the 20 vector
certificates), the certificate fuzz 2.1-2.6 s and the history fixture 0.4-0.7 s; the step-budget
self-test builds two trees of 8.4 million symbols. Under a load average of 5 to 6 an earlier,
smaller suite took 18 s. `run_tests.sh` gives the page 300 s.

## Coverage

Implemented: everything the conformance vectors cover, and around it the strict decoders,
record and absence proofs, local tree validity (`checkTree`), the derivation ops, FASTA reading,
the soft-mask layer maintenance helpers (`maskTrack`, `liftRuns`), and (3.1) the strict reader of
gl1-seq JSON text (`parseJson`), the binary forms (and, 3.2, the compact form of certificates), splice certificates (verification with both
work bounds, and the generator), certified receipts (verification, with the ids they assume
canonical, and the generators for both forms), coordinate maps (`coordinateMap`, `lift`,
`origin`) and history bundles (`verifyHistory`, `liftHistory`; making one is the repository's
job, which the browser app does from its own commits).

Not implemented, and limits:

* the diff (`delta.diff_codes`, `diff_trees`): deltas are applied and verified, not computed
  from two sequences;
* the incremental editor (`tree.edit_many`, `records.edit_rtree`) and the splice engine
  (`splice.splice`, which builds the canonical tree of a piece table from the seams): a full
  rebuild gives the same tree by definition, in time linear in the sequence. So `certify` and
  `certifyReceipt` take the output tree (its objects, or a store that has them) instead of
  computing it, and `splice_certified` has no counterpart;
* the repository, CLI, MCP server, chain upload and dispute code;
* resolving by-reference insertions (tag 129) is the caller's job (`resolve` option);
* lengths and positions are JavaScript numbers, exact below 2^53, far beyond any sequence a
  browser can hold. Two consequences are refused with a `GsqError` where the reference goes on: a
  node whose child length is 2^53 or more (it can only sit under a sequence at least that long),
  and, in `fromRecords`, a delta record deleting 2^53 codes or more (it fits no sequence; the
  reference refuses it when the script is applied). `decodeRecord` itself returns such values
  exactly, as BigInts, and the varint functions cover all 64 bits.

## Notes

* Canonical JSON (§10.1) of a JavaScript value: `canonicalJson` takes `null`, booleans, integers
  within ±(2^53 - 1) (numbers, or BigInts in that range), strings, arrays and plain objects with
  ASCII keys, nested at most 32 deep (`[[]]` is two deep). Characters above U+007F are escaped per
  UTF-16 code unit, which gives the surrogate pairs of `json.dumps(..., ensure_ascii=True)` above
  U+FFFF; unpaired surrogates are refused.
* Metadata that arrives as JSON text must go through the §10.1 reader, `parseMetadataJson(text)`
  (or `canonicalJsonText` / `metaDigestText`), never `JSON.parse` alone, which accepts `1.0` as 1
  and keeps the last of repeated keys. Like the reference's `parse_metadata_json`, the reader
  refuses text that is not UTF-8 (bytes are decoded with a fatal `TextDecoder`) or starts with a
  byte-order mark, anything outside RFC 8259 (`NaN`, `Infinity`, comments, trailing commas, raw
  control characters, leading zeros, single quotes), a key repeated within one object (compared
  after unescaping), nesting deeper than 32, and any number written with a fraction or an
  exponent (`1.0`, `1e2`, `-0.0`; `-0` is the integer 0). A lone surrogate code unit in a
  JavaScript string (no UTF-8 text holds one) is refused too. Every refusal is a `GsqError`.
* `verifyProof` grows its output only as verified codes arrive, so a forged header (anyone can
  compute a valid id for any `n`) costs nothing before its objects fail. A small proof of many
  identical leaves can still claim a long range, and its verification takes time in proportion to
  that range: pass `{ maxRange }` for untrusted proofs, as SPEC §6 asks (the browser app passes
  20,000,000, the demo 50,000,000). A `maxRange` that is not an integer is refused, not ignored.
* Certificates need two bounds (SPEC §9.1 "Work bounds", THEORY Prop 8.1): their work is not
  bounded by their size, since in a run of identical leaves or nodes two segmentations out of step
  never meet again and the walk matches the run item by item (a certificate of a few kB can stand
  for 2^44 matches). `verifyCertificate`, `verifyReceiptBundle`, `coordinateMap`, `verifyHistory`
  and `liftHistory` take `{ maxSymbols, maxSteps }`, the symbols decoded and compared and the steps
  of the walk, counted exactly where the reference counts them; a certificate needing more is
  refused. Without them the work is unbounded, as in the reference's library; a verifier of
  untrusted certificates sets both (the reference's services use 4,000,000 steps and 50,000,000
  symbols, as does the browser app). A bound relative to the certificate's size would refuse valid
  certificates, so there is none.
* `verifyCertificate` follows the reference's `verify_certificate` step for step: the accepted
  certificates of the fuzz fixture and of the vectors give the same counts (symbols compared,
  subtrees matched, objects expanded, steps), and `certify` opens the objects in the reference's
  order. An output of length 0 must be the empty leaf and its pieces must contribute no symbols, as
  SPEC §9.1 says: pieces that contribute nothing, such as `{"letters": ""}` or an empty range of an
  input whose objects are absent, are accepted, and every range must lie within its input, empty or
  not. Letters must be the profile's spelling of their codes (`UU` is no DNA literal, though it
  normalizes to the codes of `TT`), so the JSON form of a certificate is canonical.
* The empty sequence has one canonical id: its top is the empty leaf of the profile's family
  (SPEC §4). A range proof with `n = 0`, and a certificate input or output of length 0, with any
  other top is refused, since it would be a second id for the empty sequence. No node or leaf
  preimage is empty: the JSON readers of range proofs and certificates refuse a `"0x"` object
  ("objects are never empty"), and so do both binary encoders.
* For a certified receipt by recomputation, `maxSymbols` is one budget for all of its proofs
  together: each proof's decoded length is taken from what is left for the next.
* Every integer of a certificate, receipt, history or proof is read by the u64 rule of the
  reference's `_uint`: a JSON integer, or a string of at most 20 decimal digits, below 2^64; never a
  float, a boolean, or a signed or padded string. Hex is an optional `0x` and an even number of hex
  digits in either case (`0X`, whitespace and odd lengths are refused); ids are 32 bytes and
  authors 20 where a history names them. Lengths and positions of 2^53 or more are refused (a
  `CertError` that says so) where the reference goes on, as everywhere in this port; the binary
  encoders and decoders carry them exactly.
* JSON text must be read with `parseJson` (or, for metadata, the §10.1 reader): `JSON.parse` keeps
  the last of repeated keys and reads `5.0` as `5`, which the reference refuses. Given a value
  that `JSON.parse` produced, the port cannot tell `5.0` from `5`; the test harness therefore reads
  the fixture's floats as `{ $float: text }`, which the integer rule refuses as the reference
  refuses a float.
* The binary encoders refuse every JSON form the verifier refuses at parsing (gsq other than 3,
  integers outside the u64 rule, bad hex, tops that are not 32 bytes, ids that do not hash from
  their headers, letters that are not the profile's uppercase spelling, pieces naming a missing
  input), as the reference's encoder does, so encoding never turns a refused document into an
  accepted one, and never write an object the decoder would refuse (empty, or larger than the
  largest valid node or leaf); the JSON readers of proofs and certificates refuse such objects
  too ("object larger than any valid object"). The decoders count at least 2 bytes per piece or object
  entry and 40 per input when checking a count against the bytes left, as the reference does, so
  two empty object entries are refused even though they would fit.
* The compact encoder writes, byte for byte, what the reference's writes, also for certificates the
  parser accepts and the walk refuses (pieces that end before they start or do not add up to the
  output, node lengths that misstate their leaves): their leaves are written as they are, and the
  decoder gives them back. Positions are BigInts there, since a node may claim any u64 child
  length. A derived node's children are counted before any is copied and a derived leaf's codes
  before they are, with the reference's order of refusals, so a megabyte of copy ops is refused at
  once instead of holding millions of children first; the bound on decoded bytes covers what
  derivations legitimately expand to.
* `verifyHistory` and `liftHistory` follow `_verify_history` and `lift_history` check for check,
  with the reference's messages; a malformed bundle is a `HistoryError` ("malformed history
  bundle: KeyError 'commit'" where the reference says so). An entry that carries both a
  certificate and a certified receipt is refused, and the keys of an entry's
  `input_certificates` are compared as ids, as the reference does.
* Assembly member names are distinct (SPEC §7): `buildRtree(KIND_ASSEMBLY, ...)` (and so
  `assemblyId` and `fastaIds`) refuses an assembly that repeats one. A member proof in a history
  shows one record, so it cannot show that the name is not repeated elsewhere in the assembly.
