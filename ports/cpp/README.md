# gl1-seq v3, C++17 port

An independent C++17 implementation of the normative core of gl1-seq v3 (`../../SPEC.md`, version
3.2). It reproduces every value and refuses every rejected case in the four conformance files of
`tests/vectors/` (SPEC §13). A sequence gets the same id here as in Python, a proof made here
verifies in Python (and the reverse), a delta decodes and applies identically, and a splice
certificate, certified receipt or verifiable history, in JSON or binary form (plain, kind 0x02, or
compact, kind 0x03), is accepted or refused as the reference decides, with the same message and the
same summary; intervals lifted through a certificate or a history land where the reference puts them.

It uses the C++17 standard library only. Keccak-256 (EVM padding `0x01`), SHA-512, MD5 and the
JSON reader are written here, with no third-party code.

## Conformance status

All four vector files pass, including `splice_vectors.json`: binary encodings (§6.1, with the
compact certificates of 3.2), splice certificates with their work counts, certified receipts with
what they assume canonical, coordinate maps (§9.1) and verifiable histories (§10.4). Counts for the
vector files of 3.2 (`"spec": "gl1-seq v3.2"`; `gsq_test` prints the current ones):

| File | Checks passed |
|---|---|
| `tests/vectors/core_vectors.json` | 178 / 178 |
| `tests/vectors/layer_vectors.json` | 233 / 233 |
| `tests/vectors/extra_vectors.json` | 2,773 / 2,773 |
| `tests/vectors/splice_vectors.json` | 466 / 466 |
| own checks (not in the vector files) | 421 / 421 |
| **total** | **4,071 / 4,071** |

```sh
cd ports/cpp
make -s && ./gsq_test ../../tests/vectors          # what tests/test_ports.py runs; exit 0 = conformant
make test                                         # the same, through make
cd ../.. && python3 -m unittest tests.test_ports.TestCppPort   # the repository's harness
```

## Build and test

```sh
cd ports/cpp
make              # libgsq.a, gsq_test, gsq_id  (g++ -std=c++17 -O2 -Wall -Wextra, no warnings)
make test         # ./gsq_test ../../tests/vectors   exit status 0 = every vector reproduced
make CXX=clang++  # clang++ builds without warnings too (every source also with -Wconversion
                  # -Wsign-conversion -Wshadow)
make xcheck       # optional: differential check against the Python reference (python3 + numpy)
```

Without make:

```sh
g++ -std=c++17 -O2 -Wall -Wextra src/*.cpp tools/gsq_test.cpp -o gsq_test
g++ -std=c++17 -O2 -Wall -Wextra src/*.cpp tools/gsq_id.cpp  -o gsq_id
./gsq_test ../../tests/vectors
```

`gsq_test [-v] [VECTORS_DIR]` reads `core_vectors.json`, `layer_vectors.json`,
`extra_vectors.json` and `splice_vectors.json` from `VECTORS_DIR`. It prints pass counts per group
and per file, and exits non-zero on any failure. `-v` lists every check. `gsq_test --xcheck FILE`
runs the differential cases written by `tools/xcheck_gen.py` (see below).

| File | Contents |
|---|---|
| `gsq.hpp` | the whole public API, namespace `gsq` |
| `src/hash.cpp` | Keccak-256, SHA-512, MD5, `mix64`, `seed`, hex / base64url / base32 |
| `src/json.cpp` | strict JSON parser (with the §10.1 reader options), and `json::dumps` with Python's `json.dumps` layout and escaping |
| `src/core.cpp` | §2 profiles and normalization, §3 leaves, §4 segmentation, §5 nodes, trees and ids, §6 range and path proofs, local tree validation |
| `src/layers.cpp` | §7 record trees and formats, §8 deltas, normalization, liftover, merge3, §9 receipts, §10 canonical metadata and its text reader, commits, views, §11 aliases |
| `src/certify.cpp` | §6.1 binary encodings of range proofs and splice certificates (also from their JSON forms); §9.1 splice certificates (the JSON form, the verification walk and its work bounds), certified receipts and coordinate maps; §10.4 verifiable histories; the strict JSON text reader of the reference (`gl1seq.certify.loads`) and the strict JSON reader of range proofs |
| `src/unicode_lower.inc` | the code points Python's `str.islower()` calls lowercase (generated from `unicodedata`), which certificate letters must not hold |
| `tools/gsq_test.cpp` | conformance runner (four vector files, own checks, fuzzing, differential cases) |
| `tools/gsq_id.cpp` | the `gsq_id` CLI |
| `tools/xcheck_gen.py` | generator of differential cases with the Python reference |

## What the vectors check

`./gsq_test ../../tests/vectors` output (counts are individual checks; one vector can carry
several fields):

```
core_vectors.json                 layer_vectors.json                extra_vectors.json
  keccak256         4/4             record_flags      12/12          segmentation       67/67
  mix64             6/6             list_tree          7/7           big_trees          44/44
  seeds             5/5             map_tree           4/4           pages              15/15
  normalize        12/12            assembly_tree      3/3           leaf_decode       700/700
  leaves           72/72            empty_trees        6/6           mask_parse        320/320
  reject_leaves    13/13            list_tree_bcap     3/3           mask_forms         18/18
  sequences        66/66            page_reject        5/5           delta_records     300/300
                                    assembly_reject    7/7           uvarint_decode    214/214
splice_vectors.json                 varints           14/14          normalize_edits   400/400
  inputs           16/16            zigzag            16/16          liftover           50/50
  splice           63/63            delta              5/5           merge3            450/450
  certificates    136/136           delta_reject       3/3           derivations        42/42
  receipts         26/26            delta_families     8/8           metadata           78/78
  binary           28/28            normalize_edit     4/4           aliases            11/11
  compact         144/144           merge3            16/16          cids                3/3
  maps             26/26            liftover          10/10          proof_reject       61/61
  histories        27/27            receipts          25/25
                                    commits            7/7
own checks                          canonical_json    40/40
  certify         148/148           views              1/1
  strict_json      30/30            aliases           16/16
  work_bounds      11/11            mask_layer         6/6
  encoders         43/43            mask_bitmap        7/7
  assemblies        3/3             mask_records       8/8
  maps              5/5
  histories        47/47
  selfcheck       117/117
  fuzz              2/2  (40,000 mutated inputs)
  compact_decode   12/12
  fuzz_compact      3/3  (3,000 mutated compact certificates)
core 178/178   layer 233/233   extra 2773/2773   splice 466/466   own checks 421/421
TOTAL 4071/4071      the whole run takes about 2 to 3 s of CPU time, most of it building the splice inputs
```

Long inputs are recipes (SPEC §13): `["rnd", seed, alphabet, n]` draws letter i as
`alphabet[b_i mod len(alphabet)]` from the byte stream `K("gl1-seq vectors" | u64(seed) | u64(j))`,
`["lit", letters]` and `["rep", letter, n]` spell letters out. The runner expands them
(`stream`, `recipe`), checks each against the published Keccak of its codes where one is given,
and builds the record lists of `pages` from the same stream.

* **core**: Keccak-256, `mix64`, seeds, normalization, leaf encoding, hashing, strict decoding,
  validity and random access. Rejected leaves include one symbol over Lmax for N4, P5 and B8.
  For whole sequences: cuts, leaf hashes, nodes, top, id, depth. The published range and path
  proofs verify, and the proofs made here are byte-identical to them.
* **layer**: record flags and page boundaries, including the B_CAP rule and pages every reader must
  reject; assembly records every reader must reject. Record-tree ids and proofs, absent-key
  lookups, varints and zigzag. Deltas over all three families (records, id, result), rejected
  delta records, variant normalization, three-way merges with both `prefer` modes, and liftover.
  Receipts (APPLY included, the delta resolved from its records), and the ten refused
  derivations (TRANSLATE `to_stop` 2 among them: one derivation, one receipt id). Commits with 0, 2 and 8 parents, 9 refused. `canonical_json`: accepted values
  (U+1F600 and a 32-deep array included) with text and digest, refused values, and JSON texts
  (`reject`, `reject_bytes`, `text_accept`) read through `parse_metadata_json`. Views, the
  leaf-aligned soft mask and its bitmap form, refget/MD5 aliases with TEXT cases.
* **extra**: anchors exactly at and one before the cut boundary, segments valid and invalid as
  last and as non-last, trees over 1.3 Mb and over 1.1 Mb anchor-free runs (G_MAX nodes) with
  their range and path proofs. Page cuts, refused record lists, 700 strict leaf decodings, 320
  mask-record parses, the tie between the two mask-record forms, 300 delta records and 214
  varints. Randomized normalization, liftover (intervals and points) and merges (each under all
  three `prefer` modes). The full 4,096-codon IUPAC translation table, receipts for every op,
  aliases and CIDs. `metadata`: canonical values (U+1F600, U+10FFFD, 32 deep), 29 texts and 7
  byte strings every reader must refuse, 6 texts it must accept (with canonical text and digest),
  commits and views. `proof_reject`: 19 range, 9 path, 8 record and 6 lookup proofs, each
  tampered or forged in one way (a node at the wrong level or skipping one, a leaf where a node
  is required, a leaf of another family, an empty object among the leaves, an object longer than
  any valid leaf, an empty sequence whose top is not the empty leaf, a forged record tree, index
  -1 and `count`, brackets that are not adjacent, ...). Every one is refused by `verify`, `verify_symbol`, `verify_index` or
  `verify_lookup`, and each range proof also by `verify_range_json`, the strict reader of the JSON
  form.
* **splice** (3.1): the eight recipe inputs (id and depth each; up to 6 Mb and depth 3). The
  canonical tree of each of the 20 piece tables, built from the concatenation (the splice engine
  is an optimization the port does not need), with n, top and id: SNVs at depth 2 and 3, a
  20-symbol deletion, insertions at a leaf boundary, at the start and inside a 60-kb run of N,
  a whole leaf and a tail deleted, three edits, slices (one node, random, whole, at depth 3), a
  concatenation of three, a translocation, a duplication, protein edits, a TEXT concatenation,
  literals only and the empty table. The 20 certificates every verifier must accept (each states
  the splice of the same name), each with the reference's work: its `steps` (0 to 137) and
  `symbols_compared` reproduced exactly, refused under a step budget of one step fewer and
  accepted under exactly its steps; the 16 it must refuse, each at the reference's step with the
  reference's message (the unedited input claimed, a missing node or leaf, a shifted piece, wrong,
  lowercase and misspelled letters (`U` in DNA), a missing input, an output id that does not hash,
  an empty input whose top is not the empty leaf, an empty object, an object longer than any valid
  leaf, pieces that end before the output, and three outputs with the right content that are not
  canonical). Certified receipts: SLICE, CONCAT, APPLY with raw, inline-leaf and by-reference
  insertions (the by-reference sequence certified from its letters, or assumed), and TRANSLATE by
  recomputation accepted, each with the reference's `assumes_canonical`; a wrong receipt id,
  changed parameters, a missing delta record, reordered CONCAT inputs, a partial proof, an input
  certificate not made of letters, one for another sequence and a certificate with an unused input
  refused, with the reference's messages. Binary encodings: two range proofs and two certificates
  encode (from their JSON forms) to the published bytes, decode back and verify; the eight byte
  strings of `binary.reject` are refused by the dispatching decoder and by every decoder. Compact
  certificates (3.2): each of the 12 byte strings of `binary.compact` decodes to the accepted
  certificate of the same name exactly (with the compact decoder and with the one that dispatches
  on the kind byte), its plain form has the stated `plain_bytes`, it verifies with the summary of
  its JSON form, and the kind 0x02 decoder refuses it; each of the 24 of `binary.compact_reject`
  is refused with `BinaryError` and the reference's message.
  Coordinate maps of six accepted certificates: their segments, intervals lifted strictly and
  loosely (empty intervals, intervals over a seam, at the ends, from a second input) and output
  intervals traced to their origin. Verifiable histories: a curated branch (an edit, a 5-kb
  insertion by reference, a merge) accepted from its trusted root with the reference's summary and
  lifts, and 12 refused copies (metadata tampered, a commit left out, an uncertified change, an
  inserted sequence not certified, a recorded script without its receipt, a change from letters
  only, a misstated head, root sequence and sequence, a wrong trusted root, another commit's
  receipt, a change with two proofs), each with the reference's message.

**Own checks.** `certify` covers the certificate code beyond the vectors. Each of the 20 accepted
certificates round-trips through its binary form and still verifies, and each of the 154
objects they carry is needed (removed, the certificate is refused), as the reference's
`test_every_object_is_needed` expects. The symbol bound: `literal_only` decodes exactly 3,000
symbols, so it is accepted under a bound of 3,000 and refused under 2,999. The JSON form, read
as `gl1seq.certify._parse` reads it: integers as strings of at most 20 decimal digits (leading
zeros included) accepted; `true`, `1.0`, `-1`, `"-1"`, `""`, `" 0"`, 21 digits and 2^64 refused
(`"... must be an integer below 2^64"`, `"... must be below 2^64"`); `"gsq": 3.0` and `true`
refused; hex in either case and without `0x` accepted, `0X`, odd lengths, a space and a number
refused; profiles `"1"`, `"dna"`, 9, 2^64, `true` and none; `inputs` that is not a list, `leaves`
null, an input without `n` or given as a list, a piece given as a number or as a string, no
output (`"malformed certificate: KeyError 'n'"` and the like); letters in lowercase, with a
no-break space, as a number, or spelling DNA's T as U; receipts with hex spelled the same ways.
Each message is the reference's (checked against it). The corner cases of §9.1 (an output that
is one inner leaf of an input, with and without that leaf; the leaves of a level-1 node regrouped
under a level-2 top; empty outputs; output child lengths adding up only modulo 2^64; ranges past
their input and pieces naming a missing input). Certified receipts this port builds by
recomputation (REVCOMP, CONVERT, TRANSLATE frame 1 table 11, SLICE: accepted; other parameters:
refused; APPLY: refused as by the reference). APPLY receipts whose records rebuild their delta id
but break §8.1, each refused with the reference's message. The binary codec's refusals and
limits. Binary forms judged as the reference judges their JSON forms: a kind 0x02 or 0x03
certificate with an extra empty input over another top, and a kind 0x02 one with an empty object
entry (which its decoder accepts, as the reference's does), decode and are refused by
`verify_certificate` with the JSON reader's messages. Ten-byte varints whose last byte has its
continuation bit set are refused as too long (`"varint too long"`, `"overlong varint"`), one that
ends above bit 63 as out of range, by `read_uvarint` and by both certificate decoders.

`strict_json`: the reader of JSON text (`loads`) on 27 texts, each read or refused with the
reference's message and position (a repeated key, `1.5`, `1e3`, `NaN`, `-Infinity`, a
byte-order mark, three kinds of invalid UTF-8, an unclosed object, trailing commas, bad escapes,
extra data, a lone `-`, a leading zero, an unterminated string, a control character, a non-string
key, a missing comma, line and column counted in characters across non-ASCII text and newlines),
values read as the reference reads them (`-0` is 0), 64 levels of nesting read and 1,001 refused
cleanly. `work_bounds`: the test of the step budget the SPEC describes, a canonical tree of
A^(512 x 16,384) (all leaves identical) and the certificate of its SLICE without the first leaf:
accepted with 0 symbols compared and at least 511 steps, refused under 256 steps, accepted under
exactly its steps and under a symbol budget of 0; and a CONCAT receipt by recomputation over 300
and 500 symbols, accepted under a symbol budget of 800 and refused under 799, 500 (enough for each
proof alone) and 299, since the budget is one for all the proofs; a proof of 0 symbols (an empty
input) passes under a budget of 0 and is refused under one below zero, as `gsq verify --max-symbols
-1` refuses it.
`encoders`: range proofs and certificates whose JSON form the verifier refuses are not encoded
(`n` true, `gsq` 2, an id that does not hash, a 31-byte top, profile 9, a missing field, `nodes` as
an object, 2^64, letters spelling T as U, an empty object, a 2,564-byte node, an unused 16,390-byte
leaf, an empty input over another top, ...), each with the reference encoder's message, while a
range proof of `n` = 0 over another top is encoded (its verification refuses it), as is a
certificate without `pieces`; every accepted certificate gives its JSON form back through its
binary form. `assemblies`: an assembly naming a member twice is refused, with the
name quoted as the reference quotes it. `maps`: lifts of intervals over a seam, empty intervals
at piece ends, an input the certificate does not have, `[5, 3)`, and origins. `histories`: the
vector bundle changed field by field, 35 ways (the time as digits, member names and types, missing
or null metadata, entries of the wrong type, `gsq` 3.0, `rkind` 2 and `true`, a member proof page
changed, missing or of the wrong type, an edit script's base, delta or record changed and the chain
resealed, input certificates of another sequence or kept on the entry, a receipt for SLICE, nine
parents, times -1, 2^64 and 1.5, a 19-byte author, commit ids in uppercase, with a space, of 31
bytes or missing, no head, a null root sequence, a certificate and a receipt on one change),
lifts, and small histories built here (a view root with a mask layer, a change certified from it,
a commit keeping the sequence; the change certified from letters alone, view layer kinds as digits,
256 or without an id, a view of another sequence, a member name without member proofs, a wrong
head and root sequence), each verdict and message checked against the reference.

`selfcheck` covers local tree validation: `check_tree` accepts every built tree
and rejects one cut at a non-canonical boundary. Tampered proofs (flipped leaf byte, wrong id,
missing node, forged length with a matching id, wrong profile family) must fail. A forged proof
claiming 2^62 symbols with no objects must be refused without allocating. A deduplicated forged
tree that claims 1,024 x 64^6 symbols with seven objects verifies for a small range and hits the
`max_codes` limit for a long one. A top whose child lengths (2^64 - 3 and 8) add up to n = 5
only modulo 2^64 is refused by `verify`, `verify_symbol`, `check_tree` and, as a record tree,
`verify_index`. Other checks: full-range proof round trips, every record proof
and map lookup, refused shapes, edits and metadata (overlong UTF-8, encoded surrogates, code
points above U+10FFFF, 2^53, exponents, a key repeated through an escape, a byte-order mark,
trailing commas, comments, 32 levels accepted and 33 refused, as text and as a value, a key
repeated after 20 others). The `rules` check mirrors the reference's
`tests/test_conformance_rules.py`: refused derivations, 8 and 9 parents, refget letters, Lmax and
R_MAX in the decoders, assembly names, path proofs around a long N run, the `max_codes` bound at
exactly the range length and one below, and record indexes -1, `count` and `true`.

`fuzz` mutates leaves, nodes, pages, mask records, delta records, assembly records, JSON, and the
binary proofs and certificates of the vectors. Whenever a strict decoder accepts mutated bytes,
re-encoding what it decoded must give exactly those bytes (for binary certificates also through
their JSON form), and nothing may fail except with `gsq::Error`. All of this also passes under
`-fsanitize=address,undefined`, as does the differential run below.

`compact_decode` covers the compact decoder's bound on the bytes it builds (`max_bytes`, as
`gl1seq.binary`): 300 derived leaves, each all of one packed letters piece of 16,384 codes (6,560
bytes that decode to 1,247,284), decoded without a bound, refused under 1,000,000 bytes (`"decoded
certificate larger than the bound of 1000000 bytes"`), accepted under exactly 1,247,284 and refused
under one fewer, the letters counted as they are read, a bound below zero refusing at the first
count; every compact certificate of the vectors accepted under exactly the bytes it builds (its
letters, nodes and leaves) and refused under one fewer, and below zero refused unless it builds
nothing; a plain certificate decoded whatever the bound. And counting before copying: a derived node
of 20,000 copies of a 64-child base is refused (`"derived node: bad node shape"`) at once, while a
range outside the base after 128 children is reported as such.

`fuzz_compact` mutates the 12 compact certificates of the vectors, aiming most mutations at their
structure (headers, counts, piece entries, derivations, the tags and lengths of literal entries
and letters chunks, located once from the valid vectors) and the rest anywhere: bit flips,
truncations, insertions, deletions, bytes set to varint-edge values or nudged by one, and object
entries replaced by synthesized derivations (references to literal, derived and missing entries,
ranges around the ends of their sources, 0 to 70 ops or segments, levels 0 to 255). A quarter of the
samples are decoded under a bound (up to 70,000 or 2,000,000 bytes, now and then below zero). The
decoder that dispatches on the kind byte must refuse with `BinaryError` or return a certificate,
which the plain form must carry unchanged and the verifier must then judge (reference service
bounds), accepting it or refusing it with `gsq::Error`; the run must reach every stage (refusals
while reading, while building derivations and by the bound, decoded certificates refused by the
verifier). With the fixed seed, 3,000 mutations give 2,360 refusals while reading, 294 while
building, 49 by the bound and 297 certificates refused by the verifier. Compile with
`-DGSQ_COMPACT_FUZZ_ITER=N` for a longer run: 200,000 mutations pass under
`-fsanitize=address,undefined` (g++). The verdicts were also compared with the reference on 220,000
such mutants (a quarter of the last 120,000 under a bound): decoding verdict and message, decoded
certificate, verification verdict and message, all identical.

**Differential check against Python.** `make xcheck` runs `tools/xcheck_gen.py`, which draws
random cases with a fixed seed (`SEED=`, `SCALE=`), runs the Python reference on them, and
`gsq_test --xcheck` reproduces every result. The cases cover:

* sequences of all four profiles (lengths around every Lmin/Lmax boundary, N runs, IUPAC codes,
  soft masks, whitespace): ids, cuts, nodes, masks, views, aliases, CIDs, range and path proofs;
* record trees cut by the byte cap, record proofs and lookups;
* deltas in all three families, with normalized scripts and liftover;
* single-edit normalization in repeats;
* merge3 with and without a preferred side;
* receipts for all six ops;
* canonical metadata with non-ASCII and astral text (as escapes and as raw UTF-8), and commits;
* metadata JSON texts broken along every §10.1 rule, with the reference's verdict, canonical text
  and digest;
* assembly records, valid and with broken names, lengths and sizes;
* splice certificates (3.1) for random piece tables over eight trees of every profile, up to
  1.1 Mb with N runs; the same certificates tampered with in 26 ways (objects dropped, flipped,
  duplicated, shuffled or added, an empty or oversized object added, pieces shifted, swapped or dropped, letters
  changed or lowercased, headers and ids changed, an input emptied over its old top, DNA relabelled
  as RNA, integers as strings or in other forms, hex spelled other ways, `gsq` changed); and outputs
  with the right content that are not
  canonical. Each case carries the reference's verdict, its message and, when accepted, its
  summary (`steps`, `symbols_compared`, `matched_subtrees`, ...), which the port must reproduce;
  every accepted one is also refused under one step fewer and accepted under exactly its steps;
* certified receipts: SLICE, CONCAT and APPLY (raw, inline-leaf and by-reference insertions, with
  their input certificates) by certificate, REVCOMP, TRANSLATE, CONVERT, SLICE and CONCAT (one to
  three inputs) by recomputation, the CONCATs also under symbol budgets around the total, the
  largest input and 0 (one budget for all the proofs), and their tampered forms (input
  certificates dropped, added for another id, replaced by a certificate with inputs, of the wrong
  type; an unused certificate input; fields of the wrong JSON type), with the reference's summary
  (`assumes_canonical`, `certified_inputs`);
* binary encodings: the reference's bytes from the JSON forms, mutated byte strings, and JSON
  forms with one field changed that the encoder must refuse with the reference's message (empty
  objects, oversized objects and emptied inputs among them) or encode as the reference does (a range
  proof of `n` = 0 over another top, a certificate without `pieces`);
* coordinate maps of honest certificates: segments, random intervals (around piece boundaries,
  empty, past the pieces, of an input the certificate lacks) lifted strictly and loosely, and
  output intervals traced to their origin;
* verifiable histories made through the reference's service layer with a fixed clock: assembly
  members (with other members edited around them) and soft-masked sequences committed as views;
  random edits (SNVs, indels, insertions over 4,000 letters, stored by reference and certified
  from their letters inside the receipt), branches merged back (certified by a certificate),
  commits that keep the sequence, the whole sequence replaced; lifted from root to head; then
  changed field by field in 19 ways, some resealed so that only the certification is wrong. Each
  case carries the reference's verdict, message, summary and lifts;
* JSON texts made from these documents and broken (repeated keys, fractions and exponents, NaN,
  byte-order marks, invalid UTF-8, bad escapes, lone surrogates, deep nesting, trailing commas,
  oversized integers, syntax errors of every kind), read or refused by `loads` with the
  reference's message and position.

With the frozen reference (2026-10-24, 04:52), seed 22 at scale 4 passes, 10,151 checks (8
certificates and 4 encoder inputs refused for an oversized object among them), and seed 21 at
scale 2, 4,658 checks. With the reference of 04:04, seeds 16, 17 and 18 at scale 4 passed, 10,139,
10,152 and 10,162 checks: 913 to 932 certificates each (a third of them accepted, the others refused in 36 to
38 ways, counting messages that differ only in ids and numbers as one), 380 to 398 certified
receipts (20 to 38 of them under a symbol budget), 800 binary cases, 48 coordinate maps, 396
history cases (12 histories of 3 to 8 commits, with member proofs, views, receipts, by-reference
insertions and merges; 83 to 101 cases accepted, the others refused in 35 to 39 ways), 320 JSON
texts, 600 metadata texts and 240 assembly records among them. Seeds 11 to 13 at scale 1 (2,232 to
2,242 checks) and 14 and 15 at scale 2 (4,677 and 4,662) passed too, as did seeds 1 to 7 of earlier
versions. The certificate cases scale up to `SCALE=4` only, since each one carries its objects (a
scale-4 file is about 136 MB).

## Using the library

```cpp
#include "gsq.hpp"   // link with libgsq.a

std::vector<gsq::Run> mask;
gsq::Bytes codes = gsq::normalize("ACGTacgtNNNN", gsq::DNA, &mask);    // case is a soft mask
gsq::SeqTree t = gsq::build(codes, gsq::DNA);                         // canonical tree
std::string id = gsq::hex(t.id());

gsq::RangeProof p = gsq::prove(t, 2, 9);
std::string js = gsq::to_json(p);                                     // as gl1seq.proof.prove
gsq::Bytes got = gsq::verify(gsq::range_proof_from_json(gsq::json::parse(js)), 1000000);
gsq::Bytes wire = gsq::encode_proof(p);                               // §6.1: "GSQ" 03 01 ...

std::vector<gsq::Edit> edits = {{4, 1, gsq::normalize("T", gsq::DNA)}};
gsq::RTree delta = gsq::build_delta(edits, gsq::Family::Nuc);          // DELTA record tree
gsq::Bytes edited = gsq::apply_edits(codes, gsq::from_records(delta.records, gsq::Family::Nuc));

// §9.1: a splice certificate (JSON or binary) and a certified receipt; both throw gsq::CertError
gsq::json::Value doc = gsq::loads(cert_text);                          // strict JSON text, as gl1seq
gsq::SpliceCertificate c = gsq::certificate_from_json(doc);
gsq::CertSummary s = gsq::verify_certificate(c, 50000000, 4000000);    // symbol and step budgets
gsq::SpliceCertificate same = gsq::decode_certificate(gsq::encode_certificate_json(doc));
gsq::ReceiptSummary r = gsq::verify_receipt_bundle(gsq::loads(bundle_text), 50000000, 4000000);
// r.assumes_canonical: the receipt's inputs, and by-reference sequences not certified from letters

// coordinate maps: intervals of input 0 lifted into the output, as proven by the certificate
std::vector<gsq::MapSegment> segs = gsq::coordinate_map(c, 50000000, 4000000);
auto images = gsq::lift(segs, {{1000, 1100}}, 0, /*strict=*/true);
// §10.4: a history from a trusted root, and intervals of the root carried to the head
gsq::json::Value h = gsq::loads(history_text);
gsq::HistorySummary hs = gsq::verify_history(h, gsq::hash_from_hex(root_hex), 50000000, 4000000);
auto at_head = gsq::lift_history(h, {{1000, 1100}}, true);

gsq::json::Value meta = gsq::parse_metadata_json(R"({"agent": "a", "n": -0})");   // §10.1 reader
gsq::Hash md = gsq::meta_digest(meta);                                // K(0x08 | {"agent":"a","n":0})
```

API by section (all in `gsq.hpp`):

* §1: `keccak256`, `Keccak256` (incremental), `sha512`, `md5`, `mix64`, `seed`, `be64`, `hex`,
  `unhex`.
* §2: `normalize`, `normalize_text` (a str: non-ASCII refused first), `render`, `family_of`,
  `complement_code`.
* §3: `encode_leaf`, `decode_leaf` (strict, Lmax included), `leaf_hash`, `leaf_symbol`.
* §4: `seg_params`, `anchors`, `cuts_from_anchors`, `segment`, `leaf_is_valid`.
* §5: `group_flag`, `group_ends`, `node_is_valid`, `encode_node`, `decode_node` (strict),
  `span_of` (children's lengths summed without wrapping), `seq_id`, `build`, `SeqTree` (cuts,
  levels, objects, top, id, depth), and `check_tree` for local validation of a stored tree
  (THEORY.md, Theorem 2).
* §6: `prove`, `verify` (with an optional `max_codes` bound), `verify_range_json` (the strict
  reader and verifier of the JSON form, `gl1seq.proof.verify`), `proof_size`, `to_json`,
  `range_proof_from_json`, `path_proof`, `verify_symbol`.
* §6.1: `encode_proof`, `decode_proof`, `encode_certificate`, `decode_certificate`,
  `decode_certificate_compact` (kind 0x03, 3.2, with an optional bound on the bytes it builds),
  `decode_any_certificate` (either certificate form, by its kind byte), `encode_proof_json` and
  `encode_certificate_json` (refusing every JSON form
  the verifier refuses), `is_binary`, `binary_kind` (the dispatch of `gl1seq.binary.decode`),
  `BinaryError`, `BIN_KIND_RANGE`, `BIN_KIND_SPLICE`, `BIN_KIND_SPLICE_COMPACT`, `MAX_NODE_BYTES`,
  `MAX_LEAF_BYTES`.
* §7: `record_flag`, `page_ends`, `page_is_valid`, `encode_page`, `decode_page` (strict,
  R_MAX included), `rtree_id`, `build_rtree`, `RTree`, `prove_index`, `verify_index`, `lookup`,
  `verify_lookup`. Record formats: `assembly_record`, `parse_assembly_record` (names 1 to 255
  bytes 0x21..0x7E), `map_record`, `mask_record`, `parse_mask_record`, `mask_track`,
  `mask_track_runs`, `merge_runs`.
* §8: `Edit`, `canonicalize`, `apply_edits`, `normalize_edit`, `normalize_edits`, `uvarint`,
  `read_uvarint`, `zigzag`, `unzigzag`, `encode_delta_record`, `decode_delta_record`,
  `to_records`, `from_records`, `build_delta`, `Lifter`, `interacts`, `merge3`.
* §9: `receipt_id`, `run_op` (with the well-formedness checks of §9), `translate`,
  `translate_codon`, `revcomp`, `slice_params`, `translate_params`.
* §9.1: `SeqHeader`, `SplicePiece`, `SpliceCertificate`, `certificate_from_json` (the checks of
  `gl1seq.certify._parse`), `to_json_value`, `verify_certificate` (symbol and step budgets) and
  `CertSummary` (with `steps`), `verify_receipt_bundle` and `ReceiptSummary` (with
  `assumes_canonical` and `certified_inputs`), `CertError`; coordinate maps: `MapSegment`,
  `map_segments`, `coordinate_map`, `lift`, `origin`.
* §10: `canonical_json`, `meta_digest`, `parse_metadata_json`, `commit_id` (at most 8 parents),
  `view_id`, plus `json::parse` (with `json::ParseOptions`), `json::dumps` and `loads` (the
  reference's strict reader of gl1-seq documents). §10.4: `verify_history`, `lift_history`,
  `HistorySummary`, `HistoryError`.
* §11: `refget_id`, `md5_id`, `sha512t24u`, `cid_raw_keccak`.

Errors are reported by throwing `gsq::Error` or a subclass (`LeafError`, `ProofError`,
`DeltaError`, `CertError`, `BinaryError`, `HistoryError`, ...). Functions are pure, and the
library has no mutable global state (only function-local constants), so it is safe to use from several threads. `apply`
from §8 is named `apply_edits`, because an unqualified `apply(...)` call on `std::vector`
arguments would find `std::apply` through ADL. By-reference insertions (tag 129) need a `ByRef`
callback to register a long insertion and a `SeqResolver` to read one back. The port has no
sequence store.

**Untrusted proofs** (§6). Anyone can compute a valid id for any length `n` (`seq_id` is a hash
of `n` and a top), and deduplicated objects let a small proof claim a long range. As the SPEC
requires, `verify` allocates nothing for the claimed `end - start` before checking objects:
codes are appended only as checked leaves supply them. As it recommends, `verify(p, max_codes)`
takes a bound from the caller and refuses a longer claim up front (`"the proof claims 300,000,001
symbols, more than the 300,000,000 allowed"`), which also bounds the walk over a forged tree that
repeats one subtree. The library default is no bound, as in `gl1seq.proof.verify`. `gsq_id
--verify` uses 300,000,000 symbols, the bound of `gsq verify` and of the reference API.
`verify_range_json` reads the JSON form as the reference now does: profile, n, start and end as
u64s (JSON integers or strings of at most 20 digits), hex strict, a 32-byte top, lists of objects.
Both refuse an empty sequence (`n` = 0) whose top is not the empty leaf of its family, the only
canonical tree of length 0 (any other top would be a second id for it), and an empty object
(`"0x"`), which no valid node or leaf is and no binary form can carry, and an object longer than
the largest valid node (2,563 bytes) or leaf (16,389 bytes), as the binary decoder refuses it.

**Splice certificates** (§9.1). `verify_certificate` is the procedure of §9.1, step by step, and
follows `gl1seq.certify._Walk` in the order of its checks, so that verdicts, messages and the
summary's counters agree. The input list is built first: literal codes, and for each range the
maximal subtrees of its input that lie inside it (with `rightmost`), and the parts of the leaves it
cuts. The output list starts from the top: a node with at least two children that passes the node
checks for `last := true`, or a leaf, or for `n = 0` the empty leaf with pieces that contribute no
symbol. Then heads are matched (equal hash, length and level, the rightmost rule), expanded (the
item of higher level; an output node after its level, lengths and grouping rule are checked for
its position) or opened (an output leaf after strict decoding, family, length and the cut rule for
its position), and codes compared. An output item above level 0 must be a node and one at level 0
a leaf, and the output top, for `n > 0`, must be among the certificate's objects, as §9.1 requires.
Objects are indexed by hash and decoded only when the walk opens them, so unused or malformed
entries are ignored, as by the reference. Accepted means: the output's content is the pieces'
concatenation and, for canonical inputs, the output is its canonical tree (THEORY, Theorem 6).

**Work bounds** (§9.1). The work of the walk is not bounded by the certificate's size: in a run
of identical items two segmentations out of step never meet again, and the walk matches the run
item by item, so a 40-kB certificate can need 2^44 steps (THEORY Prop 8.1).
`verify_certificate(c, max_symbols, max_steps)` takes both budgets from its caller and counts as
the reference does: a symbol for every one decoded (input leaves cut by a piece or compared,
output leaves opened), a step for every iteration of the loop (after the "output is longer than
the pieces" check) and for every input node opened to build the input list (one partly inside its
range). A certificate that needs more is refused (`"certificate needs more than 4000000 walk
steps"`); the summary reports both counts, which match the vectors' `walk` exactly. No
structural bound (one relative to the number of objects, say) is applied: it would refuse valid
certificates the reference accepts. The library default is no bound, as in `gl1seq.certify`;
`gsq_id` uses 50,000,000 symbols and 4,000,000 steps, as `gsq verify`, and receipts and histories
pass both budgets to every certificate they verify.

**Certified receipts** (§9.1), checked as `gl1seq.certify.verify_receipt_bundle` checks them, in
its order. In the certificate form (SLICE, CONCAT, APPLY) every receipt input must be an input of
the certificate, and the certificate's pieces the op's piece table once empty pieces are dropped
and adjacent literals joined. For APPLY the table is read from `delta_records`, which must
rebuild the DELTA record tree named by `params` and form a canonical script of the base (§8.1); a
by-reference insertion (tag 129) is the whole certificate input of that id, longer than 4,000
symbols. The certificate's inputs must be exactly the receipt's and those by-reference sequences.
`input_certificates`, if present, maps by-reference ids (keys read as hex) to certificates that
must verify within the same budgets, have no inputs and output that id; a key for any other id is
refused. The summary lists `assumes_canonical` (the receipt's inputs, once each and in order, then
every by-reference sequence without an input certificate, sorted by id) and `certified_inputs`.
In the recompute form the proofs must be whole-range proofs of the inputs, in order, read by
`verify_range_json`, with `max_symbols` one budget for all of them: each proof is held to what the
ones before it left (`"the proof claims 500 symbols, more than the 499 allowed"`); the op is
recomputed with `run_op` (with `gl1seq.derive.run`'s checks and words) and the output id
compared. APPLY is refused in that form. Both forms then compare the
receipt id. A missing field or one of the wrong JSON type is refused as the reference words it
(`"malformed certified receipt: KeyError 'receipt'"`).

**Coordinate maps** (§9.1, informative). `coordinate_map` verifies a certificate and returns its
non-empty pieces as output intervals (`map_segments`); `lift` gives the images of input intervals
(strict: an interval inside one copied piece, with the reference's rule for empty intervals at
piece ends; loose: every copied part, clipped), sorted, and `origin` the parts of output intervals
with the input position they come from or the mark of letters. These are
`gl1seq.certify.coordinate_map`, `lift` and `origin`, step for step. Only positive answers are
proven: an interval without an image is not proven absent, and a literal piece does not prove its
symbols are new.

**Verifiable histories** (§10.4). `verify_history` follows `gl1seq.history.verify_history`
check by check, with its messages: `"gsq"` the integer 3, a member that is a name or null, every
commit id recomputed from its fields and canonical metadata, first-parent linkage, the stated
sequence through the member's record proof (read strictly: 0x-hex, integer `rkind` and `count`),
the view id, or the tree itself (a member history needs member proofs), and every change
certified by exactly one proof. A commit whose metadata records the edit script of this member
from the previous sequence needs a certified receipt for APPLY of exactly that delta to the
previous sequence that assumes nothing else canonical (input certificates inside the receipt, or
on the entry as bundles of 3.1.0 kept them); any other change needs a certificate whose output is
the new sequence and whose first input is the previous one, its other inputs certified from
letters in the entry's `input_certificates` (keys read as 32-byte ids). Then `root_sequence` and
`head` when present, and the trusted root. Hex is strict and sized (ids 32 bytes, authors 20),
integers u64s; a missing field or one of the wrong JSON type is `"malformed history bundle:
<Python exception> <message>"`, as the reference words it, and a nested certificate or receipt
refused names its entry (`"entry 3: missing input leaf 0x..."`). `lift_history` carries intervals of
the root through every change, through the certificate verified for it, sorting the images.

**JSON forms and text** (§9.1, §10.1). Integers are u64s: JSON integers or strings of at most 20
decimal digits, below 2^64 (`"piece start must be an integer below 2^64"`); hex strings are an
optional `0x` and an even number of hex digits, in either case (`0X` is refused). `letters` are
symbols of the profile without whitespace (Python's `str.isspace`), uppercase for nucleotides and
proteins (no character Python's `str.islower` accepts, non-ASCII included, from a table generated
with `unicodedata`), spelled as the profile renders their codes (no U in DNA, no T in RNA); ids,
where present, must hash from their header; an empty input's top must be the empty leaf, and no
node or leaf may be empty or longer than the largest valid one. `loads` reads text as
`gl1seq.certify.loads`: UTF-8
without a byte-order mark (the first invalid byte reported as Python's decoder reports it), then a
scanner that follows CPython's, check for check, so that syntax errors carry the reference's
message, line, column and character position, with a repeated key, NaN and infinities, and
numbers with a fraction or an exponent refused. Nesting deeper than 1,000 levels is refused
cleanly; gl1-seq documents nest a few levels (metadata at most 32), and the depth at which
CPython's scanner gives up (about 10,000) is not part of the format.

**Metadata** (§10.1). `canonical_json` accepts null, booleans, integers within ±(2^53−1),
strings of Unicode scalar values (strict UTF-8: no overlong forms, no surrogates, nothing above
U+10FFFF), arrays, and objects with ASCII keys, with arrays and objects nested at most 32 deep
(`[[]]` is two deep). Its text is Python's
`json.dumps(sort_keys=True, separators=(",", ":"), ensure_ascii=True)`, so non-ASCII is escaped
as lowercase `\uxxxx` with surrogate pairs.

`parse_metadata_json` is the §10.1 reader of metadata given as JSON text, as
`gl1seq.repo.parse_metadata_json`. It refuses:

* text that is not UTF-8, or that starts with a byte-order mark;
* anything outside RFC 8259: `NaN`, `Infinity`, comments, trailing commas, raw control characters
  in strings, leading zeros, single quotes, whitespace other than space, tab, LF and CR;
* a key repeated within one object, keys compared after unescaping (`"A"` and `"A"`);
* any number written with a fraction or an exponent (`1.0`, `1e2` and `-0.0` are errors; `-0` is
  the integer 0);
* more than 32 levels of nesting, and every value `canonical_json` refuses.

The general `json::parse` used for the vector files and proofs is the same strict grammar with
looser defaults (`ParseOptions`: 1,000 levels, last repeated key kept, fractions read). The
vector files nest metadata inside their own structure, and their numbers need no reader rules.

## gsq_id

```sh
./gsq_id genome.fa                      # 0x<id> TAB name TAB length, one line per record (DNA)
./gsq_id -p protein --mask --assembly proteome.fasta
./gsq_id --json genome.fa               # exactly what `gsq --json add genome.fa` prints
zcat chr21.fa.gz | ./gsq_id -           # stdin; gzip is not decoded internally
./gsq_id --text ACGTNNNN                # id of literal letters
./gsq_id --verify proof.json            # exit 0 valid, 1 invalid; prints what `gsq verify` prints
./gsq_id --verify cert.json             # a splice certificate, certified receipt or history; JSON or binary
./gsq_id --verify cert.json --lift 1000-1100,5000-5010 --input 0 --loose   # images in the output
./gsq_id --verify cert.json --origin 0-500                     # where output symbols come from
./gsq_id --verify history.json --lift 1000-1100               # from the root to the head
./gsq_id --verify-cert cert.gsq         # everything but range proofs
./gsq_id --max-codes 5000000000 --verify big.json   # a longer bound than the default 300,000,000
./gsq_id --max-symbols 1000000 --max-steps 100000 --verify cert.json   # defaults 50,000,000 and 4,000,000
./gsq_id --prove 1000 1100 genome.fa    # byte-identical to `gsq --json prove` (proof + "bytes")
```

Records are read exactly as `gl1seq.fasta.read_fasta` and `repo.add_fasta` read them:

* lines split on `\n`, and lines before the first header are ignored;
* the name is the stripped header up to the first ASCII whitespace byte (space, tab, VT, FF, CR:
  what samtools, minimap2 and BWA call the sequence; `seq` if empty), with non-ASCII bytes shown
  as U+FFFD;
* sequence lines are stripped of ASCII whitespace and joined, then normalized (§2);
* lowercase is a soft mask: it gives a MASK layer and a view, never a different id;
* with `--json` or `--assembly`, duplicate names and names `gsq add` cannot store are errors,
  as in Python;
* in TSV output, control bytes and backslashes in names are escaped (`\xHH`). A name ends at the
  first whitespace byte, so a header like `>id<TAB>desc` names the record `id` (3.3a5; before, only
  a space ended a name).

`--verify` takes what `gsq verify` takes: a range proof, a splice certificate, a certified
receipt or a history bundle, as JSON (read by `loads`, so a repeated key, NaN, a fraction, a
byte-order mark or invalid UTF-8 is refused with the reference's message) or in a binary form of
§6.1 (recognized by its magic; a certificate plain or compact, a compact one decoded within
`--max-symbols` bytes, as `gsq verify` decodes it), and prints the same JSON (`"valid"`, `"kind"`, then the proven
letters or the verifier's summary; a receipt's `"receipt"` and `"op"`, and a range proof's `"id"`,
`"start"` and `"end"`, echoed as given). Range proofs are read strictly, as `gl1seq.proof.verify`
now reads them (u64 integers, strict hex, a 32-byte top); the extra `"bytes"` field written by `gsq
prove` is ignored. For what is not a range proof, `--lift START-END[,...]` (of input `--input`,
default 0; of the root for a history), `--loose` and `--origin START-END[,...]` (not for histories)
add `"lifted"` and `"origin"` as `gsq verify` does: the intervals are read as the reference's
CLI reads them (both ends of every part must be digits, possibly padded with spaces; `int()`'s
rules and messages after that), checked after the document verifies (`"interval end must be below
2^64"`, `"intervals are [start, end) with start <= end"`), and at most 100,000 of each are
taken. `--input`, `--max-symbols` and `--max-steps` take any integer, as argparse does: a negative
input names no input, a negative budget refuses at the first step or symbol (with the bound named
in the message, `"more than the -1,234 allowed"` for a recompute proof, which it refuses even when
the proof claims 0 symbols), one of 2^64 or more is no bound. The options are read as argparse
reads `gsq verify`'s: `--option=value`, a long option abbreviated to a unique prefix (`--lif`,
`--max-sy`; `--max-s` is ambiguous), and a value given as the next argument refused when it looks
like an option (`--max-symbols -1_000` is a usage error, as with argparse, while `-1000` and
`--max-symbols=-1_000` are budgets). Command-line integers are read in ASCII digits only, where
Python's `int()` also takes other Unicode digits.

**Cross-checked against Python.** `gsq --json add FILE` and `gsq_id --json FILE` were compared
byte for byte (Python times include writing its object store):

| Input | Records | Result | C++ | Python |
|---|---|---|---|---|
| synthetic FASTA (text before the first header, CRLF, empty header and record, spaces, tabs, VT, FF, soft masks, IUPAC, U, no final newline) | 9 | identical | 0.01 s | 0.3 s |
| E. coli test genome | 1 | identical | < 0.01 s | 0.2 s |
| S. cerevisiae test genome | 1 | identical | 0.01 s | 0.3 s |
| yeast_UPS proteins | 6,099 | identical | 0.14 s | 36 s |
| human reference proteome UP000005640 | 20,610 | identical | 0.49 s | 58 s |
| GRCh38 chr21 from hs38DH, 46.7 Mb, 10,709 leaves, depth 4, 48,677 mask runs (C++ through `zcat`) | 1 | identical | 1.7 s | 7.3 s |
| hg38 chr22, 50.8 Mb, 10,060 leaves | 1 | identical | 0.8 s | 6.5 s |

Range proofs on chr21 (at position 0, inside the leading N run, at the very end, 50 kb wide, and
the whole chromosome, 21 MB of JSON) are byte-identical to `gsq --json prove` in both
directions. Each implementation verifies the other's proofs with identical output. Both refuse a
tampered leaf with the same message, a forged 2^62-symbol proof on the bound, and the range
cases of `proof_reject`.

`gsq_id --verify FILE` and `gsq verify FILE` print identical output and exit with the same status,
byte for byte, against the frozen reference, for 242 files (many twice over, written from the
vector files of 03:22 and again from those of 04:52): every certificate, certified receipt and
history of `splice_vectors.json` (accepted and refused), the accepted certificates in the
reference's binary form, the binary proofs and certificates of the vectors and the eight refused
byte strings, the 19 refused range proofs of `proof_reject`, range proofs with profile 9 (JSON and
binary), `n` true, `start` as digits, no id, a space in the top, an end of 10^30, `nodes` as an
object, an empty node or leaf, a 16,390-byte leaf, and `n` = 0 over another top (JSON and binary),
the empty sequence (JSON and binary), certificates with an unused 16,390-byte leaf and without
`pieces` (JSON and binary), integers written as strings, a `0X` prefix, letters spelling T as U,
an APPLY bundle by recomputation, a CONCAT receipt by recomputation, a receipt id in uppercase
hex, histories whose nested certificate or receipt is refused (`"entry 3: missing input leaf
0x..."`, `"entry 1: receipt id does not match"`), and JSON texts with a repeated key, a fraction,
NaN, a byte-order mark, invalid UTF-8, a
trailing comma, 100 levels of nesting and `"gsq": true`. With options, 213 more invocations are
identical: lifts strict and loose and origins on every map of the vectors (JSON and binary), lifts
through the history (intervals over seams, deleted, 2^64 and beyond, `[5, 3)`, malformed, padded,
with a `\x1c` that `strip()` drops but `int()` refuses, 4,301 digits), a history of one commit,
`--input` -1, 2^76, `x`, ` +0_0 ` and `=1`, origins with a history, receipts lifted and traced in
both forms, a range proof with a malformed `--lift` (ignored, as by the reference), and
`--max-steps` / `--max-symbols` of 0, 1, -5, 2^76, `x` and `=3` on six certificates and the
history. And 185 of 186 invocations on budgets and option values: CONCAT receipts by recomputation
(two inputs, an empty first, last or only input) under budgets of -1, -1,234, -1,234,567, 0, 299,
300, -0, `+5`, ` -7 `, `-1_000` (separate and after `=`), `1_000`, `-1__0`, ±10^23; certificates
and the history under negative budgets; values `-5\n`, `-.5`, `-1.5`, `- 5`, `--`, `-h`, `--lift`,
`--li`, `--x y`, `-`, the empty string; abbreviated options, repeated options, a missing value and
an extra argument. The one difference is a budget written in Arabic-Indic digits (`٣`), which
Python's `int()` reads as 3 and this port refuses. For 3.2, 41 more binary files give identical
output: the 12 compact certificates of the vectors (accepted, same summaries), the 24 refused
compact byte strings (same messages), the two plain certificates, and three binaries that only the
JSON reader's rules refuse (an extra empty input over another top, plain and compact; an empty
object entry, plain); and 84 invocations with budgets that bound the decoding (none, 1,000,000,
5,000, 0, -5, `=-1_000`, 10^20, each side of the bytes two vectors build, `--max-steps 1`) on
compact certificates of the vectors, a plain one, and two that decode to 1.2 and 49 MB.

## Not implemented

* Producing splice certificates and certified receipts (`gl1seq.certify.certify`,
  `certify_receipt`, `certify_recompute`) and the splice engine (`gl1seq.splice`). The port
  verifies them; for the `splice` vectors it builds the canonical tree of each concatenation
  directly, which the SPEC allows.
* Producing history bundles (`gl1seq.history.history_bundle`): the port verifies and lifts them.
* Binary output in `gsq_id` (as `gsq prove --binary`, `gsq certify --binary`): the library has the
  encoders.
* Writing the compact form (`gl1seq.binary.encode_certificate_compact`): the library decodes kind
  0x03 and writes kind 0x02, which stays valid (§6.1 says implementations SHOULD write 0x03).
* The incremental editor (`tree.edit_many`, `regroup`, `resegment`, `records.edit_rtree`).
  Results are identical to a full `build`, which this port does.
* The diff (`delta.diff_codes`, `diff_trees`, and the Myers/DP/k-mer heuristics), which is
  informative and not consensus-critical.
* The repository layer (SQLite store, refs, log, blame, assembly merges), the JSON service, the
  MCP server, chain planning and dispute games.
* gzip input in `gsq_id`: pipe through `zcat`.

## Notes on strictness

* `encode_leaf` refuses codes outside the family's alphabet. Python's packs them silently into
  bytes its own decoder rejects.
* `verify_symbol` also decodes the leaf strictly and checks its family against the profile,
  which §6 allows (MAY) and the contract leaves out to save gas.
* A record proof whose `index` is negative or not an integer (`-1`, `true`) is refused when the
  proof JSON is read (the index is unsigned), before `verify_index` runs. Python refuses it in
  `verify_index`. The verdict is the same.
* Children's lengths are summed without wrapping (`span_of`). Until 3.1 this port summed them
  modulo 2^64, so `verify`, `verify_symbol` and `verify_index` accepted a forged proof whose top
  claims n = 5 over children of 2^64 - 3 and 8 symbols, which the reference (unbounded integers)
  and the contracts (uint256) refuse. A JSON `profile` or `rkind` beyond 0..255 is now refused
  when a proof is read instead of being truncated to `int`.
* The binary encoders refuse what no decoder accepts, as the reference's do: an unknown profile,
  a literal code outside the family, an empty object, and an object over 2,563 (node) or 16,389
  (leaf) bytes, which the JSON readers refuse too. A certificate without a `pieces` field (no
  pieces, which the verifier accepts) is encoded with zero pieces.
* `verify_certificate` checks the input indexes and literal codes too, for certificates decoded
  from binary or built by hand, and (since 3.2) every other rule of the JSON reader a structure can
  still break, in the reader's order: an empty input's top must be the empty leaf, no object is
  empty or over the size limits. The reference parses every decoded binary form with
  `gl1seq.certify._parse`; before, a binary certificate with an extra empty input over another top
  (either kind) or an empty object entry (kind 0x02, whose decoder accepts one) was accepted here.
* `read_uvarint` refuses a ten-byte varint whose last byte has its continuation bit set as `"varint
  too long"` (`"overlong varint"` in the binary decoders) whatever that byte's other bits, as both
  reference readers do; until 3.2 it said `"varint out of range"` when those bits were above 1 (the
  verdict was the same).
* `loads` refuses nesting beyond 1,000 levels, where CPython's scanner goes on to about 10,000
  (an artifact of its C stack budget, not part of the format).
* JSON values the reference compares as Python objects (`"member"` against an edit script's, keys
  of repeated objects) are compared with Python's rules: numbers by value, objects whatever their
  key order.

## Open points

The reference changed several times while this work was in progress (SPEC 3.1 after review,
`PORT_SYNC.md` items 1 to 10 and later changes: a change with two proofs refused, entry
input-certificate keys read as ids, `gsq` and `rkind` strict integers, range and record proofs read
strictly; an empty sequence's only top is the empty leaf, objects are never empty, a recompute
receipt's symbol bound is one for all its proofs; then fixes for four points this port reported). The port
follows the frozen reference: `certify.py`, `proof.py`, `binary.py`, `history.py` and the vectors of
2026-10-24, 04:52, `SPEC.md` of 04:53. Points reported earlier and settled there: the six points of
the first 3.1 report (§6.1 now lists unknown profile bytes and piece tags and the 2-bytes-per-entry
count rule, and says encoders refuse what verifiers refuse; §9.1 requires the output top's
preimage, decides node or leaf by level, and limits the recompute form to ops other than APPLY,
comparing only `output.id`); for histories, a `KeyError: 'id'` when a receipt's certificate inputs
omit their optional ids, a `StopIteration` when lifting through a change certified from letters
alone, unchecked `head` and `root_sequence`, history hex read with `bytes.fromhex` (spaces skipped,
no size), an edit replacing the whole sequence (whose receipt's certificate left out the base and
was refused), and a change carrying both a certificate and a receipt (verified through one and
lifted through the other, unverified); and the four points of the last report: the certificate
encoder raised `KeyError: 'pieces'` for a certificate without `pieces` (it now encodes zero
pieces), the encoders wrote objects longer than the largest valid node or leaf, which their decoder
refuses (the encoders and the JSON readers now refuse them, `"object larger than any valid
object"`), an unknown profile in a range proof was reported as `"missing field 9"` (now `"unknown
profile 9"`), and a certificate or receipt refused inside a history lost its entry (now `"entry 3:
missing input leaf 0x..."`). Two observations remain:

1. **§6 SHOULD and §9.1 work bounds.** No vector can test a bound a verifier takes from its
   caller; the vectors' `walk` counts make the counting itself testable, and this port reproduces
   them. Its CLI uses the reference CLI's values (300,000,000 symbols for proofs, 50,000,000
   symbols and 4,000,000 steps for certificates, receipts and histories). The recompute form's
   proofs share one symbol budget (§9.1), but each certificate of a bundle gets the whole of both
   budgets: a receipt's certificate and every input certificate, and each change of a history, so
   one bundle can take a multiple of the caller's bound. The port does the same; a verifier that
   wants one bound per document has to divide it.
2. **A negative budget is not 0.** `gsq verify` passes any integer through (argparse `type=int`);
   for walks a budget of -1 refuses exactly what 0 refuses (every decoded span and every step is
   positive), but a recompute proof of 0 symbols passes under 0 and is refused under -1 (`0 >
   -1`). The port's CLI reproduces this; the library takes budgets as u64s, with a separate flag
   for a negative one (`verify_receipt_bundle(..., symbols_below_zero)`).

For 3.2 the port follows `binary.py` of 2026-10-24, 09:57 (the compact form with its `max_bytes`
bound, which `gsq verify` sets to its symbol budget) and the vectors of 09:59. Two points noticed
while this was written were settled in the reference meanwhile: the module cited THEORY
"Proposition 9" for the compact form (now 6.4), and compact decoding had no bound although a
derivation of 8 bytes can stand for a 16-kB leaf (a 40-kB certificate decoded to 49 MB). Two remarks
remain, neither of which makes the reference accept an invalid certificate:

3. **An empty object in kinds 0x01 and 0x02.** `_objects`' docstring says objects read back are
   "none empty", and §6 says the binary form "could not carry" an empty object, but `_read_objects`
   accepts a zero-length entry anywhere but at the end of its list (where the 2-bytes-per-entry
   count refuses it); the verifiers refuse it afterwards (`"objects are never empty"`), and kind
   0x03 refuses it while decoding. The port's decoders do the same.
4. **The letters bound.** `_read_letters` refuses a letters count above 8 times the length of the
   whole input (`"letters run past the end"`), not of the bytes left as the counts of §6.1 do;
   harmless, since every chunk must still be present.

## Performance

On one core: the 150,000-symbol vector sequence builds in 1 to 2 ms, the 1.3 Mb extra vector in
about 11 ms, chr21 with its soft-mask layer in about 0.8 s (1.7 s through `zcat`), and the human
proteome (20,610 trees) in 0.49 s. The full vector run takes about 3 s of CPU time, 1.5 s of it
building the eight splice inputs and the 20 concatenations (about 48 million symbols in all), and
about 0.3 s the work-bound test's two 8-Mb trees; the
certificates themselves verify in 0.01 to 1.2 ms each (0.4 ms on average, the 1.2 ms for a
translocation and a duplication). JSON objects are read in linear time (earlier
keys are found through a hash index past 8 keys), so a metadata text of 500,000 keys parses and
canonicalizes in about 0.6 s.
