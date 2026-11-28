# gl1-seq v3 in Go

An independent Go implementation of the normative core of gl1-seq v3 ([SPEC.md](../../SPEC.md),
version 3.1, with the compact binary certificates of 3.2). It gives the same ids, proofs, record
trees, deltas, receipts and metadata digests as the Python reference (`gl1seq/`) and the Vyper
contracts, verifies the same splice certificates, certified receipts and history bundles, answers
the same coordinate-map queries, and reads the same binary encodings (kinds 0x01, 0x02 and the
compact 0x03; it writes 0x01 and 0x02).

Go 1.22 or later (tested with 1.24), standard library only. Keccak-256 (Keccak padding `0x01`, as the EVM uses, not SHA3's
`0x06`) is implemented in `keccak.go`; SHA-512 and MD5 come from the standard library. The module
has no dependencies and never touches the network.

## Conformance status

**All four vector files pass** (SPEC §13; `splice_vectors.json` is that of version 3.2). The port
reproduces every value of `tests/vectors/core_vectors.json`, `layer_vectors.json`,
`extra_vectors.json` and `splice_vectors.json` (the walk counts of every accepted certificate, the
sequences every accepted receipt assumes canonical and the exact decoding of every compact
certificate included), and refuses every case they mark as rejected, `merge3`, `proof_reject`,
`certificates.reject`, `receipts.reject`, `binary.reject`, `binary.compact_reject` (at the
reference's check) and `histories.reject` included. Counts from `go test` on the vectors of 24
October 2026 (`splice_vectors.json` of 08:38, rewritten unchanged at 09:59):

| File | Groups | Cases | Checks |
|---|---|---|---|
| `core_vectors.json` | keccak256, mix64, seeds, normalize, leaves, reject_leaves, sequences | 53 | 221/221 |
| `layer_vectors.json` | record_flags, list_tree, list_tree_bcap, page_reject, assembly_reject, map_tree, assembly_tree, empty_trees, varints, zigzag, delta, delta_families, delta_reject, normalize_edit, merge3, liftover, receipts, commits, canonical_json, views, aliases, mask_layer, mask_bitmap, mask_records | 128 | 279/279 |
| `extra_vectors.json` | segmentation, big_trees, pages, leaf_decode, mask_parse, mask_forms, delta_records, uvarint_decode, normalize_edits, liftover, merge3, derivations, metadata, aliases, cids, proof_reject (range, path, record, lookup) | 2,065 | 5,524/5,524 |
| `splice_vectors.json` | inputs, splice, certificates (21 accept with their walks, 16 reject), receipts (5 accept with what they assume canonical, 8 reject), binary (proofs, certificates, reject, compact, compact_reject), maps, histories (1 accept, 12 reject) | 146 | 664/664 |
| `properties_test.go`, `splice_test.go`, `maps_test.go`, `compact_test.go` | the port's own rejection and property tests (below) | 420 | 801/801 |

A case is one item of a group; a check is one compared value (the range, path and record kinds of
`proof_reject` add one control each, and `certificates.reject` one: the certificate most of its
cases were edited from verifies). The tests read the vectors from `../../tests/vectors/`; set
`GSQ_VECTORS` to read them from elsewhere.

## Build and test

```sh
cd ports/go
go vet ./...
go test ./...                    # the four vector files and the port's own tests; fails on any mismatch
go test                          # the same for this package, printing one count table per file
go test -v ./...                 # the same, with each test's counts as it runs
go build -o gsq-id ./cmd/gsq-id  # the CLI
go test -run '^$' -bench .       # benchmarks
python3 testdata/crosscheck.py             # the CLI against the Python reference (needs numpy)
python3 testdata/mutants.py --official     # mutation check with the official vector files alone
python3 testdata/mutants.py                # mutation check with the whole suite
```

`go test ./...` is what `tests/test_ports.py` runs (with `GOFLAGS=-mod=mod GOTOOLCHAIN=local`). In
that package-list mode `go test` prints only `ok` for a passing package; `go test` without
arguments inside `ports/go`, or `go test -v ./...`, also prints the count tables.

## Use from another module

The module is `github.com/bioinformatics-company/gl1-seq/ports/go` and its package is `gsq`:

```sh
go get github.com/bioinformatics-company/gl1-seq/ports/go@main     # or @<commit>
```

```go
import gsq "github.com/bioinformatics-company/gl1-seq/ports/go"
```

## Layout

| File | SPEC | Contents |
|---|---|---|
| `keccak.go`, `hashing.go` | §1 | Keccak-256 (one-shot and streaming), `Hash`, domain tags, `Mix64`, `Seed`, error classes |
| `alphabet.go` | §2 | profiles and families, `Normalize` (codes + soft-mask runs), `Render` |
| `leafcodec.go` | §3 | `EncodeLeaf`, strict `DecodeLeaf` (Lmax included), `LeafHash`, `LeafSymbol` |
| `segment.go` | §4, §5 | anchors, `Cuts`, `LeafIsValid`, `GroupFlag`, `GroupEnds`, `NodeIsValid` |
| `tree.go` | §5 | `EncodeNode`, `DecodeNode`, `SeqID`, `Build`, `BuildLevels`, `CheckTree` |
| `proof.go` | §6 | `Prove`, `ParseRangeProof`, `VerifyRange`, `VerifyRangeMax`, `ProvePath`, `VerifyPath` |
| `binary.go` | §6.1 | `EncodeProof`, `DecodeProof`, `EncodeCertificate`, `DecodeCertificate`, `DecodeBinary` and `DecodeBinaryMax` (any kind), `IsBinary` |
| `compact.go` | §6.1 (3.2) | `DecodeCertificateCompact`, `DecodeCertificateCompactMax`: compact splice certificates (kind 0x03) |
| `certjson.go` | §9.1, §10.1 | the JSON forms, read strictly: `CheckJSONText` (the text rules every reader applies), `Certificate` (`SeqHeader`, `CertPiece`), `ParseCertificate`, `ReceiptBundle` (`Recompute`), `ParseReceiptBundle`; the field reader `ParseRangeProof` shares |
| `certify.go` | §9.1 | `VerifyCertificate`, `VerifyCertificateMax` (the procedure of §9.1, with the work bounds `Limits`), `VerifyReceiptBundle`, `VerifyReceiptBundleMax` |
| `coordmap.go` | §9.1 | coordinate maps: `CoordinateMap`, `CoordinateMapMax`, `Lift`, `Origin` (`Segment`, `Interval`) |
| `history.go` | §10.4 | verifiable histories: `ParseHistoryBundle`, `VerifyHistory`, `VerifyHistoryMax`, `LiftHistory`, `LiftHistoryMax` (`HistorySummary`) |
| `records.go` | §7, §8.3 | pages (R_MAX included), `RecordFlag`, `RTreeID`, `BuildRTree`, inclusion and absence proofs, ASSEMBLY / MAP / MASK records, leaf-aligned masks |
| `delta.go` | §8, §10.3 | `Edit`, `Canonicalize`, `Apply`, `NormalizeEdit(s)`, varints, delta records, `FromRecords`, `BuildDelta`, `Lifter` |
| `merge.go` | §10.2 | `Merge3` |
| `derive.go` | §9 | `ReceiptID`, `RunOp` (the well-formedness rules of §9) |
| `canonjson.go` | §10.1 | `ParseMetadataJSON` (the metadata reader), `CanonicalJSON`, `CanonicalJSONText`, `MetaDigest`, `MaxJSONDepth` |
| `meta.go` | §8.3, §10.1 | `CommitID` (at most 8 parents), `ParentsDigest`, `ViewID` |
| `interop.go` | §11 | `RefgetID`, `MD5ID`, `CIDRawKeccak`, `LeafCID`, `NodeCID` |
| `fasta.go` | | FASTA reading as `gl1seq.fasta`; `FastaIDs` and `AssemblyID` as `Repo.add_fasta` |
| `cmd/gsq-id/` | | the CLI |
| `vectors_test.go`, `extra_test.go`, `splice_test.go` | §13 | the four vector files, with the recipe decoder (`rnd`, `lit`, `rep`) |
| `properties_test.go`, `splice_test.go`, `maps_test.go`, `compact_test.go`, `example_test.go`, `bench_test.go` | | rejection and property tests, the fuzz target `FuzzDecodeBinary`, runnable examples, benchmarks |
| `testdata/` | | `crosscheck.py` (the CLI against the reference) and `mutants.py` (mutation check) |

## API in brief

`example_test.go` holds runnable examples (checked by `go test`): the id of the 10-symbol vector
sequence, a range proof through JSON, its soft-mask layer and view, a delta with its APPLY
receipt, and a liftover; and a splice certificate of a concatenation, checked as JSON and in its
binary encoding, with the CONCAT receipt it certifies. The main entry points:

| Task | Functions |
|---|---|
| codes and ids | `Normalize`, `Build` (`*SeqTree`: `ID`, `Top`, `Depth`, `Cuts`, `Leaves`, `Nodes`, `Objects`), `SeqID`, `Render` |
| leaves and nodes | `EncodeLeaf`, `DecodeLeaf`, `LeafHash`, `LeafSymbol`, `EncodeNode`, `DecodeNode`, `Cuts`, `Anchors`, `LeafIsValid`, `GroupEnds`, `NodeIsValid`, `CheckTree` |
| proofs | `Prove`, `ParseRangeProof`, `VerifyRange`, `VerifyRangeMax`, `ProofSize`, `ProvePath`, `VerifyPath` |
| binary encodings | `EncodeProof`, `DecodeProof`, `EncodeCertificate`, `DecodeCertificate`, `DecodeCertificateCompact`, `DecodeCertificateCompactMax`, `DecodeBinary`, `DecodeBinaryMax`, `IsBinary`, `MaxNodeBytes`, `MaxLeafBytes` |
| splice certificates and certified receipts | `ParseCertificate`, `VerifyCertificate`, `VerifyCertificateMax` (`*CertSummary`; `Limits`, `Unbounded`, `DefaultLimits`), `ParseReceiptBundle`, `VerifyReceiptBundle`, `VerifyReceiptBundleMax` (`*ReceiptSummary`), `CheckJSONText` |
| coordinate maps | `CoordinateMap`, `CoordinateMapMax` (`[]Segment`), `Lift`, `Origin` |
| verifiable histories | `ParseHistoryBundle`, `VerifyHistory`, `VerifyHistoryMax` (`*HistorySummary`), `LiftHistory`, `LiftHistoryMax` |
| record trees | `BuildRTree` (`*RTree`: `ID`, `PageEnds`, `Pages`, `Nodes`, `ProveIndex`, `Lookup`), `VerifyIndex`, `VerifyLookup`, `RecordFlag`, `EncodePage`, `DecodePage`, `PageIsValid`, `AssemblyRecord`, `ParseAssemblyRecord`, `MapRecord` |
| soft masks and views | `BuildMask`, `MaskTrack`, `MaskTrackRuns`, `MaskRecord`, `ParseMaskRecord`, `MergeRuns`, `LiftRuns`, `ViewID` |
| edits and deltas | `Edit`, `Canonicalize`, `Apply`, `NormalizeEdit`, `NormalizeEdits`, `ToRecords`, `FromRecords`, `DecodeDeltaRecord`, `BuildDelta`, `Uvarint`, `ReadUvarint`, `Zigzag`, `NewLifter` (`Point`, `Interval`), `Merge3` |
| derivations | `RunOp`, `ReceiptID`, `SliceParams`, `TranslateParams`, `Translate`, `TranslateCodon`, `RevComp` |
| history | `ParseMetadataJSON`, `CanonicalJSON`, `CanonicalJSONText`, `MetaDigest`, `ParentsDigest`, `CommitID` |
| aliases | `RefgetID`, `MD5ID`, `CIDRawKeccak`, `LeafCID`, `NodeCID` |
| FASTA | `ReadFASTA`, `OpenFASTA`, `FastaIDs`, `AssemblyID` |

Errors match one class each with `errors.Is` (`ErrNormalize`, `ErrLeaf`, `ErrNode`, `ErrTree`,
`ErrProof`, `ErrRecord`, `ErrDelta`, `ErrDerive`, `ErrMeta`, `ErrBinary`, `ErrCert`, `ErrHistory`,
`ErrJSON`), and an error caused by another also matches the other's class.
`Seg` panics on `FamilyNone`; nothing else panics on malformed input. Coordinates are `int` (positions, lengths, cuts) except where the
format fixes them (`uint64` sequence lengths in ids and proofs).

**Proofs and bounded work (SPEC §6).** `VerifyRange` checks the id (and, when `n = 0`, that the
top is the empty leaf of the family, the only canonical id of length 0), refuses empty objects and
objects longer than the largest valid node (2,563 bytes) or leaf (16,389 bytes), then walks from
the top as §6 describes (node levels, child lengths, leaf family and length) and returns the codes
of `[start, end)`. It allocates nothing for the claimed range before checking objects: its output
starts at the smaller of `end - start` and four symbols per supplied leaf byte, and grows only as
checked leaves supply codes. Objects are deduplicated, so a proof of a few objects over a forged
id can still claim up to 2^64 symbols; `VerifyRangeMax(proof, maxRange)` takes a bound from the
caller and refuses a longer claim before any work (as Python's `verify(proof, max_range)`, the JS
port's `opts.maxRange` and the C++ port's `max_codes`). `VerifyRange` is `VerifyRangeMax` without
a bound: use `VerifyRangeMax` for proofs you did not make (`gsq-id -verify` uses 300,000,000, as
`gsq verify` does). `VerifyPath` makes every check §6 requires of a path proof (id, `pos < n`,
node hashes, 1 to 64 non-empty children per node, levels equal to heights, child lengths, leaf
hash and length) and also decodes the leaf strictly and checks its family, which SPEC allows and
the contract skips. `VerifyLookup(result, key)`, like the reference's `verify_lookup`, takes no
tree id: check that the proofs' `RTree` is the tree you asked.

**Metadata JSON (SPEC §10.1).** `ParseMetadataJSON` is the reader §10.1 asks for (the
reference's `gl1seq.repo.parse_metadata_json`), with a strict parser of its own, since
`encoding/json` turns an unpaired surrogate or invalid UTF-8 into U+FFFD without a word and keeps
the last of repeated keys. It refuses text that is not UTF-8 or starts with a byte-order mark;
anything outside RFC 8259 (`NaN`, `Infinity`, comments, trailing commas, single quotes, leading
zeros, raw control characters in strings, trailing data); a key repeated within one object
(compared after unescaping); a number written with a fraction or an exponent (`1.0`, `1e2` and
`-0.0`; `-0` is the integer 0); integers outside ±(2^53 - 1); unpaired surrogates; non-ASCII
keys; and arrays and objects nested more than 32 deep (`MaxJSONDepth`; `[[]]` is two deep).
`CanonicalJSONText` is `ParseMetadataJSON` followed by `CanonicalJSON`, which encodes a value built
in Go (`nil`, `bool`, `string`, `json.Number`, Go integers, `*big.Int`, `[]any`, `[]string`,
`map[string]any`) under the same value rules and depth limit; floating-point values are refused
even when integral, so decode with `json.Decoder.UseNumber`. The output escapes as §10.1 lists and
equals Python's `json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)`.

**Splice certificates (SPEC §9.1).** `VerifyCertificate` is the procedure of §9.1, step for step
as `gl1seq.certify._Walk` runs it. Objects are looked up by hash (a node by `K(node)`, a leaf by
`K(0x00 | leaf)`; no object may be empty or longer than the largest valid node or leaf, and an
input of length 0 must have the empty leaf as its top). The input list is built from the pieces in order: a literal gives its codes, a
range `[a, b)` of an input the maximal subtrees inside it as items (hash, length, level,
rightmost) and the parts of the leaves straddling `a` or `b` as codes; every input node opened must
fit its parent (level one below, children adding up to its span). The output top must be the empty
leaf when `n = 0` (and the pieces must then contribute nothing), a node with at least two children
that is valid as last, or a leaf of length `n`. Then, head against head: equal items are dropped (an
input's rightmost item only where the output also ends), an input item of higher level is opened,
an output node is opened after the checks of §5 at its position (last when it ends at `n`), an
output leaf is decoded strictly and checked against the cut rule of §4 at its position, and codes
are compared. The certificate is valid when the input list runs out exactly with the output list.
The checks of the certificate and of the receipts fail with the reference's texts (after
`gsq: certificate:`), so each refusal can be compared with the `error` of the vectors.

*Work bounds.* The work of the walk is not bounded by the certificate's size: in a run of identical
items two segmentations that are out of step never meet again, so the walk drops the run's items
one pair at a time (a canonical homopolymer of 512 identical leaves sliced after its first leaf
takes 528 steps without decoding a symbol; a certificate of 56 objects over an input that groups
the leaves of a homopolymer in pairs claims 2^60 symbols and would take 2^47 steps).
`VerifyCertificateMax(cert, Limits{MaxSymbols, MaxSteps})` refuses a certificate that needs more
symbols compared or more steps than its caller allows, both counted exactly as the reference counts
them (`symbols_compared`; `steps`: one per iteration of the loop, counted after the "output is
longer than the pieces" check, plus one per input node opened to build the input list) and reported
in the summary; it reproduces the `walk` of every accepted certificate of the vectors, refuses each
with one step fewer and accepts it with exactly its steps. `VerifyCertificate` sets no bound (as the
reference's library); `gsq-id` uses `DefaultLimits`, the 50,000,000 symbols and 4,000,000 steps of
`gsq verify` and the reference's service, and refuses the 2^60 certificate above after 4,000,000
steps in about 0.2 s.

**Certified receipts (SPEC §9.1).** `VerifyReceiptBundle` checks both forms as
`verify_receipt_bundle` does. With a certificate (SLICE, CONCAT, APPLY), the certificate must hold
every input of the receipt (by id), and its pieces must equal the op's piece table once empty
pieces are dropped and adjacent literals joined, compared by value (a range by its input's header
and bounds; adjacent ranges are not joined): SLICE `[input 0, start, end)`, CONCAT every input
whole, APPLY the base ranges between the edits of `delta_records`, which must rebuild the DELTA
record tree named by `params` and form a canonical script of the base (§8.1), each insertion a
literal or, by reference, a whole input of the certificate longer than 4,000 codes. The
certificate's inputs must be exactly the receipt's inputs and the sequences the delta inserts by
reference. `input_certificates`, when present, maps ids (any hex spelling) to certificates, only
for those inserted sequences; each must verify, have no inputs and output the sequence of its key.
The summary lists `assumes_canonical` (the receipt's inputs, each once, in order, then every
inserted sequence without an input certificate, by id) and `certified_inputs` (those with one): the
output is the canonical tree of op(inputs) whenever the sequences in `assumes_canonical` are
canonical trees. With `recompute` (any op but APPLY, whose delta is not among the proven inputs),
the range proofs must be whole-sequence proofs of the inputs in order; the op is rerun (`RunOp`, so
the rules of §9 apply) and the id of the canonical tree of its output compared with `output.id`. In
both forms the receipt id must be `K(0x05 | op | n | inputs | K(params) | output id)`.
`VerifyReceiptBundleMax` applies the bounds to every certificate's walk and the symbol bound to all
the range proofs of the recompute form together, one budget as the reference's.

**Coordinate maps (SPEC §9.1, informative).** `CoordinateMap` verifies a certificate and returns
its map, one `Segment` per non-empty piece in output order: output `[Start, End)` copies input
`Input` from `From`, or is literal (`Input` -1, written `null`, as the reference's `None`). `Lift`
and `Origin` are `gl1seq.certify.lift` and `origin` exactly: images of input intervals in output
order (strict: whole images inside one copied piece, an empty interval included wherever it
touches a copied piece; loose: every copied part, clipped), and the input ranges or letters an
output interval comes from. Only the positive answers are proven: an interval without an image is
not proven absent, and output symbols traced to letters are not proven new (a certificate may
restate unchanged sequence as letters).

**Verifiable histories (SPEC §10.4).** `VerifyHistory(bundle, trustedRoot)` makes the checks of
`gl1seq.history.verify_history` in its order: every commit id recomputes from its fields (with
the canonical metadata of §10.1) and every first parent is the previous commit; the stated sequence
is the commit's, through a record proof of the ASSEMBLY member (read as `records.verify_index`
reads it; a member history needs one in every entry), through the view id, or the tree itself.
Every change is certified: if the commit's metadata records the edit script of this member from
the previous sequence (`edit_script` with the bundle's `member` and the previous sequence as
`base`), by a certified receipt for APPLY whose only input is the previous sequence, whose params
are the recorded delta and whose output is the new sequence, assuming no other sequence canonical
(an inserted sequence must be certified from its letters inside the receipt, or, as bundles of
3.1.0 kept them, in the entry's `input_certificates`); otherwise by a splice certificate whose
output is the new sequence, whose first input is the previous sequence and whose other inputs are
certified from letters alone in `input_certificates` (keyed by ids, read as 32-byte hex in any
spelling). A change carries one proof: an entry with both a certificate and a certified receipt is
refused. The bundle's `root_sequence` and `head`, when present, must be its first sequence and last
commit, and the first sequence the trusted root when one is given. `"gsq"` is the JSON integer 3;
hex fields are strict and sized, integers u64; a certificate on an entry that changes nothing is
not read; the refusals carry the reference's texts (a nested certificate's or receipt's after
`entry k: `). `LiftHistory` carries intervals of the root to
the head through the certificate that verified each change, from the previous sequence (its first
input), images sorted (`lift_history`).

**Binary encodings (SPEC §6.1).** `DecodeProof` and `DecodeCertificate` return the JSON forms (ids
recomputed from the headers, literal codes rendered as letters) and refuse what §6.1 lists: a wrong
magic, version or kind, an unknown profile byte or piece tag, a non-minimal or overlong varint (or
one of 2^64 or more), a count or length running past the end (counting at least 40 bytes per input
and 2 per piece or object entry), an object over 2,563 bytes (nodes) or 16,389 bytes (leaves), a
literal code outside the family, and trailing bytes. The encoders write the objects in the order of
the JSON form, so the encoding is a function of the JSON form, and refuse every form the verifier
refuses at parsing (§6.1): `EncodeCertificate` reads the certificate as the verifier does (gsq 3,
kind, profile, ids that hash from their headers, empty inputs with the empty leaf as top, letters,
pieces inside their inputs' numbering, no empty object) and `EncodeProof` checks gsq, kind,
profile and id, so that no refused document becomes an accepted binary; both refuse an empty
object and one longer than the decoder accepts.

*Compact certificates (SPEC 3.2).* `DecodeCertificateCompact` reads kind 0x03, and `DecodeBinary`
(so `gsq-id -verify`) dispatches to it on the kind byte: letters packed as canonical leaves of
`Lmax` codes, nodes and leaves written as derivations (child ranges of a node written as is plus new
children; code ranges of leaves written as is and of letters pieces). It returns exactly the
certificate that the kind 0x02 form decodes to, which `VerifyCertificate` then checks unchanged, and
refuses what `gl1seq.binary.decode_certificate_compact` refuses, at the same check and with the same
text: a chunk that is not the canonical leaf of its codes, a reference to a missing, derived or
undecodable entry, a range outside its source, a derived node of more than 64 children or at level
0, a derived leaf of more than `Lmax` codes, an empty literal object, counts with fewer than 2
bytes left per entry, 3 per op and 4 per segment. Every entry is read before any derivation is
resolved (trailing bytes are refused first); a derivation's ranges are all checked and its children
counted, and a derived leaf's codes counted, before anything is copied (20,000 ranges of 64
children are refused in under a millisecond). A derivation of a few bytes can stand for a 16-kB
leaf and decoding precedes the walk, so `DecodeCertificateCompactMax(data, maxBytes)` and
`DecodeBinaryMax` take the caller's bound on the bytes built, as the reference's `max_bytes`: the
codes of each letters piece as it is read, then every node and leaf, as is or derived, in list
order ("decoded certificate larger than the bound of N bytes"); `DecodeCertificateCompact` and
`DecodeBinary` set none. `gsq-id -verify` passes `-max-symbols`, as `gsq verify` and the
reference's service pass their symbol budget. The port does not write kind 0x03.

**JSON forms.** `ParseCertificate`, `ParseReceiptBundle`, `ParseRangeProof` and
`ParseHistoryBundle` first apply `CheckJSONText`, the rules of §10.1 that `gl1seq.certify.loads`
(and so `gsq verify`) applies to every gl1-seq document: UTF-8 without a byte-order mark, and no
repeated key, `NaN` or infinity, or number with a fraction or an exponent, anywhere in the text
(`ErrJSON`). They then read strictly: a field the verifier reads must be present and of its type
(integers as u64, a JSON integer or a string of at most 20 decimal digits; hex strings as an
optional `0x` and an even number of hex digits; hashes 32 bytes; §9.1), and no field may be null,
since `encoding/json` would read a null as zero where the reference fails on it. `"gsq"` must be
the JSON integer 3 where the reference checks it; fields it does not read are lenient as in the
reference (a range proof's `"gsq"` and `"kind"`, a recomputed output's `"profile"` and `"n"`); a
bundle with a certificate ignores `"recompute"`. Letters are symbols of the profile, uppercase for
nucleotides and proteins, without whitespace, and spelled as the profile renders them (`T` in DNA,
`U` in RNA), so that each literal has one spelling. Record proofs are read as
`records.verify_index` reads them: hex strings with their `0x`, `rkind` an integer from 1 to 255,
`count` and `index` integers.

## CLI: gsq-id

```sh
gsq-id [-profile dna|rna|protein|text] [-json] [-assembly] FASTA...   # "<id>  <name>" per record
gsq-id [-max-range N] [-max-symbols N] [-max-steps N] [-lift S-E,...] [-input K] [-loose]
       [-origin S-E,...] [-trusted-root ID] -verify FILE              # {"valid": ..., "kind": ..., ...}
gsq-id [the same options] -verify-cert FILE                           # no range proofs
gsq-id [-profile ...] -prove START-END [-record NAME] [-o OUT] FASTA  # a range proof
```

* Records are read as `gl1seq.fasta.read_fasta_full` reads them: a header line starts with `>`,
  the name is the stripped header up to the first ASCII whitespace byte (space, tab, VT, FF, CR:
  what samtools, minimap2 and BWA call the sequence; `seq` when empty), every other non-blank
  line is stripped of ASCII whitespace at both ends and appended, lines before the first header
  are ignored, and `.gz` files are decompressed. `-` reads standard input.
* Each id is computed as `Repo.add_fasta` computes it: `Normalize` with the profile (DNA by
  default), then `Build`. With `-json` each line also gives `n`, `profile`, `leaves`, `depth`
  and, for soft-masked records, `mask_id`, `view_id` and `mask_runs`, the fields of `gsq add`.
* `-assembly` adds the id of the ASSEMBLY record tree of the file (`assembly_id` of
  `gsq add`). As in the reference, duplicate names and names that are not 1..255 printable ASCII
  bytes make the assembly fail; the per-record ids are printed regardless.
* `-verify` reads what `gsq verify` reads and prints what it prints (exit status 1 when invalid):
  a range proof as written by `gl1seq.proof.prove` or `gsq prove -o`, a splice certificate or a
  certified receipt (SPEC §9.1), or a history bundle (SPEC §10.4, `gsq history -o`), each as JSON
  (read as `gl1seq.certify.loads` reads it, so a repeated key, `NaN`, a fraction, a byte-order mark
  or invalid UTF-8 makes the file "not a gl1-seq proof, certificate or receipt") or, for proofs and
  certificates, in the binary encodings of SPEC §6.1 (`gsq prove --binary`; `gsq certify
  --binary`, which writes the compact kind 0x03), recognized by their magic; an object of any other kind is read as a splice certificate
  and refused as one. It refuses a range proof that claims more than `-max-range` symbols (default
  300,000,000) and a certificate, receipt or history that needs more than `-max-symbols` symbols
  compared (default 50,000,000) or `-max-steps` steps of the walk (default 4,000,000), the bounds of
  `gsq verify`; `-max-symbols` also bounds the bytes a compact binary certificate decodes to. A
  valid certificate, receipt or history prints `{"valid": true, "kind": ...}` with
  the reference's summary (for certificates `output`, `n`, `inputs`, `pieces`, `nodes`, `leaves`,
  `bytes`, `symbols_compared`, `matched_subtrees`, `expanded_output`, `expanded_input`, `steps`,
  with `receipt`, `op`, `assumes_canonical` and `certified_inputs` for receipts; for histories
  `head`, `root`, `sequence`, `commits`, `changes`, `member`). As with `gsq verify`, `-lift S-E,...` adds
  `lifted`, the images of intervals of input `-input K` (of the root, for a history; strict unless
  `-loose`), and `-origin S-E,...` adds `origin`, where output intervals come from. `-trusted-root
  ID`, which `gsq verify` does not have, makes a history start at that sequence id. `-verify-cert`
  is the same without range proofs.
* `-prove` writes the proof in the exact format of `gsq prove -o` (Python's `json.dump`, with the
  `bytes` field), so the two files can be compared byte for byte.

## What is covered

**The vector files.** Every group of the four files. Long inputs are recipes (SPEC §13): an
`rnd` piece is decoded from the byte stream `K("gl1-seq vectors" | u64(seed) | u64(j))`, and the
records of `extra_vectors.json`'s `pages` are consecutive slices of the same stream. Beyond the
listed values, the tests also produce identical range, path and record proofs and lookups, check
that every built tree passes `CheckTree` and every page round-trips, and that each delta gives the
same result through the APPLY derivation. For `proof_reject`, every range, path, record and lookup
proof is refused by `VerifyRange`, `VerifyPath`, `VerifyIndex` and `VerifyLookup` (the record proof
with index -1 already fails to decode, an index being a u64). As a control for the range, path and
record kinds, the test rebuilds the valid proof the cases were made from (in every field, the value
most cases share) and checks that it verifies, so each refusal comes from the verifier and not from
reading the case wrongly.

**The splice file** (`splice_test.go`). The eight recipe inputs are decoded and built (ids and
depths checked). Every `splice` case is checked by building the concatenation of its pieces (input
ranges, literal codes) from scratch and comparing `n`, top and id; the port has no splice engine
(SPEC §8.4 is informative). Every accepted certificate is read, verified, compared with the
`splice` case of the same name (pieces, output), written back to the same JSON, encoded in binary
and decoded back to the same JSON and verified again; its walk takes exactly the reference's
`steps` and `symbols_compared`, and it is accepted with exactly those bounds and refused with one
step or one symbol fewer. Every rejected certificate and receipt is refused, and at the same check
as the reference (its `error` text is part of the refusal). Every accepted receipt verifies to its
receipt id and output, assumes exactly the listed `assumes_canonical`, certifies from letters the
sequences of its `input_certificates`, and reads back to the same JSON. The binary proofs and
certificates are encoded to the exact bytes given, decode back to their JSON forms, and verify; the
`binary.reject` strings are refused by `DecodeBinary` and by the decoder of their kind. Every
`binary.compact` string decodes (directly and through `DecodeBinary`) to exactly the accepted
certificate of its name, which verifies with that certificate's walk and has a plain form of
`plain_bytes` bytes; every `binary.compact_reject` string is refused at the reference's check (its
`error` text). For each
of the six `maps`, the certificate's coordinate map gives exactly the listed segments, and `Lift`
(strict and loose) and `Origin` exactly the listed images and parts. The accepted history gives
exactly its `summary`, with and without its trusted root, and the strict and loose `lift`, and is
refused against another root; the twelve rejected histories are refused, each at the reference's
check.

**Property and rejection tests** (`properties_test.go`): tampered range and path proofs (a path
proof against another sequence's id included), nodes at the wrong level, leaves at internal
levels or of another family, non-canonical trees (a leaf cut one symbol early, a top with one
child, an empty trailing leaf, a grouping that ignores the flags), bad lookups and inclusion
proofs, every single-bit flip of 24 leaves (a flip never yields a second encoding of the same
codes), non-canonical delta scripts, bounded work (`p:huge_header`: a header claiming 2^62
symbols; a forged id over 64-fold repeated nodes that claims about 1.7 x 10^10 symbols in five
objects, of which a range of exactly the bound verifies and anything longer is refused at once),
the rules SPEC added for derivations (TRANSLATE's `to_stop` 0 or 1 included), decoding, aliases,
distinct assembly names and record kinds 1 to 255 (`p:spec_rules`), and metadata JSON beyond the vectors
(`p:canonical_json`): both entry points, every refusal, byte-order marks and invalid UTF-8,
nesting 1 to 34 deep through values and texts, and an astral character whose low surrogate has
bit 9 set. For SPEC 3.1 (`splice_test.go`): every object of every accepted certificate is needed
(each one removed, or one of its bytes flipped, is refused), duplicated objects are harmless, a
piece bound moved by one, an output length off by one and a literal appended after the last piece
are refused (`p:certificates`); the same leaves grouped by fours regardless of the flags, and empty
outputs with another top or a non-empty piece, are refused (`p:certificate_forged`); the binary
decoders refuse every truncation, a trailing byte, any other magic, version, kind or profile,
oversized objects (and accept the largest sizes), bad varints and counts, exactly the literal codes
outside each family, and unknown piece tags, and the encoders refuse what the verifier refuses
(wrong ids, lowercase or misspelled letters, gsq 2, a piece naming a missing input, an empty node
or leaf, an object one byte longer than the largest valid one, which the verifiers refuse too),
while a certificate without a `"pieces"` field goes through the binary form (`p:binary`);
the JSON readers refuse nulls, mistyped fields, integers of 21 digits, letters with whitespace,
lowercase, non-ASCII bytes or `U` in DNA, and, anywhere in the text, repeated keys, fractions,
exponents, `NaN`, a byte-order mark, invalid UTF-8 and a second value, and accept what the
reference accepts (`p:certificate_json`); receipts: APPLY by recomputation, a split slice range,
letters standing for part of a slice (a valid certificate, the receipt id right), delta records
that do not rebuild `params` (receipt id recomputed), empty, missing or reordered records, receipts
naming inputs the certificate lacks, an input certificate keyed by malformed hex, one that does not
verify, `input_certificates` null, and a certificate input the derivation does not use are
refused; a literal split in two with empty pieces around it, an input certificate keyed in
uppercase without `0x`, and no input certificates (the inserted sequence then assumed canonical)
are accepted; the symbol bound covers the recomputed proofs together, and an input named twice is
assumed once; an input of length 0 whose top is not the empty leaf is refused, in a certificate
and in a recompute bundle, while the empty sequence itself is refused as an unused input and
accepted, and assumed canonical, as a named one (`p:receipts`); the work bounds (`p:certificate_work`): the canonical homopolymer of
512 leaves sliced after its first leaf takes the reference's 528 steps without decoding a symbol
and is refused with 256, and the 2^60 certificate above is refused by the default bound. For SPEC
3.2 (`compact_test.go`): 95 compact byte strings written by hand, each decoding to the objects it
derives or refused at the reference's check (each rule at its boundary: 64 and 65 children, levels
0 and 255, `Lmax` and `Lmax + 1` codes in each family, letters chunks of each size and family,
missing, derived and undecodable bases and sources, empty letters, the order of the checks,
varints), and every truncation, trailing byte, other kind byte and unknown profile of each
`binary.compact` string (`p:compact`); the decoding bound: 300 derived copies of one packed letters
piece of 16,384 codes (2.8 kB decoding to 1.2 MB) refused under 1,000,000 bytes and accepted
without a bound, every certificate accepted under exactly its decoded size and refused under one
byte less, letters counted before the bytes after them are read, objects in list order once built,
proofs and plain certificates taking no bound, and 20,000 ranges of 64 children refused before any
is copied (time and allocation checked) (`p:compact_bound`); 3,000 random corruptions of those
strings, each refused with `ErrBinary`, also under a bound, or decoding the same under a bound of
exactly its size (and refused under one byte less) to a certificate the verifier judges without a
panic, with the same verdict through its JSON form (`p:compact_mutations`;
`GSQ_COMPACT_MUTATIONS` sets the number); and the fuzz target `FuzzDecodeBinary`, which checks the
same on any input and is seeded with every binary vector (`go test -run '^$' -fuzz
FuzzDecodeBinary`). In `maps_test.go`: the coordinate maps of every accepted certificate tile its output, every image
holds the symbols of its source, and `Lift` and `Origin` agree with a brute-force reading of their
definitions on those maps and on 200 random piece tables (`p:coordinate_maps`); and histories
(`p:histories`): the vector branch changed by a forger who re-hashes every commit is refused at the
rule at stake (another member or base in an edit script, or none: the receipt then certifies a
script the commit does not record; another delta, or one of 31 bytes), and other changes at their
own checks (the merge's certificate given to an entry that records its script, a receipt on the
merge, an inserted sequence's certificate removed from its receipt, input certificates that are not
an object, a member entry without its member proof, a misstated or malformed `root_sequence` or
`head`, an author of 21 bytes, a commit time of 2^64 or `true`, the bundle's member, a member proof
of another index or from another assembly, nine parents, a fraction in metadata, no metadata),
while what the reference accepts is accepted (an unread certificate, unknown fields, input
certificates `false`, a time as digits, no head or root, a receipt's input certificates on its
entry); a change certified by letters alone, a certificate of another output, and a certificate
whose previous sequence is its second input, are refused; histories of a sequence tree and of a
view tree made by hand verify,
with an inserted sequence that has no certificate, or one that is not letters alone, refused;
images composed through a duplication and a swap come out in output order; a change with both a
certificate and a certified receipt is refused; an entry's input certificate keyed by its id in
uppercase without `0x` counts, and keys of 31 bytes or not hex are refused; and `"gsq": true`, a
member proof whose page lacks its `0x`, and one whose `rkind` is `true` are refused.

**Mutation check** (`testdata/mutants.py`): 200 deliberate faults, each compiled, vetted and
tested. With the port's own tests all 200 are caught, the 31 on the compact decoder of SPEC 3.2
included. The four official vector files alone caught 116 of the first 165 (`--official`, before
four faults on object sizes and the entry prefix of nested history errors, and the compact ones,
were added), and catch 15 of the 31 compact ones. The 16 compact faults they miss: the bound on
what is built (its five counts and `DecodeBinaryMax` passing it on: the files carry no bound) and
counting a derivation's children before copying them; the order of the checks (trailing bytes
before references, nodes before leaves) and the early refusals of letters running past the end and
of chunks longer than any leaf (each changes only a refusal's text); an object written as is over
the size limit, a segment of kind 2, a source leaf of another family, a derived leaf of exactly
`Lmax + 1` codes (the vectors' has 17,000), and objects that alias the input. The 49 of the first
165 they missed:

* `CheckTree` on a top with one child and on a grouping that ignores the flags: the files give
  no non-canonical tree to check (tree checking is not a conformance requirement); the
  non-ASCII-key check, which the parser and the writer each make (either alone suffices for the
  vectors), counted twice, and the unpaired-high-surrogate check, which another check also makes;
  the depth limit for values built in Go, which texts cannot reach (the parser refuses first), and
  the caller's bound in `VerifyRangeMax`, which the files cannot set (7);
* binary forms: varint minimality (`binary.reject`'s non-minimal varint is also truncated, so a
  decoder that skips the rule refuses it anyway), a tenth varint byte above 2^64, the count check
  with bytes to spare, an unknown profile byte, the proof encoder's gsq check, and the encoders'
  refusal of empty objects (6);
* certificates and proofs: the grouping rule at an output node's position, pieces left over past
  the output, a piece past its input's end, an empty output whose top is not the empty leaf, an
  input id that does not hash from its header, and an empty node in a range proof (without the
  check the walk would index an empty object) (6);
* receipts: joining adjacent literals (no accepted receipt splits one), a recomputed output id that
  differs, APPLY by recomputation, the one budget of the recompute form, and an input named twice
  assumed once (5);
* coordinate maps: literal segments under `Lift`, the input position of literal parts under
  `Origin`, and empty range pieces in the map (3);
* histories: the plain-certificate path (a certificate of another output, an inserted sequence
  without a certificate or not built from letters alone, a previous sequence that is not the first
  input, input certificates that are not an object or whose keys are not 32-byte ids), the
  recorded delta compared with the receipt's params, the member's name, a member proof of another
  tree, a member entry without its proof, the view id, input certificates kept on the entry (3.1.0
  bundles), and the order of composed images (13);
* JSON text and numbers: repeated keys, fractions, a byte-order mark, trailing data, integers as
  digit strings and their 20-digit limit (6; the vectors are JSON values, so the text rules cannot
  appear in them);
* records: distinct assembly names, record kind 0, and hex without `0x` in record proofs (3).

**Cross-check with the Python reference**: `python3 testdata/crosscheck.py` builds `gsq-id` and
writes FASTA files made of the vector sequences plus record-handling cases (soft-masked runs, IUPAC
codes and gaps, an empty name, CRLF line ends, blank lines, a 70 kb single line, an empty record,
`U` in a DNA record, no final newline, gzip). `gsq-id -json -assembly` agrees with
`Repo.add_fasta` on every field of every record and on the assembly ids, for the DNA, RNA, PROTEIN
and TEXT profiles, and a file with an invalid and a duplicate name has its assembly rejected by
both. Range proofs agree in both directions, the files of `gsq prove -o` and `gsq-id -prove -o`
are byte-identical, both verifiers reach the same verdict on 20 tampered proofs, both refuse the
range proofs of `proof_reject`, and both apply a bound on `end - start` the same way
(`verify(proof, max_range)` and `gsq-id -max-range`). For SPEC 3.1, `gsq-id -verify` and
`gl1seq.certify` agree on every certificate and receipt of `splice_vectors.json`, as JSON and in the
binary encodings written by `gl1seq.binary`, plain and compact (3.2): the same verdicts, and for
every accepted one the same summary, field for field (`symbols_compared`, `matched_subtrees`,
`expanded_output`, `expanded_input` and `steps`, and a receipt's `assumes_canonical` and
`certified_inputs`); with `-max-symbols` and `-max-steps` at, and one below, what each certificate
needs; with each object of each certificate removed; on 240 random bit flips of the binary proofs
and certificates and 240 of the compact ones; on `binary.reject`, and on `binary.compact_reject`
with the reference's texts; with `-max-symbols` as the bound on what a compact certificate decodes
to (1,000,000, and one below, at and far above the 1.2 MB of 300 derived leaves, as `gsq verify
--max-symbols`); and
on JSON texts with a repeated key, a fraction, an exponent, a byte-order mark,
invalid UTF-8, `NaN`, `-0`, and integers as 20 and 21 digits (`gl1seq.certify.loads`). `-lift`,
`-input`, `-loose` and `-origin` give the `lifted` and `origin` of `gl1seq.api.verify_certificate`
for every query of `maps`, for random intervals through every accepted certificate and for every
receipt (none for a receipt certified by recomputation), and `-verify` on history bundles gives
what `verify_history` and `lift_history` give, with and without `-trusted-root`, and refuses the
twelve rejected bundles at the reference's check. 1,485/1,485 comparisons agree (525 for proofs,
851 for certificates, receipts, binary forms and JSON texts, 58 for maps and histories, the rest
for ids).

## What is not covered

* The incremental editor (`tree.edit_many`, `records.edit_rtree`) and the splice engine
  (`gl1seq.splice`): edits and piece tables are applied by rebuilding, which gives the same
  canonical trees (SPEC §8.4 is informative).
* Making certificates, certified receipts and history bundles (`certify`, `certify_receipt`,
  `certify_recompute`, `history_bundle`): the port verifies them, maps coordinates through them and
  converts certificates and range proofs between JSON and binary (it reads the compact kind 0x03
  and writes kind 0x02), but does not produce them.
* The GA4GH sequence-collection digests of SPEC 3.2 (§11, informative).
* The base-level diff (`delta.diff_codes`, `diff_trees`), blame, search and export.
* The repository (`repo.py`: SQLite store, refs and compare-and-swap, logs, merge bases), the
  JSON service, MCP server and the `gsq` CLI, apart from the commit-id and metadata-JSON rules.
* On-chain parts: chain plans, uploads, disputes (`dispute.py`), `D(n)`, the contracts' own checks.
* `RunOp` takes decoded inputs; resolving a sequence id to its codes is up to the caller.

## Remaining ambiguities

SPEC, the reference and the vectors agree on every rule the vectors exercise; SPEC §10.1 now
settles what earlier versions left open about metadata text (encoding, byte-order mark, repeated
keys, how numbers are written, nesting), and the contract's `_descend` now checks `m <= G_MAX` and
non-empty children. What is left:

* **The empty page.** SPEC §7 allows a page of 0 records only as the whole tree of an empty list;
  `DecodePage`, like the reference's `decode_page`, accepts it on its own, and the restriction
  holds where trees are read (no record index exists in an empty tree).
* **Absence in an empty sorted tree.** SPEC §7 proves absence by the adjacent records that bracket
  a key (or the first or last record). An empty MAP, SET or DELTA tree has none: `lookup` returns
  no brackets, and `verify_lookup`, `VerifyLookup` and `proof_reject` ("no brackets at all") refuse
  that, so absence from an empty tree rests on its id (count 0) alone, which SPEC does not say.
* **Vector gaps** (see the mutation check): `proof_reject` has no range or record proof with a node
  at the wrong level, no leaf of another family, and no path proof that differs only in its id.

SPEC 3.1 (§6.1, §9.1, §10.4), the reference and `splice_vectors.json` agree on every case. The
review of 24 October settled what this port had reported earlier: encoders now refuse every form the
verifier refuses (ids, letters and their spelling, gsq), the count rule of the binary decoder is
written down (at least 2 bytes per piece or object entry), the recompute form excludes APPLY, an
empty output's pieces "contribute no symbols", the work of the walk has a step bound with exact
counts, integers and hex strings have one strict reading, JSON text is read under the §10.1 rules
everywhere, a change certified by letters alone is refused, a history's `head` and `root_sequence`
are checked, and a change that carries both a certificate and a certified receipt is refused (the
reference used to verify one and lift through the other: a receipt whose unverified certificate
moved the merge's first piece by 7 made `lift_history` report `[[3, 13]], [[93, 193]]` for
`[[10, 20], [100, 200]]`, where the verified certificate gives `[[10, 20]], [[100, 200]]`). The
last three points this port raised are settled too: the only canonical id of length 0 has the empty
leaf as its top, so a range proof or certificate input of length 0 with another top is refused (a
REVCOMP receipt over `K(0x02 | p | 0x03 | 0 | t)` with an arbitrary `t` used to verify); no object
may be empty (an empty-range proof carrying two empty node strings verified as JSON while its
binary form, ending `02 00 00 00`, could not be decoded); and the symbol bound of the recompute
form is one budget for all its proofs (it was applied to each). Nothing found by this port is left
open.

SPEC 3.2 (§6.1, compact certificates): the reference, `splice_vectors.json` and this port agree on
every case, refusal texts included, for the 95 byte strings of `p:compact` and for about 405,000
decodings by both (the vectors, random certificates of the reference's `test_compact` world, and
corruptions of them; about 217,000 of the decodings under a bound around the decoded size). The
port raised that, before the reference bounded decoding, a valid compact certificate of 176 kB
(20,000 derived copies of one text leaf, 8 bytes each) decoded to 328 MB of leaves and cost the
reference 6.5 s and 974 MB (this port 2.2 s and 453 MB) before the walk, which needs 2 steps, could
apply its bounds; decoders now take a bound (`max_bytes`, `DecodeBinaryMax`) and `gsq verify` and
`gsq-id` pass their symbol budget. One point remains for the specification: §6.1 does not say that a
derivation's base must decode as a node, or its source leaf as a canonical leaf of the profile's
family, which the reference requires (`base node: ...`, `source leaf: ...`, `source leaf of
another family`) and no vector exercises; and the vectors carry no case of the bound.

## Performance

One core of an Intel Xeon at 2.8 GHz (a shared two-core machine, so expect some spread):
building the tree of the 150,000-symbol vector sequence takes 1.1 to 1.4 ms; 16 million random
nucleotides build at about 130 M symbols/s; Keccak-256 runs at 140 to 160 MB/s; verifying a
1,000-symbol range proof of the 150k sequence takes about 31 µs. Verifying a splice certificate
takes 0.4 ms for one substitution in the 6-Mb vector input of depth 3 and 0.75 ms for three edits
in the 2.3-Mb input (the reference takes 1 and 5 ms), and decoding the 18-kB binary text
certificate 32 µs; these three were measured with the machine under load (the range proof then
took 84 µs). The default step bound refuses the 2^60-symbol forged certificate of
`p:certificate_work` after 4,000,000 steps in about 0.2 s. The whole test suite runs in about 3 s,
most of it building the splice file's recipe inputs (9 million symbols), the canonical trees of its
20 piece tables (39 million) and the 8-million-symbol homopolymer of the work-bound test from
scratch.
