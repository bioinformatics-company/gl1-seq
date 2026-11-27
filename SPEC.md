# gl1-seq v3 specification (GSQ)

*© 2026 Bioinformatics LLC and Decentralized Science Labs LLC. This specification is licensed under the Creative Commons Attribution 4.0 International licence (CC BY 4.0, `LICENSES/CC-BY-4.0.txt`): anyone may copy, adapt and implement it, with credit. Implementations are covered by the patent pledge in `PATENTS.md`; the name gl1-seq by `TRADEMARKS.md`.*

Status: draft standard, version 3.3 (3.2 plus certified reuse of results, §15: record forms, five reuse semantics, declared aligner and caller semantics, applying a certificate and chain files bound to their certificate; sequence-collection digests now follow GA4GH seqcol 1.0.0, §11. 3.2 added the compact binary form of splice certificates, §6.1, and sequence-collection digests; 3.1 added binary encodings, splice certificates, certified receipts, coordinate maps and verifiable histories to 3.0; every 3.0 id, object and proof is unchanged). The key words MUST, MUST NOT, SHOULD and MAY are to be
read as in RFC 2119. Sections marked *informative* are guidance; everything else is normative.

A conforming implementation MUST reproduce every value in the four vector files of
`tests/vectors/` (core, layer, extra and splice) and refuse every case they mark as rejected (§13). The
Python package `gl1seq` and the Vyper contracts in `contracts/` are the reference
implementations; they agree byte for byte, and so do the Go, C++ and JavaScript ports.

---

## 1. Notation

* `K(x)` is Keccak-256 (the EVM `KECCAK256` opcode; not NIST SHA3-256).
* Integers are unsigned and big-endian unless marked: `u8`, `u16`, `u32`, `u40`, `u64`.
* `|` is concatenation; `x[a:b]` is the half-open byte or symbol range.
* `uvarint(x)` is unsigned LEB128 with the minimal number of bytes (at most 10, value < 2^64).
  A decoder MUST reject a final byte of `0x00` after a continuation byte.
* `zvarint(s)` is `uvarint(zigzag(s))`, `zigzag(s) = 2s` for `s >= 0` and `-2s - 1` for `s < 0`.
* `mix64` is the SplitMix64 finalizer on 64-bit words:
  ```
  z = z XOR (z >> 30);  z = z * 0xBF58476D1CE4E5B9 mod 2^64
  z = z XOR (z >> 27);  z = z * 0x94D049BB133111EB mod 2^64
  return z XOR (z >> 31)
  ```
* `seed(label) = u64 of K("gl1seq/v3/" | label)[0:8]` (ASCII label).
* `be64(h)` is the first 8 bytes of a hash read as a `u64`.

### 1.1 Domain tags

Every hashed preimage starts with a domain tag, so no two kinds of object can share a preimage.

| Tag | Preimage | Used for |
|---|---|---|
| `0x00` | `0x00 | leaf` or `0x00 | page` | sequence leaves and record pages |
| `0x01` | the node bytes themselves (they begin with `0x01`) | internal nodes |
| `0x02` | sequence id header | sequence ids |
| `0x03` | record-tree id header | record-tree ids |
| `0x04` | view header | sequence + annotation layers |
| `0x05` | receipt header | derivation receipts |
| `0x06` | commit header | commits |
| `0x07` | `0x07 | record` | page boundary flags only |
| `0x08` | `0x08 | canonical JSON` | metadata digests |
| `0x09` | reserved | external alias claims |

Leaves and pages share tag `0x00` and are told apart by their own first byte, which is the
second byte of the preimage: a leaf begins with its codec tag (`0x01`-`0x04`), a page with
`0x10`. So the preimage of a page hash is `0x00 | 0x10 | count | ...`, and no leaf can equal a
page. Where a tree expects a leaf (a sequence) or a page (a record tree) is fixed by the id's
own tag (`0x02` or `0x03`).

`SPEC_VERSION = 3` appears inside sequence and record-tree ids.

---

## 2. Profiles, codes and normalization

A sequence is a pair *(profile, codes)*: a profile id and a string of small integer codes.

| Profile | id | Family | Codes | Letters (code 0 first) |
|---|---|---|---|---|
| DNA | 1 | nuc | 0..15, IUPAC bit mask A=1 C=2 G=4 T=8, gap = 0 | `-ACMGRSVTWYHKDBN` |
| RNA | 2 | nuc | as DNA; code 8 renders as `U` | `-ACMGRSVUWYHKDBN` |
| PROTEIN | 3 | aa | 0..27 | `-ACDEFGHIKLMNPQRSTVWYBZJUOX*` |
| TEXT | 4 | byte | 0x21..0x7E, the byte itself | the byte itself |

The nucleotide table equals NCBI4na (and BAM's table with `=` read as `-`). Profiles of one
family share every encoding; a DNA and an RNA sequence with the same codes have the same tree
(only their ids differ).

**Normalization** of input bytes, in this order:

1. Remove the four whitespace bytes `0x20 0x09 0x0A 0x0D` wherever they occur.
2. For nuc and aa profiles, record every maximal run of bytes `a`-`z` as a soft-mask run
   `(start, length)` and fold `a`-`z` to `A`-`Z`. TEXT is case-sensitive and has no mask.
3. Map every byte through the profile table (`U` and `T` both map to code 8). Any byte without
   a code MUST be rejected. No other byte, Unicode character or locale rule is ever applied.

The soft mask is an annotation layer (§8), never part of sequence identity.

---

## 3. Leaves

A leaf holds one segment of codes. Exactly one encoding exists for every segment; a decoder
MUST reject every other byte string (wrong form, non-zero padding, malformed runs, codes out
of range, trailing bytes, and a length L above the family's Lmax of §4, which no tree can hold).

| Tag | Name | Layout | Family |
|---|---|---|---|
| `0x01` | N2R | `0x01 | L:u32 | R:u16 | track | R x (off:u16 | len:u16 | code:u8)` | nuc |
| `0x02` | N4 | `0x02 | L:u32 | ceil(L/2) bytes of 4-bit codes, high nibble first` | nuc |
| `0x03` | P5 | `0x03 | L:u32 | ceil(5L/8) bytes of 5-bit codes, MSB first` | aa |
| `0x04` | B8 | `0x04 | L:u32 | L bytes, each 0x21..0x7E` | byte |

**N2R.** `track` is `ceil(L/4)` bytes of 2-bit values, first symbol in the high bits, with
A=00 C=01 G=10 T=11. Every non-A/C/G/T position holds `00` in the track and lies in exactly one
run. Runs list the *maximal* stretches of one non-A/C/G/T code, sorted by `off`, disjoint; two
runs that touch MUST carry different codes; `len >= 1`; `code` is a non-ACGT nuc code.

**Canonical form.** A nuc segment of length L with R runs MUST be encoded as N2R iff
`7 + ceil(L/4) + 5R <= 5 + ceil(L/2)`, else as N4. All padding bits are zero.

**Leaf hash** = `K(0x00 | leaf)`.

---

## 4. Segmentation (content-defined leaves)

| Family | bits b | k | Lmin | Lmax | tau | sigma |
|---|---|---|---|---|---|---|
| nuc | 4 | 16 | 1024 | 16384 | floor(2^64 / 3072) | seed("anchor/nuc") |
| aa | 5 | 12 | 2048 | 8192 | 2^53 | seed("anchor/aa") |
| byte | 8 | 8 | 1024 | 16384 | floor(2^64 / 3072) | seed("anchor/byte") |

**k-mer** ending at position p (p >= k-1): `kmer(p) = sum_{i<k} code[p-k+1+i] << (b(k-1-i))`,
a `b*k`-bit integer (64 bits for nuc and byte, 60 bits for aa).

**Anchor**: position p is an anchor iff `mix64(kmer(p) XOR sigma) < tau`.

**Cut rule** (greedy, from s = 0): the segment starting at s ends after the first anchor p with
`p >= s + Lmin - 1`, or at `s + Lmax`, or at n, whichever comes first. The next segment starts
there. Every segment of a non-empty sequence has at least one symbol; an empty sequence has one
empty leaf, which is its whole tree.

**Local validity.** Because `Lmin >= k`, every anchor that can end a segment is computed from
symbols inside that segment. A leaf of length L is *valid as last* iff `L <= Lmax` and no
anchor lies at a relative position in `[Lmin-1, L-2]`. It is *valid as non-last* iff it is valid
as last and either `L = Lmax` or (`L >= Lmin` and relative position `L-1` is an anchor). The empty
leaf (`L = 0`) is valid as last, as the vectors record, but it may stand only as the lone top of
an empty sequence (`n = 0`), never as a child: every child of a node has `L >= 1`. (Without
this rule, the canonical leaves followed by an empty leaf would pass every local check and give
a second tree, and id, for the same sequence; an independent review found exactly that.)
Conversely, the only canonical id of length 0 is the one whose top is the empty leaf of the
profile's family: a verifier that meets `n = 0` (a range proof, an input or output of a
certificate) MUST refuse any other top, which no walk would otherwise read.

---

## 5. Internal nodes and sequence ids

```
node = 0x01 | level:u8 | m:u8 | m x (len:u64 | child_hash:32)      node hash = K(node)
```
`1 <= m <= 64`, `level >= 1`; `len >= 1` is the number of symbols (or records, §7) under the
child: no child is empty.
Level 0 holds the leaves; a level-j node's children are level j-1 items.

**Grouping rule**, the same at every level: `G_MIN = 4`, `G_MAX = 64`,
`flag(h) = mix64(be64(h) XOR seed("group")) < 2^60` (probability 1/16). From the first item,
a group ends after the first item j with index (within the group) `>= G_MIN - 1` whose hash is
flagged, or after `G_MAX` items, or at the end of the level. Levels are built until one item
remains; that item is the **top**. A node is *valid as last* iff `m <= G_MAX` and no child at
index `G_MIN-1 <= j < m-1` is flagged; *valid as non-last* iff also `m = G_MAX` or
(`m >= G_MIN` and the last child is flagged). A top node has `m >= 2`.

```
sequence id = K(0x02 | profile:u8 | 0x03 | n:u64 | top:32)
```

---

## 6. Range proofs

A range proof for `[start, end)` carries the header and the node and leaf preimages on the
paths from the top to every leaf overlapping the range, each object once:

```json
{"gsq": 3, "kind": "range", "id": "0x..", "profile": 1, "n": 46709983, "top": "0x..",
 "start": 1000, "end": 1100, "nodes": ["0x01.."], "leaves": ["0x01.."]}
```

**Verification**: check `id = K(0x02 | profile | 0x03 | n | top)`; walk from `top` with
span `n`: an item is a node iff its hash is `K(x)` of a supplied `x` starting `0x01` and the
expected level is not 0, and an item at an expected level above 0 MUST be a node (only the top,
whose level is not yet known, may be a leaf); a node's level MUST equal its parent's level - 1,
and its children's lengths MUST add up to its span; a leaf's hash is `K(0x00 | leaf)`, its family MUST match the
profile and its length the span. Concatenate the codes overlapping the range; the result MUST
have `end - start` codes. If `n = 0` the top MUST be the empty leaf of the profile's family (§4).
Integers are JSON integers or strings of at most 20 decimal digits below 2^64, hex strings an
optional `0x` and an even number of hex digits, and no supplied object is empty or longer than
the largest valid node (2,563 bytes) or leaf (16,389 bytes): no valid object is, and the binary
form of §6.1 could not carry one. A *path proof* (EVM form) is the ordered list of nodes from the top
and the one leaf holding a position (`GsqCodec.verify_symbol`, `gl1seq.proof.verify_path`):
each node MUST hash to the expected item, be well formed (1 to G_MAX children, none empty),
have the level equal to its height in the path, and children whose lengths add up to its span;
the leaf MUST hash to the last item and have its length. Every check above is a MUST; a verifier
MAY also decode the leaf strictly and check its family (the contract does not, to save gas).

**Bounding the work.** Objects are deduplicated, so a small proof can stand for a long range: a
run of one repeated leaf, or a forged id over a tree that repeats one subtree, can claim up to
2^64 symbols with ten objects. Verification work and output grow with `end - start`, so a
verifier MUST NOT allocate for the claimed range before checking objects, and SHOULD take a
bound on `end - start` from its caller and refuse longer claims. The vectors list proofs every
verifier must refuse under `proof_reject` (range, path, record and lookup proofs).

### 6.1 Binary encodings

The JSON forms carry objects as hexadecimal strings, about twice their size. The binary forms
carry the same content with only lengths around the objects; ids are recomputed from the header by
the verifier, never transmitted:

```
envelope   = "GSQ" | 0x03 | kind:u8 | body                 (nothing may follow the body)
kind 0x01  range proof:  profile:u8 | n:u64 | top:32 | start:u64 | end:u64 | objects
kind 0x02  splice certificate (§9.1):
           profile:u8 | uvarint(#inputs) | #inputs x (n:u64 | top:32)
           | uvarint(#pieces) | pieces | n:u64 | top:32 | objects
piece      = 0x00 | uvarint(input index) | uvarint(start) | uvarint(end)
           | 0x01 | uvarint(len) | len codes, one byte each (codes of the profile's family)
objects    = uvarint(#nodes) | #nodes x (uvarint(len) | node) | uvarint(#leaves) | #leaves x (uvarint(len) | leaf)
```

A decoder MUST refuse a wrong magic, version or kind, an unknown profile byte, an unknown piece
tag, a non-minimal or overlong varint, a count or length that runs past the end (counting at least
40 bytes per input and 2 bytes per piece or object entry, since no valid object is empty), an
object longer than 2,563 bytes (nodes) or 16,389 bytes (leaves), a literal code outside the family,
and trailing bytes. (An empty object entry decodes in kinds 0x01 and 0x02 and is refused by the
verifier; kind 0x03 refuses it while decoding. Either way the document is refused.) An encoder MUST write the objects in the order of the JSON form, so that
encoding is a function of the JSON form (vectors: `binary`), and MUST refuse every JSON form a
verifier would refuse at parsing (§9.1: letters it would not accept, integers that are not JSON
integers or decimal strings below 2^64, malformed hex, a top that is not 32 bytes, an `id` that does
not hash from its header, a `gsq` other than 3, an empty or oversized object) rather than normalize it: the binary form drops the
ids, which the decoder recomputes, so an encoder that coerced or skipped a field would turn a
refused document into an accepted one.

**Compact splice certificates (3.2).** Kind 0x03 encodes the same JSON certificate as kind 0x02,
usually in fewer bytes (with nothing to derive it is one byte longer per object): literal letters are
packed by the leaf codec, and an object of the output side that the certificate's own input objects
and letters determine is written as a derivation instead of bytes.

```
kind 0x03  compact splice certificate:
           profile:u8 | uvarint(#inputs) | #inputs x (n:u64 | top:32)
           | uvarint(#pieces) | cpieces | n:u64 | top:32 | cobjects
cpiece     = 0x00 | uvarint(input index) | uvarint(start) | uvarint(end)
           | 0x01 | uvarint(len) | len codes, one byte each (as in kind 0x02)
           | 0x02 | uvarint(len) | ceil(len / Lmax) x (uvarint(b) | b bytes)
cobjects   = uvarint(#nodes) | #nodes x cnode | uvarint(#leaves) | #leaves x cleaf
cnode      = 0x00 | uvarint(len) | node                           a node as is
           | 0x01 | uvarint(base) | level:u8 | uvarint(#ops) | ops
op         = 0x00 | uvarint(i) | uvarint(j)                       children [i, j) of node `base`
           | 0x01 | hash:32 | uvarint(len)                        one more child
cleaf      = 0x00 | uvarint(len) | leaf                           a leaf as is
           | 0x01 | uvarint(#segs) | segs
seg        = 0x00 | uvarint(leaf) | uvarint(a) | uvarint(b)       codes [a, b) of leaf entry `leaf`
           | 0x01 | uvarint(piece) | uvarint(a) | uvarint(b)      codes [a, b) of a letters piece
```

In a tag-0x02 piece, chunk `j` MUST be the canonical leaf encoding (§3) of codes
`[j Lmax, min((j + 1) Lmax, len))`, in the profile's family, where `Lmax` is the family's (§4). A
derived node is `encode_node(level, children)`, where the children are the ops' children in order,
and MUST have 1 to 64 children and a level of at least 1; a derived leaf is the canonical leaf of
the concatenated codes and MUST hold 1 to `Lmax` codes. `base` and `leaf` MUST index entries of the
same list that are written as is (tag 0x00), never derivations; `piece` MUST index a letters piece;
every range MUST satisfy `a < b` (or `i < j`) and lie inside its source; a new child's length MUST
be at least 1; a `base` MUST decode as a node (§5) and a `leaf` entry MUST decode strictly as a
leaf of the profile's family (§3). A count runs past the end, as above, at fewer than 2 remaining
bytes per piece or object entry, 3 per op and 4 per segment. Decoding yields the JSON certificate with every object's
bytes in its list position; verification is that of §9.1, unchanged (THEORY Proposition 6.4): the
compact form saves bytes and never checks anything. Encoding is not unique (a node can be derived
from several bases); the reference encoder, which derives each output leaf from the input leaves
and letters under its position and each output node from the input node sharing most of its
children, is deterministic, and decoders MUST accept any valid derivation (vectors:
`binary.compact`, `binary.compact_reject`). An encoder MUST write a derivation only when the rules
above rebuild exactly the object's bytes from it, so that decoding its output gives the certificate
back; positions computed from lengths that nodes claim are not to be trusted for this (a malformed
certificate may misstate them, and is then written with its objects as they are). An encoder
accepts exactly the certificates kind 0x02 accepts. A derivation of a few bytes can stand for a
16-kB leaf, and decoding precedes the walk, so a decoder takes from its caller a bound on the bytes
of objects and letters it builds and refuses a certificate that would exceed it; like the work
bounds of §9.1 this limits resources, not validity (the reference service uses its symbol budget,
50,000,000). The bound counts the codes of each letters piece as it is read, then the bytes of
each node and each leaf, written as is or derived, in list order, and a decoder refuses as soon as
the running total exceeds it (so implementations that check in this order report the same refusal
when several apply). Decoders SHOULD count a derived node's children and a derived leaf's codes
before copying them. Kind 0x02 remains valid; implementations SHOULD write kind 0x03.

---

## 7. Record trees

Collections, annotation layers and edit scripts are ordered lists of records (byte strings of at
most 4096 bytes) under the same internal nodes, with *pages* as leaves.

```
page = 0x10 | count:u16 | count x (len:u16 | record)       page hash = K(0x00 | page)
rtree id = K(0x03 | kind:u8 | 0x03 | count:u64 | top:32)
```

**Page cut rule**: `R_MIN = 4`, `R_MAX = 64`, `B_CAP = 8192`,
`rflag(r) = mix64(be64(K(0x07 | r)) XOR seed("page")) < 2^60`. Within a page, a cut follows
record j (0-based) iff `(j >= R_MIN - 1 and rflag(r_j))` or `j + 1 = R_MAX` or the sum of record
lengths up to j is `>= B_CAP`. Validity as last / non-last mirrors §4. A page holds 1 to R_MAX
records, each at most 4,096 bytes; the one exception is the empty page of an empty list, which is
its whole tree. A reader rejects any other page (vectors: `page_reject`).

**Kinds and record formats**

| Kind | id | Record | Order |
|---|---|---|---|
| ASSEMBLY | 1 | `name_len:u8 | name (1..255 bytes 0x21..0x7E) | seq id:32 | n:u64 [| mask rtree id:32]` | as given |
| MAP | 2 | `key (1..32 bytes 0x21..0x7E, right-padded with 0x00 to 32) | value` | sorted |
| SET | 3 | `id:32` | sorted |
| MASK | 4 | the soft-masked runs inside leaf j (leaf length L): either a run list `(offset:u16 | length:u16)*`, ascending, disjoint, non-adjacent, `length >= 1`, `offset + length <= L`; or a bitmap `0xFF | ceil(L/8) bytes`, bit i (most significant first) set when symbol i is masked, padding bits zero. The bitmap is used exactly when `1 + ceil(L/8) < 4 x runs` | leaf-aligned |
| DELTA | 5 | §8.1 | sorted |
| LIST | 6 | any | as given |

The **sort key** of a record is its first 32 bytes, right-padded with zeros, compared as an
unsigned big-endian integer. Sorted kinds MUST be strictly ascending. The member names of an
ASSEMBLY MUST be distinct: a writer MUST refuse to build an assembly that repeats a name, and a
reader that resolves a member by name MUST refuse such an assembly rather than pick one record.
Uniqueness is a property of the whole list, which the contracts do not check, and a record proof
shows one member, not the absence of another of the same name: a client that does not trust the
writer of an assembly reads its records once and checks the names (THEORY §11). The contracts enforce the
structure of every record tree and the order of sorted kinds, not the record format of each kind;
a reader that relies on a kind's format checks the records it reads (records are bounded and
self-delimiting, so this is a local check). Inclusion proofs give
the node path and the page of a record index; absence of a key in a sorted kind is proven by
the two adjacent records that bracket it (or the first or last record).

A **leaf-aligned** layer annotates one sequence: it has exactly one record per leaf of that
sequence, record j describes leaf j, and positions inside a record are offsets from the start of
leaf j. Since leaf boundaries are a function of the sequence (§4), the layer of a given
annotation is unique. Because an edit re-segments only the leaves near it, it rewrites only
their records: no coordinate elsewhere moves, even after an insertion or deletion.

---

## 8. Deltas, views and annotation layers

An **edit** replaces `base[pos : pos + del]` with the codes `ins`. A **canonical edit script** is
sorted by `pos`, has no no-op edits, and no two edits overlap or touch (`pos_{k+1} > pos_k + del_k`;
touching edits are merged into one). `apply(base, E)` concatenates the untouched base ranges and
the insertions in order.

### 8.1 Delta records

```
record = pos:u40 | uvarint(del) | zvarint(shift_before) | tag:u8 | payload
  tag 0..127   that many inserted codes follow, one byte each (0 = pure deletion)
  tag 128      a canonical leaf (§3) of the inserted codes follows; 128 <= |ins| <= 4000
  tag 129      the 32-byte id of a registered sequence follows, inserted whole; |ins| > 4000
```
`shift_before` of record k is the sum over earlier records of `|ins| - del` (0 for record 0),
so every record places itself in result coordinates (`pos + shift_before`) without its
predecessors. The tag is chosen by `|ins|` alone. Raw codes MUST belong to the base's alphabet
(nuc 0-15, aa 0-27, byte 33-126), an inline leaf MUST be canonical and of the base's family, a
by-reference insertion MUST name a registered sequence of the base's family, and the last record
MUST end inside the base (`pos + del <= n`). A delta is the DELTA record tree of the canonical
script's records. Every rule is local to one record or two adjacent records, so a violation is
refuted on chain in one call (`GsqOps.delta_record_bad`).

### 8.2 Variant normalization (*informative*)

Diffs and imported variants are normalized as in VCF practice: the common suffix and prefix of
deleted and inserted codes are trimmed, then a pure insertion or deletion is shifted left while
the shifted form is equivalent, never into the previous edit.

### 8.3 Views and soft masks

```
view id = K(0x04 | seq id:32 | n_layers:u8 | n_layers x (layer_kind:u8 | rtree id:32))
```
A soft mask is a leaf-aligned MASK record tree (§7). A run list starts with a byte below 0x40
(offsets are below 16,384), so the 0xFF bitmap tag cannot be mistaken for one, and the rule for
choosing the form makes every record at most 1 + 2,048 bytes: a leaf of 16,384 alternating masked
and unmasked symbols has 8,192 runs (32,768 bytes as runs) but a 2,049-byte bitmap. Its runs, read back as absolute
`(start, length)` pairs, are joined across leaf boundaries; the layer of a set of runs is
obtained by merging overlapping or adjacent runs and splitting them at leaf boundaries. When a
masked sequence is edited, its runs are lifted through the edit script (§10.3, loose mode) and
merged; only the records of re-segmented leaves change.

A view is well formed when every leaf-aligned layer has exactly one record per leaf of the view's
sequence and every run lies inside its leaf. The contracts store layers as record trees without
interpreting their records, so readers check alignment and record format against the sequence
(a record proof and a path proof per leaf suffice).

### 8.4 Incremental maintenance and splices (*informative*)

Every boundary rule (§4, §5, §7) decides where a segment that starts at position s ends from the
items at and after s only, and a leaf reads no symbol outside itself (`Lmin >= k`). So the canonical
tree of any *piece table* — a concatenation of ranges of stored canonical trees and literal codes,
which covers edit scripts, slices, concatenations, duplications and translocations — can be built
from the seams: run the cut rule from the segment holding each seam until a recomputed boundary
falls on a boundary of the input being read (the result is then *in step* with it), reuse the
input's segments from there to just before the next seam (never the input's rightmost segment of a
level unless the result also ends there), and do the same one level up. The result is by
definition the canonical tree of the concatenation (THEORY Thm 4; checked against full rebuilds in
`tests/test_splice.py`). The reference engine (`gl1seq.splice`) keeps every level as runs of the
inputs' items, so its work is O(Lmax + depth x G_MAX) per seam where anchors have their usual
density, whatever the length; inside an anchor-free stretch the re-cut runs to the stretch's end
(in runs of N the re-cut leaves are identical and mostly already stored: one insertion inside
chr21's 5-Mb leading N run re-cuts 246 leaves and creates 9 new objects). Diffs can descend from
the tops of two trees and expand only subtrees whose hashes differ.

---

## 9. Derivations and receipts

| op | id | params | Semantics |
|---|---|---|---|
| SLICE | 1 | `start:u64 | end:u64` | `x[start:end]`, `0 <= start <= end <= n` |
| CONCAT | 2 | empty | inputs joined; all inputs share one profile |
| REVCOMP | 3 | empty | reverse, each nuc code complemented (bit permutation A<->T, C<->G); DNA or RNA |
| TRANSLATE | 4 | `frame:u8 | table:u8 | to_stop:u8` | codons from `frame` (0..2), NCBI tables 1 and 11; output PROTEIN |
| APPLY | 5 | delta rtree id:32 | `apply(x, records of the delta)` |
| CONVERT | 6 | `to_profile:u8` | DNA <-> RNA, codes unchanged (same top) |

**Translation of an ambiguous codon** is the one residue that all expansions of its IUPAC codes
share, else `X`; a codon with a gap code is `X`. With `to_stop` 1 the output ends before the
first stop codon (and contains no `*`); with `to_stop` 0 stops appear as `*`.

**Well-formed derivations.** `params` has exactly the length the table gives (16, 0, 0, 3, 32 and
1 bytes); CONCAT takes one or more inputs and every other op exactly one; TRANSLATE takes a DNA or
RNA input, `frame <= 2`, `table` 1 or 11 and `to_stop` 0 or 1; CONVERT turns DNA into RNA or RNA into DNA; APPLY
names a DELTA record tree. Anything else has no output and no receipt, so one derivation has one
receipt id (extra parameter bytes would otherwise change `K(params)`). These are the checks of
`GsqOps.output_length_ok`; the vectors list refused cases under `receipts.reject`.

```
receipt id = K(0x05 | op:u8 | n_inputs:u8 | inputs (32 bytes each) | K(params) | output id:32)
```

### 9.1 Splice certificates and certified receipts

A **splice certificate** states that a sequence is a piece table of others and carries what a
verifier needs to check it from the seams alone:

```json
{"gsq": 3, "kind": "splice", "profile": 1,
 "inputs": [{"id": "0x..", "n": 46709983, "top": "0x.."}],
 "pieces": [{"input": 0, "start": 0, "end": 1000}, {"letters": "ACGT"},
            {"input": 0, "start": 1001, "end": 46709983}],
 "output": {"id": "0x..", "n": 46709986, "top": "0x.."},
 "nodes": ["0x01.."], "leaves": ["0x02.."]}
```

`letters` are symbols of the profile (§2), uppercase for nucleotides and proteins, without
whitespace, and spelled as the profile renders their codes (`T` in DNA, `U` in RNA), so that each
literal has one spelling and decoding a certificate's binary form gives back its JSON form. Ids,
where present, MUST equal `K(0x02 | profile | 0x03 | n | top)`; an input or output of length 0
MUST have the empty leaf as its top (§4); no node or leaf preimage is empty or longer than the
largest valid node or leaf (§6.1).

**Verification.** Objects are looked up by hash: a node by `K(node)`, a leaf by `K(0x00 | leaf)`.
Whether an output item is a node or a leaf is decided by its level, never by which preimages
happen to be supplied: the top's level is read from its own preimage, which MUST be supplied (a
node, or a leaf when the output is a single leaf), and every other output item's level is one below
its parent's; an output item at level `l >= 1` that is expanded MUST be supplied as a node
preimage of level `l`, and one at level 0 that is opened as a leaf preimage.
The *input list* is built from the pieces in order: a literal contributes its codes; a range
`[a, b)` of input `T` contributes, left to right, the maximal subtrees of `T` that lie inside
`[a, b)` as items `(hash, length, level, rightmost)` — `rightmost` meaning the item ends at `T`'s
length — and the overlapping part of a leaf that straddles `a` or `b` as codes (decoded strictly;
family and length checked). Every input node expanded to build the list MUST hash to its parent's
child entry, have level one below its parent (the top's level is its own) and children whose
lengths add up to its span. If the output top is a node, it MUST have at least two children and
pass the node checks of step 3 below for `last := true`, and the *output list* starts with its
children; if `n > 0` and the top is not a node, the output list starts with the top itself, as a
leaf item of length `n`; if `n = 0`, the top MUST be the empty leaf and the pieces MUST contribute
no symbols (empty literals and empty ranges are allowed). Every range MUST satisfy
`0 <= start <= end <= n` of its input, empty or not. Integers in the JSON form are JSON integers
(or strings of decimal digits); hex strings are an optional `0x` and an even number of hex digits.
Every output item records its level (a node's children are one level below it, the top's level is
its own) and whether it ends at `n`. Then, while the output list is not empty, with heads `o` and
`i`:

1. if `i` is an item with the hash, length and level of `o`, and `i` is not rightmost unless `o`
   ends at `n`: drop both;
2. else if `i` is an item of higher level than `o` (codes count as level -1): replace `i` by its
   children, checked as above (the last child inherits `rightmost`), or, if it is a leaf, by its
   codes (decoded strictly; family and length checked);
3. else if `o` is a node: replace it by its children after checking that it is well formed, has
   the level its parent implies, children whose lengths add up to its span, and the grouping rule
   of §5 for `last := (o ends at n)`;
4. else if `o` is a leaf: replace it by its codes after checking strict decoding, family, length,
   and the cut rule of §4 for `last := (o ends at n)`;
5. else (both are codes): the common prefix of the two code strings MUST be equal; keep the
   remainders.

The certificate is **valid** iff no check fails and the input list is empty when the output list
is. A verifier MUST accept every valid certificate whose objects suffice for this procedure and
that stays within the work bounds below, and MUST refuse every invalid one. Validity proves that
the output's content is the concatenation and — when the inputs are canonical trees (for example
registered by `GsqStore`) — that the output is the canonical tree of it (THEORY Thm 6). The
certificate `gl1seq.certify` produces carries exactly the objects this procedure opens, in the
order it opens them; outside runs of identical items, its size and the work of checking it follow
the number of seams, not the sequences' lengths.

**Work bounds.** The work of the procedure is not bounded by the certificate's size. In a run of
identical items (the leaves of a homogeneous run, or the nodes above them) two segmentations that
are out of step never meet again, so the procedure drops the run's items one pair at a time
(THEORY Prop 8.1), and a certificate of a few kilobytes can require more than 2^40 iterations. A
verifier that checks certificates from untrusted sources MUST take from its caller a bound on the
number of *steps* — iterations of the loop above, plus input nodes expanded to build the input list
— and a bound on the number of symbols it decodes and compares, and MUST refuse a certificate that
exceeds either, without allocating for its claimed lengths first. The reference service uses
4,000,000 steps and 50,000,000 symbols by default, and its command-line tools take other bounds as
options (2,935 curated corrections of chr21 need 27,806 steps and 16.3 million symbols; B24's
27,013 major alleles of chr21 need 176,487 steps and 54.3 million symbols); a library verifier MAY
default to no bound when its caller supplies none. Verifiers agree on every certificate that fits both
bounds.

**Coordinate map** (*informative*). A valid certificate also proves its piece table position by
position: with `o_j` the sum of the lengths of the pieces before piece `j`, a piece `[input k, a, b)`
states that output symbols `[o_j, o_j + b - a)` equal symbols `[a, b)` of input `k`, and a literal
piece states which symbols fill `[o_j, o_j + |letters|)`. Lifting an interval of an input through
this map (strictly: inside one piece; loosely: every copied part, clipped) or tracing an output
interval back to its origin therefore needs nothing but the certificate, and every image or input
origin carries the certificate's guarantee (THEORY Cor 6.2). Only these positive answers are
proven: that an interval has no image, or that output symbols come from letters, describes the
piece table, not the sequences (a certificate may restate unchanged sequence as letters, and the
same symbols may occur elsewhere in the output). The map proves identity of symbols under the
stated correspondence, not homology. Written as a UCSC chain file (target: an input; query: the
output; strand `+`), each copied piece is an ungapped block, consecutive blocks of one input that
advance on both sides form one chain, and a piece that goes back on either side starts a new chain
(the reference: `certify.chain_file`, `gsq verify --chain`); liftOver-style tools then lift
through a map whose every block is proven. The file is derived from the verified certificate and
proves nothing by itself.

A **certified receipt** binds a receipt (§9) to such a proof:

```json
{"gsq": 3, "kind": "certified_receipt", "op": "apply", "inputs": ["0x.."], "params": "0x..",
 "receipt": "0x..", "delta_records": ["0x.."], "certificate": {...}}
```

For SLICE, CONCAT and APPLY the certificate's pieces MUST be the op's piece table — SLICE
`[input 0, start, end)`; CONCAT every input whole, in order; APPLY the base ranges between the
edits of the delta's records with each insertion as a literal (raw codes or an inline leaf) or as
the whole referenced sequence (a by-reference record names an input of the certificate) — after
dropping empty pieces and joining adjacent literals; for APPLY, `delta_records` MUST rebuild the
DELTA record tree whose id is `params`, and the records MUST form a canonical script of the base
(§8.1). For any op except APPLY (in practice REVCOMP, TRANSLATE and CONVERT of gene-sized inputs)
the bundle may instead carry `"recompute": {"proofs": [...], "output": {"id": .., "profile": ..,
"n": ..}}`: whole range proofs (§6) of every input, from which the verifier recomputes the op and
compares the output's id with `output.id` (`profile` and `n` are informative; a verifier's
bound on symbols applies to all the proofs together, not to each). APPLY is certified
by its piece table only, because the delta it applies is not among the proven inputs. In both
forms the receipt id MUST equal `K(0x05 | op | n | inputs | K(params) | output id)`.

A sequence that an APPLY delta inserts by reference is an input of the certificate but not of the
receipt, so the receipt's guarantee also rests on it being canonical. The certificate's inputs
MUST be exactly the receipt's inputs and those sequences. A bundle SHOULD carry, for each of them,
`"input_certificates": {"0x<id>": certificate}`: a splice certificate without inputs (literal
pieces only) whose output is that sequence. A verifier MUST check every input certificate given,
MUST refuse one for any other id, and MUST report as *assumed canonical* the receipt's inputs and
every by-reference sequence without an input certificate (the reference returns
`assumes_canonical`). On chain every input is registered, so nothing further is assumed.

---

## 10. Version control

### 10.1 Metadata and commits

`meta digest = K(0x08 | canonical JSON)`. Metadata is a JSON value: `null`, `true`, `false`, an
integer in `[-(2^53 - 1), 2^53 - 1]` (the range every JSON implementation represents exactly), a
string of Unicode scalar values (no unpaired surrogates), an array, or an object whose keys are
distinct ASCII strings. A number that is not an integer is an error. The canonical text has no
whitespace, separators `,` and `:`, object keys sorted by byte value, integers in plain decimal,
and strings escaped as follows: `"` and `\` by a backslash; U+0008, U+000C, U+000A, U+000D and
U+0009 as `\b`, `\f`, `\n`, `\r`, `\t`; other code points below U+0020, and U+007F, as `\u00xx`;
code points above U+007F as `\uxxxx` in lowercase hexadecimal, as a UTF-16 surrogate pair above
U+FFFF; every other character as itself. The text is therefore ASCII; it equals Python's
`json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)`. Arrays and
objects nest at most 32 deep (`[[]]` is two deep).

A reader of metadata given as JSON text MUST refuse: text that is not UTF-8, or starts with a
byte-order mark; anything outside the JSON grammar (RFC 8259: `NaN`, `Infinity`, comments,
trailing commas, raw control characters in strings); a key repeated within one object (keys
compared after unescaping, so `"A"` and `"\u0041"` are the same key); and any
number written with a fraction or an exponent, so `1.0`, `1e2` and `-0.0` are errors (`-0` is
the integer 0). These rules make every reader agree, whatever its JSON parser keeps. Vectors:
`canonical_json` in the layer file, `metadata` in the extra file.

```
pd_0 = 0^32;  pd_i = K(pd_{i-1} | parent_i)              (parents digest, at most 8 parents)
commit id = K(0x06 | tree:32 | n_parents:u8 | pd:32 | author:20 | time:u64 | meta:32)
```
`tree` is a sequence id, a view id, a record-tree id (for example an assembly) or a derivation
output. **Refs** are named pointers to commits, updated by compare-and-swap: an update names
the value it expects to replace and fails if the ref moved. A write that commits on a branch
expects the branch at the commit the write started from (the revision it edited, or a commit id
the caller read); a repeated write that finds its own commit (equal tree, parents, author and
metadata) on the branch's first-parent chain returns that commit instead of committing again.

A commit made by an edit binds the edit as made under the metadata key `edit_script`:
`{"member": <name or null>, "base": <sequence id before>, "delta": <DELTA record-tree id>}`.
Two scripts can turn one sequence into another (an `A` inserted before or after `AAAA`), and a
diff can only choose one; blame therefore follows a commit's recorded script when the delta
applied to `base` gives the commit's sequence, and falls back to the diff otherwise, which is
attribution under the diff's alignment rule rather than a record of what happened. The `author`
field is the chain's `msg.sender` in `GsqHistory`; off chain it is a claimed address, and
metadata (agent, model, evidence) is tamper-evident through the commit id, not authenticated;
authorship that must be proven needs a signature over the commit id.

### 10.2 Merges (*informative*)

Three-way merges diff both sides against the merge base (best common ancestor) and group
interacting edits: overlapping replaced spans, an insertion strictly inside a replaced span, and
edits whose spans touch (share an end point, insertions included) when both insert letters. The
last rule covers two insertions at one point, and also an insertion meeting an edit that was
canonicalized from a substitution plus an adjacent insertion: a canonical edit does not say where
its inserted letters sit inside its span, so their order is undefined. Touching edits where one
side only deletes are independent. A group touched by one side is taken as is; identical
rewrites merge; equal-length rewrites merge position by position (so adjacent substitutions from
the two sides merge); anything else is a conflict unless a side is preferred. Assemblies merge
member by member, by name.

### 10.3 Liftover

Through a canonical script, a base interval `[a, b)` maps strictly (no edit changes its
interior; insertions exactly at a boundary lie outside) or loosely (edited material inside is
included; an interval entirely deleted has no image). The same mapping read from a valid
certificate (§9.1, coordinate map) or composed along a verified history (§10.4) is *certified*: a
client holding only the ids checks it, and every image holds the same symbols as its source.

### 10.4 Verifiable histories

A **history bundle** lets a client that trusts one root sequence check, without the sequences,
that the head of a branch is that root plus exactly the certified changes of one sequence:

```json
{"gsq": 3, "kind": "history", "member": "chr21", "root_sequence": "0x..", "head": "0x..",
 "entries": [{"commit": "0x..", "tree": "0x..", "parents": ["0x.."], "author": "0x..", "time": 1761264000,
              "meta": {...}, "sequence": "0x..", "member_proof": {...},
              "certified_receipt": {...} | "certificate": {...} + "input_certificates": {"0x..": {...}}}]}
```

Entries run from the root commit to the head along first parents. A verifier MUST check, for every
entry: the commit id recomputes from `tree`, `parents`, `author`, `time` and the canonical
metadata (§10.1); the first parent is the previous entry's commit; the stated `sequence` is the
member of `tree` — through a record proof of an ASSEMBLY member named `member` (§7), through the
view id for a view (`"view": {"seq", "layers"}`), or `tree` itself; and, if the sequence differs
from the previous entry's, that the change is certified. If the commit's metadata records the
edit script of this member from the previous sequence (`edit_script` with `member` equal to the
bundle's and `base` equal to the previous sequence), the entry MUST carry a certified receipt
(§9.1) for APPLY whose only input is the previous sequence, whose params are the recorded `delta`,
whose output is the sequence, and which assumes no other sequence canonical (each by-reference
insertion certified from its letters): a plain certificate would prove some piece table, not the
recorded script, and two scripts can produce one child (THEORY §10). Otherwise the entry MUST carry
a splice certificate whose output is the sequence, whose first input is the previous sequence, and
whose other inputs are certified in `input_certificates` (keys compared as ids) by certificates
made of literals only. A changed entry carries exactly one of the two, so that every map lifted
through the history is one the verifier checked.
The bundle's `root_sequence` and `head`, when present, MUST be the first entry's sequence and the
last entry's commit. If the root is canonical, every sequence of the chain is then the canonical
tree of the root with the certified changes applied in order (THEORY §5). Commit authorship remains
a claim unless signed, and a member proof shows one record of the assembly (§7: names are
distinct).

---

## 11. Interoperability aliases

* **refget**: `"SQ." + base64url(SHA-512(letters)[0:24])` without padding, over the uppercase
  letters of the sequence; defined only when every symbol renders as a letter A-Z (no gap or
  stop; in TEXT, no lowercase letter, digit or punctuation). This equals the GA4GH refget v2 identifier. MD5 of the same letters gives the refget v1
  and CRAM `M5` value for such sequences.
* **CID**: `"b" + base32lower(0x01 | 0x55 | 0x1B | 0x20 | K(preimage))`, a CIDv1 with the raw codec
  and a keccak-256 multihash; for a leaf the preimage is `0x00 | leaf`, for a node the node bytes.
* **seqcol** (*informative*; GA4GH Sequence Collections 1.0.0, recommended schema): for an
  assembly with member names `N`, lengths `L` and refget ids `S` (in assembly order), the level-1
  digests are `sha512t24u(JCS(v))` for each attribute value `v` — `N`, `L`, `S`, the
  `name_length_pairs` objects, the transient `sorted_name_length_pairs` (the sorted digests of the
  canonical pair objects) and `sorted_sequences` — where JCS is RFC 8785 canonical JSON and
  `sha512t24u` the refget digest without its prefix. The collection's identifier (level 0) is
  `sha512t24u(JCS({"names": ..., "sequences": ...}))` over the level-1 digests of the inherent
  attributes only; lengths are metadata and do not contribute (`gsq seqcol`, `gsq_seqcol`; the
  specification's worked examples are test vectors). gl1-seq 3.2 followed the 0.1.0 draft, whose
  digest also covered `L`; that value is reported as `legacy_0_1_0` and is not a 1.0.0
  identifier. Defined only when every member has a refget id.

---

## 12. On-chain profile (GenesisL1 and other EVM chains)

Contracts use only `KECCAK256`, integer opcodes and contract creation; no precompile and no
chain modification. GenesisL1 blocks allow 1 billion gas and 1 MB transactions; uploads are
planned at most 900M gas per transaction (`chain_plan`), and every move of a dispute costs at
most about 6M gas whatever the delta (revealing a 16,384-symbol leaf; checking the named symbol
costs 0.4-0.7M), so disputes also run on chains with 30M-gas blocks. Direct attestation checks
whole leaves: about 0.8k gas per symbol for ordinary outputs, but an APPLY output whose every code
comes from a distant place of the base (a delta that keeps one base and deletes a long stretch,
over and over) costs up to about 1.6 billion gas for one 16,384-symbol leaf, more than a GenesisL1
block holds; such outputs should be claimed, not attested. Object bytes are stored as the code of data contracts behind a 12-byte
loader `0x61 | u16(n) | 0x80600c6000396000f3`, which returns the bytes when called.

* `GsqCodec` (pure): §3-§7 checks, range decoding, ids, path and record proofs.
* `GsqStore`: accepts a leaf only if it is canonical and valid at least as last; a page likewise;
  a node only if its children are stored, one level below, with matching non-zero lengths, its
  grouping is valid, every inner child is valid as non-last and its last child valid as last. It records
  `vlast` and `vnon` for every object (and, for record trees, the first and last sort keys and
  strict ascending order). `register(profile, top)` and `register_rtree(kind, top)` are then O(1):
  the top must be valid as last and, if it is a node, have at least two children (THEORY Cor 3.1).
* `GsqHistory`: commits (`commit` recomputes the id of §10.1 with `msg.sender` as author and the
  block time) and compare-and-swap refs; writers other than the ref owner may only fast-forward.
* `GsqOps` and `GsqDerive`: receipts (§9). `attest` checks every leaf of a stored output.
  `claim` posts `(op, inputs, params, profile, n, top)` with a bond and returns the claim id
  `K(receipt id | claimant)`, so copies of a claim by other senders are separate claims; the
  output length (for APPLY: the last record's running shift, inside the base) is checked at claim
  time. Until the window closes any number of challengers may `challenge`, each opening its own
  dispute: the claimant (or anyone) `reveal`s the item at that dispute's current position, the
  challenger `choose`s a child, and the dispute ends at the first object that fails its local
  check (§4, §5, level, length, a top with two children at a level of at most `D(n)`). When a leaf
  passes, the challenger `point`s at a window `[i, i + w)` of it, and the dispute ends on whether
  those codes equal `op(inputs)` there (`GsqOps.check_leaf_window`, which reads only what the
  window depends on). A party that misses its response window loses (the challenger also by not
  pointing). `D(n)` is the highest level any tree of length `n` can reach: with
  `m_0 = ceil(n / Lmin)` items, `m_{j+1} = floor((m_j - 1) / G_MIN) + 1`, it is the first `j` with
  `m_j = 1`; so a dispute takes at most `D(n) + 1` reveals and one pointer. `reject_bad_delta` refutes an APPLY
  claim whose delta breaks a rule of §8.1 at some record. A claim becomes valid with `finalize`
  once its window has closed and every dispute ended in the claimant's favour; the first lost
  dispute rejects it and returns the other challengers' bonds (`refund`). Payments are credited
  and withdrawn (`withdraw`), never pushed.
* `GsqSplice`: certified receipts from the seams. `attest(op, inputs, params, out_id)` builds the
  piece table of a SLICE, CONCAT or APPLY (APPLY: at most 64 records, by-reference insertions
  registered and of the base's profile) and checks that the registered output's content is its
  concatenation, walking the two trees as §9.1 does; since registered trees are canonical, the
  local checks and the rightmost-item rule are not needed, and equal content means
  `output = op(inputs)`. On success it records the receipt id of §9 as certified, final at once;
  anything else reverts. `verify_pieces` checks any piece table (view). Gas follows the seams
  (THEORY §12, B14); objects read are bounded by gas.
* `GsqAlias` + `Sha512`: the refget digest of a stored sequence, computed on chain in resumable
  steps (one job per caller and sequence), recorded both ways; the first digest recorded for a
  sequence is kept.

---

## 13. Conformance

An implementation conforms when it reproduces every value of the four vector files in
`tests/vectors/` and refuses every case they mark as rejected:

* `core_vectors.json`: Keccak-256, mix64, seeds, normalization (valid and invalid), leaves
  (encodings, hashes, validity), leaves every decoder must reject (including one symbol over
  Lmax), and whole sequences (cuts, leaf hashes, nodes, top, id, range and path proofs).
* `layer_vectors.json`: record flags, page boundaries (including the B_CAP rule), pages and
  assembly records every reader must reject, record-tree ids and proofs, varints, deltas over all three families (records,
  id, result), rejected delta records, variant normalization, three-way merges (with both
  `prefer` modes), liftover, receipts (APPLY included) and refused derivations, commits (up to 8
  parents; 9 refused), canonical metadata JSON (accepted and refused values), views, a
  leaf-aligned soft mask, refget/MD5 aliases (TEXT included).
* `extra_vectors.json`: the rules that examples on random data rarely reach, and every rejection
  path: anchors exactly at and one before the cut boundary, segments valid as non-last, nodes of
  G_MAX children, trees over long anchor-free runs and their proofs, page cuts, hundreds of
  mutated leaves, mask records, delta records and varints for the strict decoders, the tie
  between the two mask-record forms, randomized normalization, liftover, merge, translation,
  receipt, alias and CID cases, metadata JSON texts every reader must accept or refuse, and
  range, path, record and lookup proofs every verifier must refuse (`proof_reject`).
* `splice_vectors.json` (3.1): piece tables over recipe inputs with the id of their canonical tree
  (edits, slices, concatenations, rearrangements, seams at leaf and node boundaries and inside runs
  without anchors), the splice certificates of §9.1 every verifier must accept, each with the steps
  and symbols compared of its walk (counted as the work bounds define them), certificates it must
  refuse (wrong content, missing objects, tampered pieces or headers, outputs with the right content
  that are not canonical), certified receipts (accepted, each with the ids it assumes canonical,
  one inserting a sequence by reference with and one without its input certificate; and refused:
  wrong ids or params, missing delta records, input certificates not made of letters or for the
  wrong sequence, certificate inputs the derivation does not use), the binary encodings of §6.1
  (exact bytes for given proofs and certificates, and byte strings every decoder must refuse; since
  3.2, compact certificates whose decoding must give the named accepted certificate exactly, and
  compact byte strings every decoder must refuse: unknown tags, derivations from derivations or
  from missing entries, ranges outside their sources or empty, nodes of 0 or 65 children or level
  0, leaves over Lmax, letters chunks of another family, not canonical or of the wrong length), the
  coordinate maps of accepted certificates with lifted intervals (strict and loose, empty intervals
  included) and traced origins (`maps`, informative), and a verifiable history of §10.4 with its
  summary and intervals lifted from root to head, plus tampered copies every verifier must refuse
  (`histories`: metadata, chain, certificates, inserted sequences, a recorded script certified by a
  plain certificate, a change certified from letters alone, a misstated head or root).

Long inputs are given as recipes, so no implementation needs the generators' random-number
generator: `["rnd", seed, alphabet, n]` is n letters, letter i being `alphabet[b_i mod
len(alphabet)]` where `b_0 b_1 ...` is the byte stream `K("gl1-seq vectors" | u64(seed) | u64(j))`
for `j = 0, 1, 2, ...`; `["lit", letters]` is the letters; `["rep", letter, n]` is one letter n
times. The generators (`tests/make_vectors.py`, `make_layer_vectors.py`, `make_extra_vectors.py`,
`make_splice_vectors.py`) assert that the reference refuses every rejected case, and `tests/test_vectors.py` regenerates the
files to show they follow from the reference.

Implementations: the Python reference (`gl1seq/`), the contracts (`contracts/`, the on-chain
profile of §12, checked against the vectors in revm), and ports in Go (`ports/go`), C++17
(`ports/cpp`) and JavaScript (`ports/js`, for browsers), each with no third-party dependencies;
`tests/test_ports.py` runs their suites.

---

## 14. Security and privacy considerations

* Binding guarantees — ids, range proofs, registration, splice certificates and certified
  receipts — reduce to the collision resistance of Keccak-256 (THEORY Thm 16). The correctness of
  an *optimistic* receipt (§12, `claim`) does not: a false claim that nobody challenges within the
  window becomes final without any collision. It rests on the assumptions of THEORY §9.4 (inputs
  available on chain, at least one honest and informed watcher, timely inclusion of moves,
  sufficient resources and bonds, bounded concurrency). Prefer certified receipts (§9.1) where the
  change is sparse.
* Segmentation and grouping use a public, unkeyed function: anyone can construct inputs with few
  anchors, which only produces maximum-size leaves and nodes, never ambiguity; boundaries are
  visible to anyone and can be probed, as with any public content-defined chunking.
* Every object has a bounded size (leaf 16,389 bytes, node 2,563 bytes, page 12,418 bytes,
  record 4,096 bytes), so verification work per object is bounded.
* **Genomes are personal data.** A sequence id is a commitment to the sequence: for a short or
  low-diversity sequence it can be confirmed by guessing. Individual human genomes, or deltas
  that encode them, MUST NOT be written to a public chain without the consent and legal basis
  their owners require; a public chain can carry ids and receipts while the bytes stay
  elsewhere.

---

## 15. Certified reuse of results (*informative*)

A reuse check decides, from a verified splice certificate `C` (input `R`, output `R'`) and two
records, whether a result computed on `R` holds on `R'` without recomputation (THEORY §14). It is
defined here so that independent implementations reach the same decisions.

**Transcript record** (canonical JSON, keys sorted; `record_digest` = `K("gl1seq/v3/record" | 0x00
| JSON)`): `id`, `gene`, `strand` (`"+"`/`"-"`), `cds` (ascending, non-overlapping, non-empty
`[start, end]` pairs, 0-based half-open), `phase` (0..2, bases before the first complete codon in
transcript order), `code` (NCBI genetic code; kernels accept 1 and 11), `exceptions` (`[offset,
letter]` pairs: a stop codon whose first base is at that offset of the spliced CDS, in transcript
order, reads as `letter`; selenocysteine is `"U"`), `start_nf`, `end_nf` (CDS incomplete at its
start or end) and `tss` (the transcript's first base in transcript orientation: the lowest exon
start on `+`, one past the highest exon end on `-`; or null). From a GTF: CDS lines (the stop codon
is not added), the phase of the first CDS line in transcript order, `Selenocysteine` lines,
`cds_start_NF`/`cds_end_NF` tags, and transcript or exon extents. **Variant record**: `{"transcript":
<transcript record>, "variant": {"pos", "ref", "alt"}}` with `pos` 0-based and upper-case A/C/G/T
alleles on the forward strand.

**Semantics** (version suffix `/1`; footprint `F`, structure `S`):

| Name | Output | `F` | `S` |
|---|---|---|---|
| `cds/1` | the spliced CDS in transcript orientation | CDS intervals | strand, interval lengths |
| `protein/1` | translation from `phase`, code `code`, exceptions applied, trailing stop dropped | CDS intervals | strand, lengths, phase, code, exceptions |
| `promoter/1` (`up`, `down`) | counts of A, C, G, T, CpG and other symbols of the window, transcript orientation | `[tss - up, tss + down)` on `+`, `[tss - down, tss + up)` on `-` | strand, `up`, `down` |
| `uniq/1` (`k` ≤ 32) | positions, valid positions, and positions whose canonical k-mer (no N) occurs exactly once in the whole sequence, both strands | `[s, e + k - 1)` per CDS interval | lengths, `k` |
| `conseq/1` | `synonymous`, `missense:p.<aa><n><aa>`, `stop_gained:p.<aa><n>*`, `stop_lost:p.*<n><aa>`, `start_lost` (the first codon, an `M`, changes in a CDS complete at its start, phase 0), `frameshift`, `inframe_indel`, `splice_site` (the variant touches the 2 bases beyond an internal CDS boundary), `cds_boundary` (an indel across the start or end of the CDS), `intronic`, `outside` | CDS intervals, the internal flank dinucleotides, the ref allele's interval | `protein/1`'s structure, `start_nf`, the variant's place (interval index and offset, flank, or which boundary it crosses), ref, alt |

A kernel reads a record only through its footprint and its structure: every field its output depends on is in the structure (3.3's first build left `start_nf` out of `conseq/1`'s).

**Check.** Reuse `f_v(R, a)` as `f_v(R', a')` iff `S(a') = S(a)`, `F(a)` and `F(a')` have the same
number of intervals, and each interval of `F(a')` is a strict image of the matching interval of
`F(a)` (it lies inside the input range of one copied piece of `C`, shifted by that piece's offset).
For `uniq/1`, additionally no canonical k-mer of the footprint is touched: for k-mer starts `i` of
`R`, `c(i)` is the number of copied pieces whose input range contains `[i, i + k)`; occurrences with
`c(i) ≠ 1`, and occurrences in `R'` not inside one copied piece, are touched. A checker computes `F`
and `S` from the records itself and never accepts them from a producer. A refused result is
recomputed; for `uniq/1`, from the old counts plus the count changes `Σ (c(i) - 1)` over touched
`R`-occurrences and `+1` per touched `R'`-occurrence.

**What the check reads.** Local semantics (`cds/1`, `protein/1`, `promoter/1`, `conseq/1`) read
only the verified certificate and the records. `uniq/1` and the aligner declaration read symbols of
`R` and `R'` around the seams; a checker MUST read them from sequences whose ids are the
certificate's input and output (a local copy whose id it computed, a repository object under that
id, or ranges proven against the id, §5) and MUST refuse a reader whose id differs or is unknown.
Alignment files carry no id. With a reuse record (below), the steps after mapping refuse SAM text
whose `@SQ` lines are not the old (or new) assembly's names and lengths in order, and whose read
names are not those of the reads classified (old alignments) or of the reads to re-map (new ones);
a SAM file without a header is accepted only when a manifest names it by SHA-256. Without a reuse
record (one certificate), the caller step refuses SAM text whose `@SQ` lengths do not include `n(R)`
or `n(R')`, a binding by length only, and cannot check a SAM file without a header.

**Aligner reuse** (`align/minimap2-sr/2`, a declared semantics; the default from 3.3a3): a read
pair's records are reused when none of its canonical 21-mers is touched or occurs within 2,000
bases of a seam or changed range of `R`. Validity rests on the aligner's determinism, fixed
parameters and per-read independence (THEORY §14), which conformance cannot check. B20, B24 and
B25 test it against full remapping. `align/minimap2-sr/1` adds an exemption: a k-mer that occurs
more than 5,000 times in both `R` and `R'` does not block. That rests on a further assumption
(minimap2 drops minimizers by their occurrences in its index, and a k-mer occurring more than 5,000
times can be selected as a minimizer fewer times), needs the k-mer counts of `R`, and in B20 and
B24 kept at most 0.41% of a read set's pairs from re-mapping; `/2` drops it. The pairs `/2` reuses are a subset of
those `/1` reuses.

**K-mer counts kept between runs** (`/1` only). A cache of `R`'s k-mer counts (`KmerCounts.save`:
`keys`, `counts`, `k`, `seq_id`, and `digest` = SHA-256(`"gl1seq/v3/kmer-counts" | 0x00 | seq_id
| k` (one byte) `| keys | counts`), keys as 8-byte and counts as 4-byte little-endian integers) is trusted local state: its label keeps one
reference's counts from serving another, and its digest detects corruption and accidental edits,
but whoever can write the file can write a matching digest, so neither proves that the counts were
computed from `seq_id`. A cache from another party is recomputed, or accepted only when a manifest
the recipient trusts names it by SHA-256. For an assembly, `seq_id` is the id of its one sequence,
or SHA-256(`"gl1seq/v3/assembly-kmers" | 0x00 |` the sorted ids) for several.

**Assemblies.** A multi-sequence reference changes by one single-input certificate per changed
sequence. Each certificate applies to the old sequence with its input id, whatever its name
(refused when no sequence or several have that id, or when two certificates name one sequence); the
new assembly keeps the names and their order, a changed sequence replaced by the certificate's
output. Since no symbol is copied from one sequence into another, the touched k-mers and count
changes of the assembly are the unions and sums over its certificates, and zones (seams and
changed ranges widened by the window) are taken in each certificate's own input. Moves between
sequences are not covered.

**Certificates that move coordinates.** A reused read lies in one copied piece, so its records
move by that piece's offset: `POS` and `PNEXT` (an unmapped read placed at its mate moves with it),
`TLEN` recomputed as minimap2 computes it (`d + 1`, `d - 1` or 0 for `d` the mate's 5' end
minus the record's on one sequence; `d` moves by the mate's offset minus the record's own, so a
move that reverses the mates' order changes the sign, as re-mapping would; 4.0, where 3.3 refused
such a record), and the positions of `SA` entries; every other field is kept. A position or interval
with no image, or with several, is not reusable. Under such a certificate a pair whose k-mers
allow reuse is moved only under the rule `--moving-rule` names (3.3a4):

- `stationary` (the default; THEORY Proposition 22): no canonical k-mer of either read occurs in an
  input range copied to another position (a piece with `o0 ≠ s`). The *moved block* is the set of
  those k-mers: a sorted array up to 10^9 k-mer starts, else a Bloom filter (a superset: 24 bits and 8
  positions per k-mer), and "all" when less than 1% of the old assembly stays in place. No old SAM
  is needed.
- `tie-free` (THEORY Propositions 21, §14.6): stationary, or no mapped record of the pair has a bit of
  the mask in its tie report. The old SAM must have been written by minimap2 2.28 with gsq's tie
  report (`bench/minimap2_ht`; a minimap2 `@PG` line must give version `2.28-r1209-gsq-ht3`; files of
  ht2 are refused), which writes `ht:i:N` on every mapped record, N the bits of the ties whose order
  decided something, or could have under another order of tied candidates (1 chains, 2 alignments, 4
  pairing, 8 rechaining, 16 caps and written order, 32 anchors at one position, 64 stale parents in
  sub-selection, 128 chain ends of equal score under an unstable sort, 256 pairing keys that tie, 512
  a pairing start from 2^30, 1024 inversion MAPQ). The mask is bits 1, 2, 4, 8, 16, 64, 256 and 512
  when every certificate keeps its copied pieces in input order (each piece starts at or after the
  end of the previous one in the input), and also 32, 128 and 1024 otherwise. A pair with a record on
  a sequence of 2^30 bases or more (old or new) is treated as tied. A mapped record without the tag
  makes the command fail. `--tie-tags` is the same rule.
- `unique` (THEORY Proposition 20; not exact, refuted by B25 and B28): stationary, or every mapped
  read of the pair has a primary record with MAPQ 60 and tags `s1` and `s2` with `s2` = 0, and no
  supplementary record.

The record keeps the rule as `"moving_rule"` (null when every certificate keeps coordinates), how
its condition is settled as `"moving_rule_condition"` (certified, reported or assumed; THEORY
§14.9), the moved block's kind and size as `"moved_block"`, and, for `tie-free`, the mask as
`"tie_bits"` and `"tie_report_version"`. `pipeline.TIE_RULES` names four record-based rules weaker
than `unique` that B25 measures and that are not conforming. The changed output intervals of a certificate are
its letters and, as empty intervals `[x, x)`, the seams of copied pieces that do not continue the
input where the previous piece ended (including a first piece not starting at 0 and a last one not
ending at `n(R)`); for a certificate that keeps coordinates these are its letters. Caller reuse
then uses, as changed spans, the new spans of every re-mapped read whose records changed, the
images of the parts of its old spans that copied pieces contain, and the changed output intervals;
old calls outside the regions move by their piece's offset (a call whose REF interval has no unique
image is dropped and recomputed). A re-mapped read's records changed when the multiset of its new
records differs from that of its old records moved into the new coordinates (a record with no
image counts as changed), each compared as a canonical record: the SAM line without its line end,
every float tag (`TT:f:v`) rewritten as its value rounded to 32 bits and printed with nine
significant digits, since BAM keeps such tags in 32 bits and aligners and samtools print them
differently (minimap2 `de:f:0.0200`, samtools `de:f:0.02`).

**Manifests** (`gsq manifest`): `{"gsq": 3, "kind": "analysis-manifest", "reference": {"sequences":
[{"name", "n", "id"}]}, "files": [{"role", "path", "sha256", "bytes"}], "program": {"name",
"version", "args"}, "semantics", "parameters"}` binds an analysis' files (roles `reference`,
`reads`, `alignments`, `calls`, `kmer-counts`, ...) to the reference it used (every sequence's
name, length and id, in order), the program and the declared semantics' family and parameters
(`align/minimap2-sr/1` and `/2` are one family). Its digest is SHA-256 of its JSON with sorted keys
and no spaces. A manifest is an attestation by its author, not a proof that the program produced
the files. `gsq reuse-reads --manifest` refuses an old reference, reads (in order), parameters or
k-mer cache other than the manifest's. When the manifest names the old reference's FASTA file by
SHA-256 and the file has that SHA-256, its sequence ids are taken from the manifest (computed from
these bytes when it was made) after checking names and lengths, instead of being recomputed; the
result says which (`"reference_ids"`).

**Reuse records.** `gsq reuse-reads` writes `{"gsq": 3, "kind": "reuse-record", "semantics",
"parameters", "old", "new": [{"name", "n", "id"}], "certificates": [{"path", "sha256", "sequence",
"input", "output", "coordinate_preserving"}], "reads", "remap": [{"path", "sha256"}], "reads_names",
"remap_names": {"count", "digest"}, "paired", "remap_names_file": {"path", "sha256", "format"},
"aligner_domain", "manifest"}`. `remap_names_file` holds the re-mapped reads' name hashes (the
8-byte BLAKE2b values below), sorted and distinct, as a numpy `.npy` array of `uint64`; the later
steps check its SHA-256, order and digest, and use it instead of collecting names (8 bytes per read).
A gzip-compressed FASTQ file (`.gz`) is read decompressed and bound by the SHA-256 of its own bytes. A name digest is the count of read names and the
sum modulo 2^64 of each name's BLAKE2b hash with an 8-byte digest, read as a little-endian integer
(names: the FASTQ header's first word without `/1` or `/2`; in SAM, those of the primary records of
read 1 or of unpaired reads). A name digest detects a wrong or incomplete file; it is not collision
resistant against whoever chooses the names (sums of hashes are not), so it binds files the user
produced, not files from another party, which a manifest names by SHA-256.
`reuse-regions`, `reuse-merge` and `reuse-calls --reuse` re-read the certificates (checking their
SHA-256 and ids) and, when the record names a manifest, re-read it and refuse if its SHA-256 or
digest is no longer the recorded one; they need no `--manifest` argument. Every later step then
binds what it reads: the old SAM file by SHA-256 when the manifest has alignment files (it must be
one of them) or when reuse-reads read it (`"old_sam": {"path", "sha256"}`, recorded from
`--old-sam`), otherwise by its name digest; both SAM files' `@SQ` lines must be the old and new
assembly's names and lengths, in order (a headerless old file only when bound by SHA-256; the new
file always needs its header, which heads the merged file); and both read-name digests must match
the record. `reuse-regions` writes a regions record beside the reuse record (`PREFIX.reuse.regions.json`:
`{"gsq": 3, "kind": "reuse-regions", "record_sha256", "old_sam", "new_sam", "pad", "guard",
"regions_bed": {"path", "sha256"}, "compute_bed": {"path", "sha256"}, "compute"}`). `reuse-calls`
refuses without that record, a regions file whose SHA-256 is not the recorded one, an old VCF that
is not one of the manifest's call files when the manifest has any, and a VCF whose `##contig`
lines omit a sequence of the assembly or give it another length (old file: old assembly; new file:
new assembly); it reports whether each header was checked (a VCF without `##contig` lines cannot
be) and how many new records lie outside the regions the caller was to run on.

**Structure of the alignment files** (3.3a4). `reuse-merge` and `reuse-regions` check, in the passes
they make anyway, that each SAM file holds read pairs (FLAG 0x1, each record exactly one of 0x40 and
0x80) or single reads (neither) and not a mixture; one primary record (FLAG without 0x100 and 0x800)
per read, so for a pair one of each mate, the names of first and second mates forming the same
multiset; the mate fields of every primary record (RNEXT, `=` read as its own RNAME; PNEXT; flags
0x20 and 0x8; TLEN) equal to its mate's own (RNAME, POS, 0x10, 0x4, −TLEN), compared as an
order-free sum of keyed 64-bit hashes; and every secondary or supplementary record belonging to a
read with a primary record. The old file must hold the record's `reads_names` and the new one its
`remap_names` (the digest of first mates or single reads), and the new file may hold no record of a
read that was not re-mapped. `reuse-merge` writes to a temporary file and renames it only when, in
addition, the merged file holds `reads_names` again with both mates and consistent mate fields
after moving. The merged header is the new file's, with `@HD` giving `SO:unsorted` (and `GO:query`
only when both inputs were grouped by read) and a `@PG` line `ID:gsq.reuse-merge PN:gsq PP:<the new
file's last program> VN CL`.

**Execution binding** (3.3a4; THEORY §14.9). Old records are written under the new file's header,
so `reuse-merge` and `reuse-regions` refuse two SAM files whose aligners differ: the first `@PG`
line's program, version (`VN`) and options (`CL` without the positional reference and read files,
`-t`, `-o`, `-v`, `-2` and allocator or diagnostic options; minimap2's `-x` first, as minimap2 applies
it); whose `@RG` lines differ; or whose later `@PG` lines differ in programs that change records
(samtools `sort` and `collate`, samtools `view` with only format options and one input, and gsq's
merge leave records as they were). A headerless old file takes its aligner from the manifest's
`program`. `reuse-calls` refuses two VCF files whose sample columns differ (names and order;
`--rename-sample OLD=NEW` states that differently named columns are the same samples, and is
recorded), whose `##INFO`, `##FORMAT`, `##FILTER` or `##ALT` lines or `##fileformat` differ, or whose
`##source`, `##<name>Version` or `##<name>Command(Line)` lines differ (commands compared without
dates, outputs, regions, threads and file names, a list of input files counting as one). A file
named by an option that defines the calls (`binding.SEMANTIC_FILE_OPTIONS`: bcftools mpileup `-G`,
`--read-groups`, `-S`, `--samples-file`; bcftools call `--ploidy-file`, `-S`, `--samples-file`, `-G`,
`--group-samples`) is compared by content (3.3a5): the original analysis' manifest records it with
role `caller-file` (`gsq manifest make --file caller-file=PATH`), the new run's file is read
(relative paths from the working directory), and the two SHA-256 must be equal; a file the manifest
does not record, or that cannot be read, is refused, and the result lists `"semantic_files"`. A
header that names no program cannot be compared and is refused; `--unchecked-tools` accepts that
(and a difference of program lines or caller files), never a difference of samples, read groups or
definitions (read groups are compared before anything else, 3.3a5), and the result says `"status":
"unchecked by request"`. Program lines are metadata the programs wrote: binding detects mistakes and
mismatched files, it does not prove which executable ran. The aligner must also lie in the declared
semantics' domain (`binding.semantics_domain`): for `align/minimap2-sr/N`, minimap2 with `-x sr`, `-k`
equal to the declared k, `-f` with integers only (and not at all for `/1`), an index of one part
(`-I`, 8 G bases by default, at least the reference's length: with a split index minimap2 maps
against each part apart, which neither the declaration nor THEORY Proposition 22 covers; an index
built beforehand with `-d` keeps the `-I` it was built with, which the mapping run's program line
does not show, nor its k, w and flags: the whole-genome kit reads both indexes' headers, `MMI\2`
then uint32 w, k, b, n_seq and flag, and refuses a pair built differently), and otherwise only
options of output format, resources, read groups, `--seed` and
`-w`; reuse-reads checks it when the old SAM or the manifest names the aligner (`"aligner_domain"`).

**Scale** (3.3a4). Block sets with more than 10^9 k-mer starts in their zones are Bloom filters
(no exemption only). `--block-cache FILE` keeps the block set and moved block in FILE (numpy
`.npz`, labelled with SHA-256 over the old assembly's names, lengths and ids, the certificates'
SHA-256, k, the window, the exemption and the moving rule; a file with another label is refused).
`--max-memory-gb` (default 40) refuses `/1`'s k-mer counts when they would take more (about 24
bytes per reference base to build, 12 to load). `reuse-merge` and `reuse-regions --jobs N` read the
SAM files in blocks of whole lines (32 MiB) handled by N worker processes; every check above is a
count or a sum modulo 2^64, so each block's partial check is added to the file's in file order and
the output, the checks and any refusal are the same, byte for byte, for every N. Under certificates
that keep coordinates, a reused record moves by zero: it is written unchanged once its span, its
mate's position and its `SA` entries are checked to lie inside one copied piece each (a record that
does not is refused, as moving it would be). A file's SHA-256 is computed once per command when it
is 64 MiB or larger (keyed by device, inode, size and modification and change times).

**Audits** (`reuse-reads --audit f`). Declared semantics cannot be checked by conformance, but each
run can test its own: a pair the declaration reuses is also written for re-mapping when the 64-bit
BLAKE2b hash of its name keyed with the record's audit key (16 random bytes unless given), read as
a little-endian integer, is below `f · 2^64`. The record keeps `"audit": {"fraction", "key", "pairs",
"names", "names_file": {"path", "sha256"}}` (the sample's names, one per line, sorted), and the
sample is part of `remap_names`. `reuse-merge` writes the re-mapped records of the sample, compares
each sampled pair's old records, moved into the new coordinates, with them as multisets of text
records (canonical as in B20's comparison; the order of a pair's records within a file is not
compared, since a coordinate-sorted old file holds them in another order than the aligner wrote
them), and reports the number sampled `n` and differing `d` and the one-sided 95% Clopper-Pearson
upper bound on the rate at which reused pairs differ (`1 - 0.05^(1/n)` when `d` = 0); it exits with
status 3 when `d` > 0, the declaration having failed on these data. Because the key is drawn
after the reads exist and the hash is independent of the alignments, the sample is a Bernoulli
sample of the reused pairs and the bound is a bound on this run's error rate, not on other data.
With `--audit-bound p` (and `--audit-confidence c`, default 0.95) the sample is instead the
`n = ⌈ln(1 − c) / ln(1 − p)⌉` reusable pairs with the smallest keyed hashes (uniform, without
replacement; written after the other pairs to re-map), the smallest sample that, with none
differing, bounds the rate below `p` with confidence `c` (`p` = 10⁻⁴ needs 29,956 pairs at 95%);
when fewer pairs are reusable, all are audited (`"exhaustive": true`) and the run's rate is known,
not bounded. The record keeps `"mode": "bound"`, `"bound"`, `"confidence"`, `"needed"` and
`"exhaustive"`, and `reuse-merge` reports whether the target was met.

**Call audits** (`reuse-regions --audit-windows N --audit-window-bases L`). Alignment audits do not
test the caller's declaration. To test it, `reuse-regions` draws `N` windows of `L` bases
uniformly, with replacement, among the windows that lie wholly outside the replaced regions, from
a generator seeded by SHA-256(`"gl1seq/v3/call-audit" | 0x00 | key`) (key: 16 random bytes unless
given, recorded). It adds them, widened by the guard band, to the compute BED, and records them in
the regions record (`"audit": {"key", "count", "bases", "windows"}`). `reuse-calls` compares, in
each window, the caller's new records with the old ones moved into the new coordinates, line for
line. It writes the new ones, and reports the windows differing and the one-sided Clopper-Pearson
bound on the share of reused windows whose calls differ, exiting with status 3 when any does.

**Caller reuse** (`call/bcftools-mpileup/3`, a declared semantics; /2 without the rules on deep
columns, /1 without the rule on indel records below): after aligner reuse, let the
changed spans be both reference spans of every re-mapped pair whose records changed, and the changed
reference intervals of `C`. Calls at positions farther than `D` = 1,000 bases from every changed span
are reused; the caller reruns on the merged changed spans widened by `D`, run over a region widened
by a further guard band of 2,000 bases whose records are discarded, and only records inside the
widened spans are kept from it. The guarantee covers every field of a record; B20 tests it against
full recalling, and reports agreement with and without bcftools' Mann-Whitney z-score annotations
(`BQBZ`, `MQBZ`, `MQSBZ`, `RPBZ`, `SCBZ`), once suspected of depending on earlier sites (THEORY §14).
Two of them do on indel records: bcftools computes `MQSBZ` and `BQBZ` for SNV candidates only and
writes the last SNV candidate's values into the next indel records, at any distance (THEORY §14.7).
Under /2 both arms remove `INFO/MQSBZ` and `INFO/BQBZ` from records whose INFO holds the `INDEL`
flag before the calls are compared or merged, and add a `##gsq_caller=` header line saying so; the
guarantee then covers every remaining field. Under /3 also: both arms run mpileup with no depth cap
(`-d 2147483647`); the merged alignments are in the reads' input order (`reuse-merge --order input`,
below), so that a stable coordinate sort gives the full arm's file record for record and in order;
and a sequence whose regions hold a column covered by more than 255 reads, in the merged alignments
or the old ones (the old ones over the whole sequence when its coordinates moved), is called whole
(`reuse-calls --whole-sequences NAMES`: all its records are the new ones), because above 255 bases
htslib's genotype likelihoods use a random 255 of them from one generator per process (THEORY
§14.7). Audit windows that hold such a column are left out of the call audit, their old records
kept (`reuse-calls --audit-skip BED`, each line one of the regions record's windows).

**Merge order.** `reuse-merge --order input` (the default) writes, under the new SAM's header, the old
SAM's records in its order, each re-mapped read's records (a read's consecutive records, by name)
replaced in place by its records in the new SAM. The new SAM must hold the re-mapped reads in the
old SAM's order, apart from reads of the audit sample that follow all the others (reuse-reads'
bottom-k sample); otherwise, or when the old SAM holds a read's records apart, the merge is
refused and nothing is written. `--order appended` writes the kept old records, then all the new
ones (3.3a5). The checks are the same in both orders.

**Applying a certificate.** A recipient that holds the inputs builds the output from the certificate
alone: after verification, every input must have the id the certificate names (`certify.materialize`;
`gsq verify CERT --apply IN.fa --output-fasta OUT.fa`), and the output is the concatenation of the
pieces, letters taken from the certificate. No output tree needs rebuilding (THEORY, Theorem 6).

**Chain files with their proof.** A chain file carries no proof by itself. `gsq verify CERT --chain
FILE --names ...` writes, beside FILE, `FILE.gsq` (the certificate, compact binary) and `FILE.json`
(the sidecar: `{"gsq": 3, "kind": "chain-sidecar", "chain", "chain_sha256", "certificate",
"certificate_sha256", "inputs": [{"name", "id", "n"}], "output": {"name", "id", "n"}}`).
`gsq verify FILE.gsq --check-chain FILE` verifies the certificate, regenerates the chain under the
sidecar's names and accepts only if FILE is byte-identical to it.
