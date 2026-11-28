# Contracts (Vyper 0.4.3)

Pure EVM: `KECCAK256`, integer opcodes and contract creation. No precompile, no chain change.
Compiled with `--evm-version cancun` (GenesisL1's EVM generation); every runtime is below the
24,576-byte limit of EIP-170. Vyper's advisories of October 2026 cover 0.4.3; each needs a source
pattern that these contracts do not use, and `tests/test_contract_sources.py` fails if one comes in.

| Contract | Runtime | Role | Main entry points |
|---|---|---|---|
| `GsqCodec` | 22.1 kB | pure checks and decoding (SPEC §3-§7) | `check_leaf`, `check_node`, `check_page`, `leaf_symbol`, `leaf_codes`, `page_record`, `seq_id`, `rtree_id`, `verify_symbol`, `verify_record` |
| `GsqStore` | 13.2 kB | verify-on-write object store, O(1) registration | `put_leaves`, `put_nodes`, `put_pages`, `register`, `register_rtree`, `symbol_at`, `read`, `record_at`, `page_at`, `lookup` |
| `GsqHistory` | 3.1 kB | commits and compare-and-swap refs | `commit`, `update_ref`, `ref`, `is_parent`, `set_writer` |
| `GsqOps` | 19.8 kB | on-chain evaluation of derivations over a leaf or a window of it | `check_leaf_content`, `check_leaf_window`, `output_length_ok`, `delta_record_bad` |
| `GsqDerive` | 15.4 kB | receipts: direct attestation, optimistic claims, one-path disputes (one per challenger) | `attest`, `claim`, `claim_id`, `challenge`, `reveal_node`, `choose`, `reveal_leaf`, `point`, `timeout`, `refund`, `reject_bad_delta`, `finalize`, `withdraw` |
| `GsqSplice` | 22.3 kB | certified receipts from the seams: SLICE, CONCAT and APPLY of registered outputs, and any piece table, final at once (no claim, bond or dispute) | `attest`, `verify_pieces`, `certified`, `receipt_id` |
| `Sha512` | 14.9 kB | SHA-512 in 64-bit lanes of 256-bit words | `sha512`, `update_words`, `finalize_words`, `sha512t24u`, `refget_id` |
| `GsqAlias` | 4.4 kB | GA4GH refget id of a stored sequence, in resumable steps (one job per caller) | `begin`, `step`, `finish`, `refget`, `by_refget` |

## Optimistic claims and disputes

`claim(op, inputs, params, profile, n, top)` (with `claim_bond`) returns a claim id
`K(receipt id | claimant)`, so a copy of someone's claim by another sender is a separate claim
that cannot block or burn the original. During `claim_window`, any number of challengers call
`challenge(cid)` (with `challenge_bond`), each opening a dispute of its own:
`reveal_node(cid, challenger, node)` (anyone may reveal on the claimant's behalf: the data, not the
sender, decides), `choose(cid, node, j)` by the challenger, then
`reveal_leaf(cid, challenger, leaf, inputs, params)`, which checks the leaf's encoding, family,
length and segmentation rule, and finally `point(cid, leaf, inputs, params, i, w)` by the
challenger, naming codes `[i, i + w)` of that leaf as different from `op(inputs)`: only those codes
are evaluated (`GsqOps.check_leaf_window`), and the dispute goes to whoever they prove right. A side
that does not move within `response_window` loses by `timeout(cid, challenger)`, the challenger
also by not pointing. A dispute takes at most `D(n) + 1` reveals and one pointer, where `D(n)`
bounds the depth of any tree of length `n` (a top claimed higher is refuted at once). An APPLY claim over an invalid delta is refuted in one call by
`reject_bad_delta(cid, inputs, params, k)` (`GsqOps.delta_record_bad`). The claim becomes valid by
`finalize(cid)` once the window has passed and every dispute ended in the claimant's favour; the
first dispute the claimant loses rejects the claim, and the other challengers then `refund(cid)`.
Bonds move to `credit` balances, paid out by `withdraw()`.

A dispute's moves have bounded cost whatever the delta: revealing a node about 55k gas, a leaf
0.34M (2k symbols) to 6M (16k symbols), and the challenger's pointer 0.43-0.73M for one symbol of
an APPLY output (a binary search over the delta's records and one base read). Disputes therefore
run in GenesisL1 blocks (1B gas) with a wide margin, and on chains with 30M-gas blocks.

The whole-leaf check of direct attestation (`check_leaf_content`) reads the leaf once, each page
of delta records once and the base through a buffer: about 0.7k gas per symbol plus 8-10k per
delta record, plus about 0.1M per record whose deletion jumps more than 256 symbols (a fresh base
read). An adversarial but valid delta that takes every code of a leaf from a distant place of the
base costs up to about 1.6B gas for 16,384 symbols, more than a GenesisL1 block holds; claim such
outputs instead of attesting them.
(An earlier version refilled a 16,384-symbol buffer at each far deletion: 200 of them cost 1.2B
gas, and an honest claimant could not finish its last reveal. Now 26.9M, and disputes do not run
this check.)

## Certified receipts from the seams

`GsqSplice` certifies a SLICE, CONCAT or APPLY receipt in one call, final at once, with no claim,
bond, challenge window or watcher, and it reads only the objects near the seams. It relies on
registration: `GsqStore` registers only canonical trees (THEORY Thm 3) and the canonical tree of a
content is unique, so for a registered output `output = op(inputs)` holds iff the output's content
is the concatenation of the op's piece table (SPEC §9.1). `attest(op, inputs, params, out_id)` builds
that table: SLICE `[start, end)` of its input, CONCAT every input whole, APPLY the base ranges
between the records of the DELTA record tree `params`, each insertion as literal codes (raw, or an
inline leaf checked canonical and of the family by `GsqCodec.check_leaf`) or as the whole sequence a
by-reference record names (registered, of the base's profile, over 4,000 codes). A delta that breaks
SPEC §8.1 (running shifts, order, touching or no-op records, the base's end, the alphabet) is refused,
as `gl1seq.certify._delta_pieces` refuses it. The contract then walks the output tree and the pieces'
range frontiers side by side, as SPEC §9.1 does without the local-validity checks and the
rightmost-item rule, which registration makes redundant: equal subtrees (same hash) are skipped
whole, the item of higher level is expanded, and only the leaves at the seams are compared, from
their encodings (two N2R tracks 124 nucleotides per step, then their runs; two N4, P5 or byte strings
likewise; mixed encodings decoded 32 codes per step). On success it sets `certified[receipt]` (event
`Certified`) for the receipt id of SPEC §9, the one `gl1seq.derive.receipt_id` computes; anything
else reverts. `verify_pieces(profile, out_id, pieces, literals)` (view) checks any piece table
(translocations, duplications): ranges of registered sequences of the profile and literal codes. It
returns False when the content or the length differs (a literal byte outside the alphabet never
matches) and reverts on a malformed request (unregistered or mismatched ids, ranges outside their
sequence).

Bounds: APPLY deltas of at most 64 records (denser deltas stay optimistic), at most 8 inputs,
`verify_pieces` at most 129 pieces and 4,096 literal codes, trees of at most 32 levels per side;
calldata under 0.5 kB for `attest` and 21 kB for `verify_pieces`. Gas (B14, measured in revm, on 2 Mb
and 16 Mb of synthetic DNA and on chr21): an SNV 0.28-0.35M, a 20-bp indel 0.28-0.41M, a 1-kb insertion
0.25-0.42M, a 5-Mb slice 0.31M, a concat of two 2-Mb sequences 0.27-0.36M, a translocation 0.49-0.91M,
64 scattered SNVs 7.6-11.3M. Each further seam adds about 0.11-0.14M: the paths of output and input,
read cold, and the leaf the seam falls in. Direct attestation checks every leaf instead (1.54B gas for
a 2-Mb APPLY output, over a 1B-gas call). An undisputed claim + finalize costs about 0.4M, so the
certificate is also cheaper for a single edit and costs more from two scattered edits on, while
staying final at once (THEORY §9.4). Inside an anchor-free stretch (runs of N, homopolymers) the
re-cut leaves run to the stretch's end, so a seam there costs O(stretch) symbols compared.

## Deployment order

```
codec   = GsqCodec()
store   = GsqStore(codec)
ops     = GsqOps(codec, store)
derive  = GsqDerive(codec, store, ops, claim_bond, challenge_bond, claim_window, response_window)
splice  = GsqSplice(codec, store)             # certified receipts from the seams
history = GsqHistory(store, derive)          # commits may point at stored or derived trees
sha     = Sha512()
alias   = GsqAlias(store, sha)
```

`claim_window` and `response_window` are in seconds of block time; bonds are in wei. The test
suite uses 1000 s, 100 s and 1 L1 each.

## Uploading a sequence

`gsq chain-plan REV -o plan.jsonl` writes the calls in order: `put_leaves` batches (at most 64
leaves), then `put_nodes` level by level (at most 256 per call), then `register(profile, top)`.
A planner that knows which objects are already stored (for example a reference the new sequence
shares leaves with) can skip them.
Each call fits the configured caps (defaults: 1 MB of calldata and 900M gas, under GenesisL1's
1 MB transaction and 1 bn block gas limits). `gl1seq.chain.push(plan, Rpc(url), store, sender,
private_key)` sends them (signing locally with `eth-account`, or through a node-managed account);
storing an object twice is a no-op, so an interrupted upload can simply be sent again.

## Invariants the store enforces

* A leaf or page is stored only if it decodes canonically and is valid at least as the last item
  of its level; the store records whether it is also valid as a non-last item.
* A node is stored only if every child is stored one level below with the recorded length, its
  grouping is valid, every inner child is valid as non-last and its last child valid as last.
* `register` and `register_rtree` read one word: a valid-as-last top with at least two children is
  the canonical tree of its content (THEORY.md, Theorem 2). Sorted record kinds (MAP, SET, DELTA)
  must also be strictly ascending, which the store tracks per object.

## Tests

`python3 -m unittest tests.test_evm_codec tests.test_evm_store tests.test_evm_derive
tests.test_evm_splice tests.test_evm_alias tests.test_sha512_evm` compiles every contract and checks it against the
Python reference in revm (`pip install -e ".[evm]"`). The contracts are unaudited.
