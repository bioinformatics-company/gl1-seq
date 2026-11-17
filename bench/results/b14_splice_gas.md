# B14. Certified receipts on chain (GsqSplice)

Gas measured in revm (Cancun rules, no precompiles) unless marked *est.*. `GsqSplice` runtime: 22,314 bytes.
A receipt for SLICE, CONCAT or APPLY whose output is registered is certified by `attest` from the
seams; rearrangements (no op) are checked by `verify_pieces`. Every statement below was also
accepted by the Python reference (`gl1seq.certify`) on the same objects.

Columns: **certify** = `attest` (or `verify_pieces`); **upload new + register** = storing the output's
objects the store did not hold (verify on write) and `register`, which the certificate needs (as
does direct attestation; an optimistic claim needs it only if the output is to be read on chain);
**full upload** = storing the output from scratch (*est.*: the base's measured upload gas per base
times the output length); **claim + finalize** = the undisputed optimistic path on the same delta
(b4 measured 361,065 + 56,676 on chr21; APPLY also needs the delta uploaded, on every path);
**direct attestation** = `GsqDerive.attest`, which checks every output leaf.

* **synthetic 2 Mb**: 2,000,000 symbols, depth 3, 503 leaves; base upload 586,269,785 gas (293.1 per base).
* **synthetic 16 Mb**: 16,000,000 symbols, depth 4, 3,921 leaves; base upload 4,696,235,654 gas (293.5 per base).
* **human chr21**: 46,709,983 symbols, depth 4, 10,709 leaves; base upload 11,742,991,084 gas (251.4 per base).

| Dataset | Derivation | certify | upload new + register (objects) | full upload | delta upload | claim + finalize | direct attestation |
|---|---|---|---|---|---|---|---|
| synthetic 2 Mb | SNV | 283,758 | 1,622,558 (4) | ~586,000,000 *est.* | 254,400 | 404,269 | ~1,544,000,000 *est.* (over 1B) |
| synthetic 2 Mb | 20-bp deletion | 282,993 | 3,016,488 (4) | ~586,000,000 *est.* | 254,176 | 386,749 | ~1,544,000,000 *est.* (over 1B) |
| synthetic 2 Mb | 20-bp insertion | 370,711 | 4,215,747 (4) | ~586,000,000 *est.* | 258,601 | 386,761 | ~1,544,000,000 *est.* (over 1B) |
| synthetic 2 Mb | 1-kb insertion | 248,581 | 1,761,116 (4) | ~587,000,000 *est.* | 309,948 | 387,562 | ~1,545,000,000 *est.* (over 1B) |
| synthetic 2 Mb | 10 scattered SNVs | 1,476,880 | 20,629,664 (22) | ~586,000,000 *est.* | 293,575 | 390,340 | ~1,544,000,000 *est.* (over 1B) |
| synthetic 2 Mb | 8 mixed edits (SNVs, indels) | 1,274,915 | 18,296,361 (19) | ~586,000,000 *est.* | 298,529 | 389,688 | ~1,544,000,000 *est.* (over 1B) |
| synthetic 2 Mb | 64 scattered SNVs (largest delta) | 7,571,396 | 128,717,014 (86) | ~586,000,000 *est.* | 1,261,865 | 393,062 | ~1,544,000,000 *est.* (over 1B) |
| synthetic 2 Mb | 50-kb slice | 172,107 | 1,537,401 (3) | ~15,000,000 *est.* | — | — | ~37,000,000 *est.* |
| synthetic 2 Mb | concat of two ~2 Mb | 322,752 | 5,560,422 (4) | ~1,202,000,000 *est.* | — | — | ~3,035,000,000 *est.* (over 1B) |
| synthetic 2 Mb | translocation (4 pieces) | 493,790 (verify_pieces) | 4,183,803 (8) | ~586,000,000 *est.* | — | — | — |
| synthetic 2 Mb | tandem duplication (3 pieces) | 361,035 (verify_pieces) | 1,557,760 (4) | ~651,000,000 *est.* | — | — | — |
| synthetic 16 Mb | SNV | 346,738 | 2,830,602 (5) | ~4,696,000,000 *est.* | 254,400 | 386,737 | ~12,351,000,000 *est.* (over 1B) |
| synthetic 16 Mb | 20-bp deletion | 306,150 | 2,740,767 (5) | ~4,696,000,000 *est.* | 254,164 | 386,739 | ~12,351,000,000 *est.* (over 1B) |
| synthetic 16 Mb | 20-bp insertion | 295,906 | 1,468,399 (5) | ~4,696,000,000 *est.* | 258,601 | 386,773 | ~12,351,000,000 *est.* (over 1B) |
| synthetic 16 Mb | 1-kb insertion | 352,698 | 3,972,625 (5) | ~4,697,000,000 *est.* | 309,960 | 387,550 | ~12,352,000,000 *est.* (over 1B) |
| synthetic 16 Mb | 10 scattered SNVs | 2,038,862 | 32,653,572 (27) | ~4,696,000,000 *est.* | 293,575 | 390,328 | ~12,351,000,000 *est.* (over 1B) |
| synthetic 16 Mb | 8 mixed edits (SNVs, indels) | 1,636,147 | 25,415,062 (27) | ~4,696,000,000 *est.* | 290,255 | 389,548 | ~12,351,000,000 *est.* (over 1B) |
| synthetic 16 Mb | 64 scattered SNVs (largest delta) | 9,663,583 | 127,229,551 (125) | ~4,696,000,000 *est.* | 1,073,040 | 398,261 | ~12,351,000,000 *est.* (over 1B) |
| synthetic 16 Mb | 50-kb slice | 202,435 | 1,552,480 (5) | ~15,000,000 *est.* | — | — | ~37,000,000 *est.* |
| synthetic 16 Mb | 5-Mb slice | 315,519 | 3,088,766 (7) | ~1,468,000,000 *est.* | — | — | ~3,701,000,000 *est.* (over 1B) |
| synthetic 16 Mb | concat of two ~2 Mb | 360,572 | 1,805,709 (5) | ~1,203,000,000 *est.* | — | — | ~3,035,000,000 *est.* (over 1B) |
| synthetic 16 Mb | translocation (4 pieces) | 663,742 (verify_pieces) | 8,898,125 (12) | ~4,696,000,000 *est.* | — | — | — |
| synthetic 16 Mb | tandem duplication (3 pieces) | 549,759 (verify_pieces) | 5,239,002 (5) | ~6,689,000,000 *est.* | — | — | — |
| human chr21 | SNV | 325,838 | 1,837,655 (5) | ~11,743,000,000 *est.* | 254,400 | 386,761 | ~36,057,000,000 *est.* (over 1B) |
| human chr21 | 20-bp deletion | 405,768 | 4,041,988 (5) | ~11,743,000,000 *est.* | 254,176 | 386,761 | ~36,057,000,000 *est.* (over 1B) |
| human chr21 | 20-bp insertion | 373,645 | 2,236,323 (5) | ~11,743,000,000 *est.* | 258,613 | 386,785 | ~36,057,000,000 *est.* (over 1B) |
| human chr21 | 1-kb insertion | 421,461 | 2,631,593 (5) | ~11,743,000,000 *est.* | 309,960 | 387,574 | ~36,057,000,000 *est.* (over 1B) |
| human chr21 | 10 scattered SNVs | 2,374,338 | 38,857,405 (35) | ~11,743,000,000 *est.* | 642,174 | 388,334 | ~36,057,000,000 *est.* (over 1B) |
| human chr21 | 8 mixed edits (SNVs, indels) | 1,936,720 | 27,923,103 (27) | ~11,743,000,000 *est.* | 301,521 | 389,920 | ~36,057,000,000 *est.* (over 1B) |
| human chr21 | 64 scattered SNVs (largest delta) | 11,327,385 | 146,131,632 (154) | ~11,743,000,000 *est.* | 2,867,108 | 393,483 | ~36,057,000,000 *est.* (over 1B) |
| human chr21 | 50-kb slice | 261,394 | 4,076,476 (3) | ~13,000,000 *est.* | — | — | ~37,000,000 *est.* |
| human chr21 | 5-Mb slice | 305,654 | 2,715,753 (7) | ~1,257,000,000 *est.* | — | — | ~3,701,000,000 *est.* (over 1B) |
| human chr21 | concat of two ~2 Mb | 268,056 | 1,594,498 (4) | ~1,031,000,000 *est.* | — | — | ~3,035,000,000 *est.* (over 1B) |
| human chr21 | translocation (4 pieces) | 906,601 (verify_pieces) | 12,658,944 (12) | ~11,743,000,000 *est.* | — | — | — |
| human chr21 | tandem duplication (3 pieces) | 606,267 (verify_pieces) | 4,698,396 (5) | ~15,375,000,000 *est.* | — | — | — |

## Per-seam cost and crossover

k scattered SNVs on synthetic 2 Mb (APPLY, `attest`):

| k | 1 | 2 | 3 | 5 | 10 | 20 | 40 | 64 |
|---|---|---|---|---|---|---|---|---|
| attest gas | 283,758 | 424,717 | 726,260 | 837,858 | 1,476,880 | 3,129,409 | 4,688,279 | 7,571,396 |

Least squares: attest ≈ 331,654 + 113,692·k gas. The same sequence certified as k pieces of itself
(`verify_pieces`, no change, so only the walk across each seam) costs 72,599 (k = 1), 234,864 (k = 2), 671,991 (k = 5), 1,502,572 (k = 9), 2,212,583 (k = 17); least squares 7,709 + 136,943 per seam.
A seam costs the root-to-leaf paths of output and input (objects read cold: 2.1k + 2.6k gas each),
the equal siblings skipped beside them, and the comparison of the leaf it falls in (both N2R:
248 bits, 124 nucleotides, per step, about 1k gas), so it varies with the leaf's length (1-16 kb).

**Crossover.** An undisputed claim + finalize costs 404,269 here (417,741 in b4). Measured, the certificate
costs less for a single edit (283,758) and more from **k = 2** scattered edits on (424,717; against b4's
figure also from k = 2); each further edit adds about 113,692 (the slope above). Below the crossover the
certificate is also final at once, with no bond, challenge window or watcher (THEORY §9.4); above it
the certificate still fits a block with a wide margin (64 records, the bound: 7,571,396 gas). If the output
is to be read on chain, both paths upload its new objects (column above), which dominates either way;
a full upload of the edited sequence costs hundreds of millions to billions of gas.

## Direct attestation (measured)

* slice, 50,000-symbol output: 37,014,905 gas (740.3 per symbol).
* apply (SNV), 2,000,000-symbol output: 1,543,846,850 gas (771.9 per symbol).

These per-symbol costs give the *est.* column: direct attestation of a 2-Mb output already
needs more than the 1B gas we allow a call, and of chr21 tens of billions; the certificate stays
flat in the length.

## Limits

* `attest` takes at most 8 inputs (CONCAT) and an APPLY delta of at most 64 records (`MAXREC`);
  denser deltas stay optimistic. `verify_pieces` takes at most 129 pieces and 4,096 literal codes.
  Trees up to 32 levels per side (any sequence below 2^64 symbols has fewer).
* Calldata: `attest` is under 0.5 kB (op, at most 8 ids, at most 64 parameter bytes, the output id);
  `verify_pieces` at most about 21 kB (129 pieces x 128 bytes + 4,096 literal bytes), far below
  GenesisL1's 1 MB transaction limit. The output's new objects are uploaded beforehand in ordinary
  transactions: one object per call for a few objects (as here), or `put_leaves` / `put_nodes` batches
  (at most 64 leaves or 256 nodes, 1 MB, each; a batch call carries 1.3-2M gas of memory for its
  argument array, so batches pay off from a handful of objects on).
* Objects read per call are bounded only by gas: per seam the paths of output and input, the
  re-cut leaves and the equal siblings skipped beside the path. Inside an anchor-free stretch (runs
  of N, homopolymers) the re-cut runs to the stretch's end (THEORY Prop. 8), so a seam there costs
  O(stretch) symbols compared; edit positions above are drawn outside runs of N.
* Fixed costs per call: memory (about 0.1 MB, ~30k gas), the receipt's storage slot (22k), the
  output, input and delta headers (a few cold reads).
* Measured: every certify, upload, register, claim and finalize figure and the two direct
  attestations above. Estimated: full uploads (gas per base x length) and the other direct
  attestations (gas per symbol x length).
