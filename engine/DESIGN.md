# gl1-seq 4: the optimized pipeline and its benchmark

This note specifies gl1-seq 4: the Rust engine (`engine/`, binary `gl1seq`), the declared semantics it
implements (`align/minimap2-sr/4` and its predecessor `/3`, `call/bcftools-mpileup/4`), how a run
checks its own output, and the benchmark (`bench/v4/`) that compares it with full recomputation and
with lift-over and region re-mapping tools on one machine. Version 4.1 adds `/4` (§2.5): pairs whose
minimizers the update only removed are reused from what the original mapping reported about itself;
5.0 adds `/5` (§2.7), which asks where a minimizer's occurrences lie; engine 5.1 adds `/6` (§2.8), which
asks the same of the anchors minimap2 can make, with each anchor's own alignment reach, and reads where
the original mapping's ties lay (minimap2 2.28-gsq-ht5). Python (`gl1seq`, `gsq`) keeps everything that is
proven: certificates are verified there once per update and exported as a plan the engine reads.

## 1. Principles

1. **Exactness is the product.** For every run the engine's outputs must equal full recomputation
   record for record: the BAM's records in the same order with the same @SQ and @RG lines, every
   VCF record in every field and the same header. Each benchmark run compares them and reports the
   first difference if there is one.
2. **Determinism.** Every output byte of the engine is a function of its inputs and parameters,
   never of the thread count, scheduling or timing. Parallel stages split work into numbered units
   and reassemble them in order.
3. **Fairness.** Every arm runs on the same machine, from the same original analysis, with the same
   resource rule (§6.1), the same inputs and the same tool builds. A step that is not specific to
   reuse (mapping, sorting a large unsorted stream, calling a region, compressing a BAM) runs with
   the same program and options in every arm that has it. Each competitor runs in its best
   configuration on that machine, including parallelism the tool itself lacks when the work splits
   without changing its result (CrossMap, §6.2), and every engineering improvement that is not reuse
   (tiled parallel calling, piping the mapper into the sorter, writing the index while sorting) is
   given to the full-recomputation baseline too.
4. **Nothing proven is moved out of Python.** The engine never verifies a certificate; it reads a
   plan derived from verified certificates, bound to them by SHA-256.

## 2. Alignment reuse: `align/minimap2-sr/3`

### 2.1 Statement

Let `I` and `I'` be minimap2 indexes (`-x sr`, k = 21, w = 11) of the old reference `R` and the new
reference `R'`, related by verified certificates (one per changed sequence). Define, per changed
sequence:

- *old zones* `Z ⊂ R`: the touched k-mer ranges (k-mer starts covered by other than exactly one copied
  piece) widened to `[a − W, b + k − 1 + W)`, and every seam `x` of a copied piece widened to
  `[x − W − k, x + W)` (exactly the zones of `align/minimap2-sr/2`, W = 2,000), plus the pre-images
  of the new zones;
- *new zones* `Z' ⊂ R'`: the k-mer starts of `R'` not inside one copied piece, widened the same way,
  every seam of a copied piece in `R'` widened the same way, plus the images of the old zones;
- *moved ranges* `V ⊂ R` (pieces copied to another position) and their images `V' ⊂ R'`.

Let `n(h)` and `n'(h)` be the number of positions `I` and `I'` store for minimizer hash `h`, and
`T = max(max_occ, max_max_occ)` (5,000 for `-x sr`). Then

- the **block set** `B = {h : I stores h at a k-mer overlapping Z, or I' stores h at a k-mer
  overlapping Z'} \ E`,
- the **moved set** `M = {h : I stores h at a k-mer overlapping V, or I' at one overlapping V'} \ E`,
- the **exempt set** `E = {h : n(h) > T and n'(h) > T}`.

For a read, let `Q(read)` be the hashes of its *candidate minimizers*: every valid k-mer that is
minimal (by minimap2's hash) among the valid k-mers of some window of w consecutive k-mer
positions containing it. `Q` is a superset of the minimizers `mm_sketch` emits for the read (§2.3),
so computing it never requires reproducing minimap2's handling of ties, ambiguous bases or read
ends. `Q` is taken on the strand minimap2 sketches: the sr preset's `pe_ori` is FR, so `worker_for`
(map.c) reverse-complements read 2 before `mm_sketch`, and `mm_sketch` treats the two ends of a
sequence differently (§2.3), so the candidates of one strand do not cover the minimizers of the
other. The engine uses `Q(r1) ∪ Q(rc(r2))`, the strands minimap2 sketches (5.0; 4.2.1 added `Q(r2)`
as well, a superset, and 4.1 used `Q(r1) ∪ Q(r2)`, which on NA12878 missed one pair's poly-G
minimizer, CHANGES 4.2.1). A read **pair** is reused when

1. `Q(r1) ∪ Q(rc(r2))` has no element in `B`;
2. for a certificate that moves coordinates: under the *stationary* rule, no element in `M`; under
   the *tie-free* rule, either no element in `M` or the pair's tie report from the original mapping
   (`ht` bits & mask, the minimap2 tie report of 3.3a4, Proposition 21) is empty;
3. the pair has at most `mid_occ` (1,000) candidate minimizers (minimap2's query-side filter
   `mm_seed_mz_flt` cannot act).

Otherwise it is re-mapped. A reused pair keeps its old records, moved into the new coordinates
through its piece (positions, mate positions, template length, `SA` positions, `bin`).

### 2.2 Why it holds (declared semantics)

The argument extends `align/minimap2-sr/2` (THEORY §14.3) from k-mers to the objects minimap2
actually uses: query minimizers looked up in an index that stores reference minimizers with their
occurrence lists. It rests on minimap2 2.28's source; every step below names the function.

1. *Same occurrence lists.* For `h ∉ B`, every position where `I` stores `h` is outside `Z`, so its
   k-mer lies inside one copied piece, at least W from the piece's ends; the minimizer windows
   around it (w + k − 1 = 31 bases) are identical in `R'`, so `I'` stores `h` at the image, and the
   image is outside `Z'`. Symmetrically for `I'`. Hence `h` has the same occurrence list in both
   indexes up to translation, and `n(h) = n'(h)`. Hashes stored nowhere are dropped in both runs
   (`mm_seed_collect_all` keeps `t > 0` only).
2. *Same seeds and filters.* Seeds are the query minimizers with their counts. In the first pass
   (`collect_seed_hits_heap` with `max_occ = mid_occ = 1000`; `mm_seed_select` runs because
   `occ_dist > 0` and `max_max_occ = 4095 > 1000`), a seed with `n > 4095` is always filtered, and
   which seeds of count ≤ 4095 the per-streak heap keeps does not depend on the exact counts of
   seeds above 4095: such a seed is larger than every seed of count ≤ 4095, so it never displaces
   one, and a streak's boundaries depend only on which seeds exceed `mid_occ`. In the re-chaining
   pass (`max_occ = 5000`, plain filter because 4095 < 5000) seeds above 5000 are filtered. So a
   hash in `E` is treated alike in both passes of both runs, whatever its counts, and every other
   seed of an unblocked pair has equal counts in both runs: the filtered set, `rep_len` (computed
   from filtered seeds' query spans), `mini_pos` and the anchors (translated) are equal.
   "Treated alike", not "filtered" (5.11; versions up to 5.10 said filtered, which an outside
   review showed to be wrong for one case): `mm_seed_select` returns at once when a read has no
   or one matching seed, before it filters anything, so a read whose only matching seed is a hash
   of `E` keeps that seed in the first pass, and its `rl` tag is 0 where a second matching seed
   would have made it the seed's length. The number of matching seeds is the same in both runs,
   because a seed matches when its count is above zero and every seed of an unblocked pair has
   equal counts or is in `E` in both; so the early return is taken in both runs or in neither. A
   pair that gains or loses a matching seed has a candidate whose count changed and is not
   unblocked. `engine/tests/targeted.py` (`seed_filter`, a stage of E7) builds this case: a
   minimizer with 6,001 copies beside one with a single copy, the single copy masked or restored
   (the pairs are re-mapped, for the changed candidate), and one of the 6,001 copies masked (the
   pairs are reused, and their records, `rl` included, equal full recomputation's).
3. *Same alignments.* Every anchor lies outside the zones, so the reference within W − k of it is
   unchanged; chaining (gap ≤ 100), extension (band 100, z-drop 100), pairing (≤ 800 bp) and
   `mm_est_err` read nothing farther. Candidate loci that straddle a seam of either reference lie
   within W of it and are in the zones.
4. *Coordinates.* Under a certificate that moves coordinates, anchors in moved pieces change order
   relative to other loci; minimap2 orders equal candidates by position-dependent hashes and by
   position (THEORY §14.4-14.6). The stationary rule re-maps every pair with a candidate minimizer
   stored in a moved piece; the tie-free rule re-maps such a pair only when the patched minimap2
   reported a tie for it in the original mapping. Both rules are the 3.3a4 rules with k-mers
   replaced by stored minimizers; `E` applies because an exempt hash never yields an anchor.

The pairs `/3` reuses are a superset of those `/2` reuses (a stored minimizer is a k-mer, and `E`
only removes hashes), so `/3` re-maps fewer pairs. Like `/2` it is a *declared* semantics: it
assumes minimap2 is deterministic with fixed parameters and reads the reference only as stated.
Every benchmark run tests it against full recomputation, and every production run audits it (§5).

### 2.3 Candidate minimizers

`mm_sketch` keeps a circular buffer of the last w k-mer positions (an invalid position, one whose
k-mer contains a non-ACGT base or is shorter than k, holds +∞) and emits the buffer's minimum when
it changes or leaves the buffer, with all equal copies at the first window and after a rescan, and
copies of the old minimum of window `[i − w, i − 1]` when position `i − w` was not yet valid. Every
emitted k-mer is therefore the minimum of a window of w consecutive positions whose positions after
the first are valid, or of the read's last window, which `mm_sketch` flushes whatever it holds. The
engine marks exactly those minima, with every equal copy. For a read of A, C, G and T only (the
usual case, `scan_clean`; engine 5.4) it takes each window's minimum from blocks of w positions (a
window of w consecutive positions is a block or spans two neighbouring ones, so its minimum is the
smaller of the suffix minimum at its first position and the prefix minimum at its last: van Herk,
Gil and Werman), and marks a position when its hash equals the largest minimum of the counted windows
that hold it (every such window has a minimum at most the position's hash, so equality holds exactly
when the position is the minimum of one of them, ties included), the largest found the same way with
maxima. No branch depends on the hashes; on reads of 150 bases it takes about half the time of the
monotone deque it replaces, which `scan_general` (ambiguous bases, short reads) still uses: a deque of
positions whose hashes do not decrease from front to back gives each window's minimum, and every
position of the window that holds it is in the deque's front run (a position leaves the deque only
for a strictly smaller later hash). The two give the same candidates in the same order (tests
`clean_scan_equals_general_scan`, `clean_scan_ties_and_lengths`; on the stand-in, 5.4's decisions
are 5.3's for every pair). Engine 5.6, built for a CPU with AVX2, takes the same minima and maxima
from a ladder instead (`scan_ladder`): a window of w positions is covered by the two windows of p
positions at its ends (p the largest power of two not above w), the minima over 1, 2, 4, ..., p
positions come one from the other in log2(p) whole-array passes, and the largest counted minimum
over the windows holding a position comes the same way from the windows' minima written w − 1 places
to the right between zeros; passes over whole arrays are what the compiler turns into vector code
(39% fewer instructions than the block extrema on the stand-in's reads; without AVX2 the block
extrema run, being faster there). Tests compare it with the block extrema, the deque and the general
scan (`ladder_scan_equals_clean_scan`, `ladder_scan_ties_and_lengths`). With k = 21 (odd) no k-mer equals its reverse complement, so
minimap2's skipping of symmetric k-mers never applies; the engine refuses even k.
`engine/tests/sketch_check.py` checks the superset property against minimap2's own `sketch.c` on
1.56 million sequences (random, ambiguous bases, lower case, tandem and interspersed repeats, very
short sequences, real reads) at several k and w.

The property is per sequence and per strand. The first-window case copies the minimum of positions
`[k − 1, k + w − 3]` (w − 1 k-mers) before position `k + w − 2` is compared, so `mm_sketch` can emit,
at the start of the strand it reads, k-mers that are the minimum of no whole window; the engine
covers them as minima of the window whose first position is invalid, but only at the start of the
strand it is given. A read that ends in a homopolymer (a NovaSeq poly-G tail) is exactly this case
on the other strand: on NA12878 read 2 of pair `A00296:43:HCLHLDSXX:3:1621:27444:32268` ends in
26 G; minimap2 reads it reverse-complemented, emits `CCCCCCCCCCCCCCCCCCCCC` from the first window
(a smaller hash lies at the eleventh position), and the engine, reading the given strand, found the
smaller hash in the read's last window. The poly-C minimizer seeded both of the read's tied 27-32
base placements (chain scores 25 and 25, chrX and chr1:204.4M, the latter in a moved piece of the
rearrangement); the pair was reused and full re-mapping placed it on chr1 (4.1 campaign, E1
rearrange: the first differing record of both rules' merged BAMs, 52,029,086 of 761,718,891; calls
identical; whether other pairs differ is settled by re-running the arms with this engine,
`bench/v4/recheck_arm.py`). `kmer.rs` `pair_candidates` takes read 2 on both
strands; its tests check the pair's sets against the line-by-line port of `mm_sketch` on minimap2's
strands (read 1 as given, read 2 reverse-complemented), with homopolymer tails at both ends.

### 2.4 Index facts the engine checks

`gl1seq prep` reads both `.mmi` files itself (format `MMI\2`) and refuses to run when their `w`, `k`,
`b` or flags differ, when an index uses homopolymer compression, or when sequence names, order or
lengths differ from the plan. The benchmark runs minimap2 with `-ax sr` and no option that changes
`mid_occ`, `max_occ`, `max_max_occ`, `occ_dist` or `q_occ_frac` from the `sr` preset, in every arm.

### 2.5 Removed anchors: `align/minimap2-sr/4` (4.1)

Under `/3` a pair is re-mapped when any of its candidate minimizers is stored in a zone of either
index. Most such pairs come back unchanged (99.7% of them on NA12878 under the FixItFelix masks):
their minimizers are repeats, stored at many loci, one of which the update masked. `/4` reuses a pair
when the update only *removes* anchors from it and the removed anchors cannot have mattered, which it
decides from a report the original mapping writes about itself.

**Sets.** With the zones, `n`, `n'` and `E` of §2.1,

- the **near set** `N = {h : I' stores h at a k-mer overlapping Z'} \ E`;
- the **vanish set** `V = {h : I stores h at a k-mer overlapping Z} \ N \ E`, each with `n(h)`, `n'(h)`
  and the old-zone positions where `I` stores it (`prep` writes `N.hset` and `V.vmap`).

For a pair with no candidate in `N`, every anchor of the original run that lies in an old zone has its
hash in `V` (an `E` hash yields no anchor in either pass) and is absent from the new run, and every
other anchor is the same in both runs (§2.2, 1). Call the former the *removed* anchors. A removed
anchor lies within the minimizer window context (`mm_sketch` reads less than 2(w + k) bases around a
k-mer) of a changed base or a seam, since otherwise `I'` would store its hash at the image of its
position, inside `Z'`, and the hash would be in `N`. Zones extend W = 2,000 beyond every changed base
and seam, and chaining never links anchors more than `max(800, bw)` apart
on the reference (`max_frag_len`; `mg_lchain_dp`'s `max_dist_x`), so every anchor within chaining
distance of a removed anchor is itself removed. The removed anchors form **clusters** that no other
anchor of either run comes within chaining distance of.

**The report (minimap2 2.28-gsq-ht4, `bench/minimap2_ht`).** On the first SAM record of each pair:
`hf:B:I,bits,flags,(rid,rs,re)...`, removed with the `ht` tags by `gl1seq original-tee`, which writes
them per pair to `SAMPLE.foot` (`engine/src/foot.rs`). The intervals are the reference spans of every
chain `chain_post` kept (the candidates that go on to alignment) and of the chain the re-chaining test
read (the best chain of the first pass). The bits add to the tie report (§2.1): the re-chaining pass
ran (2048); the first pass's seed selection ranked frequent seeds by count, i.e. a streak with
`max_high_occ > 0` in `mm_seed_select` (4096); `mm_gen_regs` sorted more than 64 chains with two of
one key (8192); `mm_select_sub_multi` dropped a candidate while a child had a primary other than the
first (16384); two chain ends of equal score under `mg_chain_backtrack`'s unstable sort (more than 64
ends) share an anchor on their backtracking paths (32768); and, from ht2, two anchors at one
reference position (32).

**Statement.** A pair with a candidate in `V` and none in `N` (and, under a certificate that moves
coordinates, none in `M`) is reused when its report exists and is not stale (§2.6), and

1. every candidate `h ∈ V` has `n'(h) ≥ 1`; if `n(h) > mid_occ` then `n'(h) > mid_occ`, and, when the
   first pass ranked frequent seeds (4096), `n(h) > max_max_occ` and `n'(h) > max_max_occ`; if the
   re-chaining pass ran (2048), `n(h) ≤ max_occ`;
2. no two anchors met at one reference position (32);
3. either (*footprint*) bits 32768, 8192 and 16384 are clear and no interval of the report overlaps an
   old zone, or (*isolation*) no two old-zone positions of candidates in `V` whose seeds are kept in a
   pass that ran (count ≤ `mid_occ`; any count up to `max_occ` when the re-chaining pass ran) lie on
   one sequence less than W apart.

Otherwise it is re-mapped. `/4` reuses every pair `/3` reuses (a pair with no candidate in `B = N ∪ V`
is decided as in `/3`).

**Why it holds** (minimap2 2.28, `-x sr`, read with the functions named).

1. *Seeds.* `mm_seed_collect_all` keeps the same seeds in the same order (condition 1: no count
   becomes 0). Each seed keeps its side of `mid_occ`, so the high-occurrence streaks of
   `mm_seed_select` are the same; with no selection by count (bit 4096 clear) every seed above
   `mid_occ` is filtered in both runs, and with one, a seed whose counts both exceed `max_max_occ` is
   filtered and never displaces a seed of count ≤ 4095 (§2.2, 2). In the re-chaining pass (plain
   filter at `max_occ`) every seed of `V` is kept in both runs. The filtered set, `rep_len` and
   `mini_pos` are equal, and in each pass the new run's anchors are the original's less the removed
   ones.
2. *Anchor order.* `collect_seed_hits_heap` merges occurrence lists with a heap that compares
   positions only; with no two anchors at one position (condition 2) the order is the sort by
   position, so the new run's array is the original's with the removed anchors deleted.
3. *Chaining.* In `mg_lchain_dp` an anchor's window, `st`, `max_iter` cap, skip counts and the
   `max_ii` shortcut involve only anchors within `max_dist_x` on its sequence and strand, so the
   scores `f` and predecessors `p` of every kept anchor are the same (the `max_ii` carried out of a
   cluster is more than `max_dist_x` behind the next kept anchor, and is recomputed in both runs).
   `mg_chain_backtrack` sorts the chain ends with `f ≥ min_chain_score`: up to 64 ends by a stable
   insertion sort, so the kept ends keep their relative order; above 64 by an unstable in-place radix
   sort, whose order among equal scores can change when ends are removed, but only ends that share an
   anchor on their backtracking paths can then claim it in another order (bit 32768 clear). Paths
   never cross between a cluster and the kept anchors. So the chains of kept anchors are the same;
   `compact_a` orders chains by their first anchor, all distinct (condition 2). Under isolation no two
   removed anchors are within chaining distance, a lone anchor scores its span k = 21 below
   `min_chain_score` = 25, and no removed anchor reaches the sort at all.
4. *Re-chaining test.* It reads the first chain of maximal score in target order. Under footprint
   that chain lies outside the zones, so it is a chain of kept anchors and the same in both runs
   (equal scores among kept chains keep their order); under isolation the chains are the same.
5. *Candidates.* Every chain the original run kept in `chain_post` lies outside the zones
   (footprint), so chains of removed anchors were all dropped there: they were not primaries (a
   primary is always kept), so no other chain's parent changes (`mm_set_parent` compares a chain only
   with primaries); `mm_select_sub_multi` decides a chain from itself and its parent, a dropped chain
   only increments the secondary count once the cap is reached, and with bit 16384 clear every child
   reads the first slot, which compaction never overwrites; `mm_gen_regs` orders regions stably up to
   64, and above 64 by keys that do not tie (bit 8192 clear). The subscores and `n_sub` that
   `chain_post` wrote are dropped: `mm_seg_gen` builds the per-segment regions afresh from the kept
   regions and their anchors.
6. *Alignment.* From `mm_seg_gen` on, minimap2 reads the kept regions, their anchors, `rep_len`, the
   read and the reference within a few hundred bases of the kept regions, all equal (the kept regions
   lie outside the zones); so the records are equal (§2.2, 3).

`/4` is a declared semantics like `/3`, and it also rests on a *reported* condition (THEORY §14.9):
that the report is complete for the decisions it covers. `bench/minimap2_ht/harness` checks the bits
on hand-made inputs (`backtrack_order.c`: ends of equal score sharing a prefix, flagged by 32768 in
both orders), and the benchmark compares every run with full recomputation and audits reused pairs
(§5).

### 2.6 Chains of updates

A pair reused by `/4` has the same mapping on the intermediate reference, and its report stays true
for it: the kept chains and the re-chaining test's chain are the same, and each condition the report
clears for the original run (no tie at one position, no tie among sorted ends sharing an anchor, no
tie among more than 64 regions, no stale parent read) also holds on the subset of anchors, ends and
regions the intermediate run has. A pair the step re-mapped has no report (the update's re-mapping
uses stock minimap2): the next step's classify takes the step's `remap.bits` as `--unreported`, and
re-maps such a pair if it has a candidate in `V` (E6). The footprints are positions on the original
reference, so they serve the next step only when the step kept coordinates (masks, substitutions);
after a step that moved them, the next step uses `/3` (the campaign passes no footprints on). The
engine cannot tell from the file which reference its positions are on: the caller keeps that rule.

The tie bits are a report too (5.11). The tie-free rule lets a pair in a moved piece keep its
records when the original mapping met no tie; a pair an earlier step re-mapped has a mapping the
tie report says nothing about. Up to 5.10, classify read such a pair's original tie bits, and the
campaign dropped the unreported set after a step that moved coordinates. From 5.11 a pair in
`--unreported` has no tie report under any rule (`tie_bits` answers "no report", which the tie-free
rule treats as a tie), the block rule takes `--unreported` as well, and the campaign hands every
step the union of the pairs all earlier steps re-mapped. E12 runs a move after a move on real
reads under both moving rules, and `targeted.py` (`chain_moves`) small chains of both kinds.

### 2.7 Local reuse: `align/minimap2-sr/5` (5.0)

Under `/4` a pair with a candidate the new index stores in a new zone is re-mapped whatever that
occurrence does. On NA12878 under the FixItFelix masks that is 13.2 of the 16.7 million pairs `/4`
re-maps (79%), and 98% of the records re-mapped come back unchanged: the candidates are repeats with
one occurrence in the 2-kb margin of a mask. `/5` asks where the occurrences lie, not whether one does.

**The zone map** (`prep`, `Z.zmap`, `engine/src/zmap.rs`). For every hash `h ∈ B`: `n(h)`, `n'(h)`; its
zone positions in `I` and in `I'`, each with the distance of its k-mer from the nearest *change* of
that reference; and whether its occurrence list *changed*. An old zone position is *stable* when
the pieces copy its k-mer exactly once, onto a new zone position no other old zone position maps to
(that new position is stable too); a non-stable old position is *removed*, a non-stable new position
*added*, and the list changed when one of them exists or `n(h) ≠ n'(h)`. A non-stable position is
itself a change: its distance is 0, so it is inner. (A substitution's non-stable positions lie
within `2(w + k)` of it anyway; a duplicated piece's second copy does not lie near any piece
boundary, and its anchors make a new chain, a new tie: adversarial seed 502 under the tie-free
rule kept such a pair, and merge stopped on its guarantee check before this rule.) The changes of a reference are the bases no piece copies in
place, every piece boundary inside it, and an end a piece does not continue (`Cores::of`, computed
from the plan's pieces; taking every boundary can only add changes). `prep` checks, for every hash
whose counts it reads from both indexes, that `n(h) − |old zone positions| = n'(h) − |new zone
positions|` (outside the zones both indexes store the same positions, §2.2, 1), and stops otherwise.

**Statement.** For a pair with longer read length `L`, let `D = 2L + bw + 2(w + k)` (464 for 150-base
reads, `bw` = 100), and call a zone occurrence of a candidate *inner* when its distance from a change
is at most `D`. The pair, with a candidate in `B`, is reused when

1. every candidate whose list changed has `n ≥ 1` and `n' ≥ 1`, keeps its side of `mid_occ`, keeps it
   among counts above `mid_occ` too when the first pass may rank seeds by count (report bit 4096, or
   no report) unless both counts exceed `max_max_occ`, and keeps its side of `max_occ` when the
   re-chaining pass may run (bit 2048, or no report);
2. while a list changes, no two anchors can meet at one reference position (bit 32 clear; without a
   report, no hash appears twice among the pair's candidates);
3. in each index, no inner zone occurrence lies within `R` = 800 of another zone occurrence of a
   candidate, each occurrence counted once per time its hash appears among the candidates, and the
   occurrences of a seed that every pass that runs filters (report bits) left out;

or, when condition 3 fails, (*footprint*) its candidates have no added position, the report exists
and is current, no kept chain and not the re-chaining test's chain overlaps an old zone, and bits
32768, 8192 and 16384 are clear (conditions 1 and 2 hold). Otherwise it is re-mapped (reasons
`local_cluster`, `local_standing`, `local_duplicate`; `local_long_read` when `D + R > W`). Then a
certificate that moves coordinates is decided by the moving rule as in `/3`.

**Why it holds** (minimap2 2.28, `-x sr`).

1. *Seeds* are equal in both runs as in §2.5, 1: lists change only for hashes in the zone map, and
   condition 1 keeps every changed seed on the same side of every filter that runs (`mm_seed_select`'s
   streaks depend only on which seeds exceed `mid_occ`; a seed above `max_max_occ` never displaces one
   below it; the re-chaining pass filters at `max_occ`). `rep_len` and `mini_pos` are equal.
2. *Anchor order.* The heap of `collect_seed_hits_heap` orders equal positions by its own state, which
   a changed list can alter; condition 2 removes equal positions (one position stores one hash, so two
   anchors at one position come from one hash twice in the query).
3. *No chain holds an inner anchor.* `mg_lchain_dp` links an anchor only to anchors within
   `max_dist_x` on its sequence (`max_frag_len − qlen_sum`, at most 800 for `-x sr`), and a chain needs
   two anchors (`min_cnt` 2; one scores k = 21 < `min_chain_score` 25). Every occurrence within 800 of
   an inner one lies within `D + 800 ≤ W` of a change, so it is a zone occurrence, which condition 3
   counts; mates' anchors at one position can chain (`comput_sc` allows `dr = 0` across segments),
   hence the multiplicity. So in each run every inner anchor is a lone anchor, outside every window
   of every other anchor; it changes no score `f`, no predecessor, no window cap.
4. *Every chain is the same, and so is its alignment.* A chain's anchors are then all outer: stable
   positions at more than `D` from every change, present in both runs at corresponding places. Its alignment reads the reference between consecutive
   anchors of one segment (at most `L + bw` apart, so a change between them would leave one of them
   within `(L + bw)/2 < D`) and at most `L + bw` beyond its end anchors: no changed base. With the
   same chains, `chain_post`, the alignments, pairing and MAPQ (chain scores, `rep_len`) are the same.
5. *Footprint.* With no added anchor, the new run's anchors are the original's less the removed ones,
   all within `2(w + k)` of a change; the original's kept chains and the re-chaining test's chain lie
   outside the zones, farther than 800 from every removed anchor, so their anchors' windows and scores
   are the same, and §2.5, 3-6 apply: a chain in a zone loses anchors, its DP score can only fall
   (`f` is a maximum over predecessors), it was dropped and stays dropped, and dropped chains change no
   kept chain, sort or parent.

`/5` reuses every pair `/3` reuses, and every pair `/4` reuses by its footprint case (a pair with
candidates in `V` only has no added position). It is a declared semantics with a reported condition,
like `/4`, and every benchmark run compares it with full recomputation; pairs it reuses are audited at
the higher rate `audit_vanish_fraction`. On the chr21 stand-in (real reads) it re-maps 7.0% of pairs
under 300 scattered substitutions where `/4` re-maps 33.1%, 30.4% instead of 38.9% under scattered
indels (tie-free), and the same 4.30% under the B20 masks, whose re-mapped pairs lie in the masked
copies themselves; `bench/v4/dryrun_rule.py` measures it on a campaign's own data before a campaign.

### 2.8 Anchors, not occurrences: `align/minimap2-sr/6` (engine 5.1)

`/5` decides from occurrences: a zone occurrence of a candidate is *inner* when it lies within
`D = 2L + bw + 2(w + k)` of a change, and must have no other zone occurrence within `R` = 800. Each of
those numbers is a bound on something minimap2 computes exactly, and for a read pair the engine knows
enough to compute it too. `/6` decides on the anchors themselves.

**Candidate instances** (`kmer.rs`, `pair_instances`). A candidate minimizer is taken with its
*instance*: segment (0 for read 1, 1 for read 2 reverse-complemented, the strands minimap2 sketches),
strand `z` (minimap2's: 1 when the reverse complement of the k-mer is the smaller, the one hashed) and
the k-mer's last base `q` in that segment. The instances cover minimap2's minimizers instance by
instance (test `pair_instances_cover_minimap2s_instances` against the port of `mm_sketch`). An instance
and an occurrence of its hash (position word with strand `s`, as the index stores it) make an anchor of
strand `z ^ s` at the occurrence's position (`collect_seed_hits_heap`: forward when the strands agree).

**The zone map of prep 5.1** (`GL1ZMAP2`, `zmap.rs`). Per zone position: minimap2's position word (with
the strand), the distance `dl` from the k-mer's first base back to the nearest change of that
reference on its left and the distance `dr` from the base after the k-mer to the nearest change on
its right (a window `[first − a, last + 1 + b)` meets a change exactly when `a > dl` or `b > dr`,
`Cores::dist_lr`), a flag *inner for every anchor*: a position that is not stable (§2.7) or whose
k-mer lies over a change, and a flag *unstable* for the former (an anchor the update removes or adds;
a stable k-mer over a change, which overlapping pieces such as a tandem duplication make, is kept).
Per changed hash: the *divergence predecessor*, the last position before the
first place where the old and new occurrence lists, in minimap2's order, differ (below).

**Alignment reach of an anchor.** With `-x sr`, `mm_align1` (align.c) aligns a region from the longest
stretch of its anchors on one diagonal (`mm_max_stretch`): it reads the reference between the stretch's
first k-mer start `rs` and last k-mer end `re` (ungapped, then re-aligned with the same target if
z-dropped), and extends to `[rs − l(qs), rs)` on the left and `[re, re + l(qlen − qe))` on the right,
where `qs`, `qe` are the stretch's query start and end in the segment, on the strand aligned, and
`l(n) = n + ⌊(n·a + end_bonus − q) / e⌋` when `n·a + end_bonus > q`, else `n` (`sr_reach`; with
`a` = 2, `end_bonus` = 10, `q` = 12, `e` = 2: `l(n) = 2n − 1` from n = 2). `mm_update_extra` reads within
that window; a region split by z-drop is aligned again from its own stretch; the inversion re-alignment
reads between two parts of one chain. So for an anchor whose instance has `u` query bases before its
k-mer and `v` after it on the strand aligned (forward: `u = q − k + 1`, `v = L − 1 − q`; reverse: the
segment's reverse complement, `u = L − 1 − q`, `v = q − k + 1`; minimap2's `mm_seg_gen` gives each
segment's anchors those coordinates), no alignment of a chain holding it as an end of its longest
stretch reads beyond `[x − k + 1 − l(u), x + 1 + l(v))`. Between two anchors of one stretch, the earlier
one's window reaches the later one (`l(v) ≥ v` covers the diagonal gap). An anchor is **inner** when
its position is inner for every anchor or a change lies within its window (`dl < l(u)` or
`dr < l(v)`); else **outer**. This window is at most `2L − k` wide (279 bases for 150-base reads, about
`l(n)` on each side) where `/5`'s inner region was `2D` (928).

**Chaining reach.** `mg_lchain_dp` keeps an anchor's window to anchors of its strand and sequence within
`max_dist_x = max(max_frag_len − qlen_sum, max_gap, bw)` (mm_map_frag; mg_lchain_dp), 500 for a pair of
150-base reads, where `/5` used 800 for every pair.

**Statement.** For a pair with lengths `L0`, `L1` and a candidate in `B`, let
`X = max(800 − (L0 + L1), 100)`. The pair is reused when

1. every candidate whose occurrence list changed keeps its standing (§2.7, 1);
2. while a list changes, minimap2's heap orders every tie that can matter as in the original run:
   with a gsq-ht5 report and no candidate in a moved piece, in each chaining pass that ran, the last
   group of anchors at one position that has another anchor of its strand within `X` lies strictly
   before the smallest divergence predecessor of the changed candidates that pass may keep (count at
   most `mid_occ`, or `max_max_occ` when bit 4096 shows a selection by count, in the first pass;
   `max_occ` in the re-chaining pass); with a gsq-ht4 report, no two anchors at one position (bit 32);
   without a report, no hash twice on one strand among the candidates;
3. in each index, no inner anchor has another anchor of its strand on its sequence within `X`,
   counting every instance of every candidate with every zone position of its hash (an occurrence
   with two instances of one strand is two anchors at one position) and leaving out seeds that every
   pass that runs filters (report bits);

or, when condition 3 fails, (*footprint*, `/5`'s case tightened) its candidates have no added
position, the report exists and is current, no kept chain and not the re-chaining test's chain
overlaps an old zone, bits 32768, 8192 and 16384 are clear, no group of anchors at one position is not
alone (with ht5: no tie position in either pass; with ht4: bit 32 clear), and no anchor the update
keeps lies within `X` of an anchor it removes (an unstable old position; old index, same strand and
sequence). Otherwise it is re-mapped (`local_cluster`, `local_standing`, `local_duplicate`;
`local_long_read` when `X + 2·max(L0, L1) + 2(w + k) > W`).

*The moving case.* For a certificate that moves coordinates, a pair reused above with a candidate in
`M` is then decided by the moving rule as in `/3` (stationary: re-mapped; tie-free: re-mapped when the
report shows an order-dependent decision), and under the tie-free rule it is re-mapped (`local_seam`)
when, in either index, a change lies between two of its outer anchors on one sequence (of either
strand) at most `S = max(L0 + L1 + X, X + k + 2·l(Lmax − k))` apart (1,035 for two 150-base reads), or
when `S + k > W`.

**Why it holds** (minimap2 2.28, `-x sr`).

1. *Seeds* are equal in both runs as in §2.7, 1.
2. *Anchor order.* `collect_seed_hits_heap` builds a heap of the seeds' first occurrences (seeds in
   query order) and pops the smallest position word, replacing it by that seed's next occurrence; it
   compares positions only, so two seeds' equal words (two instances of one hash: a *tie*) leave in an
   order set by the heap's arrangement. Both runs hold the same seeds in the same order (condition 1)
   with the same lists except the changed ones, and outside the zones and at stable positions copied in
   place both lists hold the same words (a hash with a position in a moved piece is in `M`, and the
   rule does not use the report then). So both heaps make the same moves, pop for pop, until one pops
   the predecessor of a changed list's first difference, whose replacement differs: the first
   difference is at the smallest unstable word `d` of either list, and every word before it is common,
   so that predecessor is the word before `d` in `d`'s own list (prep computes it from each zone
   position's predecessor in its list; a list that differs from its first word gives none, and no tie
   is ordered). Every tie popped before the smallest predecessor among the changed seeds a pass keeps
   is ordered as in the original run. A tie after it may be ordered otherwise, but a *group alone* (no
   other anchor of its strand within `max_dist_x`) cannot matter in either order: its anchors link only
   to each other (same position: across segments only, `dr = 0`, score 1), so it scores at most
   `k + 1 = 22 < min_chain_score`, holds no other anchor's window, and the `max_ii` it leaves is more
   than `max_dist_x` behind the next anchor (recomputed). A group near an inner anchor fails condition 3,
   so a group alone in the original run is alone in the new run too. gsq-ht5 reports, per pass, the
   last group that is not alone (`bench/minimap2_ht`, harnesses `tie_groups.c`: inside an overlapping
   pair the order changes the chain in 9 of 236 configurations, a group alone in none of 7,128;
   `ht5_report.py`: the reported tie lies at the overlapping locus, not at a later lone copy).
3. *Inner anchors are alone.* An inner anchor lies within its window (less than `2L`) of a change, or
   is not stable (within the minimizer context `2(w + k)` of a change, or inside a range no single piece
   copies); every anchor within `X` of it lies within `X + 2L + 2(w + k) ≤ W` of a change, in a zone, so
   it is a zone occurrence of a candidate with one of the candidate's instances, which condition 3
   counts. Anchors of the other strand never share a window (mg_lchain_dp compares `x >> 32`, which
   holds the strand). So an inner anchor is in no window of another anchor and holds none: it changes
   no score, predecessor, skip count, window cap or `max_ii`, scores `k = 21 < 25` alone, and is in no
   chain.
4. *Every chain is the same, and so is its alignment.* Every anchor of a chain is outer: present in
   both runs at corresponding places (stable, or outside the zones) with no change in its alignment
   window. The chaining DP and backtracking see the same anchors in the same order (2) apart from lone
   ones, which they never touch; so chains, `chain_post`, the re-chaining test and the regions are the
   same. Each region's alignment reads only within the windows of its longest stretch's end anchors and
   between them (above): the same bases. Pairing and MAPQ read chain scores and `rep_len`: the same.
5. *Footprint.* No kept anchor lies within `X` of a removed one, so the removed anchors form clusters
   that no window of a kept anchor reaches, as in `/4` (§2.5, 3): kept anchors' scores, predecessors,
   skip counts and window caps are those of the original run, paths never cross between a cluster and
   the kept anchors, chains of removed anchors were dropped (they are not kept chains, which lie
   outside the zones), and with bits 32768, 8192 and 16384 clear nothing they leave behind reorders the
   rest (§2.5, 3-6). **A correction to `/5`:** its footprint case let kept anchors of a zone lie near
   removed ones, reading "a chain in a zone loses anchors, its score can only fall". That does not hold
   for `mg_lchain_dp` as written: a visited predecessor marks its own predecessor (`t[p[j]] = i`), the
   loop stops after `max_skip` (25) marked candidates that do not improve, and a removed anchor no
   longer marks, so the loop can go further and find a better predecessor; extraction by claimed
   anchors can also make a chain's score rise when an earlier part of its path loses more than its end.
   The 5.0 campaign and stand-ins found no difference, and every run was checked record by record, but
   the argument had a gap; `/6` closes it at a cost where substitutions sit in repeats (below). A
   removed anchor is an unstable old position: a stable k-mer over a change is kept and counted as
   kept. With no group of anchors at one position that is not alone, the original run's chains start
   at distinct positions, so `compact_a`'s order of them does not depend on whether its sort is
   stable (radix sort above 64 chains, insertion sort below), as `/4`'s condition 2 gives (§2.5, 3).
6. *The moving case.* A reused pair with a candidate in a moved piece keeps its old records moved
   through their pieces (§2.1). That is minimap2's new output when every distance minimap2 compares
   for the pair is the same in both runs (Proposition 21's premise, which `/3` ensured by blocking
   every pair within `W` of a change). Translation keeps the distance between two positions unless a
   change (a piece boundary, a base no piece copies) lies between them. minimap2 compares distances
   between anchors in `mg_lchain_dp` (a link needs `dr ≤ X`, and its gap cost reads `dr`), between
   chains in `mm_select_sub_multi` (child and parent are close when their spans together are shorter
   than `L0 + L1 + X`), and between regions in `mm_pair` (paired when the later starts at most `X`
   after the earlier ends; the proper-pair flag, pair scores and MAPQ follow) and `mm_set_pe_thru`
   (within 3 bases). A chain's span runs between its anchors' k-mers, and a region reaches at most
   `l(L − k)` beyond the k-mers of its end anchors (its alignment window), so each such distance is
   between two outer anchors at most `S` apart (inner anchors are alone and in no chain, 3), or lies
   inside one region, whose window holds no change (4). With no change between two outer anchors at
   most `S` apart in either index, every compared distance is the same; regions farther apart than `X`
   pair with nothing, so a different order of them in `mm_pair`'s sort matters only through equal
   scores, which the tie report covers as under `/3`. Both anchors of a span at most `S` long with a
   change inside lie within `S < W` of the change, in the zones, so the zone map lists them.
   **A correction to the first `/6`** (the independent review of 5.3.0): without this condition a pair
   whose mate gap held an indel that no anchor's window reached was translated with its old `s1`,
   FLAG and pairing (a synthetic test: a 10-bp insertion in the gaps of 480 pairs, 35 of the 225
   reused differed; a deletion, 48 of 206). `/5` does not state the condition either: its inner
   distance `D` and radius 800 cover it, except for a pair whose two alignments each reach more than
   about 200 bases beyond their nearest anchors (anchors more than `D` from a change on both sides
   are more than 928 apart, and `mm_pair` pairs regions whose anchors are up to 1,035 apart), which
   takes long deletions in the reads' unanchored ends; no 5.0 run differed from full recomputation.

`/6` is a declared semantics with reported conditions, like `/5`; every benchmark run compares it with
full recomputation and audits reused pairs at `audit_vanish_fraction`, those the tie-free rule then
translates included (`local_reused_translated` in classify.json). On the chr21 stand-in (590,205
pairs, the 5.0 updates; `classify --zone-rule local5` reproduces 5.0.1's decisions byte for byte) it
re-maps: masks 4.30% (`/5` 4.30%; the re-mapped pairs lie in the masked copies themselves), with gsq-ht5
ties 4.30% (25 pairs reused for ordered ties); scattered substitutions 7.72% (`/5` 6.99%: `/6`'s anchors
reuse 114,585 pairs directly where `/5` reused 82,846 and leave 78,990 in clusters where `/5` left
110,401, but the tightened footprint case reuses 35,532 of them where `/5` reused 71,621: those whose
removed anchors have a kept anchor of their strand within `X`, or ties); scattered indels under the
tie-free rule 29.56% (`/5` 30.4%; 54,997 pairs reused and translated, 559 `local_seam`); the
rearrangement 26.8% (26.8%). All 16 runs (three report kinds: ht5, ht4, none; every update and moving
rule) gave the full arm's BAM, record for record. `classify --zone-rule local5`
keeps `/5` for comparison; `bench/v4/dryrun_rule.py` measures both on a campaign's own data.

### 2.9 The seed merge replayed: `align/minimap2-sr/7` (engine 5.2)

Condition 2 of `/6` decides the order of ties from a proxy: the report's last tie against the
divergence predecessors of the changed lists. On the 5.0 campaign's FixItFelix run (379,067,602
pairs, ht5 reports) it is what re-maps 0.476% of the pairs (`local_duplicate`), 0.467% of them because
the last tie lies on a later sequence than the first difference, although the merge report shows
that 98.6% of the `local_duplicate` pairs 5.0.1 re-mapped got their old records back. `/7` computes what
the proxy stands for: the order in which minimap2's heap emits anchors, in both runs.

**The replay** (`replay.rs`). A port, function by function, of minimap2 2.28's seed path for a pair:
`collect_minimizers` (`mm_sketch` of read 1 and of read 2 reverse-complemented, positions on their
concatenation, `kmer.rs mm_sketch_words`), `mm_seed_mz_flt`, `mm_seed_collect_all` (tandem flags from
the neighbouring minimizers), `mm_collect_matches` with `mm_seed_select` in the first pass (the
per-streak heap of the least frequent seeds, `max_max_occ`) or the plain `max_occ` filter in the
re-chaining pass, `rep_len`, and `collect_seed_hits_heap` (ksort.h's heap on `mm128_t` with
`heap_lt(a, b) = a.x > b.x`: forward anchors, then reverse ones, each in pop order, `x` and `y` as
minimap2 writes them, segment and tandem bits included). For `-x sr` minimap2 skips no seed
(`skip_seed`: no `MM_F_NO_DIAG`, no `MM_F_NO_DUAL`).

**Statement.** A pair that `/6` would reuse but for condition 2 (conditions 1 and 3 hold, no candidate
in `M`) is *deferred*. After the read pass classify loads, from the old index the prep read (its
SHA-256 is checked; `prep.json`, or `--old-mmi`), the occurrence list of every hash the deferred pairs
hold, and derives the new index's: a hash of the zone map loses its old zone positions and gains its
new ones (its count in the old index and the derived count are checked against the zone map's); every
other list is the same in both indexes (§2.2, 1; no deferred pair holds a hash of `M`, so no position
moves). A list longer than `max_occ` is held as a count. For each deferred pair and each pass the
original run ran (the first; the re-chaining pass when the report's bit 2048 says it ran, or when
there is no report), the replay computes both runs' kept seeds, `rep_len` and anchors; the pair is
reused when, in each such pass,

1. both runs keep the same seeds (hash and query position) and filter the same query bases (`rep_len`);
2. every anchor at a position one run's list holds and the other's lacks (removed or added by the
   update) has no other anchor of its strand and sequence within `X`, at its own position included;
3. the other anchors form the same sequence of `(x, y)` in both runs, except that a group at one
   position with no other such anchor of its strand and sequence within `X` may come in any order;
4. every kept seed's list is held in both runs (a seed above `max_occ` kept as a pass's only seed is
   not);

otherwise it is re-mapped (`local_duplicate`), and written after every other pair (in ordinal order;
`tag` and `merge` match records to ordinals as they come).

**Why it holds.** Given the seeds and the lists, the replay computes minimap2's anchors (a port, and
checked against minimap2's own: `engine/tests/replay_check.py` builds minimap2 2.28 with
`bench/minimap2_ht/minimap2-2.28-gsq-dump.patch`, which prints each pass's anchor count, an FNV-1a
digest of its anchors in order and `rep_len`; 100,000 chr21 stand-in pairs on the old index, and with
the lists derived through the zone map against minimap2 on the new indexes of two updates (masks,
substitutions); 40,000 pairs of a 3.5-Mb synthetic reference with repeat families at about 1,000,
2,000, 4,500 and 5,500 copies and a tandem array, under 658 substitutions: 45,425 passes on the old
index (5,425 re-chaining, 35,544 with seeds filtered) and 45,561 on the new, from its own lists and
from the derived ones: every pass equal, in count, digest and `rep_len`). The lists are the indexes' own: the old
one read from the file the prep read, the new one derived as prep's check (§2.7) guarantees. Then:
anchors of 2 enter no window of another anchor and hold none, so leaving them out changes no score,
predecessor, skip count, window cap or `max_ii` (§2.8, 3, here checked on the anchors themselves);
groups of 3 never chain (§2.8, 2). So `mg_lchain_dp` sees, in both runs, the same anchors in the same
order apart from anchors it never links: the same chains, re-chaining test (which reads chains and
`rep_len`), regions and `rl:i:` tag. Every chained anchor is outer (condition 3 of `/6`), so every
alignment reads the same bases, and pairing and MAPQ follow (§2.8, 4). The re-chaining pass runs in
the new run exactly when it ran in the original: its test reads what 1 and 3 make equal.

**Cost.** The old index's SHA-256 (8.7 GB for GRCh38, read once on a thread from the start of the read
pass) and, in memory, the lists of a batch's hashes with its pairs' records. From engine 5.3 the replay
runs during the read pass, in batches of `--replay-batch` deferred pairs (500,000): classify reads the
index's bucket directory at the start and, per batch, only the buckets of the hashes the batch holds
(each list checked against the zone map as before; the first batch's verdicts wait for the SHA-256),
and the last batch after the read pass. Engine 5.2 read the whole index once more after the read pass;
the verdicts are the same (the stand-in's 16 runs, pair for pair). In the streaming arm the aligner is
still mapping while the replay runs. classify.json says what the
replay did (`replay`: pairs deferred, reused, and why the others differ; hashes and positions held;
seconds) and counts the pairs it reused in `local_reused` and `local_reused_by_replay`; they are
audited at `audit_vanish_fraction` like every pair the local rules reuse. With `--diagnose` a deferred
pair counts among `/6`'s `dup.*` as `dup.deferred`; one that fails condition 3 as well as `dup.cluster`.

On the chr21 stand-in the stand-in's ties lie mostly where condition 3 fails too (inside the changed
copies), so `/7` defers few pairs: under the masks with ht5 reports 735, of which the replay reuses 504
(re-mapped 4.30% → 4.21%; ht4 reports, whose bit 32 orders no tie, the same 4.21%; no report 18.70% →
18.48%), under the substitutions 75, 65 reused (7.72% → 7.71%; no report 16.28% → 16.26%). Under the indels and the rearrangement
the pairs with ties hold a hash stored in a moved piece, which `/7` leaves to the moving rule
(unchanged). All 16 runs (three report kinds, every update and moving rule) gave the full arm's BAM,
record for record, the masks' only after the merge's fix for records at one position (CHANGES 5.4.0).

### 2.10 Chaining and chain_post replayed: `align/minimap2-sr/8` (engine 5.3)

`/7` replays the seed merge for the pairs whose ties `/6` cannot order; everything else `/6` re-maps
stays re-mapped. On the 5.0 campaign's FixItFelix run `/7` re-maps 1.137% of the pairs, of which the
merge report says 0.086% were needed: `local_cluster` (0.704%) fails mostly on the footprint case's
order bits (`z_paths` 0.476%, `stale_parent` 0.240%), proxies for whether chaining's order-dependent
steps could differ, and `local_duplicate` keeps 0.341%. `/8` stops deciding from proxies: it computes,
in both runs, what minimap2 does from the anchors up to the end of `chain_post`, and compares what
every later step reads.

**The replay** (`chain.rs`, `replay.rs`). §2.9's seed path, then a port of minimap2 2.28's chaining for
`-x sr` (`mg_lchain_dp` with `comput_sc` and `mg_log2`, `mg_chain_backtrack`, `mg_chain_bk_end`,
`compact_a`, ksort.h's `radix_sort_128x` with its unstable order of equal keys), `mm_map_frag`'s
re-chaining test and second pass, and `chain_post` for a pair: `mm_gen_regs` (regions by score, ties
by `hash64` of the chain's first anchor and the fragment's hash: read 1's name as kseq reads it, to the
first white space with a `/1` kept, the pair's length and `opt->seed` 11, through khash's X31 and Wang
hashes), `mm_set_parent` (mask_level 0.5; before alignment no region has alignment data and, without
ALT contigs, none is ALT) and `mm_select_sub_multi` (pri_ratio 0.5, 0.2, 0.7, best_n 20, `2k`), which
compacts the regions in place and reads each one's parent where the compaction has left it, then
`mm_sync_regs`. minimap2 is built without `-march`, so its single-precision expressions round, operation
by operation, as the port's do (no fused multiply-add).

**Statement.** A pair that `/6` would re-map for `local_cluster` or `local_duplicate`, with no candidate
in `M`, is *deferred*, unless a current report shows a region that went on to alignment in the
original run (its footprint interval, `[rs, re)` of chain_post's regions) with a change within an
alignment's reach of either end (`l(L − k)` outside, one read's length plus the band inside; a change
between the mates is read by no alignment): such a pair is re-mapped at once (a filter of work, see
below). `local_standing` stays re-mapped (a candidate whose standing changes changes the seeds kept
or `rep_len`; on the stand-in the replay reused 23 of 8,222 such pairs). With `--replay-max-anchors N`
a pair whose original first pass makes more than N anchors is re-mapped too. After the read pass the
replay loads the lists as in §2.9 and computes, for each run, the final pass (the first, or the
re-chaining pass when the test asks for it: the two runs need not agree on which), its `rep_len` and
the regions `chain_post` keeps. The pair is reused when

1. both runs' final passes have the same `rep_len`;
2. the regions are the same: as many, in the same order, each with the same score and the same
   anchors `(x, y)` in order;
3. every anchor of every region is outer in both runs (§2.8: no change in its alignment window, its
   position not inner for every anchor);
4. every list a pass reads is held;

otherwise it is re-mapped with `/6`'s reason, after every other pair (§2.9). The original run is
replayed first; a pair with an inner anchor there is re-mapped without replaying the new run.

**Why it holds.** After `chain_post`, `mm_map_frag` (two segments, `-x sr`) reads only what 1-3 make
equal: `mm_seg_gen` splits each region by segment from its score and its anchors, and regenerates the
segments' regions with `mm_gen_regs` from those anchors and the fragment's hash (the same in both runs);
`mm_set_parent`, `align_regs` (the stretch and extension of each region, and the "nearby seeds" it
looks at, are anchors of these regions in this order), `mm_set_mapq` (scores and `rep_len`), `mm_pair`
and the `rl:i:` tag follow. Regions `mm_select_sub_multi` drops leave nothing behind: `mm_seg_gen`
copies no anchor of theirs, and the `subsc` and `n_sub` they set on primaries are freed with `regs0`.
No step reads which chaining pass ran (`mm_est_err` and `mm_filter_strand_retained`, which read the
minimizers, run only without `MM_F_SR`; ALT marking only with ALT contigs). Each alignment reads the
reference only within its anchors' windows (§2.8, 4), which hold no change. So both runs write the same
records. Condition 2 is a comparison of what minimap2 computes, not a bound on it: a pair whose new
chains differ (an anchor the update removes was in a chain that went on to alignment, a weak chain at a
masked copy that `mm_select_sub_multi` drops anyway, a different order of equal chain ends) is reused
exactly when the regions alignment reads are the same.

*The DP by cluster.* `mg_lchain_dp`'s window for anchor `i` holds anchors of its strand and sequence
within `max_dist_x` before it (and at most `max_chain_iter`), and `max_ii` is recomputed when it lies
farther: so in a cluster (a maximal run of anchors each within `max_dist_x` of the one before, one strand
and sequence) the scores and predecessors depend on the cluster's anchors alone, and the skip marks
`t` stay inside it. The port runs the DP cluster by cluster (test `clusters_are_independent`: the same
`f` and `p` as the single loop) and copies the values of a cluster of at least 16 anchors that the
original run's DP computed with the same anchors in the same order (`DpCache`); backtracking, sorting
and `chain_post` run on the whole pass. ksort.h's radix sort is run without the levels at which every
key has the same byte (each element is found in its own bucket and nothing moves; test
`radix_sort_skips_exactly`: the same permutation as ksort.h's on 2,000 arrays with ties).

**Validation.** `bench/minimap2_ht/minimap2-2.28-gsq-dump.patch` makes minimap2 print, after
`chain_post`, the number of regions, `rep_len` and an FNV-1a digest of each region's score, count,
hash, parent and anchors (`GSQR`); `gl1seq replay-dump --chains` prints the same from the port, and
`engine/tests/replay_check.py` compares them with the anchors and chains of every pass. On 100,000 chr21
stand-in pairs (old index; 14,972 with more than one region) and on 45,000 pairs of the 3.5-Mb synthetic
reference with repeat families (§2.9), on the old index, the new index and the new lists derived through
the zone map (51,086 and 51,238 chaining passes, 6,086 and 6,238 of them re-chaining; 26,780 and 26,931
pairs with more than one region): every pass's anchors and chains and every pair's regions equal.

**Cost, and when `/8` pays.** The replay computes one full chaining (the original run's; the new run
copies every cluster it shares) and two seed merges per deferred pair, where minimap2 re-mapping the pair
computes one seed merge, one chaining, then the alignment of every region, pairing and output. For
repeat-rich pairs chaining is most of minimap2's own time, so the replay costs about as much CPU as the
re-mapping it saves. On the stand-in's substitutions (classify with two threads, the deferred pairs
replayed after the read pass; minimap2 with two threads on half of them, by name hash, its index load
measured apart) the replay took 1.71 ms of CPU per deferred pair and minimap2 1.34 ms, and by the
anchors of the original run's first pass: 0.15 against 0.15 ms below 1,000 anchors, 0.40 against 0.33
from 1,000 to 3,000, 1.14 against 0.90 from 3,000 to 10,000, 3.07 against 2.36 above; under the masks
0.54 against 0.35 ms. Whether `/8` saves time therefore depends on how much of minimap2's work on a
campaign's re-mapped pairs is alignment: `dryrun_rule.py --zones local,local8 --time-minimap2 0.01`
measures both on the campaign's own data, per anchor bucket (classify `--deferred-sample` writes 1% of
the deferred pairs, by name hash, into one pair of files per bucket; minimap2 maps each with the new
index), and prints the CPU the rule saves over re-mapping every deferred pair and, where only lighter
pairs pay, the cap that saves most (`--replay-max-anchors N`, `replay_max_anchors` in a campaign's
configuration: a pair whose original first pass makes more anchors is re-mapped without a replay).
`local` stays `/7`; `local8` must be asked for.

The footprint filter is a filter of work: on the substitutions (ht5 reports) it leaves 38,393 pairs to the replay
instead of 44,742 and the replay reuses 38,274 instead of 39,130 (60.4 instead of 74.7 s of CPU; the 856
pairs it re-maps would have cost minimap2 about 1 s); under the masks 5,834 instead of 17,976, the same
5,577 reused (3.1 instead of 4.2 s).

On the chr21 stand-in (590,205 pairs; the 16 runs of §2.9: three report kinds, every update and moving
rule) every run under `/8` gives the full arm's BAM record for record. With ht5 or ht4 reports `/8`
re-maps 3.35% of the pairs under the masks (`/7`: 4.21%) and 1.24% under the substitutions (`/7`: 7.71%);
with no report 8.86% (18.48%) and 3.84% (16.26%), where `local_standing`, which `/8` leaves to `/6`, is
most of what remains. Under the indels and the rearrangement nothing changes: their `local_*` pairs hold
a candidate in a moved piece, which `/8` leaves to the moving rule. The two coordinate-preserving
adversarial cases of E7 (a masked duplicated copy; substitutions in repeats; 150,000 pairs each) are
exact under `/8`, re-mapping 5.40% and 0.39% of the pairs (`/7`: 5.57% and 0.88%).

## 3. Call reuse: `call/bcftools-mpileup/4` (tiles)

bcftools' calls at a column can depend on state carried from earlier columns of the same process:
the generator `errmod_cal` uses to subsample columns deeper than 255 bases, and the stale indel
fields `MQSBZ`/`BQBZ`. 3.3a6 handled this by calling whole sequences again. Version 4 removes the
dependency from the *definition* of the analysis, in both arms:

- Each reference is cut into **tiles** by a content-defined rule: a boundary falls at position `p`
  when the forward 32-mer starting at `p` is all ACGT (any case) and its 64-bit hash
  `mix64(v ⊕ 0x5bd1e9959e3779b9)` is strictly smaller than that of every other such 32-mer starting
  within `D` = mean/2 of `p` (mean = 25,000 from 4.1, 250,000 in 4.0; a campaign parameter that both
  arms share), and at every sequence's start and end. The rule reads
  only the bases within `D + 32` of `p`, so inside a piece copied unchanged a boundary moves with its
  content.
- **Calling** is one `bcftools mpileup -f REF -a AD,DP -r seq:s+1-e -Ou BAM | bcftools call -mv`
  process per tile, the parts concatenated in tile order under one normalized header (in every
  `##bcftools…Command=` line the region, the output file and the date removed and mpileup's input
  file written `<alignments>`). Full recomputation and gl1-seq call exactly the same way; per-tile
  processes also make calling parallel.
- A new tile `[s', e')` **reuses** the old tile `[s, e)` when `[s, e)` is an old tile, lies inside
  one copied piece copied once, and maps exactly onto `[s', e')`, and when `[s', e')` meets no
  *region*. Regions are the spans of the records that change *as the caller sees them*, the parts of
  the new reference where the certificates changed letters or joined pieces that are not
  consecutive in the input, and the images of old records that cannot be moved, each widened by
  `pad` = 1,000. The old tile's records are copied with POS moved by `s' − s`.
- **The caller's view of a record**: every fixed field (reference, position, MAPQ, FLAG, mate
  reference, mate position, template length, `bin`), the read name, CIGAR, sequence and qualities,
  and only the aux fields bcftools 1.21 and htslib 1.21 read when calling: `RG` (sample assignment,
  `bam_sample.c`), `NM` (NM annotations, `bam2bcf.c`), `BQ` and `ZQ` (BAQ, `realn.c`, `mpileup.c`,
  `bam2bcf_indel.c`, `bam2bcf_iaux.c`) and `CG` (long CIGARs, `sam.c`). The merge compares each
  re-mapped record with the old record it replaces in full; records that differ only in other aux
  fields (minimap2's `s1`, `s2`, `rl`, `cm`, `de`, `ms`, `AS`, `nn`, `tp`) are counted but make no
  region. On the chr21 masks stand-in this keeps 23 of 84 tiles called instead of 82.

Why: a tile's process reads the reads overlapping the tile, in BAM order, and the reference around
them. Outside the regions every overlapping read has the same caller's view and lies in the tile's
piece, so the process reads the same values in the same order (the merged BAM's order is samtools'
order, §4.4, and records of one key keep their ordinal order), and the reference within `pad` is
unchanged, which covers read spans, BAQ bands and indel windows (two scans of the indel caller have
no such bound: §3.2, from 5.11). The process starts from the same
state in both runs, so generator draws and stale fields agree. Like `/3`, this is a declared
semantics (it rests on which fields bcftools reads), tested by every run against full recomputation
and audited in every production run (§5).

### 3.1 Many tiles per run: `call/bcftools-mpileup/5` (4.2)

A tile's records under `/5` are, by definition, the records `/4` gives it: one process per tile.
`/5` computes them many tiles to a process, `bcftools mpileup -f REF -a AD,DP -R TILES -Ou BAM |
bcftools call -mv`, with bcftools 1.21-gsq-b1 (`bench/bcftools_gsq`), and splits the records back to
their tiles (`vcf-assemble --batches`). Per-process start and index loading go: on NA12878 at 25-kb
tiles they were 0.56 h of the full arm's 0.96 h of calling, and about 60% of gl1-seq's; with them
gone, tiles can be small (5 kb from 4.2), and gl1-seq calls less of the genome.

The two states a run carries from one region to the next, both named above, are what the patch
resets before each region of `-R`: the scalars `bcf_call_combine` leaves behind (an indel record
prints BQBZ and MQSBZ without computing them, so it carries the last values of an earlier site with
an alternate allele), set to zero as in a new process; and `hts_drand48`, which `errmod_cal` draws
from to sample a column of more than 255 bases, seeded again with mpileup's seed (0, or `--seed`).
Everything else a region reads is read afresh: `mpileup` queries the index again and resets the
pileup (`bam_mplp_reset`) for each region, and every per-site array is cleared per site
(`bcf_callaux_clean`). A run's tiles are of one parity in the tile list, so no two of them touch.

That this is all is a claim about bcftools 1.21's source, so it is tested where it matters: on the
chr21 stand-in (stock bcftools in batches differed from tiles alone in 4 of about 1,250 tiles, in
BQBZ and MQSBZ of one indel record each, and nowhere else in about 3,200 tiles), and in every
original analysis of a campaign, which calls a keyed sample of 2,000 tiles and up to 1,000 tiles with
a record deeper than 255 bases again one per process with stock bcftools and stops the campaign on a
single differing line. Full recomputation and gl1-seq call different tiles in different batches,
and the call audit calls reused tiles in batches of their own, so every run compares batches of
different composition too.

### 3.2 What the caller reads beyond the pad: `call/bcftools-mpileup/6` (engine 5.8, gl1-seq 5.11)

`/4` and `/5` rest on the caller reading no reference base farther than `pad` from a tile. An
outside review of 5.10 showed two places where bcftools 1.21's default indel caller does: both scan
the reference from an indel's column with no bound but the end of the sequence.

- `est_indelreg` (`bam2bcf_indel.c`, lines 87-98) finds how far an indel of length `l` at column
  `pos` can be shifted along a repeat: it walks right from `pos + 1`, scoring +1 for a base equal
  to the base one period (`|l|`) before it (for an insertion, to the inserted unit) and −10
  otherwise, and stops when the score falls below zero. The result sets the record's REF and ALT
  strings (`bam2bcf.c`, lines 1193-1208): in an imperfect tandem array of 12 kb the REF allele of a
  one-unit deletion is 12 kb long.
- `bcf_cgp_l_run` (lines 411-426) measures the homopolymer around `pos + 1` in both directions; it
  feeds the indel's sequencing quality (`est_seqQ`).

So a tile's calls can change when a base far outside its pad changes, and 5.10 would reuse them.
Exact tandem arrays were safe by an accident of the tiler (no 32-mer inside one is a strict
minimum, so no tile ends inside one); imperfect arrays, the usual kind in a genome, were not.

`/6` measures the dependence instead of bounding it by a constant. `gl1seq reach` computes, for
every tile `[s, e)` of an analysis, an interval `[lo, hi)` of the reference that holds every base
those two scans can read for any indel the caller can consider in the tile:

- An indel the caller considers at a column comes from a CIGAR insertion or deletion of a read
  there. reach takes every such operation of every record (a superset of the reads the caller
  keeps after its own filters), once per column and signed length.
- For a deletion the scan depends on the reference alone, and reach runs it as bcftools does, line
  for line. For an insertion it depends on the inserted unit, which the caller builds from the
  reads; reach bounds it for every unit of that length: after `m` bases the score is at most
  `11·M(m) − 10·m`, where `M(m)` is the largest number of the first `m` bases that any unit of
  period `l` can match (per residue class, the count of its commonest base), and the scan has
  stopped at the first `m` where that is negative. The homopolymer run is measured as bcftools
  measures it.
- A scan that goes on for more than `cap` (100,000) bases past the tile is not followed: the tile's
  reach is taken to the end of the sequence.

Only tiles whose reach passes the tile by more than `margin` (250, within `pad`) are listed in the
reach file (`BAM.reach`: tile, `lo`, `hi`, the number of sites; its header binds it to the tile
file's SHA-256). call-plan reuses a tile only if, beside `/4`'s conditions, the piece table holds
the tile's whole reach in one piece copied once with the tile's own shift; a reach that ends at the
old sequence's end must end at the new one's (the scan stopped there for lack of bases), and one
that starts at its first base must not have gained bases before it. Otherwise the tile is called
(`called_for_reach` in the plan's report). The same file serves the next update of a chain: after
an update, the reused tiles' entries move with their tiles, and the called tiles' are computed from
their records, read through the new BAM's index (a pass over the called tiles only).

The original analysis' reach file costs one pass over its records; an update's costs the records
of the tiles it called. Like `/4`, `/6` is a declared semantics: that these two scans are the only
unbounded ones is a claim about bcftools 1.21's source. It is tested where it can fail:
`targeted.py` (`long_ref`) puts a one-unit deletion at the start of a 12-kb imperfect A-rich tract
with 5-kb tiles and changes the reference inside the tract, 4.9 kb past the deletion's tile, by a
substitution, a mask and an insertion. With the check the tile is called and the result equals
full recomputation's; without it (the same harness, `call_reach` off) the reused record's REF
allele still spans the changed base, and the VCF differs. The campaign runs the headline update
once more without the check (arm `gl1seq.noreach`) and reports, for every arm, how many tiles the
check called and how far the widest reach went.

## 4. Architecture

### 4.1 The update pipeline (one sample, one update)

```
FASTQ.gz pair ─► gl1seq classify ─┬─FIFO r1─┐
                                  ├─FIFO r2─┴─► minimap2 -ax sr ─► gl1seq tag ─► samtools sort -u ─┐
                                  └─FIFO ord (ordinal, name fingerprint) ──────┘                  │
                     files: remap/audit bits, classify.json (written before the FIFOs close)      │
old BAM + ordinal sidecar ─────────────────────────────────────► gl1seq merge (waits for classify.json)
                                                                    │ regions, new sidecar, report
                                                                    └─► BAM + BAI (old blocks copied, §4.5)
new tiles + regions + old tiles ─► gl1seq call-plan ─► bcftools per tile (called and audited tiles)
                                                   └─► gl1seq vcf-assemble (reused tiles copied, POS moved;
                                                                            audited tiles compared)
```

- **classify** reads both FASTQ files (parallel inflate of BGZF members; `gzip -dc` for plain gzip),
  computes candidate minimizers and looks them up in the compact hash sets `B` and `M` (under `/4`:
  `N`, the vanish map and the pair's footprint record, read block by block beside the reads), applies
  the moving rule with the per-sample tie array, and streams the pairs to re-map, byte for byte, to two
  FIFOs that minimap2 reads as its two input files (the same invocation as the full arm except for
  the inputs). Each written pair's ordinal (its index in the FASTQ files) and name fingerprint go to
  a third FIFO, ahead of its reads. The three FIFOs are written batch by batch with no buffer of
  their own: minimap2 reads one record of r1, then one of r2, and tag waits for the ordinal of
  every pair minimap2 returns, so a batch held back in one writer while another stream is blocked
  would stop the three processes for good (with mates of different lengths, or reads longer than
  minimap2 reads ahead). It also selects audit pairs by a keyed BLAKE2b hash of the read
  name (they are re-mapped too, but their old records are kept and compared), checks every name
  against the per-sample name fingerprints of the original analysis, checks that every pair read
  was classified, and writes its bit sets and `classify.json` before it closes the streams.
- **tag** reads minimap2's SAM, takes the next ordinal and fingerprint for each pair from the third
  FIFO (a helper thread drains it, so classify never waits on tag), checks the pair (name against
  the fingerprint, exactly one primary record per mate, no unpaired record, every pair returned),
  and appends a local tag `zo:i:<ordinal>` that samtools sort carries along.
- **samtools sort -u** sorts the re-mapped records only (the same program and settings as the full
  arm's sort) and writes uncompressed BAM.
- **merge** waits for `classify.json`, then streams the old BAM (records in samtools coordinate
  order; inflated and classified by worker threads, returned in order) with its ordinal sidecar and
  the sorted re-mapped records (prepared on a thread of their own: `zo` removed, pair checked), drops
  old records of re-mapped pairs, moves kept records into new coordinates, compares each re-mapped
  record with the old record it replaces (§3), compares audit pairs, and writes the merged records in
  samtools' order: key `(tid as unsigned, pos + 1, reverse)`, ties by ordinal (samtools sort is
  stable and minimap2 writes pairs in input order, §4.4). A kept record moves with its piece: POS by
  the piece's offset, PNEXT by the mate's piece's offset, and TLEN as minimap2 computes it (TLEN =
  d + 1, d - 1 or 0 for d the mate's 5' end minus the record's, on one sequence), so a move that
  reverses the order of two mates changes the sign of TLEN as re-mapping would. Updates that change
  the order of pieces take a first pass over the old BAM for the records of out-of-order pieces:
  the pieces off the run, heaviest in bases, whose output starts increase with their input starts,
  their input ranges merged (copies make them overlap), held in memory. Output (5.0): the BAM and
  its BAI, written by the engine with the old BGZF blocks that come out unchanged copied as they
  are (§4.5); the decompressed stream is what `samtools view -b` would compress, and every arm
  checks the index against `samtools index`. Before 5.0 (and with `merge_bam_output: false`):
  uncompressed BAM to `samtools view -b --write-index`. One case is not ordered as samtools would order it: two records of one kept pair that come
  from different pieces and land on the same key (position and strand) are written in old-BAM order,
  where samtools keeps minimap2's order within the pair; it needs both mates (or a mate and its own
  supplementary alignment) moved onto the same position and strand, and the benchmark's
  record-for-record comparison would show it.
- **call-plan / vcf-assemble** implement §3 and the call audit (§5).

### 4.2 The full-recomputation baseline (optimized)

`minimap2 -ax sr -t T --secondary=no -R @RG… new.mmi r1.fq.gz r2.fq.gz | samtools sort -@ T -m M
--write-index -o full.bam##idx##full.bam.bai -`, then the tiled calls (§3), T tiles at a time,
assembled by the same assembler. The original analysis (old reference) runs the same way, with the
reporting minimap2 build (ht4, §2.5) piped through `gl1seq original-tee`, which strips the `ht` and
`hf` tags (so the BAM equals stock minimap2's), keeps the tie bits and the footprints per pair, the
name fingerprints and the sort keys from which `gl1seq sidecar-build` derives the ordinal sidecar
(checked against the BAM record by record). The update arm re-maps with stock minimap2.

### 4.2a The pairs from the alignment (engine 5.8, gl1-seq 5.11)

An archive that keeps the alignments and not the FASTQ files (a CRAM-only archive: 1000 Genomes,
UK Biobank and All of Us distribute their genomes so) still holds every read: minimap2 writes one
primary record per read, with the whole sequence and its qualities, reverse-complemented on the
reverse strand, and the ordinal sidecar names each record's pair. `classify --reads-bam OLD.bam
--reads-ord OLD.bam.gord` (and `gl1seq reads-from-bam`, which writes the pairs as FASTQ files)
gives the pairs back in the aligner's order (`alnreads.rs`):

1. Pass 1 reads the BAM once and appends each primary record (name, packed bases, qualities, mate,
   strand) to a bucket file by pair ordinal, 2^18 pairs a bucket (about 150 MB at 30× short reads;
   the whole set takes about the reads' uncompressed size on disk, `--reads-tmp`). Secondary and
   supplementary records are skipped. A primary record without bases or qualities, or with a hard
   clip, is refused: its read cannot come back from it.
2. Pass 2 runs beside the classification: it takes the buckets in order (the next one read ahead),
   puts every record in its (pair, mate) slot, refuses a pair whose mate is missing or held twice,
   and formats batches of 16,384 pairs (classify's batches and the footprint stride) as FASTQ.

The text is canonical: the name as the aligner read it (the header's first word, whole), the bases
as BAM holds them (htslib's sixteen letters, upper case), "+", the qualities. minimap2 reads a
lower-case letter as its upper case and every other letter as N, and BAM keeps neither
distinction, so the records the aligner writes from this text are the records it wrote from the
FASTQ files, and every downstream step sees the same input. The reads digest names the text (per
batch the BLAKE2b-256 of the r1 text and of the r2 text; the SHA-256 of "gl1seq-reads/1", the pair
count, the batch size and those digests); `gl1seq reads-digest` computes it from FASTQ files in
the same canonical form, and classify refuses a run whose pairs do not have it.

**The names' endings.** One thing the aligner reads is not in the alignment. minimap2 writes a
pair's name without a trailing "/1" or "/2" (`mm_qname_len`: '/' and a digit at the end of a name
of three letters or more), but it draws its choice among equally good hits from a hash of the first
read's name as it stands in the file (`mm_map_frag`: `__ac_X31_hash_string(qname)`, mixed with the
reads' lengths and the seed). The pair x/1, x/2 and the same pair named x, x are therefore placed
differently wherever two places are equally good. So the reads record that the original analysis
keeps (`SAMPLE.reads.json`, from `gl1seq reads-digest`) notes how the names of each file end
(`name_suffix`: nothing, or the same "/d" throughout; null where a file's names end in more than
one way, and then the record says that the pairs cannot come back from an alignment), the canonical
text keeps the endings, and the pairs given back get them back: `classify --reads-bam ...
--expect-reads SAMPLE.reads.json` takes the endings and the digest from the record
(`--reads-suffix /1,/2` and `--reads-digest` give them singly). A wrong ending changes the text and
fails the digest check; a record that does not say how the names end is refused. Full recomputation
from the archive has the same need: `samtools fastq -n` gives the names as the BAM holds them, and
the campaign passes `-N` instead where the record says the FASTQ files' names ended in /1 and /2.

This was found by running the route, before any release. The first version dropped the endings,
on the argument that the records print the name without them. On the chr21 stand-in, whose reads
wgsim names x/1 and x/2 and whose reference carries a duplicated sequence, the audit then found
1,368 of 10,455 audited pairs re-mapped to other records than the ones kept: every one a pair with
two equally good places. One such pair, mapped by hand with and without the endings, lands on one
copy and on the other. The campaign's real read sets carry no such endings (samtools fastq -n;
Illumina names with a comment), so the defect would not have shown there, and an archive whose
FASTQ files had them would have failed its audits.

On the chr21 stand-in (590,205 pairs, three buckets) the pairs given back equal the canonical
FASTQ byte for byte, and classify's outputs (the streams to the aligner, the ordinals, the reasons,
the audit and re-map sets, the report) are the FASTQ path's on three updates, one of which moves
coordinates.

**From a CRAM.** A CRAM becomes this input in two steps (E10; `arms.cram_decode`):

    samtools view -u --no-PG -T OLD.fa --input-fmt-option decode_md=0 X.cram \
      | gl1seq bam-restore --in - --out X.bam --header X.bam.header --expect-digest DIGEST

samtools decodes; `bam-restore` (`restore.rs`) puts back what CRAM does not keep the way a BAM has
it. CRAM stores a record's read group among the record's own fields and its tag list without it,
so htslib writes `RG` after every other tag when it decodes, where minimap2 wrote it first; and
samtools adds `M5` and `UR` to the `@SQ` lines of a CRAM's header. Neither changes what a record
says. Both change its bytes, and bytes are what reuse copies and what the audit and the comparison
with full recomputation compare: a reused record with its RG tag last differs from the record full
recomputation writes for the same pair. `bam-restore` moves the RG tag back to the first place
among a record's tags and writes the header text of the original analysis (`X.bam.header`, the text
`samtools view -H --no-PG` prints for the original BAM, kept beside it: about a kilobyte; without
it `M5` and `UR` are dropped from the `@SQ` lines), after checking that the sequences' names and
lengths and the `@RG` lines agree. The CRAM itself is written with `store_nm=1` and `store_md=1`,
so that NM and MD are stored as they are and not recomputed and appended when it is read, and
without a `@PG` line.

Whether the result is the original BAM is checked each time, not assumed. While it writes,
`bam-restore` computes the BAM's ordered digest (`gl1seq digest --bam`: SHA-256 over the `@SQ` and
`@RG` lines and every record's bytes in file order) on a thread of its own, and with
`--expect-digest`, the digest the original analysis recorded for its BAM, a different result is
removed and the run fails. An archive that keeps the CRAM, the sidecars, the header text, the reads
record and those 32 bytes therefore knows at every decode that it holds the records its sidecars
were made for: with no BAM left to compare with, and with whatever htslib it decodes with by then.
E10 also compares the restored BAM with the original record for record, once (`compare-bam`), and
runs its arms only if they are equal in order and by digest; the original's sidecars then apply to
it, and the merge copies its blocks as it copies the original's. `bam-restore --check-only` writes
no BAM and only computes and checks the digest: E10 checks the CRAM 3.1 copy of the archive so, and
an archive can verify a CRAM that way at any time. The CRAM's version is named in the command that
writes it (3.0, and 3.1 beside it): samtools' own default moved from 3.0 to 3.1 between the 1.21
the campaign builds and the 1.24 the stand-in ran with. On the stand-in, decoded with htslib 1.24 (the
samtools that pysam 0.24.1 carries; the campaign builds 1.21, and checks the same way), the restored
BAM equals the original in every one of 1,180,433 records, each of which had its RG tag moved.

Both defects of the first version of this route were found by running it with a real samtools
before any release: the RG tag's place, and a decode command that passed a compression level as
`samtools view -l 1`, where `-l` selects a library and the output was empty. Its unit tests had
checked the command lines against what the author believed samtools did. SHA-256 uses the CPU's
SHA instructions where it has them (found when the program runs; `hash.rs`, tested against the
plain code on every length around a block), which is what makes a digest of a whole BAM cheap
enough to compute on every decode.

### 4.3 Files

| File | Content |
|---|---|
| `plan.json` | from `gsq engine-export`: sequences and lengths, pieces, zones, moved ranges, changed output intervals, parameters, SHA-256 of certificates and references |
| `prep/B.hset`, `prep/M.hset`, `prep/prep.json` | sorted 64-bit hashes with an offset table; counts and SHA-256 of both indexes |
| `prep/N.hset`, `prep/V.vmap` | `/4`: the near set; the vanish map (hash, both counts, old-zone positions; `GL1VMAP1`) |
| `prep/Z.zmap` | `/5`, `/6`: the zone map (`GL1ZMAP2` from prep 5.1: position words with strands, left and right distances from changes, flags, divergence predecessors; `GL1ZMAP1` from 4.3-5.0, read by `/5` only) |
| `SAMPLE.foot` | `/4`-`/6`: per pair ordinal, the ht4 report's bits and footprint intervals, and with ht5 each pass's last tie not alone (`GL1FOOT2` from engine 5.1, `GL1FOOT1` before; varints, an offset per 16,384 pairs) |
| `SAMPLE.names` | 32-bit name fingerprint per pair ordinal (`GL1NAME1`) |
| `SAMPLE.ties` | tie bits per pair ordinal (OR over the pair's records, `GL1TIES1`) |
| `X.bam.gord` | ordinal per record of `X.bam`, in file order (`GL1GORD1`, with the digest of the records' keys and name fingerprints); with the BAM and the reads record it is all that classify needs of the reads (§4.2a) |
| `X.bam.header` | the BAM's header text (`samtools view -H --no-PG`): what `bam-restore` writes back when the BAM is decoded from a CRAM (§4.2a) |
| `REF.tiles` | tile boundaries of a reference (§3), with the FASTA's SHA-256 |
| `X.bam.reach` | `/6` (§3.2): per tile whose indel scans can read past the tile's margin, the reference interval they can read and the number of sites; text, with the tile file's SHA-256, the margin and the cap in its header (`#gl1seq-reach/1`) |
| `SAMPLE.reads.json` | the record of the reads an analysis was made from (§5): pairs, the reads digest, each file's digest, method and size, and how each file's names end (`name_suffix`, §4.2a) (`gl1seq-reads-digest/2`) |
| `classify/` | `remap.bits`, `audit.bits`, `remap.ord`, `classify.json`, `tag.json` |

### 4.4 samtools' order

samtools 1.21 sorts coordinate blocks with a stable LSD radix sort on `(tid, pos + 1, reverse)`,
unmapped records (tid −1) last, and merges blocks with a heap that breaks ties by block and record
index (bam_sort.c `ks_radixsort`, `heap_lt`): the result is the stable sort of its input by that key.
The full arm's input is minimap2's output, pairs in FASTQ order. The merge reproduces the order from
the ordinals; every benchmark run compares the record sequences, not only their multisets.

### 4.5 Performance engineering

The engine has no third-party dependencies (Rust standard library only). Measured on the chr21
stand-in with callgrind (instructions per unit), the hot paths are: BGZF inflation (an RFC 1951
decoder with an 11-bit first-level table, CRC-32 by slicing-by-8; on par with zlib, run on worker
threads), candidate minimizers (one pass, about 110 instructions per base), FASTQ parsing (newlines
found eight bytes at a time), and merge's serial loop (about 340 instructions per record, with name
fingerprints carried from the parallel stages and records grouped per key in one buffer). Raw-file
SHA-256 is never on a reading path: a BGZF file's digest is the SHA-256 of its members' CRC-32 and
size trailers (checked anyway while inflating), and BAM inputs are not hashed at all.

**The merged BAM, written by the engine (5.0).** Before 5.0 the merge streamed uncompressed records
to `samtools view -b`, which compressed every block of the output again: on NA12878 under FixItFelix
that was 4,730 of the 6,200 CPU-seconds the step spent after the re-mapping, although almost every
block held the old BAM's records, unchanged and in the same order. `merge --out-format bam` writes
the BAM and its BAI itself (`bamout.rs`):

- An old BGZF block is **copied** — its compressed bytes as they are — when the records the merge
  writes include all of its records, byte for byte, one after the other, with nothing between them.
  The merge offers a record with the place of its bytes in the old BAM's decompressed stream only
  when those are the bytes it writes (a kept record the update leaves unmoved, or a re-mapped record
  equal to the old record of its pair at the same key); the writer checks that the places follow each
  other from the block's first byte to its last, so nothing depends on the merge's bookkeeping. htslib
  writes blocks of whole records (it starts a new block before a record that would not fit), so the
  old blocks can be matched record by record; a copied block starts a block of the output.
- Every other record goes into **new blocks**, filled as htslib fills them (at most 65,280 bytes;
  a record crosses blocks only when it is longer than a block), compressed by worker threads with
  the engine's deflate encoder (`deflate.rs`: LZ77 over hash chains, one dynamic-Huffman block per
  member, about htslib-with-libdeflate's speed; within 2% of zlib level 6 in size on BAM data). Each
  member is inflated again and compared with its input before it is written; a member that does not
  come back is written stored instead and counted (`deflate_fallbacks`, 0 in every test).
- The **index** is built from the records' virtual offsets in the new file as `samtools index` builds
  it (htslib 1.21 `hts_idx_push`, `hts_idx_finish`; `bai.rs`): bins and chunks, a bin whose chunks
  span less than 64 kB joining its parent level by level, bin 0's list sorted before chunks that
  touch are joined, the metadata pseudo-bin, the linear index (an empty window takes the next
  window's offset) and `n_no_coor`. The bins are written in the order of htslib's hash table (klib
  khash: integer keys hashed to themselves, triangular probing, growth at load 0.77 with its
  kick-out rehash, replayed for every insertion), so the file is samtools' byte for byte. Every
  benchmark arm checks the index against `samtools index` of the same BAM (`evaluate.index_check`:
  same bins, chunks equal once sorted and joined, linear index exact; a difference is inexact) and
  records whether the files are the same bytes. 5.0.0 joined bin 0's chunks unsorted and lost
  chunks on references longer than 64 Mb, which have records in bin 0; the 5.0 pilot on NA12878
  found it, and `bench/v4/check_bai.py` (references of human length, every bin level, both writer
  paths) reproduces it and checks the fix.

The decompressed output is the same byte stream as before (header and records), so every record
check (compare-bam, digests, the audit) is unchanged; only the compressed form differs. On the chr21
stand-in (masks, 1.18 million records) the step after the re-mapping took 4.5 s instead of 12.3 s
on two cores, with 73% of the blocks copied and the decompressed streams identical; under the
rearrangement, where moved records change their bytes and 94% of the blocks are new, 10.0 s instead
of 14.1 s. The indexes were those of `samtools index` in both. `merge_bam_output: false` restores
the `samtools view` path.

### 4.6 Calls during the merge (engine 5.5)

On the 5.0 campaign's FixItFelix arm (5.4.0) the merge took 220 s and 1,727 CPU-seconds after
minimap2's end, and the calls then took 201 s and 3,037 CPU-seconds: the merge's main loop and its
writer are serial, so most of the machine's threads waited through it, and the calls waited for its
end. They need not: a tile's call reads only the records over the tile, and the merged BAM is in
coordinate order, so a sequence's tiles can be called once the merge has written that sequence's last
record.

- **Regions.** With `merge --ready DIR`, when the main loop's key passes into a later sequence the
  merge writes `DIR/regions.T.bed` for each sequence T it has left: the plan's changed spans and the
  changed output on T, widened by the pad and merged, as in the final `regions.bed` (the same
  function). Nothing later adds to them: records come in key order, so every record of T, kept,
  dropped or re-mapped, has been through the loop.
- **Announcements.** The writer counts a sequence as finished once its index has taken a record of a
  later sequence (or one without coordinates): from then on no byte of the file will hold a record of
  it. After each block it writes, when sequences have finished since the last announcement, it flushes
  the file, links it as `DIR/sK.bam`, writes `DIR/sK.bam.bai` — the index sections the final index
  will have for the finished sequences, empty sections for the later ones, no unplaced count
  (`bai.rs` `partial_bytes`) — and then replaces `DIR/ready.json` with `{"through": T, "bam":
  "sK.bam", "bytes": N}`. At the end it announces the final index with `"final": true` (its last
  sequence may already have been announced: every sequence finishes when the unmapped records
  begin). The links keep the announced names valid when the output is renamed into place.
- **Reading a growing file.** bcftools mpileup with `-R` reads, through the index, only the chunks of
  the regions asked for, all of them in finished sequences and before byte N; htslib reads a BAM
  without its end-of-file block (with a warning). The records it reads, and their order, are those
  of the final BAM, so the calls are the same (checked with a BAM cut at an announcement).
- **The plan in parts.** `call-plan --seqs NAME,...` decides the tiles of those sequences only; a
  tile's decision reads only its sequence's old and new tiles and the regions on it, so the parts'
  lines, in sequence order, are the plan made at once (the campaign checks each part's lines against
  the tiles).
- **The campaign** (`stream_calls`, `bench/v4/arms.py` `StreamCalls`, side work of the
  classify+map+merge step): it watches `ready.json`, plans each newly announced run of sequences, and
  sends their called tiles in batches of one parity (as §3.1's batches) to bcftools-gsq on the
  announced BAM, `call_jobs` at a time and below the merge's priority (`nice -n 10`). At the end the
  parts are the arm's call plan and the batches its batch list, and vcf-assemble assembles the VCF as
  before (reused tiles from the old VCF, called tiles from the batches, the call audit). The calls'
  CPU is counted in the step's. A merge that ends without its final announcement fails the step; a
  failed step stops the calls.

The output is unchanged: the stand-in arm (one sequence) and `engine/tests/stream_calls.py` (six
sequences, the calls planned in several parts; a mask, and a moved block under the tie-free rule,
whose moved records the merge takes from its diverted run) give full recomputation's BAM, and the
same call plan and VCF, byte for byte, with the calls during the merge as after it.

**The other arms.** The region re-mapping competitor merges with the same engine, so it calls during
its merge the same way (its regions are fixed in advance, the plan's changed intervals with the pad;
no call audit): the same call plan, VCF and records as its calls after the merge (stand-in). Full
recomputation's calls still start when `samtools sort` has written its BAM and index, which it does
only at its end; what it could overlap is the sort's last merge-and-write phase, and the step
records show how long that is.

## 5. Checks inside every run

- **Binding.** `plan.json` records the certificates' and references' SHA-256; prep records both
  indexes'; classify records a digest of each FASTQ file (BGZF member trailers) and checks every
  read name, in order, against the original analysis' name fingerprints; the sidecar binds every
  record of the old BAM to its pair (key and name fingerprint), checked again by merge.
- **The reads (5.11).** Names alone do not bind a read set: two files with the same names and
  other bases would pass. The original analysis writes a record of its reads (`gl1seq
  reads-digest`: a digest over every pair's names, bases and qualities in order, and each file's own
  digest, method and size), and classify compares the files it is given with that record before it
  writes its decisions (`--expect-reads`; a difference is a failed check, exit status 3). On the
  alignment route (§4.2a) the same record supplies the digest the pairs read back from the
  alignment must have.
- **Completeness.** tag checks that minimap2 returned every written pair, in order, with one
  primary record per mate; merge checks that every re-mapped pair appears in the sorted stream, that
  no pair is written from both streams, that the output is in order, and that every kept old record
  could be moved (one image).
- **Alignment audit.** A keyed sample of reused pairs (default 10⁻⁴; pairs reused by `/4`'s vanish
  rule at their own rate, default 10⁻³) is re-mapped and compared with its moved records in full
  (every byte); any difference fails the run (exit status 3). Audits from every run are pooled into
  a bound on the per-pair failure rate, and those of vanish-reused pairs into a bound for that rule
  (E8).
- **Call audit.** A keyed sample of reused tiles (default 1%) is called too, and vcf-assemble
  compares the call with the reused records; any difference fails the run.
- **Exactness (benchmark).** The merged BAM's record sequence and @SQ/@RG lines equal the full
  arm's, and the merged VCF's header and records equal the full arm's (compare-bam, compare-vcf; by
  content digests, `gl1seq digest`, when the full arm's files have been removed). When the BAM files
  differ, `diff-reads` (engine 5.6) names the reads whose records differ, in any order: each file's
  records hashed by name and content into 256 buckets on disk, the buckets joined as multisets per
  read (compare-bam compares record i with record i, so one extra record makes every later position
  differ). A gl1-seq arm that is not exact makes the campaign run full recomputation again, and the
  arm again when the two full runs agree (gl1-seq 5.9 `confirm_full`): a difference counts as
  gl1-seq's when every run repeats it.
- **Read names (classify, engine 5.6).** minimap2 maps consecutive reads of one name (without a
  trailing `/D`) as one fragment; classify refuses two adjacent pairs of one name.
- **Accuracy of inexact arms (benchmark).** `compare-pairs` (format 3) joins two BAM files' primary
  records by read name on disk and gives each read the first kind of difference that applies: a
  mate mapped in one file only; placed elsewhere (reference, position, strand or CIGAR); FLAG (such
  as the proper-pair bit bcftools reads); mate fields or TLEN only; MAPQ only; reads with other
  primary records, and reads in one file only, are counted apart. `compare-vcf` (format 2) adds a
  record-level concordance by position: identical; the same alleles and first-sample genotype with
  other fields differing; another genotype; in one file only; for SNVs and other variants.

## 6. Competitors

### 6.1 One resource rule for every arm

Every program gets all T hardware threads of the machine (minimap2 `-t T`, samtools `-@ T`,
LevioSAM2 `-t T`, T tiles called at a time, the engine's stages `--threads T`). samtools sort beside
an aligner gets 8 GB in total on a 32-GB machine (`-m` = 8 GB / T; 12 GB on 48 GB, 16 GB on 64 GB or
more), a sort that runs alone twice that; BAM compression uses samtools' default level in every arm.
T and the budgets are read from the machine each time the campaign starts (5.7, `bench/v4/hw.py`),
and a campaign's work folder keeps to the machine it started on. Per-update preparation shared by every sample (gl1-seq's plan
and block sets, LevioSAM2's chain index, the chain file, minimap2 indexes, tiles, rtg SDFs) is
reported apart from the per-sample times; so is the per-sample insert-size measurement CrossMap
needs.

### 6.2 Arms

All arms start from the same original analysis (old BAM, old VCF, old tiles) and end with an
indexed BAM on the new reference and calls by the same tiled caller, so their outputs can be
compared with the baseline record by record and call by call.

| Arm | What it runs | Exact? |
|---|---|---|
| `full` | §4.2 on the new reference | baseline |
| `gl1seq` | §4.1 (`align/minimap2-sr/7`, `call/bcftools-mpileup/6`), stationary and tie-free rules for updates that move coordinates; on the headline update also `gl1seq.block` (`/3`), `gl1seq.vanish` (`/4`), `gl1seq.local8` (`/8`) and `gl1seq.noreach` (calls planned without §3.2) | yes (tested) |
| `leviosam2` | LevioSAM2 (bioconda) paired-end workflow (its `workflow/leviosam2.py`): `index`, `lift -m -f` with the Illumina preset (`-G 0`, `-S hdist:5`, `-S mapq:30`, `-S aln_score:200` — the preset's 100 for bwa-mem at minimap2's match score 2), `samtools sort`, `collate`, re-alignment of the deferred pairs with the same minimap2 command as the baseline, `sort -n` twice, `reconcile -m`, `samtools merge`; then tiled calls | no |
| `crossmap_bam` | CrossMap 0.7 BAM lift-over through the certificates' chain, parallel: the old BAM cut into about 3T chunks (by records' start positions), each lifted by one CrossMap process (the function its `bam` command calls, no tags appended, with the sample's insert-size mean and standard deviation for its proper-pair window) and sorted, T at a time; `samtools merge`; tiled calls | no |
| `crossmap_vcf` | CrossMap 0.7 `vcf`: the old calls lifted, no new alignment; `bcftools sort` | no |
| `region_remap` | FixItFelix-style: pairs with a record overlapping a changed interval (± pad) re-mapped with the same minimap2 command and merged by the engine's merge; calls recomputed in tiles meeting the changed intervals | no |
| `region_remap_wide` (5.11) | the same with the intervals a user who knows the update would take: the changed intervals and the loci listed as their partners (for masked false duplications, the true copies the reads move to), each widened by 5 kb, for the re-mapping and for the calls; updates that keep coordinates | no |
| `bcftools_liftover` (5.11) | BCFtools/liftover (Genovese et al. 2024) on the old calls with both references and the certificates' chain; rejected records counted; `bcftools sort` | no |

The chain given to the lift-over tools is the most favourable standard map: one block across
same-length replacements (substitutions, masks), gaps for length changes, a new chain where order
breaks, identity chains for unchanged sequences.

Lifted calls are not asked for byte equality (5.11): beside the record-by-record comparison, the
arms that lift calls are compared with full recomputation's calls as variants, both normalised the
same way (multi-allelic records split, indels left-aligned on the new reference), with the records
the tool rejected and the lifted records whose REF allele is not the new reference's counted.

## 7. Experiments

| | Question | Design |
|---|---|---|
| E1 | Speed and exactness per update | NA12878 30×, every update, every arm |
| E2 | Run-to-run variation and determinism | gl1-seq arms 3× (each checked against its full arm by digest), the full arm of one update 3× |
| E3 | Across genomes | 4 unrelated genomes on the headline update, `full` and `gl1seq`: HG002 and HG005 (their published PCR-free FASTQ files), HG00096 and NA19240 (1000 Genomes CRAM); HG002 also with the competitors, scored against GIAB v4.2.1 and the medically relevant genes benchmark |
| E4 | Thread scaling | 4, 8, 12, 16, 20 threads (every program), keyed 2× subsample |
| E5 | Coverage scaling | keyed 5× and 15× subsamples (30× from E1) |
| E6 | Successive corrections | GIAB's first masked GRCh38 (grc-v1), then its second (grc-v2) from the first step's gl1-seq outputs: documented history |
| E7 | Adversarial correctness | synthetic references and updates (repeat families, segmental duplications, tandem arrays, N runs; masks, substitutions and indels in repeats, moved and duplicated blocks, deleted copies), simulated pairs, 200 seeds; `/4`, and `/3` beside it where coordinates stay |
| E8 | Audits | every audited pair and tile of every run, pooled; a one-sided 95% bound on the per-pair failure rate, and one for the pairs `/4`'s vanish rule reused |
| E9 | Planner | two rules, in order: an update whose zones cover more than half of the genome is planned as full recomputation from the plan alone (no read is read; its gl1-seq time is full recomputation's); otherwise the re-mapped share is estimated from the first 2 million pairs (95% Wilson interval) and compared with the measured share; the plan it implies (reuse when the upper bound is below 0.85, else full recomputation) and its speedup |
| E10 | A CRAM-only archive (5.11) | NA12878's original BAM as CRAM 3.0 (NM and MD kept as they are) and 3.1: sizes, times to write and to read; the round trip, decoded and restored (§4.2a), checked against the BAM's ordered digest and compared record for record (3.1: by the digest); per update (default: the headline update), from CRAM to CRAM: gl1-seq (decode and restore with the digest checked, the pairs from the alignment with the reads digest checked and the names' endings put back, the E1 arm, encode) and full recomputation as archives do it (the FASTQ rebuilt with samtools collate and fastq, map, sort, call, encode), against E1's full arm. A round trip that is not equal leaves the arms unrun and says so (the campaign goes on; `e10_required` stops it there) |

| E11 | Another assembly (5.11) | NA12878 on T2T-CHM13v2.0 and the published change to its analysis set (chrY's pseudoautosomal regions masked): original, `full`, `gl1seq` |
| E12 | Successive moving updates (5.11) | on a keyed 17% subsample, the rearrangement and then a second rearrangement of the same sequence from the first's gl1-seq outputs, under each moving rule |

From 5.11 (campaign v60) the headline update is documented: the difference between the GRCh38
analysis set and GIAB's masked copy of it, second release, checked against the publisher's list of
12 intervals (`bench/home/make_updates.py`). The updates `rearrange`, `major-snv` and `major` are
constructed by the benchmark and are not published reference releases. v59's `fixitfelix` update
masked both members of each of FixItFelix's twelve pairs, the true loci with the false copies, which
no published reference does; it is kept only so that v59 can be reproduced. E7 adds targeted cases
(§2.2, §2.6, §3.2); E9 a second estimate, from a keyed subsample drawn across the input; accuracy is
given per truth set and stratum (where alignments changed; the partner loci), with the analysis on
the old reference scored beside those on the new; and every arm starts on a disk that was trimmed
and whose write rate was measured (`bench/v4/disk_probe.py`).

Every step records wall time, user and system CPU (per process, `wait4`), peak memory of the
process tree (sum of PSS, sampled), bytes read and written (`/proc/PID/io`), CPU frequency and
temperature samples, and package energy when RAPL is readable. From 5.11.2 a pipeline step with an
aligner also records what the stage after the aligner waited for, from the kernel's counters: the
rates and request times of each disk, the threads kept busy, the time tasks were stalled on I/O,
and the busiest threads (`bench/v4/stagewatch.py`). v59 had put that stage's time down to a disk
that was not trimmed; v60, which trims before every arm, found it no shorter. Accuracy of the
inexact arms is measured against the full arm (read-level discordance by kind, from a partitioned
hash join of the two BAMs; calls with `rtg vcfeval`) and against the GIAB NA12878 v4.2.1 truth in
its confident regions for updates that keep coordinates; from 5.11.2 every call set is normalised
against its own reference first (`bcftools norm`), since rtg scores an indel written with its
repeat as REF, as bcftools call writes it, below the same indel trimmed. Speedups carry 95%
percentile-bootstrap intervals over replicate runs.
