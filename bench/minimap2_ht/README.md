# minimap2 with a tie report

Under a certificate that moves coordinates, `gsq reuse-reads --moving-rule tie-free` moves a read
pair's old alignments into the new coordinates when the aligner reports that no order among
candidates of equal score decided anything for it (THEORY §14, Proposition 21; a *reported*
condition, THEORY §14.9). The default rule, `stationary`, needs no report (Proposition 22). This
directory turns minimap2 2.28 (r1209) into an aligner that reports it.

    # in a pristine minimap2 2.28 source tree (github.com/lh3/minimap2, tag v2.28)
    patch -p1 < minimap2-2.28-gsq-ht5.patch      # or: python3 apply_ht_patch.py .   (--ht4: 4.1's build, --ht3: 3.3a4's)
    make
    python3 harness/run_harnesses.py .           # each known order-dependent decision is flagged in both orders

The ht3 binary prints version `2.28-r1209-gsq-ht3` and writes one more tag on every mapped SAM
record, `ht:i:N`, whose bits say what was, or under another order of tied candidates could have
been, decided by an order rather than by scores while the record's read pair was mapped (ht4, below,
writes the same tag and adds a report for gl1-seq 4.1):

| bit | where the order is consumed | matters under |
|---|---|---|
| 1 | `mm_set_parent` before alignment: the first two chains of equal score; two overlapping chains of equal score, one of them a parent; a child that two parents of equal score would both take | any move |
| 2 | the same after alignment (DP scores) | any move |
| 4 | `mm_pair`: more than one pairing with the best score | any move |
| 8 | rechaining test: more than one chain with the best score | any move |
| 16 | `mm_select_sub` dropped a qualifying candidate at its cap; two written records of equal score | any move |
| 32 | two anchors at one reference position (the heap that merges occurrence lists compares positions only) | reordering |
| 64 | `mm_select_sub`, `mm_select_sub_multi`: a child may read its parent from a slot that in-place compaction overwrote (a candidate dropped, a child of a primary other than the first, two candidates of equal score) | any move |
| 128 | `mg_chain_backtrack`: more than 64 chain ends with two of equal score, left by the unstable in-place radix sort in an order that depends on other loci | reordering |
| 256 | `mm_pair`: two candidates with one sort key (sequence, start, orientation), whose hash order decides `last[]` and the loop's break | any move |
| 512 | `mm_pair`: a start of 2^30 or more, where `rs << 1` overflows and the key loses its sequence (gsq also never moves pairs on sequences that long) | any move |
| 1024 | `mm_set_inv_mapq`: an inversion's MAPQ from its neighbours in coordinate order (unreachable with `-x sr`) | reordering |

"Any move": the order comes from a hash of reference positions (or from positions themselves), so a
certificate that changes coordinates can change it; "reordering": the order comes from the place of
loci in the reference, which only a certificate that moves or repeats pieces can change
(`gl1seq.pipeline.tie_mask`). A certificate that keeps coordinates leaves every order as it was.

Bits 64-1024 are new in ht3 (3.3a4). An independent review of minimap2's source found those five
decisions unflagged by ht2 (3.3a3); `harness/` holds a minimal reproduction of each, run in both
orders of the tied candidates, which `run_harnesses.py` checks are flagged in both (ht2 fails it).
Each bit is set under conditions an order of tied candidates does not change, so that the old
mapping's report covers the new mapping's: for bit 64, the stale read itself need not happen in the
old mapping. Completeness of the report is established by that review, the harnesses and the
adversarial search of B28 (`bench/b28_adversarial.py`), not proven; THEORY §14.9 classes it as a
reported condition.

Nothing else changes: with the tag removed, the output is byte for byte that of minimap2 2.28 (ht2: B27,
20 comparisons; ht3: `b28_adversarial.py identity`, 20 comparisons and 5,240,143 records on B28's
references and B20's pairs, and B27 rerun with ht3; `harness/run_harnesses.py SRC --json OUT` records
the harnesses' verdicts, as in `bench/results/minimap2_ht_harness.json`). Record the patched aligner's
version in the analysis' manifest (`gsq manifest make --program-version 2.28-r1209-gsq-ht3`);
`gsq reuse-reads` refuses files of other versions for the tie-free rule.

`minimap2-2.28-gsq-ht2.patch` (and `apply_ht_patch.py --ht2`) is kept only to reproduce B27 as it
was recorded with 3.3a3.

## ht4 (gl1-seq 4.1): footprints for `align/minimap2-sr/4`

`minimap2-2.28-gsq-ht4.patch` (`apply_ht_patch.py` without options) builds `2.28-r1209-gsq-ht4`: the
ht3 report, and on the first SAM record of every read pair `hf:B:I,bits,flags,rid,rs,re,...`, what
`align/minimap2-sr/4` (engine/DESIGN.md §2.5) reads to decide that an update which only removes
anchors cannot change the pair's records:

| bit | where | meaning |
|---|---|---|
| 2048 | map.c | the re-chaining pass ran |
| 4096 | seed.c `mm_seed_select` | the first pass kept frequent seeds by their counts (a streak with `max_high_occ > 0`) |
| 8192 | hit.c `mm_gen_regs` | more than 64 chains, two with one sort key (unstable in-place radix sort) |
| 16384 | pe.c `mm_select_sub_multi` | a candidate was dropped while a child had a primary other than the first: which slot a child reads as its parent depends on what was dropped before it |
| 32768 | lchain.c `mg_chain_backtrack` | of more than 64 chain ends, two of equal score share an anchor on their backtracking paths: only then can their order, which removing other ends may change, change a chain |

`flags` holds the number of intervals, `1 << 16` when the first is the chain the re-chaining test
read, and `1 << 17` when the test ran on no chain; the intervals (sequence id, start, end) are that
chain's and those of every chain `chain_post` kept (the candidates that go on to alignment).
`gl1seq original-tee` removes `hf` with `ht` and writes the per-pair report to `SAMPLE.foot`. With
both tags removed the output is byte for byte minimap2 2.28's (on the chr21 stand-in's 590,205
pairs, 1,180,433 records). `harness/removal_ends.c` and `harness/removal_parent.c` remove anchors
or a dropped candidate and check that every change of outcome is flagged (on the shared-prefix
case: 693 of 2,070 configurations change L1's chains, all flagged by 32768; on separate paths none
changes and 32768 stays clear), and `run_harnesses.py` runs them on an ht4 build.

## ht5 (gl1-seq 5.1): where the ties lie, for `align/minimap2-sr/6`

`minimap2-2.28-gsq-ht5.patch` (`apply_ht_patch.py` without options; `--ht4` builds 4.1's ht4) builds
`2.28-r1209-gsq-ht5`: the ht4 report, and in the same `hf` tag, after the intervals, four values: per
chaining pass (the first, then the re-chaining pass) the sequence id and position of the largest
reference position at which two anchors met *and that has another anchor of its strand and sequence
within mg_lchain_dp's max_dist_x*; sequence id 0xffffffff (position 0) when the pass met no such group
or did not run. `flags` gets `1 << 18`. Bit 32 still reports every group of anchors at one position.

`collect_seed_hits_heap` merges the seeds' occurrence lists with a heap that compares positions only,
so two seeds of one hash (two mates' copies of one minimizer when they overlap) leave it in an order set
by the heap's arrangement, which a changed list elsewhere can change. engine/DESIGN.md §2.8 shows that
both runs' heaps make the same moves until the first pop whose successor differs (the *divergence
predecessor* of a changed list, which gl1seq prep 5.1 computes), and that a group with no other anchor
within max_dist_x cannot matter in any order (it links only within itself, across segments with score
1, so it scores at most k + 1 < min_chain_score). `align/minimap2-sr/6` reuses a pair whose lists change
when each pass's last group that is not alone lies before the divergence predecessor of every changed
seed the pass may keep.

Two harnesses check this on an ht5 build (`run_harnesses.py` runs them with the others):
`harness/tie_groups.c` runs `mg_lchain_dp` in both orders of a group's two anchors: inside an
overlapping pair the order changes the chain in 9 of 236 configurations; a group alone, with the pair's
locus 20-40 kb away, changes nothing in any of 7,128. `harness/ht5_report.py` maps hand-made pairs with
the binary: the reported tie lies at the locus where the mates overlap, not at a later lone copy of one
of their shared k-mers; mates that do not overlap report none; the same on the reverse strand.

With both tags removed, ht5's output is byte for byte stock minimap2 2.28's (the chr21 stand-in's
590,205 pairs, 1,180,433 records), and its report carries ht4's bits and intervals for every pair, so an
original analysis made with ht4 is given ht5's report by mapping its reads again with ht5 and keeping
only the reports (`gl1seq original-tee --reports-only`, checked by `gl1seq foot-compare`;
`bench/v4/campaign.py reports`).

## A test build that prints anchors, chains and regions (gl1-seq 5.4-5.5, `align/minimap2-sr/7` and `/8`)

`minimap2-2.28-gsq-dump.patch` is not an aligner for analyses: when `GSQ_DUMP_ANCHORS` is set it
prints on stderr, per pair, a line at the end of `collect_seed_hits_heap` for every chaining pass
(`GSQA`, the query name, the pass's `max_occ` (1000: the first pass; 5000: the re-chaining pass), the
anchor count, an FNV-1a digest of the anchors' `(x, y)` words in order, and `rep_len`), a line after
each pass's chaining (`GSQC`: the pass, the number of chains and of chained anchors, a digest of `u`
and the chained anchors), and a line after `chain_post` (`GSQR`: the number of regions kept,
`rep_len`, a digest of each region's score, count, hash, parent and anchors). Without the variable
its output is stock minimap2 2.28's. `engine/tests/replay_check.py` compares them with
`gl1seq replay-dump`, the engine's port of minimap2's seed path, chaining and chain_post
(engine/DESIGN.md §2.9, §2.10), which classify uses to replay the deferred pairs:

    cp -r minimap2-2.28 mm-dump && cd mm-dump && patch -p1 < minimap2-2.28-gsq-dump.patch && make
    python3 -I engine/tests/replay_check.py --root . --engine engine/target/release/gl1seq \
        --minimap2-dump mm-dump/minimap2 --work /tmp/replay_check
