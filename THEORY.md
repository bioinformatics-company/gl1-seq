# gl1-seq v3.3: theory

*© 2026 Bioinformatics LLC and Decentralized Science Labs LLC. This note, part of the specification, is licensed under the Creative Commons Attribution 4.0 International licence (CC BY 4.0, `LICENSES/CC-BY-4.0.txt`): anyone may copy, adapt and implement it, with credit. Implementations are covered by the patent pledge in `PATENTS.md`; the name gl1-seq by `TRADEMARKS.md`.*

This note states what the design guarantees, under which assumptions, and how each claim is
supported. Notation follows SPEC.md: `F(P, x)` is the canonical tree of code string `x` (length
`n`) under profile `P` (SPEC §4-§5), `K` is Keccak-256, `θ = τ / 2^64` the anchor probability
(1/3072 for nucleotides and bytes, 1/2048 for proteins), `h` the depth of a tree.

The central result is **local certifiability** (§2-§3): whether an object of an AMST belongs, at a
given place, to the canonical tree of its content can be decided from that object alone and one
bit saying whether it is the rightmost item of its level. Everything distinctive follows from it:
contracts verify trees object by object as they are written and register them in O(1) (§3); a
fraud proof descends to one locally checkable object (§9); a splice — an edit, a slice, a
concatenation, a rearrangement — is computed from the seams and *certified* from the seams,
without a challenger (§4-§5); and edit locality reduces to a Markov chain that can be solved
exactly (§6).

*What is prior work, and what is claimed here.* Content-defined Merkle trees with history
independence, structural sharing, diff and merge are established (prolly trees in Noms and Dolt,
the POS-tree of ForkBase, Merkle search trees), and so is the parameter choice behind local
certifiability, a minimum chunk length at least as long as the hash window (LBFS, restic, FastCDC
skip cut points before the minimum). Authenticated execution proves any operation of any
authenticated data structure from a root and the objects the operation reads (Miller, Hicks, Katz
and Shi, POPL 2014), so "verify a transformation from a root and a compact witness" is not new
either; and dynamic strings with split and concatenation over locally consistent parsings rebuild
only around the changed positions (Sahinalp and Vishkin 1994; Mehlhorn, Sundar and Uhrig 1997;
Alstrup, Brodal and Rauhe 2000; Gawrychowski et al., SODA 2018). The claims here are narrower:
(i) a proof that this parameter choice makes the *canonical form* of a content-defined sequence
tree checkable object by object, with exactly how much context any other choice needs (Theorems
2-3); (ii) splice certificates, which prove from the seams alone, without replaying an update
algorithm, that a tree is the canonical tree of a piece table of canonical trees (Theorem 6), with
an exact expected cost under an explicit model (Theorem 7) and a compact encoding whose size is
that of the input objects an update must read (Proposition 6.4); (iii) a lower bound showing why
conventional canonical Merkle trees, grouped by index, cannot do the same for length-changing
splices with any hash-based proof, one from which the verifier computes the new root (Proposition
17, §13; succinct arguments are outside its model), measured against authenticated execution in
B17; (iv) the composition of certificates into verifiable histories and identity-preserving
coordinate maps (Corollaries 6.1-6.2); and (v) certified reuse of downstream results (§14): sound
reuse decisions for local and k-mer-count semantics that read no producer-supplied dependency
list (Theorems 18-19), and, for programs gl1-seq does not define, declared semantics tested record
for record, conditions under which minimap2's alignments can be moved between coordinates (one
read from the record, Proposition 20, which B25 and B28 refute; one that a patched minimap2 states itself, Proposition 21, which B27 tests on untouched data and an independent source review corrected, §14.6; and one certified from the certificate, the reads and the old sequence, Proposition 22, the default since 3.3a4),
reuse contracts that say for every condition whether it is certified, reported by the program, assumed or audited (§14.9, applied to a second aligner in B29),
and audits that bound each run's rate of wrong reuse. The AMST is a specialization of the content-defined family
whose parameters were chosen to make local certifiability hold; §2 shows exactly which choices do.

## 0. Claims and their status

| Status | Meaning |
|---|---|
| **P** | proven here, unconditionally or assuming only the collision resistance of Keccak-256 (CR) |
| **M** | proven under the random-anchor model (§6), an explicit probabilistic assumption that real sequences violate where k-mers repeat |
| **E** | measured (benchmark in `bench/`, numbers in RESULTS.md) |
| **H** | heuristic estimate, not proven |
| **O** | holds only under operational assumptions about participants and the chain (§9.4) |

| # | Claim | Status | Where |
|---|---|---|---|
| 1 | `F(P, x)` is a function of `(P, x)`; the id is injective | P (CR) | Thm 1 |
| 2 | Leaves are self-certifying iff `Lmin >= k`; a rule with window `w` needs exactly `max(0, w - Lmin)` symbols of outside context | P | Thm 2 |
| 3 | A claimed tree is canonical iff every object is locally valid at its position | P | Thm 3 |
| 4 | Verify-on-write and O(1) registration; every node with at least two children, and every leaf, is the canonical tree of its own content | P | Cor 3.1-3.2 |
| 5 | The splice engine returns exactly `F(P, concatenation)` | P | Thm 4 |
| 6 | The engine reads O(depth x G_MAX) objects plus the re-cut leaves per seam | P (deterministic part), M (size of re-cut windows) | Thm 5 |
| 7 | An accepted splice certificate proves `output = F(P, concat(pieces))` for canonical inputs; a certified receipt, for its inputs and the sequences its delta inserts by reference (certified from letters or listed as assumed) | P (CR) | Thm 6, §5 |
| 8 | Expected leaves re-cut by an edit: 1.0054 (SNV) to 1.04 (20-bp indel) for DNA; 1.065 new nodes per level | M (exact), E (Monte Carlo, random DNA) | Thm 7, B11 |
| 9 | Inside an anchor-free stretch an indel re-cuts every leaf to the stretch's end (at least `⌈(v - p) / Lmax⌉`); no shift-invariant rule with bounded segments and lookahead avoids this in homogeneous runs; storage stays bounded by the period; in runs of identical items, verification work grows with the run, not with the certificate | P | Prop 8, 8.1 |
| 10 | Depth `<= ceil(log_4(n / Lmin)) + 2` | P | Thm 9 |
| 11 | Range proofs are sound and their size is `O(depth x G_MAX x 40 + range)` bytes | P (CR) | Thm 10 |
| 12 | The one-path dispute game is complete and sound against an honest challenger | P (CR) | Thm 11-12 |
| 13 | An optimistic receipt is final only if it is correct | **O** (A1-A6), not reducible to CR | §9.4 |
| 14 | Liftover maps coordinates exactly through the recorded script; a certificate's coordinate map proves symbol identity of every mapped interval (an interval without an image is not proven absent) | P (CR for maps) | Prop 15, Cor 6.2 |
| 15 | ... and the mapped interval is homologous to the original | **not claimed** | §10 |
| 16 | Storage, proof sizes, edit latency, gas, cross-species behaviour | E | B1-B16 |
| 17 | The compact binary form decodes to exactly the certificate it encodes, so verification and Theorem 6 are unchanged; its size is the input-side objects plus O(1) per derived object | P | Prop 6.4, B12 |
| 18 | In a canonical tree grouped by index, a splice that shifts items by a non-multiple of the fan-out forces every hash-based proof (one from which the verifier computes the output root; succinct arguments are outside the model) to carry about min(H, λ · items after the seam) bits, H the entropy of the shifted content; with fixed-size leaves, a length change forces Ω(symbols after it) | P (random-oracle model) | Prop 17 |
| 19 | Against authenticated execution on conventional canonical trees: binary trees over fixed chunks give 2.5 times smaller proofs for substitutions but megabytes for any indel, slice or move; content-defined leaves grouped by index match the AMST on point edits that keep the leaf count and cost 10^2 kB when it changes (0.5-1% of edits) and for slices and moves, but match it on a revision whose seams are dense; AMST certificates stay at 5-16 kB for every point edit, slice and move measured; on the AMST, the replay witness of the reference engine is about twice the certificate for point edits, 1.2-1.3 times for slices and moves, and the same size for the revision | E | B17, §13 |
| 20 | Repository edits use the splice engine; ids equal those of the 3.0-3.1 editor; with nothing cached an edit reads only the seams (5.1 ms at 1 Gb against 411 ms for the 3.1 path) | E (tests), E (B13r latency) | §4, B13r |
| 21 | A certified correction of a documented reference error restores unique placement of reads; certified protein derivations agree with Swiss-Prot for 92.6% (chr22) and 96.6% (chr21 subset) of genes through certified steps alone, disagreements classified; a certified assembly map proves 2,239 of 2,329 chr22 transcripts unchanged | E (independent curation, criteria stated in advance) | B18 |
| 22 | A footprint-determined result is reused soundly when its structure is equal and every footprint interval of the new record is a strict image of the old one under a verified certificate; the check reads no sequence | P | Thm 18 |
| 23 | Under a verified certificate, k-mers outside the touched set keep their occurrences (translated) and counts; count changes are computable from the symbols of the touched ranges (around the seams, plus deleted, duplicated and literal sequence), without recounting; k-mer-count semantics (uniqueness) are reused soundly | P | Thm 19, Cor 19.1 |
| 24 | Seed-and-extend alignments of reads none of whose k-mers is touched, or occurs within `W` of a seam or changed range, are unchanged, translated through the copied pieces (declared for minimap2 -x sr: k 21, w 11, W = 2 kb; version 2, the 3.3a3 default, has no exemption; version 1 assumed that k-mers occurring more than 5,000 times in both sequences give no seed); under a certificate that moves coordinates a pair is moved, by default, only when none of its k-mers lies in a piece copied to another position (Proposition 22), or, when asked, when minimap2's tie report is clear (Proposition 21) or its placement was unique (Proposition 20, refuted by B25 and B28) | rests on declared aligner properties; E (B20: 1,411,639 reused pairs; B24: 2,905,483 reused pairs over three held-out updates and three read sets, two of them real; none differ from full re-mapping; B25, B27: claims 34-37) | §14 |
| 25 | Reuse agrees with full recomputation on reference corrections, an assembly revision with two annotation releases (four conditions) and simulated structural variants | E (B19: 196,540 decisions, 189,158 reused, none wrong) | B19 |
| 26 | Pileup calls farther than `D` = 1 kb from every changed alignment record and changed base are unchanged; the caller reruns on the rest, widened by a 2-kb guard band whose records are discarded (declared for bcftools mpileup \| call) | rests on declared caller properties; E (B20: merged calls equal full recalling in every field, z-scores included) | §14 |
| 27 | Declared semantics compose along a pipeline: if every stage's declaration holds, the merged final output equals full reprocessing (the converse does not follow, so each stage is tested) | P (given each declaration), E (B20, every stage record for record) | §14 |
| 28 | Across the canonical-tree family, against a model estimate of the witness an optimized replay verifier must read: the AMST certificate is within 6% of the AMST's own estimate for point edits and slices, 11% larger for a 1-Mb move and 5-6% larger for dense updates, and at most 1.19 times the smallest estimate of any content-defined grouping; prolly-style windows need 0.87-1.18 times the AMST estimate for point edits and 0.95-1.09 times for slices and moves with w = 2 or 4 (a window of at most G_MIN children never crosses a group start, so it reads no neighbour), 1.04-1.24 times with w = 8; index-grouped content-defined leaves need 8-23% less for point edits but 6.1 times for a 5-Mb slice and 11.7 times for a 1-Mb move. Estimates, not bounds; B22x implements the competing verifiers for w = 2 and 4 and finds the model about half of what an executable replay verifier reads for point edits (claim 42) | E (model witness, bench/b22_family.py) | B22 |
| 29 | AMST certificate size by sequence context: medians 4.6-6.1 kB in every stratum (gap edge, low complexity, leaf end, repeat, unique); 99th percentiles 20.8-23.9 kB for indels in repeats (maximum 28.2 kB), at most 18.3 kB elsewhere | E (200 positions per cell, bootstrap intervals) | B22 |
| 30 | A plain chain file lifts intervals whose bases changed without saying so (CrossMap with the Ensembl chains: 29 CDS intervals of chr21 and chr22 whose sequence differs between GRCh37 and GRCh38); a strict lift through a certificate refuses them | E | B21 |
| 31 | Protein differences between (GRCh37, Ensembl 75) and (GRCh38, Ensembl 111) on chr22 separate into annotation-driven (115 transcripts), reference-driven (18) and both (1) by the four-condition design | E | B21 |
| 32 | Selecting reads to re-map from the alignments, as alignment lift-over does, does not reproduce full re-mapping: LevioSAM2's selection rules (lift with no gap allowed, commit thresholds, collate, reconcile; implemented from its source) on B20's reads leave, as its workflow reconciles them, 23,275 pairs different when only unliftable pairs are re-mapped (0.8%), 8,359 at MAPQ >= 10 (6.3%), 2,818 at its BWA-MEM preset (7.9%) and 89 when only mapping quality 60 is kept (10.9%), the differences being stale mapping qualities, lost supplementary alignments and, with lift only, 31 placements; CrossMap, an executable lift-over that re-maps nothing, leaves 38,334 (15,093 in placement, 23,241 in mapping quality alone; its own proper-pair flag and template lengths not counted); certified reuse re-maps 28.2% and leaves none | E (LevioSAM2's rules re-implemented, the tool itself not run; CrossMap run) | B23 |
| 33 | The declared semantics held on held-out updates: three further coordinate-preserving updates of chr21 (the U2AF1 locus masked alone, 1,000 point corrections, the 27,013 gnomAD major alleles), each with 1.97 million simulated pairs and the real NA12878 and NA19401 pairs, merged alignments and calls equal to full reprocessing in all nine tests, every field, under the default align/minimap2-sr/2 (2,905,483 reused pairs; 16–85% of a read set, fewer the denser the update); the first declaration's frequent-k-mer exemption reuses 8,125 more pairs over the nine tests (at most 0.41% of a read set); every pair the exemption reused was exact too | E (B24) | §14, B24 |
| 34 | On chr21 + chr22 as one reference, with one certificate per changed sequence and four updates (three move coordinates), reused records and old calls moved by their pieces' offsets give merged calls equal to full recalling in all 12 tests; 2,970,774 pairs reused, 1,064,814 moved, one of them different from full re-mapping under rule unique (its overlapping reads swapped minimizers between their chains: seeds at one position follow the heap order of other loci). Moving every pair the k-mers allow, as a lift-over by offset does, leaves 38,552 of 2,437,917 different | E (B25) | §14, B25 |
| 35 | With minimap2's tie report (bench/minimap2_ht, ht3) clear of the bits that matter under the certificate (1-16, 64, 256, 512; also 32, 128 and 1024 when a certificate reorders or repeats pieces), a reusable pair's output on R' is its output on R translated | P from minimap2 2.28's source, given that the steps the report watches are all the steps that consume an order among equal candidates (declared; the first list missed three steps and two edge cases that an independent review found, §14.6; tested by B27 with ht2 and B28 with ht3) | Prop 21, §14.6 |
| 36 | The tie report changes nothing else: with the tag removed the output is minimap2's byte for byte | E (B27: 20 comparisons, 10,683,666 records, ht2; ht3 on every read set and reference of B28) | B27, B28 |
| 37 | Rule tie-free on development data (B25's three moving updates, three read sets): every one of the 38,552 pairs that differ when moved reported a tie; 2,167,881 pairs moved (83,064 more than rule unique), none different, the anchor-order pair included. Frozen, on untouched data (GRCh38 chr20:1-2 Mb + chr21 + chr22; scattered indels and substitutions, a chr20 rearrangement, dense masks; four 1000 Genomes individuals, 600,000 new simulated pairs, the nf-core normal and tumour pairs): Under the two updates that move coordinates, moving every pair the k-mer test allowed left 20,084 of 1,545,987 different, every one of which had reported a tie; the tie-free rule moved 1,369,772 with none different, and unique placement, exact here too, moved 1,089,920. In all 21 tests the merged calls under the tie-free rule equalled full recalling in every field | E (B27) | §14, B27 |
| 38 | A keyed uniform audit of n reused pairs with none differing bounds the run's rate of wrong reuse by 1 - (1 - c)^(1/n) at confidence c, and n = ⌈ln(1 - c)/ln(1 - p)⌉ pairs reach a target p (29,956 for p = 10^-4 at 95%); a call audit recomputes keyed random windows outside the regions | P (Clopper-Pearson; the key makes sampling independent of correctness) | §14 |
| 39 | The planner, run as the command (`gsq reuse-reads --plan auto`, deciding before classification from the certificates' zones and the pair count, then from a keyed sample): its choices, decisions included (0.01–65 s each), took 1,769 s in all, against 1,259 s for the faster path every time, 2,061 s for always reusing and 1,404 s for always re-mapping; it chose re-mapping in 12 of the 20 cases where reuse loses, but reuse in 8 where re-mapping was faster, because it counts pairs rather than the time each takes and leaves out fixed costs. Reuse was faster than re-mapping every pair in 2 of the 22 cases: the five-mask correction and the U2AF1 correction with the simulated pairs, updates confined to a few loci, where it re-mapped 28% and 22% of the pairs (146 and 128 s against 210 and 208 s). | E (B26) | B26 |
| 40 | End to end, sorting and indexing included, the certified update of B20 takes 279 s against 469 s for full reprocessing (medians of three runs; version 3.3a4, every check on, merge and regions steps with two workers; outputs equal; peak memory 895 MB against 880 MB; version 3.3a3: 264 s against 451 s) | E (B20 e2e) | B20 |
| 41 | The reuse record and the manifest bind every later step: reuse-merge, reuse-regions and reuse-calls refuse a changed manifest, an old SAM or VCF other than the ones bound, SAM `@SQ` or VCF `##contig` lines of other assemblies, and calls without the regions record | E (negative tests) | SPEC §15 |
| 42 | Executable competitors over the same leaves: the AMST compact certificate is 1.8–2.1 times smaller than the AMST's own replay certificate and 1.5–2.3 times smaller than prolly-style replay certificates (w = 2, 4) for point edits, 1.1–1.5 times for slices and moves, and 3–5% larger for dense updates; prolly-style replay certificates are 0.80–1.10 times the AMST's | E (B22x) | B22x |
| 43 | A reusable pair none of whose k-mers occurs in a piece copied to another position has, under minimap2 2.28 -x sr, the same output on R' as on R, coordinates included | P from minimap2's source, given determinism, occurrence thresholds fixed by the preset, integer `-f` and a single-part index (no assumption about which steps consume orders) | Prop 22 |
| 44 | An independent review of minimap2 2.28's source found three order-consuming steps the ht2 report did not watch (stale parents after in-place compaction, unstable backtracking order above 64 chain ends, equal pairing keys) and two edge cases (pairing keys from 2^30, inversion MAPQ); ht3 flags each with a condition no order of the tied candidates changes; the four harness programs for the three missed steps fail with ht2 and pass with ht3, a fifth shows the pairing key losing its sequence from 2^30, and with the tag removed ht3's output equals stock minimap2's (20 comparisons, 5,240,143 records) | E (harnesses, results/minimap2_ht_harness.json; review; b28_identity.json) | §14.6 |
| 45 | Against an adversarial search (three repeat-rich synthetic references, five moving certificates each, two libraries): moving every allowed pair leaves 76,761 of 1,172,612 different; rule unique 349 of 782,729; tie-free with ht2's bits 0 of 729,437; tie-free with ht3 0 of 720,494; stationary 0 of 305,355; their union 0 of 859,430; every differing pair had a k-mer in a moved piece and an ht3 bit that matters | E (B28) | §14.6, B28 |
| 46 | Reuse of a program's output is a contract C ⟹ P(R', x) = T_Δ(P(R, x)) whose conditions are each certified, reported, assumed or audited; a condition a run cannot settle makes C false and the step recomputes or refuses | definition; the classification of each condition is stated, not proved | §14.9 |
| 47 | BWA-MEM 0.7.19: re-mapping a keyed 10% subset alone differs from mapping all pairs together for 483 of 9,985 pairs (ties keyed on the read's ordinal) and for none with ties keyed on the name; under B20's update merged alignments equal full re-mapping only with name-keyed ties, a fixed insert size and bwa's ambiguous-base replacements modelled (0 of 59,962 reused and 0 of 40,038 re-mapped pairs differ) | E (B29) | §14.9, B29 |
| 48 | reuse-merge, reuse-regions and reuse-calls refuse inputs with a missing or repeated mate, inconsistent mate fields, stray secondary records, other aligner versions, options or read groups, other samples or header definitions; reuse-merge writes nothing then; with N worker processes the output, checks and refusals are those of one process | E (negative tests; tests compare 1 and 3 workers byte for byte) | SPEC §15 |
| 49 | Planner v2 on B26's 22 measured cases, every parameter fitted leaving the case out: 21 right choices (v1 14), 1,474 s in all (v1 1,769 s; always re-mapping 1,404 s; the faster path every time 1,259 s) | E (re-analysis of measured runs) | B26 |
| 50 | reuse-merge and reuse-regions keep 8-24 bytes per pair of state; their peak memory was 0.15-0.5 GB from 125,000 to 1,000,000 synthetic pairs, growing by 2-76 MB per doubling (most with two workers: 46-76 MB, more than the per-pair state); projected for a 30x genome, 2.8-3.7 GB and 2.1 h + 1.3 h on one core | E (B30; the projection adds a model of the per-pair state, 8.8 and 11.7 bytes, to the largest measured peak and extrapolates a linear fit of time; it is not an extrapolation of the measured peaks) | B30 |
| 51 | B27 rerun with the reviewed report (ht3), on the development data (B25's three moving updates, three read sets) and the untouched data (two moving updates, seven read sets): stationary moved 945,393 and 888,874 pairs, tie-free (ht3) 2,079,851 and 1,344,870, their union 2,250,672 and 1,490,970, none different from full re-mapping; merged calls under the union equal full recalling in all 21 untouched tests; 1% audits of the union found none of 22,359 and 14,738 sampled pairs different; with the tag removed ht3's output equals stock minimap2's in 20 of 20 comparisons (10,683,618 records) | E (B27, `b27_ties_ht3.json`) | §14.6, B27 |
| 52 | bcftools mpileup (1.21 to 1.24 and its development code) writes INFO/MQSBZ and INFO/BQBZ on indel records from the last SNV candidate before them (the tests are computed for SNVs only and the stored values are never reset), so these fields of an indel record depend on an earlier site at any distance, which no guard band bounds; on the whole-genome kit's chr21 stand-in (20,000 pairs) each of the four dense-update runs had one indel record differing in these two fields only; with them removed from indel records in both arms (`call/bcftools-mpileup/2`) every call of every update and rule equalled full recalling | E (bcftools source, `bam2bcf.c` `bcf_call_combine`; the campaign stand-in) | §14.7 |
| 53 | reuse-calls compares by content (the SHA-256 the original analysis' manifest records) the files that define a caller's computation (bcftools mpileup -G and -S, call --ploidy-file, -S and -G), and `--unchecked-tools` never waives read groups, samples or header definitions | E (negative tests, `tests/test_intermediates.py`) | SPEC §15, §14.9 |
| 54 | At a column of more than 250 reads, bcftools mpileup (htslib 1.21) skips reads that start at the current column (depth cap, `bam_plp_push`), and above 255 bases its genotype likelihoods use a random 255 from one generator per run (`errmod_cal`), so calls there depend on the order of reads that start at one position and on every earlier such column of the run; the smoke run found 7 and 19 records differing at such columns with alignments equal (fixitfelix; rearrange), and B31 reproduces both effects; with no cap, the merged file in the reads' order and sequences with such a column in their regions called whole (`call/bcftools-mpileup/3`), merged calls equal full recalling on B31's data and in all 7 runs of the whole-genome smoke stage (every update and rule; 5 to 8 sequences per run called whole) | E (htslib and bcftools source; B31; the smoke runs, 3.3a5 and 3.3a6) | §14.7 |
| 55 | Under a verified certificate, a pair none of whose candidate minimizers (every k-mer minimal in some window mm_sketch can emit from: a superset of its minimizers, checked against minimap2's sketch.c on 1.56 million sequences) is stored by either minimap2 -x sr index within the zones, except hashes stored more than 5,000 times by both, gets the same alignments on R' as on R, translated (`align/minimap2-sr/3`, version 4's engine); its reusable set contains version 2's | rests on declared aligner properties (minimap2 2.28's seeding passes, read in the source); E (chr21 stand-in: four updates, both moving rules, merged BAM equal to full re-mapping record for record in order; the whole-genome campaign, bench/v4, tests every update) | Prop 23, §14.11 |
| 56 | Calls made per content-defined tile, in both arms, are reused per tile (POS moved) when no record whose caller's view (every fixed field, name, CIGAR, sequence, qualities; aux fields RG, NM, BQ, ZQ, CG) changed, no unmovable record and no changed output interval lies within pad of the tile (`call/bcftools-mpileup/4`); audited by recomputing a keyed sample of reused tiles | rests on declared caller properties (bcftools 1.21's reads of a record, checked in its source); E (chr21 stand-in: merged VCF equal to full recalling, header and every field, in every run; masks: 23 of 84 tiles called instead of 82 with every byte compared) | Prop 24, §14.11 |
| 57 | Tiles called many per run with bcftools 1.21-gsq-b1 (`call/bcftools-mpileup/5`: before each region of `-R`, the bias scalars `bcf_call_combine` leaves behind set to zero and `hts_drand48` seeded with mpileup's seed) get exactly the records each gets alone (`/4`) | rests on bcftools 1.21's and htslib 1.21's source (the two states a run carries across regions); E (chr21 stand-in: stock bcftools in batches differed in 4 of ~1,250 tiles, BQBZ and MQSBZ of one indel record each, none in ~3,200 tiles with those set aside); every campaign compares a keyed sample and deep tiles with tiles called alone | Prop 26, engine/DESIGN.md §3.1 |

---

## 1. Model

A **windowed greedy cut rule** `R = (w, Lmin, Lmax, α)` segments a string `x` of length `n`: an
item `p >= w - 1` is an *anchor* when `α(x[p - w + 1 .. p]) = 1`; the segment starting at `s` ends
after the first anchor `p >= s + Lmin - 1`, or at `s + Lmax`, or at `n`, whichever comes first, and
the next segment starts there. Leaves use `w = k` and `α(kmer) = [mix64(kmer XOR σ) < τ]` (SPEC §4);
every internal level uses `w = 1`, `Lmin = G_MIN = 4`, `Lmax = G_MAX = 64` and `α = flag` on the
item's hash (SPEC §5); record pages add a byte cap (SPEC §7). The canonical tree applies the leaf
rule to the codes and the grouping rule level by level until one item, the top, remains.

An object is **valid as last** / **valid as non-last** when it satisfies the predicates of SPEC
§4-§5 for that role. Its **position class** in a tree is *last* if it is the rightmost item of its
level (it ends at `n`), *inner* otherwise. An object is **locally valid at its position** when it
decodes strictly, has the expected level, family and length, its children's lengths add up to its
span, and it is valid for its position class; a top node must have at least two children.

**Theorem 1 (canonicality and injectivity).** `F(P, x)` is a function of `(P, x)` alone, and the
id `K(0x02 | P | 3 | n | top)` is injective on `(P, x)` unless Keccak-256 has a collision.
*Proof.* The cut and grouping rules are deterministic functions of the codes and of child hashes,
every leaf has exactly one encoding (SPEC §3), and every node's bytes are fixed by its children, so
the construction is a function. For injectivity, two different `(P, x)` with the same id give equal
preimages `0x02 | P | 3 | n | top` (else a collision of `K`), so equal `P`, `n` and top hash; descend
from the top: equal hashes of different preimages are a collision, and domain tags make a node
preimage and a leaf preimage distinct, so equal hashes force equal node bytes, hence equal child
lists, down to equal leaves, whose strict decoding gives equal codes. ∎

---

## 2. Self-certification

Call a rule *c-certifiable* when there is a predicate `V` such that, for every string `x`, every
canonical boundary `s` of `x` and every `e > s`, the canonical segment of `x` that starts at `s`
is `[s, e)` if and only if `V(x[max(0, s - c) : s], x[s : e], [e = n])`. A 0-certifiable rule is
*self-certifying*: a segment's canonicality depends on its own symbols and one bit.

**Theorem 2.** (a) A windowed greedy rule with `Lmin >= w` is self-certifying.
(b) A rule with `Lmin < w` is `(w - Lmin)`-certifiable, and in general no better: for the anchor
function of SPEC §4 with `k = 16` and any `Lmin < 16` there are strings `x, x'` with a common
canonical boundary `s` that agree from `s - (w - Lmin) + 1` on, such that a segment starting at `s`
is canonical in `x` and not in `x'`.

*Proof.* (a) The end of the segment starting at `s` is decided by the anchor status of items
`p in [s + Lmin - 1, e - 1]` (and by `Lmax` and `n`). Each status reads `x[p - w + 1 .. p]`, and
`p - w + 1 >= s + Lmin - w >= s`: every window lies inside the segment. So `V` evaluates the rule
on the segment alone: no anchor at relative positions `[Lmin - 1, L - 2]`, `L <= Lmax`, and, unless
`e = n`, an anchor at `L - 1` with `L >= Lmin` or `L = Lmax`. These are the predicates of SPEC §4.
(b) Upper bound: the windows read start at `s + Lmin - w`, so `w - Lmin` symbols before `s`
suffice. Lower bound, constructively for `Lmin = 8`, where `w - Lmin = 8`: let `s = 16384 = Lmax`,
`x = A^16385 | CAAATTT | ...`, and let `x'` differ from `x` only at position `s - 8 = 16376`
(`A -> C`). No 16-mer `A^16` is an anchor, and none of the eight 16-mers of `x'` that contain the
`C` and end before `s` is one, so both strings have a forced boundary at `s`. The window ending at
`s + 7` covers `[s - 8, s + 7]`: it is `A^9 CAAATTT` in `x`, an anchor, and `C A^8 CAAATTT` in `x'`,
not an anchor. So the 8-symbol segment `x[s : s + 8]` is canonical in `x` and not in `x'`, though
the two strings agree on `[s - 7, ∞)`: no predicate that reads only 7 symbols of context decides
it. The same 16-mer is a witness for every `Lmin` from 7 to 15 (segment `A^(Lmin - 7) CAAATTT`, the
change at `s - (16 - Lmin)`); for `Lmin` from 1 to 6, where the segment is too short to choose the
window freely, a search over the 15 symbols the two strings share in the deciding window finds one
in a few thousand trials. `tests/test_splice.py` checks all fifteen against the reference
segmentation. ∎

Internal levels have `w = 1`, so any `G_MIN >= 1` makes nodes self-certifying. For comparison,
Noms (prolly trees) cuts after a 64-byte window hash with no minimum chunk size, so a chunk's
validity depends on up to 63 bytes of its predecessor; its internal levels hash windows of the
serialized child entries, which again cross node boundaries. The POS-tree of ForkBase uses a
rolling hash without a minimum at the leaves (context `w - 1`) and a pattern on each child's id at
internal levels (context-free, like AMST nodes). Both systems verify that bytes belong to a root,
not that the chunking is canonical. B9 measures the property against these designs with the same
leaf codec and matched chunk sizes. On chr21, a prolly-style rule with a 64-symbol window and no
minimum needs 63 symbols of the predecessor; 81 of 1,965 sampled canonical leaves (4.1%) stop being
canonical after another canonical predecessor, and a check that sees only the leaf wrongly
accepts 36 of 8,000 near misses and rejects 38 of 2,000 canonical leaves; for the AMST every count
is 0. Self-certification costs nothing measurable in storage (POS-style trees are 0.06-0.12%
smaller on chr21 and chr22, prolly-style trees within 0.02% on random DNA), and every
content-defined rule rewrites about one leaf per edit. The bound `Lmax` matters as much: without it
chr21's 5-Mb run of N becomes one 1.25-MB leaf, storage grows 14.8% (chr21) and 34% (chr22), and an
indel inside the run costs 63 times the AMST's bytes. Fixed chunks give the smallest proofs (0.64-0.92
times the AMST's) but rewrite everything after an indel (118-135 times the bytes).

Self-certification is what makes validity a property of an *object* rather than of a tree: an
object valid as inner is valid in every inner position of every tree that contains it. A store
can therefore check each object once, when it is written, independently of order and of the other
objects, and share that verdict among all the sequences that contain the object.

---

## 3. From local to global

**Theorem 3.** A claimed tree (a top hash, a length `n`, and preimages for everything reachable)
is the canonical tree of the concatenation `x` of its leaves iff every object in it is locally
valid at its position.

*Proof.* (⇒) The greedy construction produces objects that satisfy their predicates.

(⇐) *Leaves.* Levels are uniform because every node's children sit one level below it, so the
leaves, read left to right, partition `[0, n)` into non-empty segments. (Positivity matters: an
empty leaf at offset `n` would be "valid as last", since no anchor lies in an empty window, so the
canonical leaves plus an empty leaf would pass every other check; the specification, the reference
and the contracts reject empty children.) Let a leaf start at `s` and have length `L`. By Theorem
2(a) its validity for its class says exactly that the greedy rule started at `s` ends the segment
at `s + L`. The first leaf starts at 0, as the greedy rule does; by induction on the leaves, the
claimed cuts are the canonical cuts. Strict decoding makes each leaf the unique encoding of its
segment.

*Levels.* Assume level `j - 1` equals the canonical level `j - 1`. Group flags depend only on child
hashes, so the same argument with `G_MIN, G_MAX` and `flag` in place of `Lmin, Lmax` and anchors
shows that the claimed level-`j` nodes cut the level-`j - 1` items exactly as the greedy rule does.
Equal children and level give equal node bytes. The canonical construction stops at the first
level `D*` with one item. If the claimed top sat below `D*`, the claimed top level would equal a
canonical level with one item, so the construction would have stopped there. If the claimed tree
went above `D*`, the item at level `D*` would be the unique canonical top, spanning `[0, n)`; every
claimed node above it would have one child, including the claimed top, which violates the
two-children rule. ∎

**Corollary 3.1 (verify on write, O(1) registration).** `GsqStore` accepts a leaf or page only if
it is valid at least as last, and records `vlast` and `vnon`; it accepts a node only if its
children are stored one level down with the recorded lengths, its grouping is valid, every inner
child has `vnon` and the last child `vlast`; it sets `vlast(node)` = grouping valid as last and
`vnon(node)` = grouping valid as non-last and every child `vnon`. A top registered with `vlast` and
at least two children is then canonical: by induction every object sits in a position for which
its recorded bit holds, so Theorem 3 applies. Registration reads one stored word (71k gas, B4).

**Corollary 3.2 (subtree closure).** Every node of a canonical tree that has at least two children
is the top of the canonical tree of the content it spans; so is every leaf, as a one-leaf tree.
*Proof.* Inside the subtree, an object keeps its class if it is inner in the whole tree; an object
on the subtree's right spine becomes last, and an object valid as inner is valid as last. Theorem 3
applied to the subtree. ∎ So a subtree id `K(0x02 | P | 3 | span | node)` is a canonical sequence
id obtained without any work, and a splice may reuse whole subtrees of its inputs (§4).

**Corollary 3.3 (dispute localization).** If a claimed tree is not canonical, one root-to-leaf path
reaches an object that is not locally valid at its position, or a leaf whose content is wrong
(Theorem 12 makes this an interactive game).

---

## 4. Canonical splices

A *piece table* is a list of pieces, each a range `Ref(T, a, b)` of a stored canonical tree `T` or
literal codes `Lit(y)`; its value is the concatenation `s`. Edits (APPLY), slices, concatenations,
duplications and translocations are piece tables (inversions and other content transforms are not:
their content is new). The splice engine (`gl1seq/splice.py`) keeps each level of the result as a
list of *segments*: explicit new items, or a *run* `Run(T, l, u, v)` standing for the level-`l`
items of `T` between two of its level-`l` boundaries `u < v`.

*Level 0.* The engine runs the greedy cut rule over the pieces' content, decoding input leaves on
demand. Whenever it starts a leaf at a place that corresponds to a cut `c` of the input tree `T`
of the current piece `Ref(T, a, b)` (it is *in step* with `T`), it emits `Run(T, 0, c, w)` and jumps
to `w`, the last cut of `T` before `b` that ends an inner leaf of `T` (or `b = |T|` itself when the
piece is the last of the table). *Level l >= 1.* It runs the grouping rule over the items, expanding
runs through `T`'s nodes item by item, and when a group starts at a level-`(l + 1)` boundary of `T`
inside a run it emits `Run(T, l + 1, ., .)` and jumps the same way. It stops at the first level with
one item.

**Lemma 4.1 (reproduction).** Let a segment of the result start, at level `l`, at the place of a
boundary `c` of `T`'s level `l`, inside a piece or run that continues `T` past the end of `T`'s
segment at `c`. If that segment of `T` is not the last of its level in `T`, it is a segment of the
result.
*Proof.* Where a segment that starts at `c` ends depends only on its own items (Theorem 2(a); `w = 1`
for groups) and on whether the list ends inside it. The items agree, and in `T` the segment ended at
an anchor, a flag or the maximum, not at the end of the list. ∎

**Theorem 4 (correctness).** For canonical inputs, `splice(pieces) = F(P, s)`.
*Proof.* By induction on levels, the items listed by the engine's segments at level `l` are the
canonical level `l` of `s`: explicit items come from the greedy rule itself, and each run is emitted
only when the engine is in step, so its items are reproduced by Lemma 4.1 (the jump target excludes
the last segment of `T`'s level unless the result also ends there). The engine stops at the first
level with one item, as the canonical construction does. ∎

**Theorem 5 (work).** Let `W_i` be the number of leaves the engine re-cuts after seam `i` before it is
in step again, and `V_{i,l}` the number of groups it regroups at level `l`. The engine decodes
`O(Σ_i W_i · Lmax + |literals|)` symbols, hashes and writes exactly the new objects, and reads
`O(Σ_i Σ_l (V_{i,l} · G_MAX + h))` nodes: the root-to-seam paths and the regrouped windows. It reads
no input object outside the root-to-seam paths, the re-cut leaves and the regrouped windows: what
the result shares with an input elsewhere is referenced by hash. (Inside a run of identical items
these windows extend over the run, Propositions 8 and 8.1.)
*Proof.* Each piece starts one re-cut (until in step) and ends with at most one partial leaf and
`G_MAX` items per level before the next seam; each jump and each boundary lookup descends one path
from the top of an input. ∎

*Remark 4.2 (other group-local rules).* Lemma 4.1 uses only that a group's end is decided by the
group's own items and whether the list ends inside it. Any internal rule with that property — a group
ending after a child when the hash of its last `w <= G_MIN` children carries the flag (prolly-style
windows that never leave their group), for instance — therefore has the same engine and the same
Theorems 4 and 5, with that rule in place of the flag. B22x implements it for w = 2 and 4, checks
every result against a rebuild, and uses the objects it reads as replay certificates, so that
competing content-defined trees are compared with executable verifiers rather than estimates. A
window that can reach across a group start (`w > G_MIN`), or grouping by index, breaks the
property: the first needs the previous group's last children, the second the item's absolute index.

`W_i` and `V_{i,l}` are random variables governed by Theorem 7 (expected ~1 leaf and ~1.07 nodes per
level per seam where anchors have their usual density) and by Proposition 8 inside anchor-free
stretches. In B13 (uniformly random DNA, medians, a shared two-core machine) a point edit takes
1.08 ms at 1 Mb and 3.14 ms at 1 Gb (depth 2 to 5), reading 6 to 14 objects, while the
list-copying editor of v3.0 grows with the number of leaves, from 0.92 ms to 79.6 ms. Both return the same tree (Theorem 4, and checked).

---

## 5. Splice certificates

A splice certificate (SPEC §9.1) states that the sequence with id `out` is the concatenation of a
piece table over input ids, and carries node and leaf preimages. The verifier keeps two lists: the
output frontier, initially the output top's children, and the input frontier, the pieces' content
as items of the input trees (the maximal subtrees inside each range, plus decoded partial leaves at
the range ends) and literal codes. It compares their heads:

* equal items (same hash, level and length) are skipped whole, provided the input item is not the
  rightmost item of its level in its input, or the output item is the rightmost of the output;
* otherwise the item of higher level is expanded (an output node is checked for local validity at
  its position — level, lengths, grouping rule for its class — before its children replace it);
* two unequal leaves, or a leaf facing literal codes, are decoded and compared symbol by symbol; an
  output leaf is first checked against the cut rule for its class.

It accepts when both lists run out together. The output top must be a node with at least two
children (or a leaf, or the empty leaf of an empty output).

**Theorem 6.** (Soundness) If every input is a canonical tree and the verifier accepts, then the
output's content is `concat(pieces)` and the output is `F(P, concat(pieces))`, unless Keccak-256
has a collision. (Completeness) For a true statement, the certificate made by `certify` — the
objects the same walk opens — is accepted. (Size) For the honest certificate, the objects are those
on the root-to-seam paths of the output and of the inputs, the regrouped nodes, and the re-cut
leaves: `O(#pieces · (h · G_MAX · 40 + W · Lmax / 4))` bytes, independent of the sequences' length.
*Proof.* Content: at every step the content already consumed from the two lists is equal. Equal
items have equal content (otherwise two distinct preimages of one hash, as in Theorem 1); an
expansion replaces an item by its children, which hash to it; compared codes are equal. At the end
both lists are empty, so the contents are equal.
Canonicality: every output object is either expanded, and then checked locally valid at its
position (Theorem 2(a) makes this check self-contained), or inside a subtree `X` matched whole
against an input item `I` with the same hash, level and length. `I`'s objects are locally valid at
their positions in the input (Theorem 3, ⇒). If `X` is not the output's rightmost item, the rule
makes `I` an inner item of its input, so every object under `I` was valid as inner; in the output,
every object under `X` is inner. If `X` is the output's rightmost item, the objects on its right
spine are last in the output and were valid as last or as inner (which implies last) in the input;
the others are inner in both. Levels are uniform (each expanded node's children are checked one
level down; matched items carry their level). Theorem 3 applies to the output. ∎

What the certificate does *not* need: the inputs' data, re-running the cut rule outside the re-cut
leaves, a challenger, a challenge window or bonds. What it needs: the inputs to be canonical — on
chain, registered by `GsqStore` (Corollary 3.1); off chain, verified once (`check_tree`) or built
by a trusted implementation. For a certified receipt the certificate's inputs are the receipt's
inputs *and* the sequences an APPLY delta inserts by reference; a bundle certifies each of the
latter from its letters (`input_certificates`), and the verifier returns the list of ids it
assumes canonical, so nothing is assumed silently (an off-chain verifier cannot see whether a
sequence is registered). On chain, `GsqSplice` checks the same statement against the store, where
every input is registered (B14: 326k gas for an SNV on chr21, 306k for a 5-Mb slice, about 0.11M
per further seam). B12 measures 4.8 kB for an SNV on chr21 in the compact binary form of
Proposition 6.4 (9.0 kB plain, 18.3 kB as JSON), 7.3 kB for a 5-Mb slice and 17.1 kB for
chr21 + chr22, verified in 1.0-1.3 ms for one seam and 6.0 ms for chr21 + chr22 (means), in at
most 141 and 2,678 walk steps; dense deltas (a haplotype with thousands of variants) touch most leaves
and are cheaper as optimistic claims (§9) or, for a recipient who holds the input, as the delta
itself, rebuilt locally by the splice engine; so the mechanisms are complementary (§13).

**Corollary 6.1 (verifiable histories).** A history bundle (SPEC §10.4) whose root sequence is
canonical and which the verifier accepts proves that each sequence of the chain is canonical and
differs from its predecessor exactly as certified, that where a commit records its edit script the
certified change is that script (a certified receipt for exactly that delta), and that the commits
(with their metadata) form the stated first-parent chain. *Proof.* Induction along the chain with
Theorem 6; every change certificate has the previous sequence as its first input, and inserted
sequences are certified from literals, so every certificate's inputs are canonical; commit ids
bind their fields (Theorem 16). ∎ In B15, the history of the curated chr21 — 3 commits, 2,949
edits, a merge — is checked by a client holding only the original sequence id.

**Corollary 6.2 (certified coordinate maps).** An accepted certificate proves, for every piece
`Ref(T_k, a, b)` filling output positions `[o, o + b - a)`, that `output[o + i] = T_k[a + i]` for every
`i`, unless Keccak-256 has a collision. So the piece table, with output offsets, is a coordinate map
between two canonical sequences that carries its own proof: an interval of `T_k` inside one piece
has the image given by the offsets, with identical symbols. Maps compose along a verified history
(Corollary 6.1), so an interval of the root can be carried to the head with every step proven
(`certify.coordinate_map`, `lift`, `origin`, `history.lift_history`; `certify.chain_file` writes the map as a UCSC chain file whose every block is a proven copy, for liftOver-style tools). *Proof.* The content part of
Theorem 6 compares the two lists position by position, so equality holds piece by piece, not only
for the whole concatenation. ∎ Only the positive answers are proven. That an interval of `T_k` has
no image, or that an output interval lies in a literal piece, is a fact about the piece table, not
about the sequences: the same symbols may occur elsewhere in the output, and a certificate may
restate unchanged sequence as letters (it remains valid, with fewer mapped bases). A map that
claims few images therefore proves less; it cannot prove that sequence was lost. In B16,
GRCh38 chr22 is a certified piece table over GRCh37 chr22: 96.3% of GRCh37's non-N bases (33.6 of
34.9 Mb) have a certified image and 91.0% of GRCh38's non-N bases a certified origin; of 10,000
random 100-bp GRCh37 intervals, 9,564 lift to one image, 1 to two and 435 to none (they overlap
changed sequence), every image holding the same bases. The map comes from a certificate of 2.9 MB of objects (2.03 MB in the compact binary form with
its 3.5 Mb of literal sequence; 6.4 MB plain) that verifies in 0.7 s, in 21,834 walk steps.

**Proposition 6.4 (compact certificates).** Let `E` be the reference encoder of the compact binary
form (SPEC §6.1, kind 0x03) and `D` its decoder. (a) For every certificate `c` that `E` accepts,
`D(E(c))` is the normalized JSON form of `c`, the form the verifier's parser reads (integers as
JSON numbers, lowercase `0x` hex, ids recomputed from their headers, no other fields), so the walk
judges `D(E(c))` exactly as it judges `c`. (b) For every byte string `b`, `D(b)` is refused or is a
certificate, which the walk judges as it judges any certificate: Theorem 6 and Corollaries 6.1-6.2
apply to `D(b)` as they are. A caller's bound on the bytes `D` builds adds refusals and nothing
else. (c) `|E(c)|` is at most the header, plus every input-side object with its tag and length,
plus the letters (packed by the leaf codec when shorter), plus, for each output-side object, one tag
byte and the smaller of its bytes (with their length) and its derivation: a leaf written as `s`
code ranges of input leaves and letters costs `O(s)` bytes, and a node written as `r` copied child
ranges plus `t` new children `O(r)` bytes plus at most 43 bytes per new child (an op byte, the
32-byte hash and a length of at most 10 bytes).
*Proof.* (a) The encoder parses `c` with the verifier's parser and writes the parsed fields, so
decoding gives the normalized form. A leaf derivation is written only after checking, under the
decoder's own rules (sources written as they are, ranges inside their sources, 1 to `Lmax` codes),
that it rebuilds the leaf's exact bytes. A node derivation copies ranges of the children of a node
written as it is and adds the node's other children in order, so the decoder's `encode_node` rebuilds
the node's exact bytes by construction (the final comparison in the encoder is a safeguard). Objects
are written in list order. (Version 3.2's first
encoder checked the rebuilt bytes with Python's clamping slices, so a certificate whose nodes
overstated a leaf's length could be encoded into bytes its decoder refused; the JavaScript port's
differential fixture found it, with three inputs that raised untyped errors, and the encoder now
writes such certificates without derivations.) (b) The decoder only builds byte strings (nodes with
`encode_node`, leaves with the canonical leaf encoder) from referenced literal entries and puts them
in their list positions; nothing it decides is trusted by the walk, which binds every object to
the hash it is reached by. (c) Counting. ∎
For an edit, every re-cut output leaf is covered by opened input leaves and letters, and every
output node on a seam path differs from an input node by a few children, so the compact form costs
about the input-side objects: B12 measures 49-53% of the plain binary form for edits of chr21
(4.8 kB for an SNV against 9.0 kB, means; B17's random SNVs: 5.7 kB against 10.8 kB, medians),
67% for a 5-Mb slice, and 32% for GRCh38 chr22 as a piece table over GRCh37 chr22 (2.03 MB against
6.41 MB, where the plain form carried every literal base twice); B17 places it below the read set
of the reference splice engine (10.7 kB for an SNV). What it cannot remove is the input-side
leaves: a leaf is hashed whole, so opening one symbol opens its leaf (about 1.8 kB at the AMST's
length-biased mean), which dominates dense deltas. Hashing leaves and nodes as trees of their
parts (as EMB-trees do for B-tree nodes) would shrink openings further but would change every id;
§13 estimates the effect.

*Rules with context.* Theorem 2 also prices the alternative. For a `c`-certifiable rule (`c > 0`) a
certificate remains possible, but every boundary between objects that are checked separately —
each matched subtree next to a seam, each object a store accepts on its own — needs the `c`
symbols before it, which belong to another object: a verifier must open the right spine of the
predecessor (O(h) objects) at every such boundary, and a store cannot record a verdict for an
object alone, because its validity changes with its neighbour. Self-certification (`c = 0`) removes
that cost and makes validity a property of the object, shared by every tree that contains it.

*Related work.* Authenticated execution (Miller, Hicks, Katz and Shi, POPL 2014) proves any
operation of any authenticated data structure, including a positional splice: the prover records
the objects the operation reads, the verifier reruns the operation over that record. Its proof is
the operation's read set, so its size is decided by the tree's shape (Proposition 17) and its
verifier must run the prover's algorithm; a splice certificate is checked against the statement by
one fixed walk, whoever produced the output and however, which is what lets five implementations
and a contract verify the same bytes. B17 measures both on the same tree and on conventional
canonical trees. Certificate Transparency's consistency proofs (RFC 6962/9162) show that one Merkle
log extends another, for append-only logs with a fixed shape. Stateless-client witnesses for
Merkle-Patricia and Verkle tries prove state transitions of key-addressed maps. Some prolly-tree
libraries prove a bounded page of differences between two map roots (e.g. the `prolly` crate's
diff-page proofs). Dynamic strings over locally consistent parsings (Mehlhorn, Sundar and Uhrig
1997; Alstrup, Brodal and Rauhe 2000; Gawrychowski et al. 2018) support split and concatenation in
polylogarithmic time with context-insensitive decompositions, the algorithmic counterpart of the
locality used here, without hashes chosen for third-party verification. Incremental hashing of
documents under insertions and deletions goes back to Bellare, Goldreich and Goldwasser (1994-95),
with history-independent ("oblivious") 2-3 trees by Micciancio (1997) and history-independent data
structures more generally (Naor and Teague 2001; Blelloch and Golovin 2007). Icefish (Frolov, Shih,
Patro and Miers, 2026) proves genomic computations such as alignment with zk-SNARKs over Merkle
indexes, privately; it addresses computations, not the canonical form or splices of sequence trees.

---

## 6. Edit locality

Let `x' = x[0:p] | y | x[p + d:n]` replace `d` codes at `p` by `m` codes, `δ = m - d`.

**Lemma 6.1 (prefix).** Every canonical cut `c <= p` of `x` with `c < n` is a cut of `x'`.
*Proof.* Cuts up to `c` are decided by anchors at positions `< c <= p`, whose k-mers lie in
`x[0:p]`, which the edit does not change, and by lengths from the previous cut. (The end `c = n`
is excluded: it is a boundary only because `x` ends there, and an insertion at `p = n` moves it.) ∎

**Lemma 6.2 (resynchronization).** If some cut `c'` of `x'` with `c' >= p + m` satisfies
`c' - δ ∈ cuts(x)`, every later cut of `x'` is a cut of `x` shifted by `δ`.
*Proof.* From a common start `b >= p + m` the greedy rule reads anchors at positions
`>= b + Lmin - 1 >= b + k - 1`, whose k-mers lie in `x'[b:] = x[b - δ:]`. ∎

**The random-anchor model.** The anchor indicators of positions of `x` are independent
Bernoulli(θ); so are the indicators of the `m + k - 1` positions of `x'` whose k-mer contains an
edited symbol or the junction (they are fresh k-mers), independent of everything else; all other
positions of `x'` share the indicator of the corresponding position of `x`. This holds exactly when
the anchor function is a random oracle and the k-mers involved are distinct; it fails where k-mers
repeat (tandem repeats, satellites, runs of N), and B6/B10 measure how much.

**Theorem 7 (exact locality, model).** Let `N` be the number of leaves of `F(x')` from the leaf that
holds the edit up to the first cut common to both segmentations (inclusive; a cut `c'` of `x'` is
common when `c' >= p + m` and `c' - δ` is a cut of `x`), for an edit with `m, d < Lmin - k` at a
uniformly random position. Under the random-anchor model:

(i) Between cuts, the two segmentations are summarized by their *offset* `D`, the difference of
the ages of their current segments at the same position. Right after a cut made by one chain alone
(a *solo* cut) the cutting chain has age 0, so the offsets after solo cuts form a Markov chain on
`{1, ..., Lmax - 1}`, absorbed when both chains cut at the same position. From offset `D`, with the
older chain at age `t` and the younger at `t - D`: if the older chain is eligible (`t >= Lmin - 1`)
and the younger is not, an anchor makes the older chain cut alone and the offset becomes
`t - D + 1 <= Lmin - 1`; if both are eligible, an anchor makes both cut (absorption); the older
chain reaching `Lmax` alone makes the offset `Lmax - D`. Solo cuts alternate between the chains.

(ii) `N = C_R + S_new + 1`, where `C_R ∈ {0, 1}` says whether the new chain cut inside its stretch
of fresh indicators at a cut that is not common, and `S_new` counts the new chain's solo cuts after
that stretch, before absorption. (When both chains cut inside their fresh stretches at
corresponding places, the cut is common, and `N = 1`, unless it falls strictly inside the inserted
material, where it is not common and the next cut is: `N = 2`.) Summing over the stationary age at
`p` (`P(age = a) = P(L > a) / E[L]`) and over the first cut of each chain inside its fresh stretch
gives `E[N]` as a finite sum, evaluated exactly in `bench/b11_locality.py`:

| Edit | DNA (θ = 1/3072, Lmin 1024) | protein (θ = 1/2048, Lmin 2048) | bytes |
|---|---|---|---|
| SNV | 1.00540 | 1.00700 | 1.00271 |
| insertion of 1 | 1.03254 | 1.11410 | 1.02991 |
| deletion of 1 | 1.03230 | 1.11385 | 1.02966 |
| insertion of 20 | 1.03920 | 1.12848 | 1.03659 |
| deletion of 20 | 1.03429 | 1.12347 | 1.03168 |
| substitution of 20 | 1.01182 | 1.01824 | 1.00914 |

At internal levels (`w = 1`, `G_MIN = 4`, `G_MAX = 64`, flag probability 1/16) replacing one child by
one new child creates 1.06512 new nodes in expectation (one child by two: 1.19547; two by one:
1.14196), so a point edit creates about `E[N] + 1.065 h` objects.

(iii) Tail: from any state, `P(S >= j + 1) <= t_j := max_D P_D(S >= j)`, with `t_2 = 0.2499`,
`t_3 = 0.0455`, `t_4 = 0.0105`, `t_5 = 0.0021`, `t_6 = 0.00047` for DNA (ratio about 0.21 per further
solo cut), `t_2 = 0.482`, ratio about 0.52, for proteins, and `t_2 = 0.185`, ratio about 0.23, for
groups; since `N <= S + 2`, `P(N >= j + 3) <= t_j`.

*Proof.* (i) Between cuts the ages advance together, so `D` is constant. A chain at age `a` cuts
after the current position iff (`a >= Lmin - 1` and the shared indicator is set) or `a = Lmax - 1`.
When both chains are eligible a set indicator makes both cut at once; when only the older one is,
it cuts alone; the transition probabilities are geometric in the number of eligible positions,
and the indicators are independent of the past (model), so the post-solo-cut offsets are Markov.
After a solo cut the cutting chain is the younger one, so solo cuts alternate. (ii) Both chains
share the cut at the start `s` of the leaf holding `p` (Lemma 6.1) and the age `p - s` at `p`;
inside their fresh stretches each chain cuts at most once (the stretches are shorter than `Lmin`
for `m, d < Lmin - k`), after which the shared region starts with known ages; the leaves of `x'`
counted by `N` are the new chain's leaves up to and including the one closed by the common cut.
(iii) After the first transition the process is the standard chain; `t_j` is its tail, maximized
over states, computed by iterating the kernel. ∎

*Validation.* A direct Monte Carlo simulation of the model, sharing no code with the computation,
gives 1.00570 ± 0.00058 (SNV), 1.03170 ± 0.00126 (1-bp insertion), 1.03945 ± 0.00140 (20-bp
insertion), 1.03445 ± 0.00132 (20-bp deletion) and 1.06745 ± 0.00133 new nodes per level, all
within 1.8 standard errors of the exact values. The splice engine on 32 Mb of uniformly random DNA
re-cuts 1.0050 ± 0.0026 leaves per SNV, 1.029 ± 0.005 per 1-bp insertion and 1.043-1.049 ± 0.007
per 20-bp indel, creating 4.3 objects per edit (B11).

*Design consequence.* From a small offset `D` the next solo cut happens with probability
`1 - (1 - θ)^D <= 1 - e^{-λ}`, `λ = Lmin θ`. DNA has `λ = 1/3`, proteins `λ = 1`, which is why protein
indels re-cut 11% more leaves and the tail decays half as fast. The cost of a smaller `λ` is a
larger fraction of leaves capped at `Lmax` or a larger `Lmin`; the v3 parameters are kept for
compatibility, and a future profile could raise θ for proteins.

**Real chromosomes** break the model where k-mers repeat. On chr21 (B6) an SNV re-cuts 1.005 leaves
at uniformly drawn positions outside runs of N and a 1-20 bp indel 1.034, close to the model; in
the centromeric satellite arrays 1.13 (indels 1.36); inside runs of N the re-cut runs to the end of
the run (Proposition 8). B10 reports the same quantities per repeat class for human chr21 and chr1 (GRCh38), mouse chr19
(GRCm39), 7 Mb of kiwifruit chr1 and the *B. fragilis* chromosome: outside anchor-free stretches
longer than `Lmax`, in unique sequence, interspersed repeats and long tandem arrays alike, an SNV
re-cuts 1.000-1.013 leaves and a 1-20 bp indel 1.000-1.023 (Theorem 7: 1.0054 and 1.0346, averages
that include the ~3% of positions inside such stretches). Real anchor-free stretches hold 2.8-5.6%
of the non-N bases (model 3.06%; 63 stretches longer than `Lmax` on chr21 against 62.9 expected),
and there an indel re-cuts 1.8-2.2 leaves on average (at most 7) while SNVs stay at 1.00-1.01: the
leaf there is cut at `Lmax`, so an indel shifts its content against a cut that does not move. Over
uniform positions outside runs of N, indels therefore re-cut 1.02-1.06 leaves, above Theorem 7
exactly where real stretches cover more than the model's 3.06% of bases (kiwifruit 5.6%: 1.056;
*B. fragilis* 2.8%: 1.023). The anchor density itself is 0.99-1.03 θ on every sequence of at least
1 Mb. In runs of N an indel re-cuts to the end of the run (up to 1,098 leaves in chr1's 18-Mb gap,
on average about `1 + R / (2 Lmax)` for a run of length `R`) but adds only 5.9-7.3 new objects
(Proposition 8).

**Proposition 8 (anchor-free stretches).** (a) Inside a stretch `[u, v)` with no anchor, cuts fall
every `Lmax` from the last cut before the stretch. An indel (`0 < |δ| < Lmax`) at `p` inside it that
creates no anchor leaves those cut positions in place, so none of them is common after `p`: every
leaf of `x'` from the one holding `p` to the end of the stretch is re-cut, at least
`⌈(v - p) / Lmax⌉` leaves (under the model, about one more while the chains resynchronize after
`v`). (b) No segmentation rule whose decisions depend only on the symbols within a bounded
distance λ and on the distance from the previous cut, and whose segments are at most `Lmax` long,
avoids this in a homogeneous run (one repeated symbol) longer than `Lmax + 2λ`: all windows inside
the run are equal, so cuts there are a function of the entry cut alone and stay at the same
absolute places after an insertion, which no longer correspond to the old ones unless the
insertion length is a multiple of their spacing.
(c) Storage nevertheless stays bounded: in a homogeneous run the re-cut leaves are copies of one
leaf and the nodes above them copies of one node per level; in a run with period `P` and no anchor
at any phase, the re-cut leaves take at most `P / gcd(P, Lmax)` distinct values, so an indel adds
`O(min(R / Lmax, P) · h)` distinct objects whatever the run length `R`.
*Proof.* (a) Without anchors in `x'` between `p` and `v + δ`, the cuts of `x'` there are the cuts
`c_0 + j Lmax` of `x`, where `c_0 <= p` is the start of the leaf holding `p`; such a cut is common only
if `c_0 + j Lmax - δ` is also one, i.e. `Lmax | δ`, which `0 < |δ| < Lmax` excludes. The leaves of
`x'` that start in `[c_0, v)` number `⌈(v - c_0) / Lmax⌉ >= ⌈(v - p) / Lmax⌉`. (b) As stated. (c) A
leaf inside the run is determined by its phase modulo `P` and its length (`Lmax`), and consecutive
phases differ by `Lmax mod P`. ∎ Satellite
arrays whose period contains an anchor (most human higher-order repeats: a 2-3 kb period has
`P θ ~ 1`) resynchronize at once; periods without one (probability `(1 - θ)^P`, 95% for an isolated
171-bp monomer) behave like (a) and (c). In chr21's 5-Mb leading run of N one insertion re-cuts 246
leaves and creates 9 new objects.

**Proposition 8.1 (runs of identical items).** Let a level `l >= 0` hold a run of `r` identical items
(one hash repeated: the leaves of a homogeneous run, or the nodes above them). They share one flag,
so the grouping rule cuts the run at a constant spacing `g` (`G_MAX` if the flag is clear, `G_MIN`
if it is set) from the run's entry, and two segmentations whose entry phases differ by
`j ≢ 0 (mod g)` share no boundary inside the run. Hence (a) after a seam that shifts the run by such a `j`, the engine regroups the whole
run, reading `Θ(r)` items while writing `O(1)` distinct nodes per level (Proposition 8(c)); and
(b) the certificate walk matches no level-`(l + 1)` node of the run whole and matches its `r`
items one by one: `Θ(r)` steps for a certificate with `O(h)` objects. *Proof.* Group boundaries in
the run depend only on the entry phase and `g`; equal items make the nodes of both segmentations
equal as objects but offset, so every comparison of heads in the walk pairs a node with a partly
consumed node of the other list, and the walk descends to the items. ∎ A certificate's *size* and
its verification *work* therefore differ in such runs. With a leaf-sized offset over a homogeneous
run of `2^44` leaves, a 40-kB certificate needs `2^44` matches; assembly gaps, the longest runs in
real data, give at most about a thousand (chr1's 18-Mb gap), 2,935 curated corrections of chr21
(B15) need 27,806 steps and B24's 27,013 major alleles of chr21 176,487. Verifiers therefore bound
the steps of the walk as well as the symbols compared (SPEC §9.1; the reference service refuses
beyond 4 million steps, which the 40-kB certificate reaches in about ten seconds). A verifier could avoid the bound by deciding equality of the two lists as
grammar-compressed strings, in time polynomial in the number of distinct objects: an AMST with
shared subtrees is a straight-line program, and equality of straight-line programs is decidable in
polynomial time (Plandowski 1994; Jeż 2015, by recompression). The format does not require it.

---

## 7. Size and depth

**Theorem 9.** Every leaf but the last has at least `Lmin` codes and every node but the last of its
level at least `G_MIN` children, so `#leaves <= ceil(n / Lmin)` and the level sizes satisfy
`m_{j+1} <= floor(m_j / G_MIN) + 1`. Hence `depth <= ceil(log_4(n / Lmin)) + 2`: at most 13 for
`n = 3.1 × 10^9` and 17 for `n = 2^40`, within the contracts' bound of 24. ∎

*(model)* The leaf length is `Lmin + min(G, Lmax - Lmin)` with `G` geometric(θ):
`E[L] = Lmin + Σ_{g=1}^{Lmax-Lmin} (1-θ)^g = 4074` codes for nucleotides and
`P(L = Lmax) = (1-θ)^{Lmax - Lmin} = 0.67%`. Measured on 20 Mb of random DNA: mean 4141, 0.81%
capped; on chr21: mean 4361, 4.45% capped (N runs and repeats). The fan-out has mean 18.7 by the
model, 19.3 and 19.1 measured. Node bytes are about 0.08 bits per base (0.078 on chr21), and the
depth of a human chromosome is 3-4.

---

## 8. Proofs of ranges

**Theorem 10.** A range proof for `[a, b)` contains the nodes on the paths from the top to every leaf
overlapping the range — two root-to-leaf paths, plus the nodes above the interior leaves, which add
at most one 40-byte entry per covered leaf and level, `4/3 · 40 / Lmin` bytes per symbol (0.42 bits
per nucleotide) — and those leaves. So its size is `O(depth · G_MAX · 40 + (b - a) · bits/8 + Lmax)`
bytes, and it verifies with one Keccak-256 per object. An accepted proof yields `x[a:b]` for the `x`
committed by the id, unless Keccak-256 has a collision. ∎ An empty range reads no object, so
for `n = 0` the verifier checks that the top is the empty leaf, the only canonical tree of the
empty sequence; certificates check their empty inputs the same way (SPEC §4, §9.1).

Sizes are reported three ways (B12): object bytes, the binary encoding of SPEC §6.1 (objects plus
a few bytes of lengths) and compact JSON, which carries objects as hexadecimal and is about twice
as large. On chr21, a 1-kb range is 5.0 kB of objects on average (4.5 kB median, B3), 5.1 kB
binary and 10.3 kB JSON; a 1-Mb range 263.4 kB, 264.0 kB and 528.4 kB (means, B12). (v3.0 quoted
object bytes only; the reviewer's 5,815-byte proof that became 11,906 bytes of JSON is this
factor.) Wide nodes trade proof size (a binary tree over 1-kb chunks gives 1.3 kB for one base) for
8x fewer objects and 79x fewer internal nodes, hence fewer on-chain writes.

---

## 9. Optimistic derivations

A *claim* states that `(P, n, top)` is the canonical tree of `op(inputs)`. Certificates (§5) settle
SLICE, CONCAT and APPLY with few seams directly. For the rest — a personal genome as reference plus
thousands of variants, a whole-chromosome reverse complement — the protocol accepts the claim
optimistically and lets anyone refute it along one path.

### 9.1 The game

The game keeps a current item `(h, offset, span, level)`, starting at `(top, 0, n, unknown)`. The
claimant reveals the preimage of `h`; a node is checked locally (§1 predicates with
`last := offset + span = n`, the expected level, the length sum, two children if it is the top) and
the challenger picks a child; a leaf is checked locally (canonical encoding, family, length,
segmentation rule). The challenger then names a window `[i, i + w)` of the revealed leaf whose codes
it says differ from `op(inputs)[offset + i : offset + i + w]`, and only that window is evaluated,
from the inputs on chain (`GsqOps.check_leaf_window`); naming nothing before the deadline concedes.
The claimant wins iff every revealed object passes and the named codes are right.

**Theorem 11 (completeness).** If the claim is true, the claimant wins against every challenger.
*Proof.* Every object of a canonical tree is locally valid at its position (Theorem 3, ⇒) and each
leaf's codes are `op(inputs)` on its range, so every window of it is right. ∎

**Theorem 12 (soundness).** If the claim is false, the challenger who knows the canonical tree `C` of
`op(inputs)`, always picks *the leftmost child that is not the item of `C` at the same level and
offset*, and at the leaf names *the first code that differs from `op(inputs)`* (`w = 1`), wins in at
most `D(n) + 1` reveals and one pointer, where `D(n)` is the highest level a tree of length `n` can
reach (SPEC §12). The contract refutes a top revealed above level `D(n)` at once.

*Proof.* Call an item at level `l` and offset `o` *canonical* if `C` has an item with the same level,
offset and hash. Invariant: the current item `X` is not canonical, and its offset is a level-`l`
boundary of `C`. At the top this holds: offset 0 is a boundary of every level, and the top is not
canonical since the claim is false. Suppose `X` is a node that passes its local checks. Its first
child starts at `o`, a boundary of level `l - 1`. If every child were canonical, `X` would group
canonical level-`l - 1` items starting at a level-`l` boundary, by the same greedy rule (its grouping
predicate holds for its actual `last`), so `X` would equal the canonical node at `o`; contradiction.
So some child is not canonical; the leftmost such child starts where the previous canonical child
ends, a boundary of level `l - 1`. If `X` is a leaf that passes its local checks and its codes equal
`op(inputs)` on its range, the greedy cut from the boundary `o` produces exactly this leaf (Theorem
2(a)), so `X` is canonical; contradiction. So the leaf has a code that differs from `op(inputs)` (or a
position where `op` is undefined because the delta is not valid there), and the challenger names
it; the window check evaluates exactly that code and fails. Above the canonical depth no item is
canonical and the challenger descends through first children; a level-`D*` node's children are not
canonical unless one is the canonical top spanning `[0, n)`, which would force a single-child chain
up to the top and fail the two-children rule. ∎

*Many challengers.* Each challenger plays its own instance of the game. The claim is rejected as
soon as the claimant loses any instance, and becomes valid only after the challenge window has
closed and every instance opened in it ended in the claimant's favour. Theorem 12 therefore holds
for each honest challenger whatever other challengers do, and claims are keyed by claimant, so a
copy of a claim lost on purpose cannot burn another's receipt.

### 9.2 The last step and delta validity

**Proposition 13.1 (cost of the last step).** The pointer check of one code reads what that code
depends on and nothing else: for SLICE, CONCAT, REVCOMP and CONVERT one input symbol, for
TRANSLATE three, and for APPLY a binary search over the delta's records by result position
(`O(log m)` page reads), the record holding the code or the one before it and the next one, and
one symbol of the base or of the insertion. Measured in revm (B4): 0.43-0.73M gas for an APPLY
claim, whatever the delta looks like. Revealing a leaf costs 0.34M gas for 2,032 symbols and
4.3-6.0M for 16,384. So every move has a gas cost bounded independently of the delta, below a
GenesisL1 block (1 billion gas) and below a 30M-gas block.

The whole-leaf check that direct attestation runs (`check_leaf_content`) costs about
`a + b·L + c·K + r·J` gas for a leaf of `L` symbols holding `K` delta records of which `J` delete far
(`b ≈ 0.7k`, `c ≈ 8-10k`, `r ≈ 0.1M`); a delta built to take every code of a leaf from a different
distant place costs up to about 1.6 billion gas for one 16,384-symbol leaf, so such outputs are
claimed, not attested; disputes never run the whole-leaf check (26.9M gas for 200 far deletions in
a whole-leaf check, 0.48M in a dispute, B4).

**Lemma 13.2 (delta validity is local).** Let a DELTA record tree with records `r_0 .. r_{m-1}` be
registered and `n0` the base length. Call record `k` *locally good* when it parses, is not a no-op,
its codes, inline leaf or referenced sequence belong to the base's family, `shift_0 = 0` if `k = 0`,
and, if `k + 1 < m`, `shift_{k+1} = shift_k + |ins_k| - del_k` and `pos_{k+1} > pos_k + del_k`, and, if
`k = m - 1`, `pos_k + del_k <= n0`. If every record is locally good, the records are a canonical edit
script of the base, every stored `shift_k` is correct, and the output length is
`n0 + shift_{m-1} + |ins_{m-1}| - del_{m-1}`. *Proof.* Induction on `k`. ∎ Conversely a delta that is not
a canonical script has a record that is not locally good, and `reject_bad_delta` refutes the claim
in one call by exhibiting it (or the pair of adjacent records).

Costs for a 2-Mb personal sequence (2,428 gnomAD-sampled variants, B4): uploading the delta 36.7M
gas, the claim 361k, finalizing 57k: 37.1M when nobody disputes, against 557M to upload the leaves
the reference does not share and 586M from scratch. A disputed true claim took 8 transactions
(0.53M gas for the claimant, 1.04M for the challenger); a false claim (one wrong base) was refuted in
the same 8 transactions and the claimant lost its bond.

### 9.3 Liveness

**Proposition 13.3.** Let `W` be the claim window, `Δ` the response window, `B_c` and `B_x` the
claimant's and each challenger's bonds, `G(n)` the gas to defend one game (at most `D(n)` node
reveals and one leaf reveal; at most about 6M gas). (i) A claim is finalized or rejected within
`W + (2 D(n) + 3) Δ` of being posted (2,100 s with the test parameters). (ii) Games share nothing but
the claim's status; a lost game rejects the claim and refunds the other challengers. (iii) A game
against a true claim costs its challenger `B_x` and the claimant at most `G(n)`; with `B_x` above the
value of `G(n)`, griefing transfers value to the claimant, but the claimant must still have the
liquidity to answer every open game within `Δ`.

### 9.4 What optimistic finality rests on

The binding guarantees of this design — ids, range proofs, registration, certificates, receipts as
names — reduce to collision resistance. **The correctness of an optimistic receipt does not**: a
false claim that nobody challenges in time becomes final without any hash collision. Its
correctness rests on all of the following, which are the usual assumptions of optimistic
verification and are stated here so that users can judge them:

| | Assumption | What fails without it |
|---|---|---|
| A0 | Keccak-256 is collision resistant | every binding guarantee |
| A1 | **Data availability.** The inputs and the delta are on chain (registered in `GsqStore`); the claimed output's objects are revealed by the claimant during the game, on demand (a claimant that does not reveal loses by timeout) | a challenger cannot compute `op(inputs)`; the protocol itself never needs off-chain data |
| A2 | **An honest, informed, watching challenger.** At least one party monitors every claim, recomputes `op(inputs)` and challenges false claims within `W` | false claims finalize |
| A3 | **Timely inclusion.** Every honest move is included within `Δ` (no censorship or congestion longer than `Δ`) | honest parties lose by timeout |
| A4 | **Resources.** The honest challenger can post `B_x` and pay for up to `D(n) + 2` moves; an honest claimant can answer every open game within `Δ` | honest parties are priced out; a claimant flooded with games beyond its liquidity loses a true claim |
| A5 | **Incentives.** Bonds exceed the cost of defending (`B_x > G(n)` at the gas price) and reward refutation (`B_c`) | griefing is cheap; watching is unpaid |
| A6 | **Bounded concurrency.** The number of games a claimant must answer at once is bounded (by A4/A5) | fitting each move in a block does not imply that unboundedly many concurrent disputes can be served |

Under A0-A4, Theorems 11-12 and Proposition 13.3 give: a false claim is rejected and a true claim is
accepted within `W + (2 D(n) + 3) Δ`. Certified receipts (§5) need only A0 and canonical inputs —
the receipt's inputs and any sequence its delta inserts by reference, unless the bundle certifies
that sequence from its letters; the verifier lists the ids it assumes.
Permissionless rollup dispute protocols (e.g. BoLD) bound delays and honest resources under
all-against-all disputes; for one-shot claims about a canonical tree, independent games with bonds
that cover the defence are simpler and suffice under A4-A6.

---

## 10. Deltas, merges and liftover

**Proposition 14 (deltas).** `canonicalize` is idempotent and `apply(x, canonicalize(E)) = apply(x, E)`
for non-overlapping `E`. The record encoding is injective on canonical scripts; `shift_before`
places each record in result coordinates; `from_records ∘ to_records` is the identity.
Left-alignment picks, for an isolated insertion or deletion, the leftmost member of its equivalence
class, as in VCF normalization. Distinct scripts can still describe the same result when events
cluster; diff guarantees `apply(a, diff(a, b)) = b` exactly and reports 97% of real-variation events
in identical normalized form (B2).

**Proposition 14.1 (merge).** If no edit of `E1` interacts with an edit of `E2` (SPEC §10.2), `merge3`
returns `canonicalize(E1 ∪ E2)`, symmetric in `E1, E2`, and applying the two sides in either order
gives one result. Interacting groups whose rewrites agree merge; equal-length rewrites merge symbol
by symbol; every other overlap is reported, never resolved silently. Touching edits that both
insert interact, because a canonical edit fixes the span it replaces, not where its inserted
letters sit inside it.

**Proposition 15 (liftover).** For a canonical script and a base interval with no edit in its
interior, the strict liftover returns the exact image interval, whose content equals the original;
positions inside deleted material have no image.

*What liftover is not.* Liftover through a script establishes *correspondence under that script*:
the mapped interval is where the script put the original symbols. It does not establish biological
homology. A script is one of several that explain a change (inside a repeat, which copy of a unit
was inserted is a choice, not a fact; left-normalization only fixes a convention), and across
assembly revisions or species the scripts come from an alignment whose own choices carry over. An
annotation lifted through an edit script is exact for the edit as recorded. A certificate (§5)
proves that the recorded edit turns the parent into the child, not that it is the only edit that
does: inserting an `A` before or after a run `AAAA` gives the same child, and both certificates
verify. A history therefore certifies the commit's *recorded* script (a certified receipt for
exactly that delta, SPEC §10.4); whether the annotated feature is the same biological feature is a
question for alignment and biology.

Certified coordinate maps (Corollary 6.2) sharpen what can be claimed. A conventional liftover
trusts its chain file, which records the choices of an alignment and of whoever produced it; a map
read from an accepted certificate proves that every mapped interval holds the same symbols at both
ends, relative to two ids that anyone can recompute. It still does not prove homology: if the piece
table copies one copy of a repeat into the place of another, the map reports exactly that.

---

## 11. Security and its limits

**Theorem 16 (binding).** Producing an accepted range proof, record proof, splice certificate,
certified receipt, commit or registered id for content other than the content committed requires
a Keccak-256 collision.
*Proof.* Each artifact is checked by recomputing hashes from preimages down to the content. Domain
tags make the first byte of every preimage determine its kind (SPEC §1.1), and node and page lengths
and levels are checked against their parents, so any accepted forgery exhibits two distinct
preimages with one hash. ∎

Outside the scope of Theorem 16:

* **Optimistic finality** (§9.4): an unchallenged false claim finalizes without a collision.
* **Authorship.** The `author` of an off-chain commit is a claim; metadata is tamper-evident through
  the commit id, not authenticated. On chain, `GsqHistory` records `msg.sender`; elsewhere, sign the
  commit id.
* **Member names.** Assembly member names are unique (SPEC §7.1), and every writer and reader of the
  reference refuses an assembly that repeats one; but a member proof shows one record, not the
  absence of another with the same name, and `GsqStore` cannot check uniqueness when an assembly is
  registered. A light client that does not trust the writer reads the assembly's records once
  (a range of record proofs) and checks the names.
* **Work.** Verification time follows the walk, not the certificate's size (Proposition 8.1);
  verifiers take step and symbol budgets from their callers.
* **Meaning.** A TRANSLATE receipt proves the specified transformation, not that the frame is
  biologically right; a range proof proves consistency with a committed id, not that the sample was
  sequenced correctly.
* **Performance attacks.** The anchor and flag functions are public and unkeyed; an adversary can
  build sequences with no anchors (all leaves `Lmax`) or anchors everywhere (all leaves `Lmin`), and
  can choose chunk boundaries to probe or to inflate costs, as for any public content-defined
  chunking. Bounds `Lmin <= L <= Lmax` and `G_MIN <= m <= G_MAX` cap every object and every check; no
  input creates two canonical trees for one sequence.
* **Privacy.** An id commits to a sequence; for a short or low-diversity sequence it can be
  confirmed by guessing, and content-defined boundaries leak where anchors are. Individual genomes,
  or deltas that encode them, must not be published without consent.

### 11.1 What a successful verification establishes

Four different claims are easily confused: that two parties hold the same sequence, that one
sequence was transformed into another in a stated way, that a computation's result is what the
computation gives, and that someone in particular asserted any of these. Each artifact establishes
exactly one of them, and none establishes biological correctness.

| A verifier accepts | It establishes | It does not establish |
|---|---|---|
| a range proof against an id | the symbols `[a, b)` of the sequence with that id (identity) | that the sequence is a correct assembly or sample |
| a splice certificate (JSON or compact) | the output id is the canonical tree of the concatenation of the stated pieces of the inputs, if the inputs are canonical (Theorem 6): a transformation relation | why the change was made, that it is biologically right, who made it |
| a coordinate map, lift or chain file checked with its certificate | every image interval holds the same symbols as its source (Corollary 6.2) | homology; that an interval without an image is absent |
| a history bundle | the head is the root plus exactly the certified changes, commit by commit, with metadata bound to each commit id | authorship (metadata is tamper-evident, not authenticated, unless signed or registered on chain) |
| a certified receipt | a stated derivation (slice, concatenation, edit, translation by recomputation) of the stated inputs | that the derivation was the right one to apply (a reading frame, a genetic code) |
| a reuse decision (reused) | for footprint-determined semantics, `f_v(R', a') = f_v(R, a)` (Theorems 18, 19); for declared semantics (an aligner, a caller), the same under the stated properties of the program | that the old result was correct: reuse transfers validity, it never creates it |
| an on-chain registration | that an id was registered by a transaction from a key (provenance attributed to a signer), and, for verify-on-write paths, local validity of every object | that the content is what it claims to represent |

**The kernel.** What must be trusted to accept the first five rows is small: binary decoding with
byte limits (SPEC §6.1, compact form §9.1), the walk of §5 with step and symbol budgets, leaf
decoding and the local validity rules of §2-§4, node decoding, and Keccak-256. In the reference
implementation these are about 1,500 lines of Python (gl1seq/binary.py, the walk and parsing in
gl1seq/certify.py, gl1seq/leafcodec.py's decoder, the validity predicates of gl1seq/segment.py,
gl1seq/proof.py); the Go, C++ and JavaScript ports reimplement them independently and pass the same
acceptance and rejection vectors (SPEC §13). Verification takes budgets — the service, the MCP
server and the command-line tools pass 4 million walk steps, 50 million symbols compared and 50
million bytes decoded by default (the command-line tools take others as options); library callers
pass their own, and none means unbounded — and refuses work
beyond them whatever the certificate's size, so an adversarial certificate costs at most a bounded,
configurable amount of work (Proposition 8.1 explains why size alone cannot bound it). The kernel
has not been formally verified. The reuse checker adds the
semantics kernels (gl1seq/reuse.py), whose footprints and structures are functions of the records
alone; declared semantics add a property of an external program that no verifier checks, and are
reported as such (§14).

---

## 12. Costs at a glance

| Operation | Off chain (reference Python) | On chain (gas, B4) |
|---|---|---|
| Build / verify-on-write | 8 Mb/s per core | 293 per base (DNA), 766 per residue (proteins, incl. register) |
| Register a sequence | O(1) | 71k |
| Random read | 0.09 ms per kb, soft mask included | 66k per symbol, 6.0M per 16 kb |
| Range proof | 0.06 ms build, 0.22 ms verify (1 kb) | 217k (light-client path, depth 3) |
| Point edit (splice engine) | 1.1 ms (1 Mb) to 3.1 ms (1 Gb), 6-14 objects read | upload of ~1 leaf + depth nodes |
| Splice certificate | 5.7 kB compact (10.8 kB plain) for an SNV on chr21, verified in 1.4 ms | 326k to certify an SNV on chr21 (`GsqSplice`); with its new objects (1.77M), registration (71k) and the delta (254k), 2.42M in all, the reference being stored (its upload: 11.74B); 2.9-4.7M for a 20-bp indel or 1-kb insertion; about +0.11M per further seam (B14) |
| Diff after 60 edits | 0.12 s (chr21) | — |
| Personal genome (reference + delta) | apply 0.1 s, diff 23 s (chr21, 46k variants) | 15k per variant (delta) + 361k claim |
| Refuting a false derivation | — | ≤ D(n) + 1 reveals and one pointer; 8 transactions, 5.5M gas in all for a 2-Mb APPLY claim |
| Last step of a dispute | — | 0.43-0.73M gas to check the named symbol (APPLY), whatever the delta |

---

## 13. Authenticated execution and the shape of the tree

Authenticated execution (Miller, Hicks, Katz and Shi 2014) proves an update by its read set, so the
question it leaves open is which objects an update *must* read; the tree's shape decides. Call a
canonical tree *index-grouped* at level `l >= 1` if its level-`l` items are the hashes of
consecutive groups of `F >= 2` items of level `l - 1` taken by position: RFC 6962 logs, BitTorrent
v2 piece trees, IPFS's balanced layout and any B-tree laid out by index are index-grouped at every
level, with fixed-size or content-defined leaves. The AMST is grouped by content at every level:
an item ends a group when its own hash carries a flag (with the bounds `G_MIN`, `G_MAX`), so a
group's extent does not depend on its position.

**Proposition 17 (index-grouped trees).** Model Keccak-256 as a random oracle with `λ`-bit outputs
and consider *hash-based* proofs: a verifier holding only the input's root and the lengths computes
the output's root from the proof by evaluating the oracle, and accepts a claimed root only if it
equals the computed one. Authenticated execution is such a proof system, and so are certificates;
succinct arguments (CS proofs, STARKs, SNARKs), which convince a verifier of a claimed root without
its computing the root, are outside this model and can be of size poly(λ, log n). Let a splice of
an index-grouped canonical tree leave `r` consecutive items of level `l - 1` unchanged in content
but shift their positions by `δ`, with `δ` not a multiple of `F`, and suppose that no shifted window
of `F` of these items occurs as a group anywhere in the input (true with high probability for
distinct, random content; repeats and segmental duplications can break it). Then every output node
of level `l` that contains one of these items, except at most two at the ends, has a child list
that no input node has; and the proof has expected length at least `min(H, (r - 2F) λ) - O(λ)`
bits, where `H` is the min-entropy of the shifted items' contents given the rest of the input. With
fixed leaves of `B` symbols, a change of length `Δ` (not a multiple of `B`) before position `p`
changes the content of every leaf after `p`, and the verifier must learn the information content of
the symbols after `p` (2 bits per base for uniform DNA).
*Proof (sketch).* The output's level-`l` groups after the shift are shifted windows of the `r`
items, so consecutive output groups together cover all of them, and by assumption none equals an
input group. The output root is a chain of oracle outputs above these groups; a verifier that
outputs it without querying the oracle on each such group's preimage succeeds with probability
`2^-λ` per group, and each preimage contains the `F` item hashes of its group. The verifier obtains
an item hash either from the proof (λ bits) or by querying the oracle on the item's content, which
it must then learn from the proof; the input root is one λ-bit function of all of them. So the
proof carries at least `min(H, (r - 2F) λ) - O(λ)` bits of information about the shifted items:
their hashes are uniform and independent where their contents are distinct, and their contents
cost `H`. For fixed leaves, each new leaf's preimage is a window of the old symbols shifted by `Δ`,
which the verifier must learn in the same way. ∎
Repetition matters: in a run of identical items (a run of N, a satellite array) a shifted group can
equal an input group, and low-entropy content can be described in few bits; the bound then applies
to the stretches whose content carries entropy, which is most of a genome (B17 draws its edits
outside runs of N).

The AMST escapes the bound because its boundaries move with content, not with positions: after a
seam, the output's segmentation resynchronizes with the input's at the first boundary both share,
within `O(1)` items per level in expectation (Theorem 5; Theorem 7 gives 1.0054 leaves for an SNV
and 1.065 new nodes per level). Content-defined leaves alone are not enough. In a tree with the
AMST's leaves grouped by index (CDC2 and CDC32 below), an edit that keeps the number of leaves
needs a path, but one that changes it shifts every later leaf, and so does every slice, move and
concatenation: on chr21, 0.67% of SNVs, 0.5% of 1-bp insertions and deletions and 0.9-1.0% of 20-bp
indels change the number of leaves (B17, 3,000 edits each), and the expected proof of an
index-grouped tree over content-defined leaves therefore grows linearly with the sequence's
length, while the AMST's grows with its depth.

*Measured (B17, human chr21; compact certificates for the AMST; every proof charged the same
statement in the compact encoding; medians, with the maximum where it departs).* SNV: AMST 5.7 kB;
fixed 4,096-symbol leaves grouped by two (FB2) 2.3 kB, by 32 (FB32) 4.2 kB; IPFS defaults 72.7 kB;
content-defined leaves grouped by two (CDC2) 2.8 kB (maximum 371 kB), by 32 (CDC32) 4.6 kB (maximum
185 kB). 1-bp insertion or deletion: AMST 5.5-6.1 kB; FB2, FB32 and IPFS 5.2-6.8 MB (up to 11 MB);
CDC2 and CDC32 2.7-5.0 kB. 1-kb insertion: AMST 5.6 kB; fixed leaves 2.0-2.1 MB; CDC 3.2-4.8 kB (up
to 103 kB). 5-Mb slice: AMST 9.2 kB; fixed leaves 1.3-1.4 MB; CDC 59-63 kB. 1-Mb block moved: AMST
14.1 kB; fixed leaves 3.8-4.1 MB; CDC 161-305 kB (up to 760 kB). 1,000 SNVs in one statement: AMST
1.87 MB; FB2 1.28 MB; CDC 1.8-2.0 MB. GRCh38 chr22 as a 4,279-piece table over GRCh37 chr22 (a
0.90-MB statement, mostly its 3.5 Mb of new sequence at two bits per base): AMST 2.03 MB (6.41 MB
in the plain v3.1 form; GRCh38's own objects are 9.83 MB); CDC 2.01-2.19 MB; fixed leaves
9.6-10.1 MB.

The revision shows the scale of the cost Proposition 17 attributes to index grouping: rewriting
the flank after a seam costs about one node entry (a 32-byte hash and a length) per later leaf in a
32-ary tree and two in a binary one, up to 0.43 and 0.86 MB for chr21's 10,709 leaves (the worst
SNV of B17 cost 185 and 371 kB). That matters for sparse changes and is absorbed when 4,279 seams
already open most of the tree, so a 32-ary tree over content-defined leaves is then as small as the
AMST's certificate. On the AMST itself, the replay witness of the reference splice engine is
about twice the compact certificate for point edits (10.7 against 5.7 kB for an SNV) and 1.2-1.3
times for slices and moves, largely because the engine reads the left spine of each input it starts
from (the three nodes below chr21's top total 3.4 kB), which a witness-minimal engine would avoid; for the revision it is slightly smaller (1.93 MB), because
there the output-side objects that a certificate carries as derivations outweigh the spines. On one
tree, then, a certificate's advantage over authenticated execution is that it is declarative — one
fixed walk checks it, whatever algorithm produced the output, which is what four implementations and
a contract can share — rather than its size; against trees grouped by index, its advantage is size.

Two consequences shape the claims. First, binary index trees give the smallest proofs for
substitutions and range reads (2.3 kB against 5.1-5.7 kB): an AMST node lists all its children,
about 20 of 40 bytes each, so every level of a path costs about 0.9 kB against 40 bytes in a binary
tree. The AMST's wide, content-defined nodes buy shallow trees and few objects on chain (593
internal nodes for chr21 against 9,942 in FB2, each a contract creation in `GsqStore`) and
seam-local cost for every splice; a variant hashing each node's children as a binary tree
(EMB-trees, Li et al. 2006) would bring a 1-kb range proof to about 2.3 kB, at the price of new
ids. Second, dense changes are expensive for every structure that must open a leaf per change
(1,000 SNVs: 1.3-2.0 MB everywhere but IPFS), and a recipient who already holds the input should
check them differently: by rebuilding the output from the delta with the splice engine and
comparing ids (B15: 2,935 corrections of chr21 are a 29-kB delta, rebuilt and checked by a recipient
holding chr21 in 0.74 s, against a 2.55-MB compact certificate), or, on chain, by an optimistic
claim (§9). Certificates are for recipients who hold only identifiers.

---

## 14. Certified reuse of downstream results

A certificate proves how one sequence was made from another. Most work in genomics is downstream
of sequences: proteins derived from transcript models, features of promoters, mappability, variant
consequences, read alignments. When a reference or an annotation changes, the usual choice is to
recompute everything or to trust a list of what changed. This section shows when a result computed
on (R, a) can be asserted for (R', a') from a certificate alone, and proves the rule sound.

### 14.1 Local semantics

**Model.** A result is `y = f_v(R, a, θ)`: `v` names a *semantics* (a versioned kernel), `R` a
canonical sequence (by its id), `a` a record (a transcript model, a variant on a transcript; SPEC
§15) and `θ` parameters. A semantics fixes two functions of `(a, θ)` alone: the *footprint*
`F_v(a, θ) = (I_1, ..., I_m)`, the intervals of `R` it reads, in order; and the *structure*
`S_v(a, θ)`, everything else the output depends on, written without reference coordinates (strand,
phase, genetic code, exceptions as CDS offsets, interval lengths, a variant's place in the
footprint and its alleles). `v` is *footprint-determined* if `f_v(R, a, θ) = g_v(R[I_1], ...,
R[I_m], S_v(a, θ), θ)` for some function `g_v`. The five kernels of gl1seq/reuse.py (cds/1,
protein/1, promoter/1, conseq/1, and uniq/1 below) are, by construction: their code reads `R` only
through the footprint.

**Definition (local reuse condition).** For a verified splice certificate `C` with input `R` and
output `R'` and a new record `a'`: `S_v(a', θ) = S_v(a, θ)`, both footprints have `m` intervals, and
for every `j` the interval `I'_j` of `F_v(a')` is a strict image of `I_j` under `C` (Corollary 6.2:
`I_j` lies inside the input range of one copied piece and `I'_j` is `I_j` shifted by that piece's
offset).

**Theorem 18 (sound local reuse).** If `v` is footprint-determined, `C` verifies and the local
reuse condition holds, then `f_v(R', a', θ) = f_v(R, a, θ)`.
*Proof.* By Corollary 6.2, `R'[I'_j] = R[I_j]` for every `j`; with `S_v(a') = S_v(a)`, `g_v` receives
identical arguments. ∎
The check reads no symbol of `R` or `R'`: a recipient holding the certificate and the two records
decides it. It never consults a dependency list from the producer; `F_v` and `S_v` are computed
from the records by the checker. The rule is conservative, not complete: a refused result can be
unchanged (a synonymous edit inside a CDS), and is then recomputed.

### 14.2 Global semantics

**Global semantics.** Some outputs depend on the whole sequence through how often k-mers occur:
k-mer uniqueness (a mappability proxy), the candidate loci of a seed-and-extend aligner. An edit far
from a locus can change them, by adding or removing a competing copy (the U2AF1 case: masking the
false copy at 6.4 Mb makes the true locus at 43.1 Mb unique). For k-mer starts define the coverage
`c(i)` = the number of copied pieces whose input range contains `[i, i + k)`. An occurrence of a
k-mer at `i` in `R` is *touched* if `c(i) ≠ 1`; an occurrence at `j` in `R'` is touched if
`[j, j + k)` is not inside one copied piece. `T_k(C)` is the set of canonical k-mers (the smaller
of a k-mer and its reverse complement) with a touched occurrence in `R` or `R'`.

**Theorem 19 (occurrences under a certified change).** If the canonical k-mer `x` is not in
`T_k(C)`, the occurrences of `x` and of its reverse complement in `R'` are exactly the images of
their occurrences in `R` under the copied pieces, one image each; in particular `count_R'(x) =
count_R(x)`. For every `x`,
`count_R'(x) - count_R(x) = Σ_{i touched in R, x at i} (c(i) - 1) + #{j touched in R' : x at j}`.
*Proof.* An occurrence in `R'` that is not touched lies inside one copied piece, whose content is
the input range it copies (Corollary 6.2), so it is the image of an occurrence at the same offset in
`R`, at a start `i` with `c(i) ≥ 1`. If `x ∉ T_k(C)` that start has `c(i) = 1`, so the piece is
unique and the map from `R'`-occurrences to `R`-occurrences is injective; every `R`-occurrence has
`c(i) = 1` and is copied exactly once, so the map is onto. For the count identity, every
`R`-occurrence at `i` contributes `c(i)` images and every untouched `R'`-occurrence is such an image,
so `count_R'(x) = Σ_i c(i)[x at i] + #(touched R'-occurrences)`; subtract `count_R(x) = Σ_i [x at
i]`. ∎
*Corollary 19.1.* For a semantics whose output is determined by its footprint's symbols, its
structure and the counts of its footprint's k-mers (uniq/1), the local reuse condition together with
"no footprint k-mer is in `T_k(C)`" implies `f_v(R', a') = f_v(R, a)`; a refused result is recomputed
from the old counts and the deltas of Theorem 19, without recounting `R'`.

*Cost.* The local condition costs `O(m log P)` for `P` pieces. `T_k(C)` and the deltas read the
symbols of the touched ranges: about `k` per seam on each side plus deleted, duplicated and literal
symbols, `O(change)`, each readable with a range proof against the ids (§8).

*What the checker must trust.* Theorem 18 needs only the verified certificate and the two records:
local semantics read nothing else, so neither sequence can mislead them. Theorem 19 is about the
symbols of `R` and `R'` themselves: computed from any other sequences of the same lengths, `T_k(C)`
and its deltas mean nothing, and Corollary 19.1 fails. A checker of k-mer-count semantics (and of
the aligner declaration below) must therefore read exactly the certified sequences — readers bound
to the certificate's input and output ids, local copies whose ids were computed, or ranges proven
against those ids when another party holds the sequence. 3.3's first build of the service accepted
any reader; it now refuses readers whose ids are not the certificate's (`reuse_check(old_id,
new_id)`). Alignment files carry no id; the caller step refuses them when their reference lengths do
not match `R` and `R'` (a binding by length only, and none for a file without a header), and the
caller is responsible for passing alignments to the sequences it verified.

### 14.3 Aligner reuse

**Aligner reuse (a declared semantics).** A read's alignment by a seed-and-extend aligner depends
on the reference through the occurrences of its seeds and the reference symbols around those
occurrences. For an aligner whose seeds are k-mers, or minimizers drawn from them, used only when
they occur at most `M` times, and whose output for a read is determined by the reference within a
window `W` of its seed hits (band, chaining gap, pairing distance, minimizer windows), the read's
output is unchanged, up to translating coordinates through the copied pieces, if none of its
canonical k-mers is in `T_k(C)` or has an occurrence within `W` of a seam or a changed range, unless
the k-mer is filtered as too frequent in both sequences (count above `M` in both). This follows from
Theorem 19 by the same argument, applied to every hit's neighbourhood. Unlike Theorems 18 and 19 it
rests on properties of a program that gl1-seq does not define: that the aligner is deterministic
with fixed parameters, treats reads independently, and reads the reference only as stated; and the
exception for frequent k-mers is itself an assumption, because minimap2 filters minimizers by their
occurrences in its index, and a k-mer occurring more than `M` times may be selected fewer times. For
minimap2's short-read preset (k = 21, w = 11, minimizers used up to 5,000 occurrences, chaining gap
100, fragments up to 800 bp; W = 2,000) B20 tests it: the merged result of reused and remapped reads
equals full remapping record for record.

*Without the exception* (`align/minimap2-sr/2`, the default from 3.3a3) every k-mer near a change
blocks, however often it occurs, and the frequency assumption is gone; so is the need for the
reference's k-mer counts, which only the exception reads. The pairs it reuses are a subset of those
the exception reuses, so it is exact wherever the exception was found exact, and what it costs is
the extra re-mapping: the block set grew by 3 k-mers in every test, and 381 of B20's 1,965,868
pairs (0.02%) moved to re-mapping; in B24, between 0 and 8,097 pairs per test, at most 0.41% of a
read set (simulated pairs after the U2AF1 correction; 13-15 of the real pairs there, none after
the point corrections or the major alleles).

### 14.4 Assemblies and certificates that move coordinates

*Assemblies.* For a reference of several sequences changed by one single-input certificate per
changed sequence, no symbol is copied from one sequence into another, so the touched k-mers of the
assembly are the union of the certificates' touched sets and a k-mer's count change is the sum of
its changes in each sequence (Theorem 19 per sequence; counts add over sequences). A read of an
unchanged sequence is re-mapped exactly when it shares a blocking k-mer with a changed one: the
competition the global check exists for, now across chromosomes.

*Certificates that move coordinates.* The condition above makes every seed hit of a reused read lie
in a copied piece, more than `W` from its seams, so the read's output on `R'` is its output on `R`
with every reference coordinate moved by its piece's offset — positions, mate positions,
supplementary alignment positions — and its template length by the difference of the two mates'
offsets (a mate pair more than `W` from every seam lies in one piece, or across seams it does not
touch). This translation is exact for an aligner whose output depends on reference coordinates only
through differences of nearby positions. minimap2 is not quite such an aligner: it orders equally
scoring candidates by a hash of their first anchor, reference position included — chains by
chaining score (hit.c `mm_gen_regs`), aligned regions by alignment score (`mm_hit_sort`) and pairings
by summed alignment score (pe.c `mm_pair`) — so a read with two equal candidates can change the one
it reports when its loci move, though nothing around them changed. B25 found such reads with MAPQ
60: in a tandem repeat, two chains of different chaining scores aligned to the same place with equal
scores, and moving the locus swapped which was primary, changing `s1`, `s2` and the mapping quality.
Under a certificate that moves coordinates a pair is therefore moved only under a rule that rules
such ties out, and is re-mapped otherwise: 3.3a3 used unique placement (Proposition 20) or the
aligner's report (Proposition 21); since 3.3a4 the default is the stationary rule (Proposition 22).

### 14.5 Ties: unique placement and the aligner's own report

**Proposition 20 (unique placement).** Let a reusable pair (condition above) be mapped by minimap2
-x sr with paired reads, and suppose each mapped read's primary record has MAPQ 60 and `s2` = 0 and
no read has a supplementary record. If the aligner's output depends on reference coordinates only
through differences of nearby positions and through the hash orderings named above, and a chain
that the alignment filters later drop is never tied in chaining score with the primary, the pair's
output on `R'` is its output on `R` translated.

*Argument (from minimap2 2.28's source).* For each read, regions are ordered by score with the hash
breaking ties, and a region that overlaps an earlier one on the read by more than the mask level
becomes its child: the parent's `s2` takes the child's chaining score and is not reset while the read
is processed (`mm_set_parent` runs before and after alignment). Every region that is not a child is a
parent; the first is the primary record and the others are written as supplementary records, with
`--secondary=no` too. `mm_set_mapq` gives every child MAPQ 0, and pairing that promotes a child to
primary raises its MAPQ to at most ⌊0.8 · 60 + 0.499⌋ = 48. So the primary of such a read had no
child (`s2` = 0), no other parent (no supplementary record) and was not promoted (MAPQ above 48):
the read had one region when the last ordering ran, and the pair one pairing. No comparison that the
hash decided affected the output, and every other step reads positions through differences within
a copied piece. The excepted path is a chain with the primary's chaining score, overlapping it and
ordered first, that the alignment filters then drop: the primary keeps `s2` = 0, whereas the other
order would have made that chain its child. No field of the record excludes it; B25 measures the
rule as a whole. ∎

B25 measures this rule and four weaker ones on the same pairs (none; chain ties `s2` ≥ `s1`; ties,
adding MAPQ 0 and equal `s1` among a read's records; and any other chain, `s2` > 0): for every pair the
rule re-maps although its k-mers allow reuse, it also moves the old records and compares them with
full re-mapping.

*The aligner states the condition.* Proposition 20 infers from the final record that no tie decided
anything, and its assumptions leave room for more than the one excepted path: B25 later found a pair
that every rule moved and whose records then differed from re-mapping (MAPQ 60, `s2` = 0, no
supplementary record, inside the 50-kb block that its chr22 update moves 5 Mb along): its two reads
had the same alignments, but the numbers of minimizers in their chains (`cm`, 20 and 19) were
swapped. The reads overlap, so some of their minimizers hit one reference position twice, once per
read, and which of those two anchors comes first decides which read's chain takes them. minimap2
merges the minimizers' occurrence lists with a heap that compares positions alone
(`collect_seed_hits_heap`), so equal positions leave it in an order set by the other occurrences in
the heap; when a block moves past other loci of the read's minimizers, that order can change. gl1-seq
therefore ships a patch to minimap2 2.28 (`bench/minimap2_ht`, 71 added lines, version
2.28-r1209-gsq-ht2, extended in 3.3a4 to ht3 after an independent review; §14.6) that reports what
the record cannot show. While a read pair is mapped it notes
every order among candidates of equal score that decided something, where the order is consumed
rather than where it is made: in `mm_set_parent`, before and after alignment, the first two
candidates having equal score, two candidates of equal score overlapping on the read when one of
them became a parent, or a child that two parents of equal score would both have taken; in
`mm_pair`, the best pair score reached by more than one pair; in the rechaining test, the best chain
score reached by more than one chain; in `mm_select_sub`, a cap on secondary hits that dropped a
candidate that qualified; among the records written, two of equal score, whose order (and that of
the SA tag) follows the hash; and, after seeds are collected, two anchors at one reference position.
Each mapped record carries the result, `ht:i:N` (bits 1, 2, 4, 8, 16 and 32: chains, alignments,
pairing, rechaining, caps and written order, anchors at one position). With the tag removed the
output is minimap2's byte for byte (B27).

**Proposition 21 (tie-free reuse).** Let a pair be reusable by its k-mers under
`align/minimap2-sr/2` (the condition above, with `W` at least the aligner's reach), and let minimap2
2.28 -x sr with the tie report give, on `R`, a value with none of the bits that matter under the
certificate: bits 1-16 when every certificate keeps its copied pieces in input order (insertions,
deletions, substitutions), bits 1-32 when one reorders or repeats them (moves, duplications). If
minimap2's output depends on reference coordinates only through differences of positions inside a
copied piece and through the orders the report watches, the pair's output on `R'` is its output on
`R` translated.

*Argument.* Run minimap2 on `R` and on `R'` side by side. Everything the two runs compute from the
read and from the reference within the reach of its seed hits is the same up to the offset of the
piece that holds it: minimizers and their occurrence counts (every k-mer whose count changes is
blocked), scores of anchors, chains and alignments, mapping qualities. Positions enter otherwise only
through orders: a sort breaks equal scores by a hash of positions (`mm_gen_regs`, `mm_hit_sort`,
`mm_pair`), and arrays sorted by position put loci, and anchors at one position, in an order that
follows the reference (the heap merge of occurrence lists, chain backtracking, the rechaining test,
the pairing scan). When every certificate keeps its copied pieces in order, every comparison of two
positions has the same outcome in both runs (positions copied in order keep their order, and equal
ones stay equal), so these arrays come out alike and only the hash breaks ties differently; when a
certificate reorders pieces, positions of different pieces can change their order, which can change
the order of anchors at one position (bit 32) and of distinct loci, and the latter is consumed only by
steps the report watches (the rechaining test, pairing, and the sorts by score, which see loci only
through ties). Orders among candidates of different scores are the same in both runs. Among
candidates of equal score the order is consumed only by the steps the report watches, and an
exchange argument shows that when none of its conditions holds every order gives the same result: in
`mm_set_parent` a candidate's decision depends only on the parents before it that overlap it on the
read, so swapping two adjacent candidates of equal score changes nothing unless they overlap and one
of them becomes a parent, a later candidate has two eligible parents of equal score, or the first
candidate (the primary) changes; `mm_select_sub` depends on the order only through its cap; `mm_pair`
only when the best pair is not unique; the rechaining test only when the best chain is not unique; the
written records only through the order of records of equal score. Up to the first step where the runs
could diverge they compare the same values, so that step meets the same tie in both, and the run on
`R` reports it. A report clear of the bits that matter therefore leaves no step where they diverge,
and the output on `R'` is the translated output on `R`. ∎

The proposition makes no assumption about discarded chains: a chain that the alignment filters later
drop is a candidate like any other while it exists, and a tie that involves it is reported. What
stays declared is that the list of order-consuming steps is complete, a property of minimap2 2.28's
source that the patch makes small enough to review and that B27 tests, on B25's updates (where the
anchor-order pair was found) and on untouched data. Rule "tie-free" (`gsq reuse-reads --old-sam
old.sam --tie-tags`) moves a pair whose k-mers allow reuse and whose records report none of those
bits; it moves pairs of mapping quality below 60 whose candidates differ in score, and re-maps the
pairs that rule "unique" would move although a tie decided them. B27 tests it: on B25's updates that move coordinates every pair whose moved records differ from re-mapping (38,552) reported a tie, and the rule moves 2,167,881 pairs with none different, the anchor-order pair included; on data made after the rule was fixed, under the two updates that move coordinates, moving every pair the k-mer test allowed left 20,084 of 1,545,987 different, every one of which had reported a tie; the tie-free rule moved 1,369,772 with none different, and unique placement, exact here too, moved 1,089,920. In all 21 tests the merged calls under the tie-free rule equalled full recalling in every field.

### 14.6 An independent review of the report, and stationary reuse

The sixth review asked for the report's completeness to be challenged rather than asserted. A
separate reviewer, given minimap2 2.28's source and the patch but not this argument, traced the
mapping path of `-ax sr` pairs and tested every step that consumes an order with harnesses linked
against the patched library. The exchange argument above misses three steps and two edge cases:

- **(A) stale parents.** `mm_select_sub` and `mm_select_sub_multi` compact the candidate array in
  place (`r[k++] = r[i]`) and then read a child's parent through its original index, `r[r[i].parent]`,
  a slot that compaction may already have given to a later candidate. Which candidate sits there
  follows the order of earlier candidates of equal score, so a child can be judged against another
  parent: in the harness a secondary survives in one order of two equal siblings and is dropped in
  the other, with no bit set. The argument assumed each decision reads only the candidate and the
  parents before it.
- **(B) backtracking order.** `mg_chain_backtrack` sorts chain ends by score alone; above 64 ends the
  in-place radix sort is unstable and leaves ends of equal score in an order set by the whole array,
  other loci included, and the first end processed takes the anchors two ends share. In the harness
  two loci that exchange places give chains of 13 and 14 anchors. The argument assumed that arrays
  sorted by position come out alike, which holds for their contents but not for the permutation an
  unstable sort applies to equal keys.
- **(C) pairing keys.** `mm_pair` sorts candidates by (sequence, start, orientation); two candidates
  of one read with one start keep their hash order, which decides the last left candidate and where
  the scan stops. In the harness one order gives a proper pair and the other none. The argument
  covered ties of the best pair score only.
- **(D)** the pairing key packs `rs << 1` into an int, so a start from 2^30 loses its sequence; and
  **(E)** an inversion's MAPQ is taken from its neighbours in coordinate order (unreachable with `-x
  sr`, whose z-drop test never marks inversions).

None changed a record in B27's data. Version `2.28-r1209-gsq-ht3` flags each: bit 64 when a
candidate is dropped, a primary other than the first has a child and two candidates tie in the sort
order; bit 128 when more than 64 chain ends include two of equal score; bit 256 when two pairing
candidates share a key; bit 512 when a pairing start reaches 2^30 (and gsq never moves pairs on
sequences that long); bit 1024 for an inversion's MAPQ. Each flag is defined by conditions that no
order of the tied candidates changes. That is the property the report needs and the first argument
did not state: the report is read from the run on `R`, and must cover the run on `R'`, which may meet
the tied candidates in the other order. A first instrumentation of (A), which flagged a stale read
only when one happened, missed the review's own case in one of its two orders. The harnesses, kept in
`bench/minimap2_ht/harness`: the four programs for (A)-(C) (the stale parent in both functions, the
backtracking order over 34 configurations, the pairing keys) see the outcome change with the order of
the tied candidates, unflagged by ht2 and flagged in both orders by ht3; a fifth prints the pairing key,
which loses its sequence from 2^30 (`results/minimap2_ht_harness.json`). Bits 128 and 1024, like
32, depend on the place of loci in the reference and matter only under certificates that reorder
pieces; bits 64, 256 and 512 matter under any move. With the tag removed, ht3's output equals stock
minimap2's byte for byte on every read set and reference compared (B28's references, old and moved,
and B20's pairs: 20 comparisons, 5,240,143 records; `results/b28_identity.json`).

The corrected argument is the one above with these steps added to the watched list, each with an
order-invariant flag. That the list is complete remains a property of minimap2's source, established
by two reviews, harnesses and adversarial search (B28), not proved. The tie report is therefore a
*reported* condition (§14.9), and since 3.3a4 the default rule for certificates that move
coordinates depends on no report:

**Proposition 22 (stationary reuse).** Let a pair be reusable by its k-mers under
`align/minimap2-sr/2`, and let none of its canonical k-mers occur in a piece that a certificate
copies to another position (offset `o0 − s ≠ 0`). If minimap2 2.28 `-x sr` is deterministic, maps each
pair from the pair and the index alone, with occurrence thresholds fixed by the preset (`mid_occ`
1,000 and `max_occ` 5,000 are constants of `-x sr`, not computed from the index; `-f` with integers
only) and a single-part index, then the pair's output on `R'` equals its output on `R`, coordinates
included.

*Proof.* Every minimizer of the pair is an untouched k-mer, so by Theorem 19 its occurrences in `R'`
are the images of its occurrences in `R` under the copied pieces, one each; none lies in a moved
piece, so every image keeps its position, and every sequence keeps its index (an assembly change
keeps names and order). Whether a reference position carries a minimizer depends on the `w`
k-mers around it, all inside one piece more than `W` from its seams, so the index of `R'` holds the
pair's minimizers at exactly the positions where the index of `R` holds them, with the same counts,
and the reference within the pair's reach is the same. The anchor array minimap2 builds for the pair
— (sequence, strand, position) and query position of every hit, the input of every later step — is
therefore identical in the two runs, and so is everything computed from it, the read and the
parameters: chains and their backtracking, every hash of positions and every order among equal
scores, parents, sub-selection, alignment, pairing, MAPQ and the written records. ∎

The proof assumes nothing about which steps consume orders: orders are equal because their inputs
are, positions included. What it costs is reuse. Every pair with a k-mer anywhere downstream of the
first insertion or deletion in a sequence is re-mapped, so scattered indels leave almost nothing to
reuse, while point corrections, masks and other coordinate-preserving changes need no moving rule at
all. Rules for certificates that move coordinates, from strongest to weakest (`gsq reuse-reads
--moving-rule`):

| rule | moves a reusable pair when | condition (§14.9) | evidence |
|---|---|---|---|
| stationary (default) | no k-mer in a moved piece | certified (Proposition 22) | B27 (ht3): none of 945,393 (development) and 888,874 (untouched) moved pairs differs; B28: none of 305,355 |
| tie-free | stationary, or the ht3 report shows none of the bits that matter | reported (Proposition 21, review above) | B27 (ht2: the report alone); B27 (ht3): none of 2,250,672 and 1,490,970; B28: none of 859,430 |
| unique | stationary, or unique placement by its records | assumed (Proposition 20); refuted | B25: one pair; B28: 349 of 782,729 pairs |

B28 searches for counterexamples where they are likeliest: synthetic references built from repeat
families, segmental duplications, tandem arrays and a satellite, each changed by five certificates
that move coordinates (a prepended kilobase, which moves every position and re-draws every hash
tie; 200 indels; a moved block; two exchanged blocks; a duplicated block), with two libraries of read
pairs (one with overlapping mates). Moving every pair the k-mer test allows left 76,761 of
1,172,612 pairs different from re-mapping; every one of them had a k-mer in a moved piece and
an ht3 bit that matters.

### 14.7 Calls

Calls translate the same way. A re-mapped read whose new records equal its old ones moved into the
new coordinates changed nothing a caller reads — the reference around it is copied and its records
are the same up to the offset — so only reads whose records differ after the move (or have no
image) give changed spans: their new spans and the images of their old ones, with the seams of
pieces that do not continue the input (SPEC §15). Records are compared with float tags rounded to
32 bits, as BAM stores them, so that alignments printed by the aligner and by samtools from a BAM
compare equal when they are. B25 tests both on a two-sequence reference with insertions, deletions and a
moved block.

**Calling reuse (a declared semantics).** A pileup caller computes the record at reference position
`p` from the reference symbols near `p` and the alignment records that overlap a bounded window
around `p` (base alignment quality, indel realignment and the depth cap read a neighbourhood of a
read length or so). Composed with alignment reuse, the records that changed are known exactly: the
old and new versions of every remapped record that differs. Every position farther than `D` from
both spans of each changed record and from each changed reference base keeps its call; the caller
reruns on the rest, and its output is kept only inside those regions. For bcftools mpileup | call
with fixed parameters we take `D` = 1 kb, and run the caller on the regions widened by a 2-kb guard
band whose records are discarded, because restricted to a region bcftools computes some records
within a few hundred bases of the region's start differently: they come from where the run starts,
not from the data. B20 measured it three ways. Without the guard band, 7 of 54,282 merged records
differed from full recalling (3 in their genotype or other fields, 4 only in the Mann-Whitney
z-score annotations BQBZ, MQBZ, MQSBZ, RPBZ and SCBZ); in a run restricted to the guard-widened
regions, 5 of 18,168 records differed from the whole-chromosome run, 10 to 137 bases after a
region start; and of 300 low-depth called sites, 1 gave a different record when the run started 100
bases before it rather than 3,000 bases before, none differing only in the z-scores. With the guard
band, a second run on new haplotypes reproduced full recalling line for line in every field, the
z-scores included, so the declared semantics covers the whole record. The same effect makes
region-scattered runs, a common way to parallelize calling, differ from whole-chromosome runs near
region starts unless neighbouring regions overlap by such a band.

**A dependency at any distance (3.3a5).** Two fields escape every window. bcftools computes the
Mann-Whitney tests MQSBZ and BQBZ for SNV candidates only (`bam2bcf.c`, `bcf_call_combine`: the
indel branch computes RPBZ, MQBZ and SCBZ), and the call structure that holds them is reused from
site to site without being reset, so an indel record carries the values of the last SNV candidate
processed before it: at any distance, or, in a restricted run, whatever the previous region left.
B20's comparisons did not see it, because at their depth an SNV candidate lies within the guard band
of nearly every indel; the whole-genome kit's chr21 stand-in, at 20,000 pairs, found one indel
record per dense update that differed in these two fields and nothing else. The fields say nothing
about the indel. Declared semantics `call/bcftools-mpileup/2` is /1 with INFO/MQSBZ and INFO/BQBZ
removed from indel records, in the full arm as in the reuse arm (`bench/home/wg_reuse.py`; a header
line says so); under it every call of every update and rule of the stand-in equals full recalling.
It is a case of §14.9's effective input: a caller's record reads state left by earlier sites, which
a reuse condition must cover or remove.

**Deep columns: the reads' order and the run's earlier columns (3.3a6).** The whole-genome smoke run
(NA12878's first 2 M pairs on all of GRCh38) found merged alignments equal to full re-mapping in
every run, and calls that differed for fixitfelix (7 records) and rearrange (19 records under the
stationary rule; the tie-free rule differed too), all at columns covered by 61 to 329 reads at 0.2x
in collapsed repeats (chrUn_KI270438v1; the chr3 centromere): the same records, counts and depths
with other z-scores and QUAL, and one record missing. htslib, which bcftools builds on, makes two
choices there that /2 did not name. Its pileup holds at most `-d` reads per file (250 by default):
a read that starts at the current column is skipped once more are held (`bam_plp_push`), so which
reads count depends on their order among reads that start at the same position, and at a region's
start on reads outside the region. And above 255 bases `errmod_cal` keeps a random 255 of them for
the genotype likelihoods, shuffled with a generator that mpileup seeds once per process, so a deep
column's PL and QUAL depend on its bases' order and on how many numbers every earlier deep column of
the run drew: a dependency at any distance, like the stale fields, but in the fields that make the
call. B31 shows both on synthetic data (two tie orders of the same 400 reads: QUAL 117.3 and 120.3;
the same BAM called from its start and from a region: 132.3 and 103.3). The merged file held the
full file's records, but 3.3a5's reuse-merge wrote the kept records first and the re-mapped ones
after, so the coordinate sort, which keeps ties in input order, ordered them otherwise. Declared
semantics `call/bcftools-mpileup/3` is /2 with three conditions: both arms call with no depth cap;
the merged file is written in the reads' input order (reuse-merge `--order input`, which refuses
files in another order), so that the sorted merged file is the full one record for record and in
order; and a sequence whose regions hold a column covered by more than 255 reads, in the merged
alignments or the old ones, is called whole, as full recalling calls it. Outside the regions the
reads, their order and every deep column's base count are the same in the old and full runs, so the
generator's stream is the same at every reused deep column; inside, a deep column could change the
count and with it every later deep column of the sequence, which only a whole-sequence call
reproduces. The call audit leaves out windows that hold such a column, since no region call
reproduces them. The cost falls on calling, where changed regions meet deep repeats; alignment reuse
is unchanged. Run again with /3, the whole-genome smoke stage equalled full recomputation in every
field for every update and rule, with 5 to 8 sequences per run called whole.

**Composition.** Declared semantics compose along a pipeline: the changed outputs of one stage are
the change set of the next (changed reference bases for the aligner; changed records for the
caller). Each stage's reuse is exact under its own declaration, so the merged final output equals
full reprocessing whenever every declaration holds. The converse does not hold — a wrongly reused
alignment that changes no call leaves the final output equal — so each stage's merged output is
compared with full reprocessing on held-out updates (B20 compares alignments and calls record for
record).

### 14.8 Audits

**Audits.** A declared semantics can be wrong for data its authors never tested, and conformance
cannot check it. Each run can test it on its own data at a small cost: re-map a random fraction `f`
of the pairs the declaration reuses, chosen by a keyed hash of their names with a key drawn for the
run (SPEC §15), and compare their moved old records with the re-mapped ones, as multisets per pair
(the order of a pair's records in a file is not output: a coordinate-sorted old file holds them in
another order than the aligner wrote them, which a comparison in file order took for a difference
in half of B20's audited pairs until 3.3a4). Whether a pair is
sampled is then independent of whether its reuse is right, so with `d` differing pairs among `n`
sampled the rate at which this run's reused pairs differ from re-mapping is at most the
Clopper-Pearson bound `u(d, n)` with 95% confidence (`1 - 0.05^(1/n)` ≈ `3/n` when `d` = 0), and
the merged output is right for the sampled pairs whatever the outcome, since their re-mapped
records are the ones written. A nonzero `d` shows the declaration failed on these data. A run can
also aim at a rate: with none differing, `n = ⌈ln(1 − c) / ln(1 − p)⌉` audited pairs bound it
below `p` with confidence `c` (about `3/p` at 95%: 29,956 pairs for `p` = 10⁻⁴), so small samples
catch gross failures but say little about rare ones, and a run with fewer reusable pairs than `n`
is audited exhaustively. The caller's declaration is audited the same way, with windows drawn
where calls are reused and recomputed. B25 reports, for each rule of the moving-coordinate case,
what a 1% audit would have found. On B20's correction, a bound of 10⁻⁴ (29,956 reused pairs re-mapped
as well) and 20 call windows found no difference and added 4% to the certified update's time.

### 14.9 Reuse contracts

The pieces of this section share one form. For a program `P`, an old input `R` (a reference), a new
input `R'` with a verified certificate `Δ` from `R` to `R'`, and the rest of the input `x` (reads,
records, parameters), a *reuse contract* is a predicate `C(P, R, R', x, Δ)` with

    C(P, R, R', x, Δ)  ⟹  P(R', x) = T_Δ(P(R, x)),

where `T_Δ` moves an output into the new coordinates by the certificate's coordinate map (the
identity on outputs that hold no coordinates). `C` is a conjunction of conditions, and each condition
is settled in one of four ways, which a reuse record states:

- **certified**: gsq decides it from the certificate and the files themselves, and the decision is
  exact (Theorems 18-19, the block set, the stationary test, read-set digests and mate consistency,
  the execution binding of §15 in SPEC);
- **reported**: the program states it about its own execution, and gsq reads the statement (the tie
  report; a version string that names a build with a stated property);
- **assumed**: a property of the program that nothing checks per run (determinism; a declared
  semantics' window `W` or `D`; the completeness of a list of steps);
- **audited**: tested on each run's own data by a keyed random sample, with a bound on the rate at
  which it fails (§14.8).

Execution information moves a condition up this list: for minimap2 under a certificate that moves
coordinates, "no tie decided anything" was *assumed* from the record (Proposition 20, refuted), is
*reported* by the patched aligner (Proposition 21), and is replaced by a *certified* condition at
the price of reuse (Proposition 22). A condition that cannot be settled at all for a run (no tie
report, no program line to compare) makes `C` false, and the step recomputes or refuses; settling it
by assumption is an explicit choice that the result records (`--moving-rule unique`,
`--unchecked-tools`).

| condition | align/minimap2-sr/2 | bwa mem 0.7.19 (B29) | call/bcftools-mpileup/3 |
|---|---|---|---|
| the change | verified certificate (certified) | the same | the same |
| inputs that reach the output unchanged | no touched k-mer of the pair, none within `W` = 2 kb of a change (k = 21; certified) | no touched 19-mer (bwa's minimum seed length), none within `W` (certified) | no changed record or base within `D` = 1 kb (certified from the merged alignments) |
| coordinates | stationary (certified, Proposition 22), or the tie report clear (reported) | not tested (B29's update keeps coordinates; bwa's dedup and pairing sort by position, which calls for the stationary condition, unproven for bwa) | moved by the coordinate map; regions rerun with a 2-kb guard band |
| reads independent | pairs mapped one by one (assumed; B24) | insert-size statistics fixed with `-I` (checkable from @PG; checked in B29) | records independent beyond `D` (assumed; B20), except INFO/MQSBZ and INFO/BQBZ of indel records, which carry the last SNV candidate's values from any distance (refuted in 3.3a5; /2 removes them), and columns of more than 255 reads, whose likelihoods use a random 255 from one generator per run (refuted in 3.3a6; /3 calls their sequences whole) |
| ties independent of input order | keyed on the read name (assumed, minimap2 2.28) | keyed on the read's ordinal: refuted; the name-keyed build (reportable by its version) | the depth cap and the 255-base sample read the order of reads that start at one position (refuted in 3.3a6): no cap, and the merged file in the reads' order (certified: reuse-merge refuses another order) |
| same program, version, options, samples, definitions | @PG, @RG (certified, binding) | @PG, @RG (certified) | ##...Version, ##...Command, #CHROM samples, INFO/FORMAT/FILTER (certified) |
| the reference as the program reads it | the certified sequence (ambiguous bases give no seed and score as mismatches; certified by the k-mer rule) | ambiguous bases replaced by `lrand48() & 3` after `srand48(11)` in reference order: gsq reproduces bwa's index and blocks reads near every replacement that changed (certified) | the certified sequence |
| determinism | assumed; audited | assumed; audited | assumed; audited |

B29 derives the bwa column from bwa's source and tests it on 100,000 of B20's pairs, settling each
condition in its own workflow: gsq's commands so far accept minimap2 alone (other aligners only with
`--unchecked-tools`), so the column says how each condition can be settled, not that gsq enforces it. With no change
of reference, re-mapping a keyed 10% subset (9,985 pairs) alone gives other records than mapping
every pair together for 483 of them with stock bwa, whether the insert size is estimated per batch
or fixed with `-I`, and for none with the name-keyed build (bench/bwa_nk: ties keyed on the read
name; 0.7.19-r1273-gsq-nk1): bwa's ties follow a read's ordinal in the input. Under B20's certified
update (five masked windows of chr21, coordinates kept), merged alignments equal full re-mapping in
only one arm: the name-keyed build with `-I`, with the block set extended by bwa's reference model (0
reused and 0 re-mapped pairs differ, of 59,962 and 40,038). Each condition left out has its own
signature: ordinal ties change 1,305-2,552 re-mapped pairs; batch-estimated insert sizes 1 reused
and 3-18 re-mapped pairs; and the k-mer rule on the certified sequences alone leaves 11-13 reused
pairs whose alternative hits (XA) differ, at loci next to ambiguous bases. The last condition was
not in the contract derived from source. bwa index replaces every ambiguous base with a
pseudorandom one drawn from a single stream in reference order, so the masks, which add ambiguous
bases near the start of chr21, re-draw all 1,611,364 later ones, 1,208,385 of them to another base:
bwa's reference changed where the
certified one did not. gsq now reproduces bwa's index (`pipeline.bwa_effective`, equal to bwa's
`.pac` base for base on both references) and blocks the reads within `W` of every replacement that
changed (675,777 more k-mers; 7,894 more pairs re-mapped). The framework thus named, from source,
two conditions a second aligner violates, the exact comparison exposed a third, and each became a
condition gsq checks or the program reports.

**Effective inputs.** The certificate states how the sequence changed; a program reads something
derived from it, and a contract must be stated over the change to what the program reads. Write
`E_P(R, x)` for that effective input, so that `P(R, x) = P'(E_P(R, x))`; a condition that holds for
the change from `E_P(R, x)` to `E_P(R', x)` carries over to `P`. For minimap2 under `-x sr`, `E` is
the certified sequence itself (ambiguous bases give no seed and score as mismatches), so the change
is the certificate's. For bwa, `E` replaces ambiguous bases by a pseudorandom stream in reference
order, so a sparse change of `R` can change `E` across a whole sequence: gsq computes both `E` and
blocks reads near every base where they differ. For a batch, `E` includes the other reads: bwa's
ordinal ties and estimated insert sizes read them, so the contract fixes both. For bcftools, `E`
of a record includes state left by earlier sites in the same run (the last SNV candidate's MQSBZ
and BQBZ on indel records, §14.7), which no window covers, so `call/bcftools-mpileup/2` removes the
two fields; and, at a column of more than 255 reads, the order of its reads and the state of a
random generator that every earlier such column of the run advanced (3.3a6), so /3 keeps the merged
file in the reads' order and calls such a column's sequence whole. Each was found by comparing merged outputs with full recomputation field by field, the
only test that sees a dependency the contract did not name; deriving `E` from a program's source
is the general step, and exact comparisons on held-out data are how a derivation is checked.

### 14.10 What reuse establishes

**What reuse establishes.** A reused result is proven equal to recomputation *given* that the old
result was `f_v(R, a, θ)`; reuse transfers validity and never creates it. Bind old results with
certified receipts where they exist (a certified translation is one), or treat them as claims of
whoever computed them. Nothing here says that a transcript model, a correction or a variant call is
biologically right.

### 14.11 Version 4: stored minimizers and calling tiles

gl1-seq 4 (the Rust engine, `engine/DESIGN.md`) restates aligner and caller reuse on the objects the
programs actually read, which makes the reusable set larger without weakening what is declared.

**Proposition 23 (stored-minimizer reuse, `align/minimap2-sr/3`).** Let `I`, `I'` be minimap2
`-x sr` indexes (k = 21, w = 11) of `R` and `R'`, related by verified certificates; let `Z`, `Z'` be
the zones of §14.3 in both coordinate systems (each widened by the other's images), `T` = 5,000,
`E = {h : n(h) > T and n'(h) > T}` and `B` the hashes either index stores at a k-mer overlapping its
zones, minus `E`. A pair none of whose candidate minimizers (every valid k-mer minimal in some
window of w positions whose positions after the first are valid, or in the read's last window: a
superset of what `mm_sketch` emits) lies in `B`, with at most `mid_occ` candidates, gets the same
alignments from minimap2 2.28 on `R'` as on `R`, translated through its copied piece. Under a
certificate that moves coordinates the stationary rule of Proposition 22 (moved pieces' stored
minimizers, minus `E`) and the tie-free rule of Proposition 21 apply unchanged.

*Argument (engine/DESIGN.md §2.2, with the minimap2 functions named).* A hash not in `B` has the
same occurrence list in both indexes up to translation (its minimizer windows lie inside one copied
piece). A hash in `E` is filtered in both seeding passes of both runs whatever its counts
(`mm_seed_select`'s heap never lets a count above `max_max_occ` displace a smaller one, and the
re-chaining pass filters above 5,000), so the filtered seeds, `rep_len` and the anchors agree; every
anchor is outside the zones, so chaining, extension, pairing and the error estimate read only
unchanged sequence. The reusable set contains `/2`'s (a stored minimizer is a k-mer; `E` only
removes hashes). Declared, like Propositions 21 and 22: tested record for record in every benchmark
run and audited in every production run.

**Proposition 24 (tile reuse, `call/bcftools-mpileup/4`).** Define calling as one
`bcftools mpileup -r TILE | bcftools call` process per content-defined tile (a boundary where a
32-mer's hash is a strict local minimum within mean/2, so boundaries move with copied content),
in both arms. A new tile that is the exact image of an old tile through one piece copied once
reuses its records (POS moved) when it meets no region: the span, ± pad, of every alignment record
whose *caller's view* changed (every fixed field, name, CIGAR, sequence, qualities, and the aux
fields bcftools and htslib read: RG, NM, BQ, ZQ, CG), of every old record that cannot be moved, and
of every changed output interval of the certificates.

*Argument (engine/DESIGN.md §3).* A tile's process reads only the records overlapping it, in BAM
order, and the reference around them; outside the regions those records have the same caller's
view in the same order (the merged BAM's order is samtools' stable order, reproduced from pair
ordinals), the reference within pad is unchanged, and each process starts from the same state, so
the depth cap, the 255-base subsampling generator and the stale indel fields of §14.7 see the same
inputs. Declared: it rests on which fields bcftools reads (checked in the 1.21 source); tested in
every benchmark run and audited by recomputing a keyed sample of reused tiles in every production run.

*Later rules (engine notes, not restated here).* `align/minimap2-sr/5` (5.0) and `/6` (engine 5.1)
refine Proposition 25's setting from the occurrences of minimizers to the anchors minimap2 makes, with
each anchor's alignment reach and the order of tied anchors in minimap2's heap; their statements and
arguments are in `engine/DESIGN.md` §2.7-2.8, which also records a gap in `/5`'s footprint case
(minimap2's chaining skip heuristic can raise a score when anchors are removed) and `/6`'s fix.

**Proposition 25 (removed anchors, `align/minimap2-sr/4`, 4.1).** With the notation of
Proposition 23, let `N` be the hashes `I'` stores at a k-mer overlapping `Z'` and `V` those `I`
stores at a k-mer overlapping `Z`, both minus `E`, `V` also minus `N`. Let the original mapping be
made by minimap2 2.28-gsq-ht4, which reports per pair the spans of the chains `chain_post` kept and
of the chain its re-chaining test read, and whether the re-chaining pass ran, the first pass ranked
frequent seeds by count, two anchors met at one position, two of more than 64 chain ends of equal
score shared an anchor on their backtracking paths, more than 64 chains tied in `mm_gen_regs`, and
`mm_select_sub_multi` dropped a candidate while a child had a primary other than the first. A pair
with candidates in `V` and none in `N` (none in `M` if coordinates move) gets the same records from
minimap2 2.28 on `R'` as on `R` when every candidate in `V` keeps a count of at least one on its
side of `mid_occ` (above `max_max_occ` in both indexes if the first pass ranked by count; at most
`max_occ` if the re-chaining pass ran), no two anchors met at one position, and either the reported
spans miss the old zones and the three order conditions are clear, or the old-zone positions of its
`V` candidates kept in a pass that ran are pairwise W apart.

*Argument (engine/DESIGN.md §2.5).* The new run's anchors are the original's less those in old zones;
each removed anchor lies within `mm_sketch`'s window context of a changed base or seam, so with
W = 2,000 every anchor within chaining distance of it is removed too: the removed anchors form
clusters apart from all kept ones. Seeds keep their filter state (counts on the same side of each
threshold; no selection by count, or counts above the cap in both runs), so `rep_len` and the kept
anchors agree and their order is the sort by position (no two at one position). Chaining scores of
kept anchors depend only on anchors within chaining distance; backtracking keeps their chains (a
stable sort up to 64 ends; above, ends of equal score whose order could change share no anchor), and
chains of removed anchors were all dropped by `chain_post` (their spans lie in old zones and none
was kept), never as primaries, never read as another chain's parent; `mm_seg_gen` then rebuilds the
regions from the kept ones alone, and alignment reads only unchanged reference around them. Under
isolation no removed anchor scores enough to enter backtracking. Declared and *reported* (§14.9):
it rests on the report's completeness for the decisions it covers, checked by the ht4 harnesses,
and is tested record for record in every benchmark run and audited in every production run. On the
chr21 masks stand-in it re-maps 4.3% of pairs where Proposition 23 re-maps 23.9%; 3.2% change.

**Proposition 26 (many tiles per run, `call/bcftools-mpileup/5`, 4.2).** Calling the tiles of a set
`S` in one `bcftools mpileup -R S | bcftools call` run with bcftools 1.21-gsq-b1, no two tiles of `S`
adjacent, gives each tile of `S` exactly the records Proposition 24 defines for it (one process per
tile), whatever else `S` holds.

*Argument (engine/DESIGN.md §3.1, bench/bcftools_gsq).* For each region of `-R`, mpileup queries the
index afresh and resets the pileup, so the region reads the records overlapping it in BAM order and
the reference around them, as alone. What a run carries from one region to the next is the state a
single-tile process starts with and the region's own sites then overwrite, except two things: the
bias scalars of `bcf_call_t`, which `bcf_call_combine` leaves unchanged at a site without an
alternate allele and an indel record prints without computing (BQBZ, MQSBZ), and `hts_drand48`, from
which `errmod_cal` samples columns of more than 255 bases. gsq-b1 sets the former to zero and seeds
the latter with mpileup's seed before every region, which is the state of a new process. Declared:
it rests on bcftools 1.21's and htslib 1.21's source; tested on the chr21 stand-in (stock bcftools in
batches differed in 4 of about 1,250 tiles, in those fields only) and in every campaign's original
analyses against tiles called alone (a keyed sample, and tiles deeper than 255 bases).
