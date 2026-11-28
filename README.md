# gl1-seq

[![CI](https://github.com/bioinformatics-company/gl1-seq/actions/workflows/ci.yml/badge.svg)](https://github.com/bioinformatics-company/gl1-seq/actions/workflows/ci.yml)

**Verifiable, versioned biological sequences, and certified reuse of what is computed from them.**

gl1-seq gives every DNA, RNA, protein or text sequence one identifier computed from its content, the
same in every program and inside an EVM contract. It records each genome as a commit of edits
against its reference, proves any range of bases against an identifier in a few kilobytes, and
certifies how one sequence was made from others. When a reference or an annotation changes, it
decides for each result computed from the old one, such as an alignment, a variant call or a protein,
whether it still holds, so that only what changed is computed again and the output equals full
recomputation, record for record.

gl1-seq is developed by The Bioinformatics Company (Bioinformatics LLC) as an open standard: an open
specification, reference implementations in five languages, conformance vectors that every
implementation must reproduce, and contracts that verify the same objects on GenesisL1, part of its
open infrastructure for decentralized science.

| | |
|---|---|
| **Specification** | [SPEC.md](SPEC.md), normative; [THEORY.md](THEORY.md), the proofs |
| **Reference implementation** | [`gl1seq/`](gl1seq) in Python, with the `gsq` command line and an MCP server for AI agents ([AGENTS.md](AGENTS.md)) |
| **Other implementations** | [Go](ports/go), [C++](ports/cpp), [JavaScript](ports/js), and the whole-genome engine in Rust ([engine/](engine)) |
| **Conformance** | [tests/vectors/](tests/vectors), the cases every implementation must reproduce (SPEC §13) |
| **Contracts** | [contracts/](contracts) (Vyper reference), [genome/contracts/](genome/contracts) (GenomeStore, GenomeRegistry), [pilot/contracts/](pilot/contracts) (salted commitments) |
| **Data on GenesisL1** | [DEPLOYMENTS.md](DEPLOYMENTS.md): GRCh38 with its GENCODE genes and UniProt proteins, and 12 open-access genomes |
| **Institutions** | [pilot/](pilot): integrity for private genomes with salted commitments ([pilot/BIOBANKS.md](pilot/BIOBANKS.md)) |
| **Benchmarks** | [bench/](bench); the paper's campaign, [bench/v4](bench/v4), with its records in [gl1-seq-paper](https://github.com/bioinformatics-company/gl1-seq-paper) |
| **Applications** | [gl1-seq Atlas](https://github.com/bioinformatics-company/gl1-seq-atlas) ([app.gl1-seq.com](https://app.gl1-seq.com), [web3.gl1-seq.com](https://web3.gl1-seq.com)) and [gl1-seq.com](https://gl1-seq.com) |
| **Project** | [CHANGES.md](CHANGES.md), [GOVERNANCE.md](GOVERNANCE.md), [SECURITY.md](SECURITY.md), [CONTRIBUTING.md](CONTRIBUTING.md); cite with [CITATION.cff](CITATION.cff) |

## Quick start

```bash
python3 -m venv .venv && . .venv/bin/activate    # Python 3.10 or later
python -m pip install -e .                       # numpy and pycryptodome
gsq add GRCh38.fa -m "GRCh38"                    # a FASTA file as a commit on main
gsq alias main:chr21                             # its gl1-seq id, GA4GH refget id and MD5
gsq prove main:chr21 30000000 30001000 -o p.bin --binary && gsq verify p.bin
python -m unittest discover -s tests             # the whole test suite, a few minutes
```

The sections below describe the method, its results and every part of the repository in detail.

## Overview

Reference genomes and gene annotations change, and every change raises the same question for every
result computed from them — a protein, the uniqueness of a probe, a variant's consequence, a read's
alignment, a variant call: does it still hold? gl1-seq answers it with **certified reuse**: from a
compact certificate of how a sequence changed, a checker decides for each result whether it equals
what recomputation would give, deriving what the result depends on from its declared semantics and
never from anyone's list of what changed. Reuse is proven sound for local computations and for
k-mer counts, whose dependencies span the genome, and tested record for record for minimap2 and
bcftools; across 196,540 decisions no reused result differed from recomputation (B19, B20), and in pipeline tests on held-out updates and reads the merged alignments and calls equalled full reprocessing (B24, B25, B27-B29).

gl1-seq gives every DNA, RNA, protein or text sequence **one identifier that means the same thing
everywhere**: in a Python, Go or C++ program, in a web page, in an AI agent's tool call, and inside
an EVM contract that recomputes it with nothing but `KECCAK256`. On top of that identifier it
builds **git for sequences** (commits, branches, base-level diff, three-way merge, liftover,
provenance), **certificates** that prove how one sequence was made from others, and a
**verify-on-write store** with certified and optimistic derivation receipts that run on GenesisL1
without precompiles or chain changes (blocks of 1B gas; every call is kept under 900M gas, and
disputes need at most ~6M gas per move, so other EVM chains work too).

The core object is the **Anchored Merkle Sequence Tree (AMST)**, a content-defined Merkle tree in
the family of prolly trees and POS-trees, grouped by content at every level, whose parameters make
it **locally certifiable**: each leaf and node proves its own canonicality, from its own bytes and
one bit (rightmost or not), because no leaf boundary reads a symbol outside its leaf (minimum leaf
length ≥ k, the condition chunkers such as restic and FastCDC also use, for other reasons).
THEORY.md proves that this holds exactly when `Lmin >= k` (below it, exactly `k - Lmin` symbols of
outside context are needed, with a checked witness for every `Lmin < 16`) and that local validity
of every object implies global canonicality. What follows from it:

* a contract checks a tree one object at a time as it is written and registers it in O(1);
* a **splice engine** builds the canonical tree of any piece table — an edit, a slice, a
  concatenation, a duplication or translocation — from the seams only (1.1 ms per point edit at
  1 Mb, 3.1 ms at 1 Gb), and every repository edit now goes through it;
* a **splice certificate** proves, from the seams alone and without a challenger, that a sequence
  is such a piece table of registered sequences (4.8 kB for an SNV in chr21 and 7.3 kB for a 5-Mb
  slice in the compact binary form of 3.2); certified receipts and **verifiable histories**
  follow, and on chain `GsqSplice` checks the same statement in one call, final at once (326k gas
  for an SNV in chr21; 2.42M with the new objects, registration and delta);
* a verified certificate is also a **proven coordinate map**: intervals lift between versions or
  assemblies with every image shown to hold the same bases, with no chain file or service to trust
  (GRCh37 → GRCh38 chr22: 96% of non-N bases mapped, 10,000 intervals lifted in 12 ms), and can
  be written as a UCSC chain file for liftOver or CrossMap whose every block is a proven copy;
* the number of leaves an edit re-cuts reduces to a Markov chain that is solved exactly
  (1.0054 for an SNV in DNA, validated by simulation and on data);
* a false claim about a 250-Mb chromosome is refuted by walking one root-to-leaf path.

**New in 5.11: an outside review answered, and the paper's campaign on published references.** The
review found that the 5.9-5.10 campaign's headline update masked the true loci of GRCh38's false
duplications along with the false copies, that the calls' reuse contract had a gap (bcftools scans
the reference along an indel's repeat with no bound, so a call can depend on a base far outside its
tile), and that updates checked their reads by name only. 5.11 corrects all three and says plainly
what is proven (the certificates) and what is derived from the aligner's and the caller's source and
tested in every run (the reuse contracts). The campaign (v60, `bench/v4/GO.md` L) now takes its
updates from published references, as the difference between two published FASTA files checked
against the publisher's own list: GIAB's masked GRCh38 (first and second release) and T2T-CHM13's
maskedY analysis set. It scores accuracy against GIAB's benchmarks for three genomes, with the
medically relevant genes for HG002, runs stronger competitors (wider region re-mapping,
BCFtools/liftover), and puts the disk in a known state before every timed arm. 5.11 also carries the
CRAM-only archive route (the CRAM decoded and put back to the original BAM's bytes, checked against
its digest at every decode; the pairs read from the alignment, checked against the reads digest) and
the pilot kit for institutions (`pilot/README.md`). CHANGES.md has every item. 5.11.1 corrects one
competitor arm of the campaign that could not read a published interval list. 5.11.2 normalises
every call set before it is scored (a tool that writes trimmed alleles had been scored above the
calls it lifted), and records what the stage after the aligner waits for, in the campaign and in the
pilot kit's report: v60 showed that trimming the disk does not shorten that stage, as 5.11.0 had
said it would. 5.11.3 counts as lifted calls only records that state a variant; 5.11.4 lets E12 run when E5 has removed the subsample's BAM they share; 5.11.5 adds what the paper's second review asked for (lift-over on normalised input, wide region re-mapping with gl1-seq's call plan, the records rtg cannot assess, the partner loci gene by gene, audits bounded by class); 5.11.6, from the third, one policy for call records outside the VCF alphabet (set aside before any tool or score, counted and listed) and what the evaluable subset leaves out, per stratum and interval; 5.11.7, also from the third, AirLift's published pipeline as one more arm, and one command after the campaign (`bash bench/v4/go.sh --final`) that runs every correction and AirLift and writes the final report for the paper; 5.11.8 groups AirLift's exact chain as a chaining tool would, so that a moved piece does not make the rest of its sequence look changed; 5.11.9 gives FastRemap's records the new reference's header by sequence name; 5.11.10, from the fifth review, checks only literal alleles against the VCF alphabet and takes the shared exclusion from the source and the baseline alone, fixes signing with a key file (a lower-case address was refused), and adds an exact gas price to the genome deployment tool and a chr21 pilot for GenesisL1 (`genome/pilot_chr21.sh`). 5.11.11 fixes a sort that met an earlier attempt's temporary files (two of v60's E12 arms lost records) and lets E12's chain go on after a confirmation; 5.11.12 fixes the two faults v60's records still held (lift-over calls on normalised input left out of order by their last normalisation, a replicate's evaluation in its full arm's folder), adds a verdict over every record of a campaign, and makes v61, run once from the start, the paper's campaign (`bench/v4/GO.md` M); 5.11.13 records the whole machine (board, firmware, system, CPU policy, memory modules, and every step's clocks, temperatures, free memory, swap and energy) and reports it with the verdict; 5.11.14 writes a genome to the chain in transactions that the endpoint takes (GenesisL1's refused the chr21 pilot's first with HTTP 413) and goes on when an endpoint fails for a moment; 5.11.15 has the genome browser read a chain with requests side by side instead of in turn, and no longer wait for a node that hangs; 5.11.16 starts every read that does not depend on another at once, gathers reads, puts the view's reads first and keeps what it read in the browser between visits; 5.11.17 reads a genome's edits for the window on view instead of its whole delta, and the whole delta only when a view asks for it; 5.11.18 compares the lift-over arms' calls in the order the comparison walks them (CrossMap lists sequences in name order, and v61's pilot compared none of its call sets record by record), stops the pilot on everything the verdict names, and makes v62, run once from the start, the paper's campaign (`bench/v4/GO.md` N); 5.11.19 writes the whole genome on top of the chr21 pilot, to its contracts with its key (`genome/whole_genome.sh`: a man's chrX carried once, the plan entry by entry, transactions in flight). None of the nineteen changes the engine; it is 5.11.0's.

**New in 5.10: less CPU, the same bytes, and one command for a new machine.** A faster inflate
(two-level tables and a fast loop: 1.3-1.5 times the previous decoder, held to it stream for stream
and refusal for refusal), CRC-32 by carry-less multiplication (15.6 GB/s), read names hashed four at a
time with AVX2, classify running ahead while the aligner loads its index, and an arm's streamed calls
in fewer, larger batches: classify 13% and merge 21-24% less CPU on the stand-in, with every decision
and every output byte as 5.9.1's. `bench/v4/fresh_start.sh` takes a fresh Ubuntu machine to the
paper's campaign running: system packages, tools built from source, every download with its SHA-256
lock, the reads, the updates, the setup and the campaign (`bench/v4/GO.md` J).

**New in 5.9: the paper's campaign, where a difference counts when it comes back.** A fresh campaign
(v59) runs every arm with one engine build. When a gl1-seq arm is not exact, full recomputation runs
again on the same machine, and the arm runs again too if the two full runs agree. A difference counts
as gl1-seq's only when every run repeats it; one that does not means the machine or the aligner did not
reproduce a run. `gl1seq diff-reads` names the reads whose records differ between two BAM files in any
order, and the report shows which check failed and where. Full recomputation's replicate is compared
with its first run. classify refuses adjacent pairs that share a name (minimap2 would map them as one
fragment). With AVX2, the sketch takes 39% fewer instructions and gives the same candidates. 5.9.1
fixes the assembly of an arm's streamed calls on a whole genome, which opened more batch files at
once than the usual limit of 1,024.

**New in 5.8: genes and proteins across genomes, and a local copy of the chain.** Any gene compared
across every public genome on chain, from a laptop: each variant described in HGVS (`c.`, `p.`, `g.`)
with its Sequence Ontology consequence and impact as Ensembl VEP gives them, its frequency and every
genome's genotype; each haplotype's protein from all its edits together (edits acting in cis
flagged); the distinct proteins with their carriers, compared with UniProt and aligned from the edits;
TSV, VCF with VEP-style CSQ, FASTA and Clustal. Only the gene's region is read (an interpolation search
over each delta's pages), in Python (`genome/compare.py`, and `gsq_gene_compare` for agents) and in the
genome browser, which matches Python case for case. `genome/mirror.py` keeps a verified copy of the
chain's genome data on disk, every object checked, updated incrementally.

**New in 5.7: engine 5.5, the calls during the merge, and a campaign that follows its machine.** The
merge now announces each sequence whose records are all written, with the BAM and an index of those
sequences, and the campaign calls that sequence's tiles while the merge writes the later ones: the
same BAM, call plan and VCF, with the calls no longer waiting for the merge's end (the merge's serial
loop leaves most threads idle). The campaign's threads, sort budgets and thread-scaling points are
resolved on the machine it runs on, so one configuration runs on a 20-thread mini PC with 32 GB and
on a 32-thread desktop with 48 GB; a work folder keeps to the machine it started on.

**New in 5.6: engine 5.4, the same decisions faster.** Measured on the 5.0 campaign's FixItFelix
arm, the arm is CPU-bound: minimap2 on the re-mapped pairs is 62% of its CPU and classify 25%, the
merge and the calls run after them. 5.4 sketches reads without a deque (block minima, no branch on
the data: the same candidates in the same order, checked against minimap2's own `sketch.c`) and
hashes read names without allocating; classify gives 5.3's decision for every pair in 24-30% less
time on the stand-in. The campaign's sort budget now follows the machine's memory, and
`bench/v4/GO.md` G runs the whole campaign from scratch on a 32-thread, 48-GB machine with NVMe disks.

**New in 5.5: engine 5.3, chaining and chain_post replayed (`align/minimap2-sr/8`, opt-in).** For
every pair the local rule would re-map for `local_cluster` or `local_duplicate`, 5.3 can compute, in both
runs, what minimap2 does from the anchors to the end of `chain_post`: a port of minimap2 2.28's
chaining (the DP, backtracking, its radix sort with the order it leaves equal keys in, the re-chaining
test) and of `mm_gen_regs`, `mm_set_parent` and `mm_select_sub_multi`; a pair is reused when the regions
that go on to alignment are the same in both runs, with the same scores and anchors, and none of their
anchors can read a change. Checked against minimap2's own regions pair by pair (100,000 stand-in pairs
on the old index, 45,000 pairs of a repeat-rich synthetic reference on the old, new and derived lists:
all equal). On the chr21 stand-in it cuts re-mapping under the substitutions from
7.71% to 1.24% and under the masks from 4.21% to 3.35%, every run still equal to full recomputation
record for record; but the replay redoes the chaining, which is most of minimap2's time on such
repeat-rich pairs, so there it costs about as much CPU as the re-mapping it saves (1.71 against 1.34 ms
per pair). `zone_rule: local` therefore stays `/7`; `local8` is `/8`, and `bench/v4/dryrun_rule.py
--time-minimap2` measures on a campaign's own data whether it saves time (engine/DESIGN.md §2.10).

**New in 5.4: engine 5.2, minimap2's seed merge replayed (`align/minimap2-sr/7`).** 5.1 decided
whether minimap2's heap orders tied anchors as before from a proxy (where the report's last tie lies
against the first difference between a minimizer's old and new occurrence lists) and re-mapped every
pair the proxy could not clear: 0.476% of the pairs of the FixItFelix update on NA12878, nearly all
of which get their old records back. 5.2 defers those pairs and, after reading all pairs, computes
what the proxy stands for: it reads the old minimap2 index once more (the one the prep read, checked
by its SHA-256), derives the new index's occurrence lists through the zone map, and replays minimap2
2.28's seed path (minimizers, seed filters, the heap merge) for both runs; a pair is reused when both
runs give the same anchors in the same order, apart from anchors that can never chain. The port is
checked against minimap2's own anchors, pass by pass (`engine/tests/replay_check.py` with a test patch
that prints them: 100,000 stand-in pairs and 40,000 pairs of a repeat-rich synthetic reference, old,
new and derived lists, every pass equal). On the chr21 stand-in every run under every update and
report kind still equals full recomputation record for record; there the deferred pairs are few, since
the stand-in's ties sit where condition 3 fails as well (masks 4.30% → 4.21% re-mapped). The re-mapped
deferred pairs are written last, and `gl1seq merge` now orders records at one position by ordinal
itself (§2.9).

**New in 5.3: engine 5.1, reuse decided on anchors (`align/minimap2-sr/6`).** 5.0's rule asked where
a minimizer's occurrences lie near a change; 5.1 asks the same of the anchors minimap2 can make, with
each anchor's own alignment reach read from minimap2's `mm_align1` (at most 279 bases for 150-base
reads, where 5.0 counted 928), its strand, and the pair's own chaining distance (500 bases for two
150-base reads, where 5.0 used 800). minimap2 2.28-gsq-ht5 adds to the original mapping's report where
each chaining pass's last tie lay (two mates' anchors at one position), so that a pair whose minimizer
lists change can still be reused when minimap2's heap orders its ties as before; a group of tied
anchors alone in its window is left out, since it can never chain. The footprint case is tightened:
5.0's argument for it read that a chain can only lose score when anchors are removed, which minimap2's
skip heuristic does not guarantee (`engine/DESIGN.md` §2.8 states the gap and the fix). On the chr21
stand-in every run under every update and report kind equals full recomputation record for record,
re-mapping about what 5.0 re-maps: 4.30% of pairs under the FixItFelix chr21 masks, where 73% of the
re-mapped pairs change their records (no exact rule can reuse those; on the whole genome, the 5.0
campaign's FixItFelix run changed only 0.086% of pairs of the 1.64% it re-mapped, the room 5.1's rules
have there), and 7.7% instead of 7.0% under
scattered substitutions, the price of the tightened footprint case. An independent review before
release found that the first build translated pairs whose mates lay on either side of an indel that
no alignment window reached, keeping records minimap2 changes; such pairs are now re-mapped
(`local_seam`; §2.8 states the case, `engine/tests/mate_gap.py` tests it). `bench/v4/dryrun_rule.py` measures
both rules on a campaign's own reads before any arm runs and prints what the earlier run's re-mapped
pairs became, and `campaign.py reports` adds the ht5 report to an existing original analysis
(`bench/v4/GO.md` D).

**New in 4.2: many tiles per bcftools run.** Calling one tile per bcftools process cost more in
process starts than in calling on a whole genome (NA12878, 4.1: 0.56 h of the full arm's 0.96 h).
4.2 calls many tiles per run (`call/bcftools-mpileup/5`, `engine/DESIGN.md` §3.1) with bcftools
1.21-gsq-b1 (`bench/bcftools_gsq`), which starts each region of a run from a new process's state:
stock bcftools carries two indel annotations and the generator that samples deep columns from one
region to the next. Each tile still gets exactly the records it gets alone, and every campaign checks
that against tiles called alone; tiles are 5 kb, so an update re-calls less of the genome. The
merge also tallies, per reason a pair was re-mapped, how many re-mapped pairs actually changed.

**New in 4.1: reuse from the aligner's own report.** The original analysis maps with minimap2
2.28-gsq-ht4, which records per read pair where the chains that went on to alignment lay. A pair
whose minimizers an update only removed from the index is then reused when that record shows the
removed anchors could not have mattered (`align/minimap2-sr/4`, `engine/DESIGN.md` §2.5): on the chr21
masks stand-in 4.3% of pairs are re-mapped instead of 23.9% (3.2% change). Calling tiles are 25 kb,
so scattered changes re-call a quarter of the genome instead of most of it. In the stand-in campaign
(every stage) and seven kinds of adversarial update, every gl1-seq arm equals full recomputation
record for record, and no audited pair differs.

**New in 4.0: the engine.** `engine/` is a Rust program (`gl1seq`, standard library only) that runs
certified reuse of alignments and calls at whole-genome speed, with Python still verifying every
certificate once per update and exporting a plan bound to it by SHA-256 (`gsq engine-export`). It
restates the two declared semantics on what the programs actually read — minimap2's stored
minimizers instead of every 21-mer (`align/minimap2-sr/3`), and bcftools calls per content-defined
tile, reused when nothing bcftools reads changed nearby (`call/bcftools-mpileup/4`) — streams the
pairs to re-map straight into minimap2, merges kept and re-mapped records in samtools' exact order,
and audits both alignments and calls in every run. `bench/v4/` is the campaign that measures it
against full recomputation, LevioSAM2, CrossMap and FixItFelix-style region re-mapping on one
machine under one resource rule, comparing every output record by record (`engine/DESIGN.md`,
`bench/v4/README.md`, `bench/v4/GO.md`).

**New in 3.3: certified reuse.** THEORY §14 describes a result by its semantics — the intervals it
reads (its footprint) and everything else it depends on (its structure), both computed by the
checker from the records — and proves reuse sound under a verified certificate for semantics
determined by their footprint (Theorem 18) and for k-mer-count semantics such as 32-mer uniqueness,
whose dependencies span the genome; the count changes that refused results need come from the
seams, without recounting (Theorem 19). `gsq reuse` and the MCP tool `gsq_reuse` apply it to CDSs,
proteins, promoter composition, uniqueness and variant consequences (SPEC §15). For programs
gl1-seq does not define, a *declared* semantics states what the program reads: minimap2's
short-read preset keeps a read pair's alignment when none of its 21-mers is touched or near a seam,
and bcftools keeps a call far from every changed alignment; `gsq reuse-reads`, `reuse-merge` and
`reuse-regions` chain them along a pipeline. B19 checks 196,540 reuse decisions against
recomputation — false-duplication corrections of chr21, GRCh37 with Ensembl 75 to GRCh38 with
Ensembl 111 on chr22 in four conditions (nothing, the reference, the annotation, or both changed),
40 structural variants — and none of the 189,158 reused results differs. B20 corrects GRCh38 chr21
three ways (original, five false duplications masked from a BED file, the same correction as a
certificate): the certified arm reproduces the masked one exactly, recall of GIAB variants where
the false copies hid them rises from 11% to 96%, 71.8% of read pairs are reused without
re-mapping, and rerunning the caller on 27.5% of the chromosome (replacing the calls in 14.8%)
reproduces full calling in every field, in 279 s against 469 s end to end, sorting and indexing
included (three runs each, every check on).
B21 is a pilot atlas of reference and annotation change across GRCh37, GRCh38 and CHM13; B22
compares certificates with model estimates of the replay witness of other canonical
content-defined trees (prolly-style windows, positional grouping) over the same leaves, and
measures their tails by sequence context. Also new: chain files bound to their certificate (`--chain`
writes the chain, the certificate and a sidecar of ids and digests; `--check-chain` checks them),
building a new reference from the old one and a certificate (`gsq verify CERT --apply OLD.fa
--output-fasta NEW.fa`), GA4GH seqcol 1.0.0 digests, and certification of many-piece certificates
about 70 times faster (134,865 pieces: 754 s → 11 s).

**New in 3.3a6: the first whole-genome run, and two more bcftools dependencies.** On the home
machine's smoke run (the whole GRCh38 reference, NA12878's first 2 M pairs, every update and rule),
merged alignments equalled full re-mapping in every run, but calls differed at a few dozen records
for two updates, all at columns of 61 to 329 reads in collapsed repeats. bcftools' default depth cap
skips reads by their order in the BAM, and above 255 bases its genotype likelihoods use a random 255
from one generator per run (htslib `errmod_cal`), so calls at deep columns depend on the order of
reads that start at one position and on every earlier deep column (B31). `reuse-merge` now writes the
merged file in the reads' input order, so that it sorts to full re-mapping's file record for record and
in order, and `call/bcftools-mpileup/3` calls with no depth cap and calls whole the sequences whose
changed regions hold a column of more than 255 reads (`reuse-calls --whole-sequences`). Run again with
3.3a6, the smoke stage equalled full recomputation in every field for every update and rule (5 to 8
sequences per run called whole), and NA12878's original 30x analysis took 6.9 h on the mini PC; the
30x comparisons are running.

**New in 3.3a5: the whole-genome campaign on one machine, files that define a computation bound by
content, and a dependency found in bcftools.** The seventh review found two binding gaps: two runs
of the caller with different ploidy files passed as checked, because command lines are compared
with file names removed, and `--unchecked-tools` skipped the read-group check. Files that define a
caller's computation (ploidy, sample and read-group files) are now compared by content, through the
SHA-256 the original analysis' manifest records, and read groups are never waived. `bench/home/campaign.py`
runs the whole-genome study on a 32-GB, 20-thread machine as one resumable command ([GO.md](bench/home/GO.md)):
tools built from source, inputs fetched and hashed, CRAMs converted, certificates built and verified
(FixItFelix's false duplications, major alleles with and without indels, a chr1 rearrangement, and a
successive correction whose reuse arm starts from the previous update's merged outputs), a smoke run on
the whole reference, then every update for NA12878 and a cohort, the full arm mapped and sorted in one
pipe, audits in every reuse arm, the memory of each step's whole process tree, its bytes and disk growth,
the biological readout against GIAB HG001 gene by gene, B28 and B30 at larger scale, and the report. Run
end to end on a chr21 stand-in, it found that bcftools writes INFO/MQSBZ and INFO/BQBZ on indel records
from the last SNV candidate before them, at any distance (computed for SNVs only, never reset): one
indel record per dense update differed in those two fields and nothing else. Both arms now remove them
from indel records (`call/bcftools-mpileup/2`), and every call of every update and rule of the stand-in
equals full recalling. A FASTA record's name now ends at the first ASCII whitespace byte, in gsq and the
three ports alike, as samtools, minimap2 and BWA name sequences (a tab-separated header no longer gives a
name no SAM file carries). Nothing has run on whole genomes yet: the campaign is ready for the home machine.

**New in 3.3a4: exact merges, bound executions, a certified default for moving coordinates, reuse
contracts, whole genomes within 48 GB.** The sixth review found two merges that succeeded when they
should not: a new SAM file without its second mates, and an old genotype written under another sample's
name. `reuse-merge` and `reuse-regions` now check, in the passes they make anyway, that every read has
one primary record per mate with mate fields that agree, and that the merged file does too; `reuse-calls`
requires equal sample columns (or `--rename-sample`) and equal header definitions; and every step binds the
aligner's or caller's program, version, options and read groups (`gl1seq.binding`). Certificates that move
coordinates now default to rule *stationary* (THEORY Proposition 22): a pair is moved only when none of its
k-mers lies in a piece that moved, so minimap2 sees the same anchors and gives the same output whatever
order it breaks ties in — a certified condition, not a reported one. The tie report remains an explicit
choice (`--moving-rule tie-free`): an independent review of minimap2's source found three order-consuming
steps and two edge cases the 3.3a3 report missed, now flagged by ht3 with conditions no order changes, and
B28's adversarial search (repeat-rich references, five moving certificates, 1.17 million pairs) refuted
rule unique again (349 pairs) while stationary, tie-free and their union moved 305,355, 720,494 and 859,430
pairs with none different. B27 rerun with ht3 confirms the final rules on its development and untouched data:
stationary moved 945,393 and 888,874 pairs, the union 2,250,672 and 1,490,970, none different, and the merged
calls under the union equalled full recalling in all 21 untouched tests. THEORY §14.9 states reuse of any program as a contract whose conditions are each
certified, reported by the program, assumed or audited, and B29 applies it to BWA-MEM: from its source it
names two conditions minimap2 does not need (ties keyed on a read's place in the input; insert sizes
estimated per batch), the exact comparison exposed a third (`bwa index` re-draws its pseudorandom bases
for ambiguous positions after any change), and with all three handled in B29's workflow the merged
alignments equal full re-mapping (gsq's commands accept minimap2 alone so far; gsq's model of bwa's index
equals bwa's own `.pac` base for base). The harnesses for the review's findings fail with ht2 and pass
with ht3, and with the tag removed ht3's output equals stock minimap2's (20 comparisons, 5.2 million
records, B28's references and B20's pairs). Measuring what the audits cost found a flaw in the audit
itself: it compared a pair's records in file order, so a coordinate-sorted old file looked different in
half the sampled pairs; it now compares multisets, and on B20 `--audit-bound 1e-4` with 20 call windows
finds nothing and adds 4% to the run. Planner v2 counts fixed costs and the re-mapped pairs' difficulty (B26's 22 cases: 21 right
choices, against 14). For whole genomes: names as sorted 64-bit hashes, Bloom block sets, a block-set cache
for cohorts, `--jobs` for the merge and region passes (identical output), and B30's projection for a 30x
genome of 2.8-3.7 GB and 2.1 + 1.3 h on one core; `bench/home` holds the runbook and the orchestrator, whose
dry run on chr21 reproduces full reprocessing, with lift-over arms (LevioSAM2, AirLift) that lift through a
genome-wide chain built from the verified certificates and are compared with full re-mapping read by read.

**New in 3.3a3: held-out tests, moving coordinates, an aligner that states its own condition, audits, a
planner.** The declared aligner and caller semantics were tested on updates and reads they had not seen:
B24 applies three further updates of chr21 to 1.97 million simulated pairs and to real NA12878 and
NA19401 reads, and B25 joins chr21 and chr22 into one reference (one certificate per changed sequence,
bound by id) under four updates, three of which move coordinates; reused records, and the old calls
outside the re-called regions, are moved by their piece's offset. The tests found that moving alignments
by offset, as lift-over tools do, is not exact for minimap2, which orders equal candidates by a hash of
reference positions and orders seeds at one position by the order of other loci: moving every pair the
k-mers allow left 38,552 of 2,437,917 moved pairs different, and a rule read from the final record
(THEORY Proposition 20) still left one. So minimap2 now states the condition itself: `bench/minimap2_ht`
(71 added lines) writes on every record a tag saying whether an order among equal candidates decided
anything, with the output otherwise byte-identical, and `gsq reuse-reads --tie-tags` moves a pair only
when its report is clear (Proposition 21). On B25's data that rule moved 2,167,881 pairs with none
different; frozen and run on data made after it (B27: a chr20 segment with chr21 and chr22, three new
updates, four further 1000 Genomes individuals, fresh simulated pairs and the nf-core test pairs), under
the two updates that move coordinates, moving every pair the k-mer test allowed left 20,084 of 1,545,987
different, every one of which had reported a tie; the tie-free rule moved 1,369,772 with none different,
and unique placement, exact here too, moved 1,089,920. In all 21 tests the merged calls under the
tie-free rule equalled full recalling in every field. `--audit-bound P` re-maps the smallest keyed
sample that bounds a run's rate of wrong reuse below P, and `reuse-regions --audit-windows N` tests the
caller the same way. `--plan auto` decides before classifying whether reuse will pay (B26: its choices,
decisions included (0.01–65 s each), took 1,769 s in all, against 1,259 s for the faster path every
time, 2,061 s for always reusing and 1,404 s for always re-mapping; it chose re-mapping in 12 of the 20
cases where reuse loses, but reuse in 8 where re-mapping was faster, because it counts pairs rather than
the time each takes and leaves out fixed costs). Every later step enforces the manifest and the reuse
record; `bench/reproduce.py` fetches and checks every input and fails unless every recorded field is
reproduced.

**From 3.2.** The compact binary form halves certificates of edits and cuts GRCh38 chr22 as a
certified piece table over GRCh37 chr22 from 6.41 MB to 2.03 MB (GRCh38's own objects: 9.83 MB).
B17 compares certificates with *authenticated execution* (Miller et al. 2014), the general way to
prove any update of any authenticated structure, on conventional canonical trees: binary trees
over fixed chunks give smaller proofs for substitutions (2.3 kB against 5.7 kB) but 1-11 MB for
any indel, slice or move; content-defined leaves under an index-balanced tree match the AMST on
most point edits but cost up to hundreds of kB when the number of leaves changes, 59-63 kB for a
5-Mb slice and 161-305 kB for a 1-Mb move (on a revision whose seams are dense they match it: 2.0 MB
each for GRCh37 → GRCh38 chr22);
a lower bound for hash-based proofs (THEORY Prop 17) says why, and the AMST's certificates stay at
5-16 kB for every point edit, slice and move measured. B18 adds biology with independent curation and criteria stated
in advance: the certified correction of the GRCh38 false duplication that hides the U2AF1 S34F and
Q157 hotspots of myeloid neoplasms (Miller et al. 2022) makes simulated mutant reads map uniquely (450 of 450,
from 0) and proves that nothing else changed; certified derivations of 2,329 chr22 transcripts
reproduce the Swiss-Prot protein for 92.6% of genes through certified steps alone (disagreements
classified; selenoproteins, whose UGA read-through is outside the certified translation, reported
apart); and the GRCh37 to GRCh38 certificate proves 2,239 of 2,329 transcripts unchanged and shows
which coding sequence changed, with the GRCh37-derived protein equal to Swiss-Prot where only the
old assembly agrees. Also: certified UCSC chain files (a verified certificate's map, for liftOver
and CrossMap) and GA4GH sequence-collection digests.

What it does not claim: a new Merkle-tree paradigm or the first verifiable transformations
(content-defined Merkle trees, minimum chunk lengths at least the window, authenticated execution
of updates and split/concatenate over locally consistent parsings are prior work; THEORY's
introduction states what is claimed instead), incremental re-mapping between reference versions
(AirLift and LevioSAM2 select the reads to re-map; what gl1-seq adds is that the selection follows
from a verified certificate under stated conditions, so that the merged output equals full
recomputation, and that every step checks the files it is given), that agreeing exactly with full
recomputation is biological accuracy (it is reproducibility: lifting alignments from a better
reference can call variants more accurately than mapping directly, as LevioSAM2's evaluation
shows; B20 measures accuracy against GIAB truth separately), the smallest proofs for substitutions
(binary trees over fixed chunks are 2.5 times smaller, B17), proofs for aligner and caller reuse
(they rest on declared properties of those programs — determinism, windows, independence of reads —
tested record for record in B20, B24, B25, B27-B29 and auditable on each run's own data; under
certificates that move coordinates the default rule needs nothing more, THEORY Proposition 22, while
the tie report of rule tie-free is the patched aligner's statement about its own run, not a
cryptographic proof that it ran, and exists only for alignments made with it: old alignments from a
stock aligner cannot acquire it afterwards), whole-genome validation (the real read sets are regional
subsets of 3,300-9,600 pairs; the millions of decisions come from simulated pairs, the same read
sets reused across updates; `bench/home` is ready to run whole genomes but has not been run), complete reuse (an
unchanged result can be refused, and is then recomputed: 4,077 of 196,540 decisions in B19),
locality of every repository operation (a diff loads both versions' skeletons, and an edit that
carries a soft-mask layer reads the leaf list, B5 and B13r), a better genome compressor (AGC
stores chr21 with 16 haplotypes in 11.4 MB against gl1-seq's 137.7 MB and builds it 7.5 times
faster, `bench/agc_compare.py`; what gl1-seq adds is authentication), biological correctness (certificates
prove sequence integrity: a translation receipt proves the transformation, not the frame; a
coordinate map proves that images hold the same bases, not homology, and not that an interval
without one is gone), correctness of an *optimistic* receipt without watchers (THEORY §9.4), or
verification work bounded by a certificate's size alone (in long runs of one repeated base a small
certificate can stand for much work, so verifiers take a step budget; THEORY Prop 8.1).

```
                     ┌──────────────────────── agents (MCP, JSON CLI) ───────────────────────┐
                     │ gsq_get + proofs · gsq_edit · gsq_merge · gsq_derive · gsq_certify ... │
                     └───────────────────────────────────────────────────────────────────────┘
  history     commits (provenance metadata) · compare-and-swap branches · merge · verifiable histories
  relations   splice engine (piece tables) · splice certificates · certified receipts
  layers      record trees: assemblies, maps, sets, soft masks, deltas · views · receipts
  core        normalize → content-defined leaves (N2R/N4/P5/B8) → content-defined nodes → id
  chain       GsqCodec · GsqStore (verify on write) · GsqSplice (certified receipts) · GsqHistory
              · GsqOps/GsqDerive (fraud proofs) · GsqAlias + Sha512 (GA4GH refget on chain)
```

## Results at a glance

The development benchmarks of `bench/`, on chromosomes 21 and 22. The paper's campaign, v62 on
whole genomes, with every record and the scripts that recompute its numbers, is in
[gl1-seq-paper](https://github.com/bioinformatics-company/gl1-seq-paper).

Real data (human chr21/chr22 in GRCh37, GRCh38 and T2T-CHM13, Ensembl, RefSeq and GENCODE
annotations, the GIAB HG002 and CMRG benchmarks, the human reference proteome, chr21 haplotypes
drawn from gnomAD allele frequencies, 6,398 phased haplotypes of the 1000 Genomes panel); full
tables in [bench/RESULTS.md](bench/RESULTS.md).

| | gl1-seq v3 | for comparison |
|---|---|---|
| Certified reuse against full recomputation (B19): chr21 false-duplication corrections, GRCh37 + Ensembl 75 → GRCh38 + Ensembl 111 on chr22 in four conditions, 40 structural variants; proteins, promoters, 32-mer uniqueness, variant consequences | **196,540 decisions, 189,158 results reused, none differing from recomputation**; 7,382 refused and recomputed, 4,077 of them unchanged (the price of a conservative rule); uniqueness after the U2AF1 correction checked in 0.4 s, refused results recomputed from the certificate's count changes in 0.01 s; across the chr22 assembly revision deciding uniqueness costs more than recounting (18.7 s with the certificate's own cost) | recounting chr21's 32-mers: 8.8 s (chr22: 15.3 s) |
| A certified correction of GRCh38 chr21, from reads to calls (B20): five false duplications masked; 1.97 million simulated HG002 read pairs; minimap2, bcftools | outputs identical to masking from a BED file; GIAB recall where the false copies hid variants 11% → 96% (CMRG 7% → 98%), precision unchanged; **71.8% of read pairs reused without re-mapping** (0 of 1,411,639 differ from full re-mapping), and the caller rerun on 27.5% of the chromosome (calls replaced in 14.8%) merges into exactly the full calls, every field: **279 s** end to end with the command-line tools, sorting and indexing included, every check on (median of three runs; no command above 895 MB) | full re-mapping, sorting, indexing and calling: 469 s (880 MB) |
| Against alignment lift-over on the same reads (B23): LevioSAM2's selection rules (lift, commit thresholds, collate, reconcile; implemented from its source) and CrossMap 0.7.4 (run) | certified reuse: 28.2% of pairs re-mapped, **0** differ from full re-mapping | LevioSAM2's rules, as its paired-end workflow reconciles them: re-map only unliftable pairs 0.8% → 23,275 pairs differ; MAPQ ≥ 10 6.3% → 8,359; BWA-MEM preset (MAPQ ≥ 30, AS ≥ 100, NM ≤ 5) 7.9% → 2,818; MAPQ 60 10.9% → 89 (differences: mapping quality, lost supplementary alignments, and 31 placements with lift only) · CrossMap, no re-mapping: 38,334 (15,093 placements, 23,241 mapping qualities; its proper-pair flag and template lengths not counted) |
| Held-out pipeline tests (B24, B25): three updates of chr21 that keep coordinates; chr21 + chr22 as one reference under four updates, three of which move coordinates; simulated pairs and real NA12878 and NA19401 pairs | **B24: 2,905,483 reused pairs, none differing**; merged calls equal full recalling in all nine tests, every field · B25: 2,970,774 reused, 1,064,814 moved into new coordinates, calls equal in all 12 tests; one moved pair differed under rule unique (seeds at one position, ordered by other loci) | moving every pair the k-mers allow, as a lift-over by offset: 38,552 of 2,437,917 moved pairs differ |
| minimap2 states its own condition (B27): `bench/minimap2_ht` tags every record with the ties whose order decided something; rule tie-free on B25's data and, frozen, on untouched data (chr20 segment + chr21 + chr22, three new updates, four further 1000 Genomes individuals, fresh simulated pairs, nf-core test pairs) | output byte-identical without the tag (20 comparisons); development data: 2,167,881 pairs moved, **0** differ; untouched: Under the two updates that move coordinates, moving every pair the k-mer test allowed left 20,084 of 1,545,987 different, every one of which had reported a tie; the tie-free rule moved 1,369,772 with none different, and unique placement, exact here too, moved 1,089,920. In all 21 tests the merged calls under the tie-free rule equalled full recalling in every field. | unique placement, read from the record: 1 of 2,084,817 differs on the development data |
| The final moving rules on B27's data, rerun with the ht3 build: development (B25's three moving updates, three read sets) and untouched (two moving updates, seven read sets) | stationary: 945,393 and 888,874 pairs moved, **0** differ; tie-free with ht3: 2,079,851 and 1,344,870, **0**; their union: 2,250,672 and 1,490,970, **0**; merged calls under the union equal full recalling in all 21 untouched tests; ht3 without its tag = stock minimap2 (20 comparisons) | moving every allowed pair: 38,552 of 2,437,917 and 20,084 of 1,545,969 differ |
| Moving rules against an adversarial search (B28): three repeat-rich synthetic references, five certificates that move coordinates each, two libraries (one with overlapping mates) | rule stationary (the 3.3a4 default; THEORY Proposition 22): 305,355 pairs moved, **0** differ; tie-free with the ht3 report: 720,494, **0**; their union (`--moving-rule tie-free`): 859,430, **0** | moving every allowed pair: 76,761 of 1,172,612 differ · unique placement: 349 of 782,729 |
| A second aligner (B29): BWA-MEM 0.7.19, B20's certified update, 100,000 pairs | ties keyed on the read name (`bench/bwa_nk`), insert size fixed (`-I`), reads near bwa's re-drawn ambiguous bases blocked: merged alignments equal full re-mapping (**0** of 59,962 reused and 0 of 40,038 re-mapped pairs differ) | stock bwa: 483 of 9,985 pairs re-mapped alone differ with no change of reference at all (its ties follow a read's ordinal in the input) · k-mer rule on the certified sequences alone: 11-13 reused pairs differ (bwa's index re-draws ambiguous bases) |
| Whole-genome scale (B30): reuse-merge and reuse-regions on synthetic SAM files of 0.125-1 million pairs, every check on | peak memory 0.15-0.5 GB, growing by 2-76 MB per doubling of the pairs; projected for a 30x genome (310 million pairs), with a model of the 8-24 bytes per pair each step keeps (not an extrapolation of the peaks): 2.8-3.7 GB and 2.1 h + 1.3 h on one core; `--jobs` shares the passes (1.34 and 1.76 times faster with two workers on two CPUs; identical output) | — |
| Reuse or recompute (B26): `gsq reuse-reads --plan auto` run as a command on every case of B20, B24 and B25, every command timed | its choices, decisions included (0.01–65 s each), took 1,769 s in all, against 1,259 s for the faster path every time, 2,061 s for always reusing and 1,404 s for always re-mapping; it chose re-mapping in 12 of the 20 cases where reuse loses, but reuse in 8 where re-mapping was faster, because it counts pairs rather than the time each takes and leaves out fixed costs. Reuse was faster than re-mapping every pair in 2 of the 22 cases: the five-mask correction and the U2AF1 correction with the simulated pairs, updates confined to a few loci, where it re-mapped 28% and 22% of the pairs (146 and 128 s against 210 and 208 s). | always reuse or always re-map · planner v2 (3.3a4) on the same 22 measured cases, parameters fitted leaving each case out: 21 right choices (v1: 14), 1,474 s in all |
| Reference and annotation change across GRCh37, GRCh38 and CHM13 (B21, a pilot) | certified maps: 86% (chr21) and 91% (chr22) of GRCh38's non-N bases copied from GRCh37, 79% of CHM13 chr21 from GRCh38 (134,865 pieces; 12.2-MB certificate decoded and verified in 11.4 s); changes are enriched in duplicated sequence (GRCh38 chr21: 13% of the sequence outside gaps, 82% of the changes); chr22 protein differences between (GRCh37, Ensembl 75) and (GRCh38, Ensembl 111): 115 transcripts annotation-driven, 18 reference-driven, 1 both | CrossMap with the Ensembl chain files lifts 29 CDS intervals whose bases differ without saying so; a strict certified lift refuses them |
| Certificates against the replay certificates of the canonical content-defined family, chr21 (B22, B22x) | AMST certificate within 6% of the AMST's own replay estimate for point edits and slices (11% larger for a 1-Mb move), and at most 1.19 times the smallest estimate of any content-defined grouping; medians 4.6-6.1 kB in every sequence context, 99th percentiles up to 20.8-23.9 kB for indels in repeats (maximum 28.2 kB) | prolly-style windows: 0.87-1.18 times the AMST estimate for point edits and 0.95-1.09 times for slices and moves with w = 2 or 4 (windows that never cross a group start), 1.04-1.24 times with w = 8 · index-grouped content-defined leaves: 8-23% smaller for point edits, 6.1 times for a 5-Mb slice, 11.7 times for a 1-Mb move · executable replay (B22x, prolly-style w = 2 and 4, verified): the compact certificate is 1.5–2.3 times smaller for point edits, 1.1–1.5 times for slices and moves, 3–5% larger for dense updates; w = 8 and index grouping estimated from a model |
| chr21 and 16 haplotypes as one collection (agc_compare.py) | 137.7 MB of objects, built in 108 s; 200 random 10-kb ranges in 0.045 s, each with a 7.8-kB proof verified in 0.9 ms | AGC 3.2.5: 11.4 MB, built in 14.4 s; the 200 ranges in 0.064 s in one call (2.06 s in 200 calls); no proofs |
| chr21 storage, with random access, proofs and a canonical id | **1.85 bits/base** | .2bit 2.07 · gzip 2.11 · GL1ENCv2 3.77 · xz 1.69 (no random access) |
| chr22 storage (this copy has no soft mask) | **1.55 bits/base** | .2bit 2.00 · gzip 1.64 · xz 1.37 |
| Human proteome | **5.07 bits/residue**; 8.4 MB with a name→id collection | SIXBIT 6.0 · GL1 SeqNFT 29.4 MB |
| One more chr21 haplotype (46k real-frequency variants) | **0.67 MB** delta with random access, verifiable on chain (0.29 MB compressed for transport) | VCF.gz 0.24 MB (with tabix: random access to variant records, not to bases) · zstd -19 --long increment 0.11-0.22 MB, one byte per base (no random access, no ids) · fresh 2-bit copy 11.7 MB |
| Non-N bases of a chr21 haplotype in pieces identical to a reference piece (one per-base N mask for every chunking) | **18.5%** as content-defined leaves (29.9% of all bases) | fixed chunks 1 kb-1 Mb: 5.5-6.4% (17-20%): they lose the reference's frame at the first indel |
| 6,398 real phased haplotypes of a 200-kb region (1000 Genomes) | 19.7 MB of new leaves and nodes; 14.1% of a haplotype's bases in leaves shared with the reference | 1-kb chunks framed at the region's start, same leaf codec: 1.6 MB of chunks + 13.1 MB for a content-defined index (32.4 MB as flat manifests), 39.9% shared · deltas 23.4 MB · the panel's BCF 1.9 MB · zstd --long, first 1,000 haplotypes: 60 kB beyond the reference |
| Edit of chr21 (SNVs and indels, uniform positions) | 1.06 leaves rewritten (SNVs outside runs of N: 1.005); 1.7 ms in memory, 8-14 ms through the repository with the soft mask carried along; up to 0.16 s inside a long run of N | full rebuild 5.7 s |
| Soft-mask layer after an indel in chr21 | 1.04 records rewritten (leaf-aligned layer, 263 kB), found through the leaf index | absolute u32 pairs: 29,000 records (604 kB) · gap-encoded: 1 record (375 kB; 397 kB with subtree spans for logarithmic lookup) |
| Diff of chr21 after 60 edits | 0.12 s, exact, normalized (a whole haplotype, 46k variants: ~23 s) | — |
| Proof of a 1-kb range | 4.5 kB median (5.0 kB mean) of objects, 5.1 kB binary; verified in 0.2-0.3 ms | binary Merkle tree over fixed 4-kb chunks 2.3 kB (B17) · GL1 1-Mb chunk 500 kB |
| On chain: verify-on-write upload | 293 gas/base; register 71k gas | — |
| On chain: a 2-Mb personal sequence as reference + delta | 37.1M gas (delta 36.7M, claim 0.36M), 15.8 times less than uploading it; a dispute takes at most D(n)+1 reveals and one pointer (here 8 transactions: 0.53M gas for the claimant, 1.0M for the challenger), and no move costs more than ~6M gas whatever the delta | 557M gas to upload the leaves it does not share with the reference (586M in full) |
| GA4GH refget id computed on chain | `SQ.` digests equal the reference implementation | — |
| The ids `gsq add` computes for chr21, in four languages | identical; Go 0.85 s, C++ 0.87 s, JavaScript 2.5 s (in Chromium), Python 5.9 s | — |
| Certificate that a sequence is an edit of chr21 (SNV / 20-bp indel / 1-kb insertion) | **4.8 / 5.3 / 5.1 kB** compact binary (9.0 / 10.1 / 10.4 kB in the plain v3.1 form), verified in 1.1-1.3 ms, no challenger | the same as JSON: 18-21 kB · uploading the edited chromosome: 11.7 MB of 2-bit data |
| Certificate for a 5-Mb slice of chr21 / chr21 + chr22 / a 1-Mb translocation | **7.3 / 17.1 / 16.1 kB** compact (10.9 / 27.3 / 27.9 kB plain) | — |
| Certified receipt on chain (`GsqSplice`, one call, final at once): SNV / 20-bp deletion / 1-kb insertion / 5-Mb slice of chr21 | **326k / 406k / 421k / 306k gas** to certify; in all, with the output's new objects, registration and the delta: **2.42M / 4.70M / 3.36M** for the edits (the reference being stored; uploading chr21 itself costs 11.74B); each further seam about +0.11M | direct attestation of every leaf: about 36B gas (estimate; already 1.54B for a 2-Mb output) · optimistic claim + finalize: about 0.4M gas, final only after the challenge window |
| Matched chunk rules on chr21 (same leaf codec, matched chunk sizes): checking a leaf without its neighbours | **0** wrong verdicts for the AMST; storage within 0.12% of POS-style trees | rules whose window is longer than their minimum (prolly-style, 64 symbols, no minimum) need the predecessor's last symbols: 4.1% of leaves change status after another predecessor and a leaf-only check accepts 36 of 8,000 near misses, so a context-free check does not suit them (Noms and ForkBase never check chunks alone; this is not a flaw of theirs); without a maximum, chr21's 5-Mb run of N is one 1.25-MB leaf and storage grows 14.8% (chr22: 34%) |
| Point edit with the splice engine, 1 Mb → 1 Gb of sequence | **1.1 → 3.1 ms**, 6 → 14 objects read | list-copying editor of v3.0: 0.9 → 79.6 ms |
| Repository edit (SQLite, soft mask), 1 Mb → 1 Gb (B13r; cold = nothing cached by the process, the operating system's file cache left as it is; warm = the old item lists in memory) | **2.7 → 5.1 ms** cold (a splice from the store, nothing else); 1.0 → 12 ms warm; carrying a soft-mask layer along: 2.7 → 346 ms cold (it needs the leaf list), 1.1 → 28 ms warm | v3.1 repository path: 1.4 → 411 ms cold, 0.9 → 73 ms warm (masked view: 1.3 → 407 ms cold, 1.0 → 72 ms warm); at 1 Mb v3.1 is as fast or faster |
| Against authenticated execution (Miller et al. 2014) on chr21, median proof with the same statement (B17): SNV / 1-bp indel / 5-Mb slice / 1-Mb move | AMST compact certificate **5.7 / 5.5-6.1 / 9.2 / 14.1 kB**; the AMST's own engine replayed: 10.7 kB for an SNV | fixed 4-kb chunks, binary tree: 2.3 kB / 5.6-6.8 MB / 1.4 MB / 4.1 MB · content-defined leaves, binary tree by index: 2.8 / 2.7-3.4 / 63 / 305 kB, and up to 371 kB (185 kB with 32-way nodes) when an edit changes the number of leaves (0.5-1% of point edits) |
| Documented reference error: GRCh38 chr21's false copy of the CBS-U2AF1-CRYAA locus (B18) | masked as a certified edit (20.6-kB certificate; every base outside proven unchanged): unique 150-mers of the true locus 16.8% → 99.9% (coding bases of U2AF1 30.7% → 100%); simulated reads with U2AF1 S34F, Q157P or Q157R placed uniquely 0 → 450 of 450 | the published correction (Miller et al. 2022) |
| Certified protein derivations vs Swiss-Prot (B18) | chr22 (Ensembl 111): 2,329 transcripts; a third party verifies all from the chromosome id in 5.7 s, including that each derivation's steps chain to the protein compared; **92.6%** of 420 genes reproduce the Swiss-Prot sequence through certified steps alone, 3 selenoproteins once UGA is read as selenocysteine (outside the certified translation); 9 differ by residues one base change explains, 10 by length, 7 have incomplete CDS, 2 diverge · chr21 subset: 28 of 29 genes | — |
| What GRCh37 → GRCh38 changed in chr22's coding sequence (B18) | 2,239 of 2,329 transcripts proven unchanged (every CDS interval a proven, collinear copy); 90 to re-examine, in 31 genes (79 with new bases; 11 where overlapping copies stand for an insertion); for AP1B1, APOL2 and SPECC1L the protein derived from GRCh37 through the certificate equals Swiss-Prot while GRCh38's differs | — |
| Leaves re-cut by an edit, random-anchor model, exact (DNA) | **1.0054** (SNV), 1.032 (1-bp indel), 1.039 (20-bp insertion); a Monte Carlo simulation of the model and the engine on random DNA agree within about two standard errors | — |
| Five genomes, by repeat class (human chr21 and chr1, mouse chr19, kiwifruit, *B. fragilis*) | outside anchor-free stretches, 1.000-1.013 leaves re-cut per SNV and 1.000-1.023 per indel, in unique sequence, interspersed and tandem repeats alike; inside stretches longer than Lmax (2.8-5.6% of non-N bases, model 3.06%) indels re-cut 1.8-2.2, the mechanism Theorem 7 predicts; anchor density 0.99-1.03 θ; 1.4-2.1 bits/base | runs of N: an indel re-cuts to the run's end (93-564 leaves on average) but writes 6-7 objects |
| GRCh38 chr22 against GRCh37 chr22 | 82.9% of non-N bases in leaves identical to GRCh37 leaves; GRCh38 rebuilt exactly as a certified piece table of 4,279 pieces over GRCh37: **2.03 MB** compact certificate with its 3.5 Mb of new sequence (6.41 MB plain), verified in 0.7 s; as a certified liftover, 96.3% of GRCh37's non-N bases have a proven image, and 9,564 of 10,000 random 100-bp intervals lift to one image with identical bases (the rest overlap changed sequence) | GRCh38's own objects: 9.8 MB · authenticated execution charged the same statement: 2.0-2.2 MB (content-defined leaves, index-grouped; the AMST engine's own replay 1.9 MB) and 9.6-10.1 MB (fixed chunks) · chain-file liftover: no proof that mapped bases match |
| 40 simulated structural variants on chr21 | certificate 240 kB compact (391 kB plain), verified in 0.04 s; splice 0.05 s; GENCODE CDS lifted exactly (313 one image, 17 duplicated, 20 deleted) | rebuilt tree 9.8 MB |
| Workflow at scale on chr21 (two branches, 2,955 population-frequency edits, merge with conflicts, 855 CDS segments migrated, 83 proteins re-derived; a test of the operations, not of biological accuracy) | every derivation certified; a third party verifies all 166 in 0.5 s; the branch's history verified against the original id alone in 0.6 s; 2,935 edits: 2.55-MB compact certificate, or a 29-kB delta that a recipient holding chr21 rebuilds and checks in 0.74 s | — |

## Install

```bash
python3 -m venv .venv && . .venv/bin/activate    # or any environment with Python 3.10 or later
pip install -e .                    # needs only numpy and pycryptodome (no Node.js anywhere)
pip install -e ".[chain]"           # + eth-account, to sign uploads with a local key
pip install -e ".[evm]"             # + vyper 0.4.3 and pyrevm to compile and test contracts
```

## Use it like git

```bash
gsq add GRCh38.fa -m "GRCh38 release"          # import a FASTA as a commit on main
gsq cat main:chr21 --start 30000000 --end 30000100
gsq edit main --member chr21 --at 30000050 --del 1 --ins T -m "fix base" --meta agent=curator
gsq diff main~1 main                           # per-sequence, normalized edit scripts
gsq branch agent-b main && ...                 # parallel work
gsq merge main agent-b -m "merge" --branch main # three-way, base resolution, conflicts reported
gsq prove main:chr21 30000000 30001000 -o p.bin --binary && gsq verify p.bin
gsq certify main:chr21 --at 30000050 --del 1 --ins T -o c.json   # certificate of an edit
gsq derive slice main:chr21 --start 25880000 --end 26170000 --certify   # certified receipt
gsq history main:chr21 -o h.json && gsq verify h.json   # a branch's history, checkable by anyone
gsq verify c.json --lift 31000000-31002000     # lift through a certificate: images proven to hold the same bases
gsq verify c.json --chain map.chain --names chr21,chr21   # the verified map as a UCSC chain file (+ map.chain.gsq, map.chain.json)
gsq verify map.chain.gsq --check-chain map.chain   # a received chain file is exactly the certificate's map
gsq verify c.json --apply old.fa --output-fasta new.fa   # build the new reference from the old one and the certificate
gsq reuse c.json --semantics protein/1 --old-gtf old.gtf --new-gtf new.gtf --chrom chr21   # which proteins still hold
gsq reuse-reads c.json --old old.fa --reads r_1.fq r_2.fq --remap redo --old-sam old.sam --audit 0.01
                                               # the pairs to re-map (+ a 1% audit sample) and a reuse record
gsq reuse-merge --reuse redo.reuse.json --old-sam old.sam --new-sam redo.sam -o merged.sam
                                               # reused (moved) + re-mapped alignments; audit result and bound
gsq reuse-regions --reuse redo.reuse.json --old-sam old.sam --new-sam redo.sam --regions r.bed --compute c.bed
gsq reuse-calls --reuse redo.reuse.json --old-vcf old.vcf --new-vcf c.vcf --regions r.bed -o merged.vcf
gsq derive translate main:cds --to-stop        # derived sequence + receipt anyone can recheck
gsq liftover main~1:chr21 main:chr21 31000000-31002000
gsq blame main:chr21 --start 30000000 --end 30001000   # which commit (agent, evidence) wrote each base
gsq search main:chr21 GAATTC                   # motif hits on both strands, IUPAC codes allowed
gsq alias main:chr21                           # gsq id, GA4GH refget SQ., MD5
gsq seqcol main                                # GA4GH sequence-collection digests of the assembly
gsq chain-plan main:chr21                      # transactions, bytes, gas to put it on chain
```

From Python:

```python
import gl1seq
t = gl1seq.sequence("ATGGCCATTGTAATGGGCCGC", gl1seq.DNA)
print(t.id.hex(), t.n)
proof = gl1seq.prove(t, 3, 12)                  # verify with gl1seq.verify(proof)
```

## For AI agents

`gsq mcp` serves 29 tools over the Model Context Protocol (stdio; the protocol layer is plain
Python standard library), including `gsq_certify`, `gsq_verify_certificate`, `gsq_history` and
`gsq_reuse`, which tells an agent which of its results survive a reference or annotation update.
Every result is structured JSON with content ids, and any agent can verify what another returns.
Reads name the commit they saw; writes that pass it back as `expected` commit only if the branch
has not moved, and a retried write returns the commit it already made. FASTA imports are confined
to `GSQ_ALLOW`. See [AGENTS.md](AGENTS.md).

```json
{"mcpServers": {"gsq": {"command": "python3", "args": ["-m", "gl1seq", "mcp"],
                        "env": {"GSQ_REPO": "/data/genomes/.gsq", "GSQ_ALLOW": "/data/genomes"}}}}
```

## Other languages

The format has four independent implementations, none with third-party dependencies. All four
reproduce every value of the four conformance-vector files in `tests/vectors/` (core, layers,
extra cases, and splices with certificates, receipts, binary forms, coordinate maps and
histories) and refuse every case marked as rejected; the contracts check the same leaves, pages,
ids and splice statements on chain.

| Implementation | Covers | Checks |
|---|---|---|
| Python, `gl1seq/` (reference) | everything: format, layers, repository, diff, merge, blame, CLI, MCP server, chain tools | `python3 -m unittest discover -s tests` |
| Go (1.22 or later), `ports/go` | ids, leaves, trees, range and path proofs, record trees, deltas, receipts, commits, views, aliases, merge, liftover; verifies splice certificates (compact included), certified receipts, binary forms, coordinate maps and history bundles; `gsq-id` tool (`-verify`) | `cd ports/go && go test ./...` (6,703 vector checks, 801 own checks) |
| C++17, `ports/cpp` | the same, as `libgsq.a` and the `gsq_id` tool (`verify`), compact certificates included | `cd ports/cpp && make test` (4,086 checks) |
| JavaScript (ES modules), `ports/js` | the same, in any modern browser, synchronous, no WebCrypto; also makes certificates (compact by default), certified receipts, history bundles and certified chain files | `ports/js/run_tests.sh` (headless Chromium; 9,301 checks) |

The ports apply and verify deltas but do not compute diffs, and they hold no repository; Go and
C++ verify certificates without making them. Their tools give a FASTA file the same ids as
`gsq add`, byte for byte: for GRCh38 chr21 (46.7 Mb, soft mask included) Go takes 0.85 s, C++
0.87 s, JavaScript in Chromium 2.5 s and the Python reference 5.9 s (B8). Each is also checked
differentially against the reference (Go: 1,169 + 1,485 cross-checks, 3,100 fuzz cases and 292,698
compact decodings with the same outcomes and messages; C++: 10,151
differential checks, 220,000 mutated compact certificates and command-line output identical to
`gsq verify` on 242 + 41 files; JavaScript: 2,099 certificate, receipt, binary and compact cases,
46 chain-file cases and 198 history cases). Writing them found places
where the reference accepted what the specification or the contracts refuse — in 3.0 nine such
places, one contract that accepted what the reference refuses and an underspecified metadata
JSON; in 3.1 a history entry whose second, unverified proof could be lifted through, an id of
length 0 accepted with any top, and encoders that wrote objects their decoders refuse; in 3.2 a
compact encoder that could write bytes its own decoder refused, untyped encoder errors and a
decoder that copied before it counted (JavaScript), and a C++ verifier that skipped two checks on
binary input. All are fixed. The vectors alone catch 116 of 165 deliberate faults planted in the Go port's 3.1 code, and its
full suite catches all 200 now planted, 31 of them in the compact decoder. `tests/test_ports.py` runs the three suites when their toolchains are installed.

## In the browser

`ui/` holds **gl1-seq Studio**, a browser app built on the JavaScript port: import FASTA or
pasted letters, see the gl1-seq id with its GA4GH refget and MD5 aliases, edit with a preview of
the leaves an edit rewrites, commit with provenance, fork branches, compare versions and lift
intervals between them, and make or verify range proofs. Everything is computed in the page and
kept in the browser; nothing is uploaded. `python3 ui/build.py` links it into one file,
`ui/dist/gl1seq-studio.html`, that opens from disk; `mount(element)` embeds it in another page,
the first step toward a sequence browser in the GenesisL1 explorer. See [ui/README.md](ui/README.md).

## Whole genomes on chain

`genome/` puts the human reference in chain state in full (2-bit leaves, about 66 gas a base with
its soft-mask and overview layers, a quarter of verify-on-write) and every public genome as
haplotype deltas against it: two Solidity contracts (GenomeStore: content-addressed objects as
data contracts at CREATE2 addresses; GenomeRegistry: curated assemblies and genomes), a preparer
that writes every object, entry and transaction and runs them on an exact Python mirror of the
contracts (checked word for word against the compiled contracts in revm), a resumable deployer, and
**gl1-seq Genome**, a one-file browser that reads the reference and the genomes from a pack or from
the chain, compares genomes, and rebuilds any haplotype to check it against the id the chain
records. With an annotation (GENCODE, Ensembl or RefSeq) and UniProt, the assembly carries its genes,
transcripts and proteins as layers, and the browser finds genes, translates them, compares them with
UniProt, names what each genome's haplotypes do to every protein (HGVS, change by change), and
translates any sequence in six frames. A gene compared across all the genomes (`genome/compare.py`,
the browser's Across genomes) gives every variant's HGVS, VEP consequence and frequency and the
distinct proteins aligned; `genome/mirror.py` keeps a verified local copy of everything on chain.
Only open-consent genomes belong there; personal genomic data never goes on chain. See
[genome/README.md](genome/README.md); the chr21 pilot is `genome/pilot_chr21.sh`, and the whole
genome on top of it `genome/whole_genome.sh` ([genome/WHOLE_GENOME.md](genome/WHOLE_GENOME.md)).
What is on GenesisL1 now, and how anyone can check it: [DEPLOYMENTS.md](DEPLOYMENTS.md).

## How it compares

| | id independent of encoding | random access | subsequence proofs | canonicality checkable per object | edits rewrite O(1) objects | versions, diff, merge | proofs of edits, slices, concatenations | verifiable in an EVM |
|---|---|---|---|---|---|---|---|---|
| FASTA + gzip/xz | — | — | — | — | — | — | — | — |
| UCSC .2bit, BAM 4-bit | — | ✓ | — | — | — | — | — | — |
| GA4GH refget / seqcol | ✓ | ✓ (API) | — | — | — | — | — | — |
| CRAM | MD5 (M5) | slices | — | — | — | — | — | — |
| AGC, other collection compressors | — | intervals of contigs | — | — | — | — | — | — |
| git / DVC on FASTA files | file hash | — | — | — | — (whole blobs) | lines | — | — |
| IPFS with content-defined (Rabin) chunking | CID (depends on chunker) | blocks | block + path | — | ✓ at the leaves (index-balanced above) | — | — | SHA-256 precompile, no sequence semantics |
| Prolly trees (Noms, Dolt), ForkBase POS-tree, SIRI indexes, bup hashsplit | content hash (depends on chunker parameters) | ✓ | ✓ (Merkle paths) | — (their chunk rules read the predecessor's bytes; a context-free check does not suit them, B9) | ✓ (content-defined) | ✓ (rows, files) | some libraries prove a page of map differences | — |
| Authenticated execution (Miller et al. 2014) over a canonical Merkle tree | tree hash | ✓ | ✓ (paths) | — | depends on the tree | — | ✓ any operation; the proof is the read set: kB for substitutions, MB for indels, slices and moves on trees grouped by index (B17, THEORY Prop 17) | the verifier reruns the update |
| Icefish (zk-SNARKs for genomic computations; ePrint 2026/463) | — | — | Merkle indexes | — | — | — | proves computations, privately (alignment, GWAS, CRISPR checks) | SNARK verifier |
| GL1ENCv2 + SeqNFT (v2) | partial | 1 Mb chunks | chunk + path | — | — (shifts) | commits | — | not implemented |
| **gl1-seq v3.3** | ✓ (plus refget and seqcol aliases) | ✓ | ✓ (kB) | ✓ (THEORY Thm 2-3) | ✓ (content-defined at every level) | ✓ (bases) | ✓ splice certificates, 5-16 kB for every point edit, slice and move measured, checked by one fixed walk | ✓ (no precompiles) |

The AMST belongs to the family of content-defined Merkle structures: prolly trees, ForkBase's
POS-tree and the SIRI indexes it generalizes, bup's hashsplit trees. What gl1-seq adds is a choice
of parameters that makes the family *locally certifiable* (Lmin ≥ k at the leaves, item-local flags
at the nodes, bounded sizes), and what that property enables: verify-on-write with O(1)
registration, splices built and certified from the seams, verifiable histories, and one-path fraud
proofs (a bisection game in the line of refereed delegation, Canetti, Riva and Rothblum 2011);
plus the sequence layer — a fixed, versioned parameter set so the id is a standard rather than a
configuration, alphabet-aware leaf codecs with canonical encodings, canonical normalized deltas,
base-level diff, merge, liftover and blame — and an EVM implementation without precompiles.
Authenticated execution (Miller, Hicks, Katz and Shi 2014) already proves any update of any
authenticated structure; B17 measures it on conventional canonical trees with real provers and
verifiers, and THEORY Proposition 17 shows that, for any hash-based proof (one from which the
verifier computes the new root; succinct arguments are outside the model), a tree grouped by index
must reveal the items after a length-changing splice, which is the cost content-defined grouping at
every level removes. Dynamic-string algorithms (Gawrychowski et al. 2018 and the locally consistent
parsings before them) rebuild only around the seams, too; gl1-seq adds hashes and certificates that
a third party checks. B9 compares the AMST with prolly- and POS-style chunk rules and fixed chunks
under the same codec and chunk sizes. Icefish (Frolov, Shih, Patro and Miers; ePrint 2026/463,
under revision at USENIX Security) proves genomic computations with zero-knowledge proofs,
privately; gl1-seq proves sequence relations openly and cheaply, and the two are complementary.

For results computed from sequences, the usual alternatives decide reuse in ways nobody else can
check. Workflow managers (Snakemake, Nextflow) rerun a task when an input file's hash or time
changes, so a corrected reference invalidates everything downstream; incremental systems such as
GeStore, build systems and self-adjusting computation track dependencies inside the system and
trust them; chain files and liftOver/CrossMap move coordinates, as a coordinate conversion should,
without saying whether the bases they move are the same (B21 counts 29 coding intervals CrossMap
lifts although their bases differ). Alignment lift-over is the closest prior work: LevioSAM2 (Chen
et al., Nat. Methods 2024) lifts alignments to a new reference and re-maps the reads that
thresholds on mapping quality and alignment score judge unreliable, and AirLift (Kim et al.,
IEEE/ACM TCBB 2024) moves reads from regions identical in both references by offset and re-aligns
the others where an index of the two references places them. Both are judged by accuracy (truth
sets, variant calls against full mapping), not by agreement with full re-mapping, which certified
reuse guarantees under its declared semantics. B23 applies LevioSAM2's selection rules to the B20
reads (implemented from its source; the tool itself could not be built in the benchmark
environment): at its BWA-MEM preset it re-maps 7.9% of read pairs and leaves 2,813 pairs different
from full re-mapping, 2,744 of them in mapping quality alone and 69 through a lost supplementary
alignment; committing only mapping quality 60 re-maps 10.9% and leaves 71. Certified reuse re-maps
28.2% and leaves none. AirLift was not run. gl1-seq's checker takes only a verified certificate and
the records, derives each result's dependencies from its semantics, and refuses when it cannot
prove them unchanged.

## Documents

* [SPEC.md](SPEC.md) — the normative byte-level specification, with conformance vectors in
  `tests/vectors/`.
* [THEORY.md](THEORY.md) — every claim with its status (proven, model, measured, operational):
  self-certification, local-to-global canonicality, splices and certificates, the exact locality
  theorem, size bounds, proofs, fraud-proof soundness and completeness, and what optimistic
  finality rests on.
* [AGENTS.md](AGENTS.md) — MCP tools and multi-agent workflows.
* [CHANGES.md](CHANGES.md) — what 3.3, 3.2 and 3.1 add, and what the independent reviews found and
  how each finding was fixed.
* [bench/](bench/) — reproducible benchmarks; [bench/RESULTS.md](bench/RESULTS.md).
* [contracts/](contracts/) — Vyper 0.4.3 contracts and deployment order.
* [ports/go](ports/go/README.md), [ports/cpp](ports/cpp/README.md),
  [ports/js](ports/js/README.md) — the other implementations; [ui/](ui/README.md) — the browser app.
* [genome/](genome/README.md) — whole genomes on chain: contracts, preparer, deployer, genome browser.

## Layout

```
gl1seq/      reference implementation: alphabet, leafcodec, segment, tree, splice, certify, history,
             binary, proof, records, delta, derive, dispute, repo (SQLite), interop, chain, api, cli, mcp;
             annot (transcript records), reuse (certified reuse), pipeline (reads and calls)
engine/      the Rust engine (gl1seq): prep, classify, tag, merge, tiles, reach, call-plan,
             vcf-assemble, reads-digest, comparisons; DESIGN.md (the reuse contracts for the aligner
             and the caller, architecture, benchmark)
contracts/   GsqCodec, GsqStore, GsqSplice, GsqHistory, GsqOps, GsqDerive, GsqAlias, Sha512
ports/       go/, cpp/, js/: the core in Go, C++17 and JavaScript, checked against the vectors
ui/          gl1-seq Studio, the browser app (static HTML and ES modules; build.py makes one file)
genome/      whole genomes on chain: GenomeStore and GenomeRegistry (Solidity), prepare, verify,
             deploy, mirror, compare, serve; ui/ the genome browser (one file); gl1seq/genome/ the Python side
tests/       unit, property, EVM parity, port and agent-interface tests; conformance vectors
bench/       B1 storage · B2 cohort · B3 proofs · B4 gas · B5 throughput · B6 model vs data
             · B7 real phased haplotypes · B8 ports · B9 matched baselines · B10 species and repeats
             · B11 exact locality · B12 proof and certificate sizes · B13 scaling (B13r repository)
             · B14 certified receipts on chain · B15 workflow at scale · B16 assembly revisions and SVs
             · B17 authenticated execution baselines (adsbase.py) · B18 biological case studies
             · B19 reuse against recomputation · B20 reads to calls (b20_timing.py)
             · B21 change atlas · B22 canonical-tree family (B22x executable replay)
             · B23 against alignment lift-over · B24 held-out updates and real reads
             · B25 two-sequence reference, moving coordinates, tie rules · B26 planner
             · B27 minimap2's tie report · B28 adversarial references · B29 BWA-MEM
             · B30 memory and time as reads grow · B31 bcftools at deep columns
             · home/ whole genomes on one machine (3.3) · v4/ the gl1-seq 4 campaign (GO.md)
             · AGC comparison · data manifest · reproduce.py
```

`python3 -m unittest discover -s tests` runs the whole suite (711 tests with the optional EVM
packages, `pip install -e '.[evm]'`, solc 0.8.28 named by `GSQ_SOLC` and the engine built; 596
without the EVM packages, the contract tests then skipped; a few minutes; `.github/workflows/ci.yml`
runs both), including property tests of incremental edits against full rebuilds, every contract in revm (the
Vyper contracts and the genome contracts, which are checked against their Python mirror), the
four conformance-vector files, and the Go, C++ and JavaScript suites and the browser app when
their toolchains (and a headless Chromium) are installed.

## Status

Draft standard 3.3 (3.2 plus certified reuse of results and chain files bound to their
certificate, with seqcol digests following GA4GH 1.0.0; 3.2 added the compact binary form of
splice certificates and sequence-collection digests; 3.1 added binary encodings, splice
certificates, certified receipts on chain, coordinate maps and verifiable histories to 3.0; every
3.0 id, object and proof is unchanged; since 3.1 a TRANSLATE `to_stop` byte other than 0 or 1 is
refused, so a derivation has one receipt id), reference implementation alpha. The contracts are unaudited. Individual genomes are personal data:
put ids and receipts on a public chain, keep personal sequences where consent and law allow (SPEC
§14). Open source under the Apache License 2.0 since 5.11.20; releases up to 5.11.19 are in the
public domain (Unlicense). See *Licence, patents and the name* below.

## Licence, patents and the name

gl1-seq is meant to become a common standard, so it is licensed the way the field's standards are:

| What | Licence |
|---|---|
| The code: the Python package, the Go, C++ and JavaScript ports, the engine, the Vyper contracts, the UI, the genome and pilot tools, the benchmarks | Apache License 2.0 (`LICENSE`, `NOTICE`) |
| The specification: `SPEC.md`, `THEORY.md` | CC BY 4.0 |
| The conformance vectors: `tests/vectors/`, the data in `ports/js/fixtures/` | CC0 1.0 |
| The Solidity contracts: `genome/contracts/` (deployed on GenesisL1, [DEPLOYMENTS.md](DEPLOYMENTS.md)) and `pilot/contracts/` (deployed by each institution) | MIT, as deployed (their source must match the bytecode on chain) |

`REUSE.toml` states the licence of every file, and `LICENSES/` holds the texts. Implementations of the
specification are covered by a royalty-free patent pledge (`PATENTS.md`). "gl1-seq compatible" is
for implementations that pass the conformance vectors (`TRADEMARKS.md`).

## Citing

`CITATION.cff` says how to cite gl1-seq; GitHub's "Cite this repository" reads it.

## Contributing

Contributions come under the same licences, each commit signed off under the Developer Certificate
of Origin (`CONTRIBUTING.md`).
