# bench/v4: the gl1-seq benchmark campaign (4.x and 5.0)

The campaign that produces the paper's measurements: full recomputation, gl1-seq 4 and four
competitors on the same machine, from the same original analysis, under one resource rule, with
every output compared with full recomputation. `GO.md` is the runbook (a new machine from scratch,
or the mini PC); `engine/DESIGN.md` specifies the engine and the semantics it implements; this page
explains the campaign's design and what each file does.

**4.1.** The original analysis maps with minimap2 2.28-gsq-ht4 (`bench/minimap2_ht`), whose report
adds, per read pair, where the chains that went on to alignment lay (`SAMPLE.foot`). gl1-seq's arm
then uses `align/minimap2-sr/4` (`engine/DESIGN.md` §2.5): a pair whose minimizers the update only
removed from the index is reused when its report shows the removed anchors could not have mattered
(on the chr21 masks stand-in, 4.3% of pairs re-mapped instead of 23.9%, against 3.2% whose records
change). Calling tiles have a mean of 25 kb (`tiles_mean`; 250 kb in 4.0) in every arm, so an
update re-calls about a quarter as much sequence for the same scattered changes (NA12878 under
FixItFelix: 25% of the genome instead of 83%) for a few more seconds of process starts in the full
arm. `zone_rule: block` restores 4.0's rule.

**4.2.** Every arm calls many tiles per bcftools run (`call/bcftools-mpileup/5`, `engine/DESIGN.md`
§3.1) with bcftools 1.21-gsq-b1 (`../bcftools_gsq`), which starts each tile of a run from a new
process's state, so a tile's records are those it gets alone. On NA12878 in 4.1, process starts were
0.56 h of the full arm's 0.96 h of calling at 25-kb tiles and about 60% of gl1-seq's; without them,
tiles are 5 kb (`tiles_mean`), and gl1-seq re-calls less sequence. Every original analysis checks the
batched calls against tiles called alone with stock bcftools (`tile_control`: a keyed sample of 2,000
tiles and up to 1,000 with a column deeper than 255 bases) and stops the campaign on one differing
line. `call_batch: false` calls one tile per process, 4.1's way.

**5.0.** gl1-seq's arm uses `align/minimap2-sr/5` (`zone_rule: local`, `engine/DESIGN.md` §2.7): a
pair with a candidate in a zone is re-mapped only when a zone occurrence near a change could join a
chain (or, failing that, when the footprint argument of `/4` does not apply), from the zone map prep
writes; `vanish` is 4.1's rule. On the chr21 stand-in (real reads) it re-maps 7.0% of pairs under
scattered substitutions instead of 33.1%, and 30.4% instead of 38.9% under scattered indels
(tie-free); `dryrun_rule.py` measures it on a campaign's own data in about an hour. And the merge
writes the BAM and its index itself (`merge_bam_output`, §4.5), copying the old BGZF blocks whose
records come out unchanged instead of compressing every block again; every arm compares the engine's
index with `samtools index` of the same BAM (`index_equals_samtools` in its exactness record).

**5.1 (gl1-seq 5.3.0).** With engine 5.1, `zone_rule: local` is `align/minimap2-sr/6`
(`engine/DESIGN.md` §2.8; `local5` keeps `/5`): reuse is decided on the anchors minimap2 can make, each
with its own alignment reach and strand, within the pair's own chaining distance, and the original
mapping's ties are read from minimap2 2.28-gsq-ht5 (`campaign.py reports` adds that report to an
existing original analysis; the stage checks it carries the ht4 report for every pair). The footprint
case is tightened (§2.8 states the gap in `/5`'s). A campaign resumed with `rerun_gl1seq_before_engine`
(set by `repoint.py --rerun-gl1seq`) runs its gl1-seq arms again and keeps every other arm; each
earlier result stays under `superseded` and the report sets the two side by side. GO.md D is the
sequence on the mini PC.

**5.2 (gl1-seq 5.4.0).** With engine 5.2, `zone_rule: local` is `align/minimap2-sr/7`
(`engine/DESIGN.md` §2.9; `local6` keeps `/6`): the pairs whose ties `/6` cannot order are decided
after classify's read pass by replaying minimap2's seed merge in both runs from the old index the prep
read (classify.json `replay`; `dryrun_rule.py` prints it). Same prep, reports and minimap2 builds as
5.1. GO.md E is the sequence on the mini PC.

**5.3 (gl1-seq 5.5.0).** Engine 5.3 adds `zone_rule: local8`, `align/minimap2-sr/8` (`engine/DESIGN.md`
§2.10): the pairs `/6` re-maps for `local_cluster` or `local_duplicate` are decided by replaying
minimap2's chaining and `chain_post` in both runs and comparing the regions that go on to alignment.
`local` stays `/7`. `dryrun_rule.py --zones local,local8 --time-minimap2 0.01` prints both rules'
shares and weighs `/8`'s replay against minimap2 on a sample of the deferred pairs. GO.md F is the
sequence on the mini PC.

**5.5 (gl1-seq 5.7.0).** The gl1-seq arm calls each finished sequence while its merge writes the later
ones (`stream_calls`, `engine/DESIGN.md` §4.6): `merge --ready` announces the sequences whose records
are all in the file, with the BAM and an index of them, and the arm plans and calls their tiles at
once, below the merge's priority; the step `classify+map+merge+calls` holds the calls, and the BAM,
call plan and VCF are those of the calls after the merge. Threads, sort budgets and E4's thread counts
are `"auto"` in new configurations, resolved on the machine each time the campaign starts (`hw.py`),
and a work folder keeps to the machine it started on (`hardware.json`; `--other-hardware`). GO.md G
is the whole campaign on a new machine, H the mini PC's next steps.

## Files

| File | Role |
|---|---|
| `go.sh` | set up (once) and start the campaign in tmux session `gsq42`; `--status`, `--resume`, `--setup-only`, `--stages` |
| `setup.sh` | Python environment, Rust, the engine (tests and conformance checks), micromamba with LevioSAM2, CrossMap and rtg-tools, and (5.11.7) AirLift's environment (bwa 0.7.18, fastremap-bio 1.0.0, seqtk 1.4), tools, updates, configuration |
| `run.sh` | what runs inside tmux: every stage, then the report and the results archive |
| `campaign.py` | the stages (`init`, `status`, `check`, `smoke`, `references`, `plans`, `pilot`, `original`, `e9`, `e1`, `e6`, `e2`, `e5`, `e4`, `e3`, `e7`, `report`) |
| `arms.py` | the arms (full, gl1-seq, LevioSAM2, AirLift, CrossMap BAM and VCF, BCFtools/liftover, region re-mapping), the original analysis, reference preparation, tiled calling |
| `airlift.py`, `airlift_chunk.py` | 5.11.7: AirLift's region steps (its scripts at commit 038a558, written again) and one chunk of its FastRemap step |
| `final_report.py` | 5.11.7: FINAL_REPORT.md after the final pass (`go.sh --final`): what is complete, every arm against full recomputation and the truth, AirLift, the corrections; 5.11.12: at the end of every whole campaign, opening with the verdict over every record (`--verdict` alone) |
| `crossmap_stream.py` | CrossMap's BAM lift-over as a stream (one chunk per process) |
| `evaluate.py` | exactness (compare-bam, compare-vcf; digests), read-level accuracy (compare-pairs), call concordance (compare-vcf), rtg vcfeval |
| `runner.py` | steps as pipelines of processes, measured (wall, CPU per process by `wait4`, peak tree memory, I/O, frequency, temperature, RAPL energy) and resumable (markers); a step whose processes use no CPU for an hour (`stall_s`) is stopped and recorded as stalled |
| `stagewatch.py` | what the stage after the aligner waits for, from the kernel's counters (5.11.2): used by `runner.py` for every pipeline step, and run on its own beside a campaign that was started with an earlier release (GO.md L5) |
| `report.py` | `results/v4_campaign.json` and `results/V4_RESULTS.md` |
| `figures.py` | the paper's figures as SVG (standard library only), from the report; `PAPER_PLAN.md` maps each figure and table to the results |
| `pack_results.sh` | the results archive to send back (measurements only), named after the work folder |
| `progress.py` | where a campaign (4.0, 4.1, 4.2 or 5.0) stands: running or not, stages done, the step running now, each E1 update and arm |
| `dryrun_rule.py` | prep and classify only (no aligner, no merge) on a campaign's data under each zone rule and moving rule: the share of pairs each re-maps, by reason, next to the campaign's run (5.0); with `--ht5-first N`, the ht5 report's effect estimated on the first N pairs (5.3.0) |
| `remap_floor.py` | what each finished gl1-seq arm's re-mapped pairs became (merge report): changed pairs, needed by any exact rule, and the rest, per reason; reads only small reports (5.3.0) |
| `recheck_arm.py` | re-runs one gl1-seq arm's logged pipeline with another engine and compares its BAM with a kept full-arm BAM, record for record (4.2.1; one run per output folder at a time) |
| `check_bai.py` | the merge's BAI against `samtools index` on references of human length (bins of every level, bin 0 included): a synthetic sorted BAM written again by the engine with every block compressed and with every block copied (5.0.1; `--bytes`: byte for byte) |
| `repoint.py` | points a campaign's configuration (`root`, `tools.gl1seq`) at the tree it runs from, keeping the old file: a campaign resumed with a newer release (5.0.1, GO.md B7); `--rerun-gl1seq`, `--zone-rule`, `--stream-calls`, `--auto-hw` |
| `hw.py` | the machine: threads, memory, CPU; settings written `"auto"` resolved at each start; one campaign, one machine (`hardware.json`) (5.7) |
| `stop_campaign.py` | stop a campaign cleanly by PID, now or once a stage is done (`--after e1`), leaving it resumable; its run.sh then writes the report and the archive |
| `clean_old.sh` | frees the 3.3 campaign's run outputs (asks first) |
| `standin.py` | a stand-in campaign on chr21 for testing all of the above in a few hours |
| `../bcftools_gsq/` | bcftools 1.21-gsq-b1 (`apply_batch_patch.py`): many tiles per run, each from a new process's state; why, and how it is checked |
| `../minimap2_ht/` | the reporting minimap2 builds: `apply_ht_patch.py` (ht4 by default; `--ht3`, `--ht2` for the 3.3 benchmarks), the unified patches, the harnesses |

## Fairness

1. **Same start.** Every arm starts from the same original analysis of the sample on the old
   reference (BAM, VCF, tiles), made once with the same minimap2 2.28 command every arm uses.
   The reporting build's output equals stock minimap2's once its tags are removed: checked by
   the smoke stage, by E7, and on NA12878's own 30× reads by the control (stock minimap2 and sort on
   the same reads, compared record by record with the original BAM). The time of the original
   analysis is reported, not charged to any arm; what gl1-seq adds to it (the reporting build,
   the tee, the footprints and the sidecar) is reported against the control's time. The update arm
   re-maps with stock minimap2, the same build and command as the full arm.
2. **Same end.** Every arm ends with an indexed BAM on the new reference and calls by the same tiled
   caller, so every output is compared with full recomputation the same way (CrossMap on VCF ends
   with lifted calls only).
3. **One resource rule** (`engine/DESIGN.md` §6.1): all T hardware threads for every program,
   8 GB in total for a sort beside an aligner and 16 GB for a sort alone, the default BAM
   compression level everywhere. Shared per-update preparation (indexes, plans, chains, LevioSAM2's
   index, SDFs) is reported apart from per-sample times.
4. **Optimized baseline.** Full recomputation pipes minimap2 into samtools sort, writes the index
   while sorting and calls T batches of tiles at a time: everything that is not reuse is given to
   it. The tiles are the same in every arm (5 kb from 4.2, so that an update re-calls little); with
   many tiles per bcftools run they cost an arm that calls every tile almost nothing, which the
   tiling control measures on the original BAM against 250-kb tiles (and the speedups are also
   given against a full arm at 250-kb tiles).
5. **Optimized competitors.** LevioSAM2 runs its own paired-end workflow with its Illumina preset
   (alignment-score cut scaled to minimap2's scoring) and all threads; CrossMap, single-threaded,
   is run as 3T chunks T at a time (records are lifted independently, so the chunks' union is
   CrossMap's output) with the sample's measured insert size for its proper-pair window (its default
   window would mark most pairs improper and bcftools would skip them); region re-mapping uses
   gl1-seq's own merge. Each gets the most favourable standard chain.
6. **Same tools.** One build of samtools/bcftools 1.21, bcftools 1.21-gsq-b1 and minimap2 2.28 for every arm.
7. **Same starting state.** Before each arm, its inputs are read through once when they fit in
   half of the memory (so every arm starts with them cached, whatever ran before; the 30× inputs
   cannot stay cached, so every arm reads them from disk), and the run waits until the CPU is below
   60 °C (at most 3 minutes); both are recorded with the arm (`settle`).

## What is measured

Per step: wall time, user and system CPU of every process, peak memory of the process tree
(proportional set size), bytes read and written, CPU frequency and temperature, package energy
(RAPL, when readable). Per arm: the sum over its steps, the step breakdown and the CPU of each
program per step. Per gl1-seq run: the share of pairs re-mapped and why (block, moved, tie, too
many minimizers; under the vanish rule also: lost from the index, a frequency threshold crossed, a
seed selection by count, no report or two anchors at one position, a chain kept for alignment in a
zone, and how many pairs the footprints or isolation let it reuse), the aligner CPU it re-spends against full recomputation's (re-mapped pairs are
not average pairs: those near repeats cost more), regions, tiles called and reused, records changed
as the caller sees them and in tags only, audits of alignments and of calls. Per inexact arm: reads
whose primary records differ from full recomputation, by the first kind that applies (a mate mapped
in one file only; placed elsewhere; FLAG, such as the proper-pair bit the caller reads; mate fields
or TLEN only; MAPQ only), calls compared record by record (identical; same genotype with other
fields differing; another genotype; missed; extra; for SNVs and other variants), and rtg vcfeval
precision, recall and F1 against full recomputation and against GIAB v4.2.1 (updates that keep
coordinates). rtg reads every arm's VCF after one check, the same for all: records whose genotype
names an allele the record does not have are left out and counted (CrossMap 0.7.x writes them when
it lifts a deletion with two ALT alleles: it shortens REF to one base, drops the ALT that now equals
REF and keeps the genotype, and rtg refuses a file holding one). Full recomputation's calls are also
compared with themselves: that F1 is the most rtg reports on these calls, and an arm whose calls are
full recomputation's, record for record, has the same value.

## Experiments

| | Question | Design |
|---|---|---|
| E1 | speed, exactness, accuracy per update | NA12878 30×; grc-v2 (GIAB's masked GRCh38, second release: the headline, also under the earlier alignment rules and without the reach check), rearrange, major-snv, major; every arm |
| E2 | variation between runs, determinism | each gl1-seq arm 3× (digests compared with the full arm), one full arm 3× |
| E3 | other genomes | HG002, HG005 (published FASTQ files), HG00096, NA19240 (CRAM); grc-v2; full and gl1-seq, for HG002 also the competitors; GIAB v4.2.1 and, for HG002, the medically relevant genes |
| E4 | thread scaling | 4-20 threads, every program at that count, keyed 2× subsample |
| E5 | coverage scaling | keyed 5× and 15× subsamples (30× is E1) |
| E6 | successive corrections | GIAB's first masked GRCh38 (grc-v1), then its second from the first step's gl1-seq outputs |
| E7 | adversarial correctness | 200 synthetic references and updates built to break reuse; targeted cases (an indel allele that reaches far along a repeat, seeds at the aligner's occurrence filter, a move after a move) |
| E8 | audits | every audited pair and tile pooled into a bound on the failure rate |
| E9 | planner | the re-mapped share estimated from the first pairs and from a keyed subsample across the input, against the measured share; the plan it implies |
| E10 | a CRAM-only archive | CRAM 3.0 and 3.1 of the original; the round trip (decoded, restored by `gl1seq bam-restore`, checked by digest and record for record); gl1-seq from the alignment and full recomputation from a rebuilt FASTQ, CRAM to CRAM |
| E11 | another assembly | NA12878 on T2T-CHM13v2.0; its maskedY analysis set; original, full, gl1-seq |
| E12 | successive moving updates | a rearrangement, then a second one of the same sequence from the first's outputs, both moving rules, keyed 17% subsample |

Updates whose zones cover more than half of the genome (`dense_cutoff`) are planned as full
recomputation without running the reuse arm (the classification would re-map almost every pair);
the report also shows, for every update and rule, the plan the prefix estimate implies.

## Outputs

`/data/gsq/v4/results/`: `check.json` (machine, tools), `smoke.json`, `pilot.json`, `plans.json`,
`original_SAMPLE.json` (with the control), `update_SAMPLE_UPDATE[LABEL].json` (every arm of one
run: times, steps, classification, merge, call plan, exactness, accuracy), `e2_replicates.json`,
`e3_cohort.json`, `e4_threads.json`, `e5_coverage.json`, `e6_successive.json`,
`e7_adversarial.json`, `e7_targeted.json`, `e9_planner.json`, `e10_cram.json`, `e11_assembly.json`,
`e12_moves.json`, and the report (`v4_campaign.json`, `V4_RESULTS.md`, `figures/*.svg`). The work
folder's name is the campaign's (`/data/gsq/v61` for `~/gsq/v61.json`).

Settings added in 5.11 (`campaign.py init` writes them; GO.md L): `headline_update`, `zone_variants`
and `reach_ablation` (the headline update's further gl1-seq arms), `moves_chain` and `moves_fraction`
(E12), `e11` (the update of another assembly, and the share of the reads), `partner_beds` and
`region_remap_wide_pad`, `read_sources` and `cohort_arms`, `truth_extra`, `call_reach` and
`reads_check` (both on), and the disk's: `disk_settle`, `fstrim`, `disk_probe_mb`,
`disk_min_write_mb_s`, `disk_wait_max_s` (a configuration that does not set `fstrim` never trims:
sudo is called only where it was asked for). `e10_required` (off) stops the campaign when the CRAM
does not give the original BAM back; without it E10's arms are left unrun, the report says why, and
the other stages go on. `stages_may_fail` (default `e9 e2 e6 e5 e4 e10 e12 e11 e3 e7`, the stages no
other builds on): an unplanned error in one of them is recorded (`results/stage_errors.json`, the top
of the report) and the campaign goes on; an inexact gl1-seq arm or a failed check stops it wherever
it happens.

5.11.2. Every call set is normalised against its own reference before rtg scores it (`bcftools norm
-f REFERENCE -c x`: indels left-aligned, alleles trimmed, a record whose REF is not the reference's
left out and counted; `evaluate.rtg_input`), because rtg vcfeval scores the form bcftools call writes
(an indel with its whole repeat as REF) below the trimmed form a lift-over tool may write; the
scores an earlier pass gave the files as written stay in the record (`calls_accuracy_as_written`)
and the report shows both. `score_as_written` (off) scores the files as the tools wrote them. Every
pipeline step with an aligner records what the stage after it waited for (`after_aligner` in the
step's marker and in the arm's record; `stagewatch.py`, which also watches a campaign started with
an earlier release from outside: GO.md L5).

## The stand-in

`standin.py` builds a small campaign on chr21 in the real one's layout: a folder of "downloads"
with its lock file (a reference with a false-duplication contig, two masked releases of it with
their lists, another assembly with a copied stretch on a chrY and its masked form, a FASTQ-sourced
genome, optionally a truth set), from which `bench/home/make_updates.py` builds the documented
updates as it does for the real ones; a rearrangement and a second one after it; scattered indels
and sparse substitutions. The same orchestrator, engine and arms run on it, to test every stage
before a machine spends days on the real campaign. Its results test the code; they are not the
paper's measurements.
