# From the campaign's results to the paper

Every number in the manuscript comes from `results/v4_campaign.json` (written by `report.py`), and
every figure is drawn from it by `figures.py`. This page maps the paper's figures, tables and claims
to the fields that hold them, so that each statement can be traced back to a measurement.

## Figures (`results/figures/`)

| figure | file | what it shows | fields (`rows` unless stated) |
|---|---|---|---|
| 2 | `e1_wall.svg` | wall time per update and arm on one machine; gl1-seq's speedup over full recomputation on its columns | `wall_s`, `speedup`, `dense` |
| 3a | `e1_misplaced.svg` | reads the inexact arms place differently from full recomputation (log scale) | `reads_misplaced` |
| 3b | `e1_calls.svg` | full recomputation's call records the inexact arms do not reproduce (log scale) | `calls_identical_of_full` |
| 3c | `e1_f1_truth.svg` | F1 against GIAB v4.2.1 in confident regions outside changed bases | `f1_vs_truth` |
| 4a | `e1_remapped.svg` | the share of pairs gl1-seq re-maps, by the first reason that applies (the vanish rule's reasons as one) | `by_reason`, `pairs`, `zone_rule` |
| 4b | `e1_steps.svg` | where the time goes: mapping (and merging), calling, other steps | `steps.*.wall_s` |
| 5a | `e2_speedup.svg` | speedups over replicate runs with 95% bootstrap intervals | `replicate_stats[].speedup` |
| 5b | `e4_threads.svg` | wall time against threads (every program at that count) | `e4_rows` |
| 5c | `e5_coverage.svg` | wall time against coverage (keyed subsamples; the full set is E1) | `e5_rows`, E1 rows |
| 5d | `e3_cohort.svg` | full recomputation and gl1-seq on four more samples | `e3_rows` |
| 5e | `e6_successive.svg` | a chain of two corrections, each from the previous gl1-seq outputs | `e6_rows` |
| 6 | `e9_planner.svg` | the planner's prefix estimate (95% interval) against the share measured on every pair | `planner` |
| 7 | `e10_cram.svg` | a CRAM-only archive: each path from CRAM to CRAM by step (FASTQ rebuilt or CRAM decoded, the arm, CRAM written), and what an archive keeps per genome | `cram.updates[]`, `cram.archive_bytes` |

Figure 1 (the method) is a schematic drawn for the manuscript, not from data.

## Tables (`results/V4_RESULTS.md`)

| table | section of V4_RESULTS.md | content |
|---|---|---|
| 1 | E1 | per update and arm: wall, CPU, peak memory, speedup, exactness or reads differing, calls, F1, re-mapped share, calls reused, audits |
| 2 | Inexact arms in detail | reads by kind of difference; calls identical, same genotype, other genotype, missed, extra |
| 3 | Why gl1-seq re-maps | reasons, the aligner CPU re-spent, regions, records changed for the caller, tiles called, audits |
| 4 | E7, E8, smoke, pilot | correctness evidence: adversarial cases, pooled audits with an upper bound, smoke and pilot verdicts |
| 5 | E10 | a CRAM-only archive: BAM, CRAM 3.0 and 3.1 sizes and times, the round trip; per update, gl1-seq and full recomputation from CRAM to CRAM, exactness, speedup; bytes kept per genome |
| S1 | E2 | replicate medians, ranges, coefficients of variation, speedup intervals, determinism by digest |
| S2 | E3-E6 | cohort, threads, coverage, successive corrections |
| S3 | The original analysis | what gl1-seq adds to the original analysis against the control, and the control's record-for-record equality |
| S4 | Per-update preparation | plan export and minimizer-set preparation per update (shared by every sample) |
| S5 | Time per step | every step of every arm |
| S6 | header | machine, tool versions, resource rule |

## Claims and the evidence for each

| claim | evidence |
|---|---|
| gl1-seq's alignments and calls equal full recomputation's, record for record | `exact` of every gl1-seq row (E1 by comparison; E2 by content digest; E3-E6 by comparison); E7 `exact` of every case; E8 0 differing audited pairs; the pilot and smoke verdicts |
| the vanish rule (`align/minimap2-sr/4`, 4.1) re-maps far fewer pairs than `/3` and is exact | E1 `fraction_remapped` and `by_reason` (rule `vanish`); E7 re-mapped share under `/4` and `/3` per case kind; E8 `audits.vanish` (pairs the rule reused, audited at 10⁻³, and the bound) |
| the reporting minimap2 build (ht4) changes nothing but its tags | `original_overhead.*.control_identical` (NA12878, 30×), smoke, E7 |
| gl1-seq is faster than full recomputation by X (interval) | `replicate_stats[].speedup` (median of full's runs over median of gl1-seq's, 95% percentile bootstrap, 4,000 resamples); E1 `speedup` per update |
| the finer calling tiles do not inflate the speedup | `tiling_control` (the original BAM called at 25-kb and at 250-kb tiles, timed): `cost_s`; `speedup_coarse_full` per E1 row and replicate statistic, against a full arm without that cost |
| where reuse does not pay, the planner says so before mapping | `planner[].plan`, `planned_speedup`; `dense` updates are full recomputation by plan |
| competitors are fast but not exact | `reads_misplaced`, `read_kinds`, `reads_proper_pair_differs`, `calls_concordance`, `f1_vs_full`, `f1_vs_truth` |
| reuse costs follow the re-mapped pairs, not their number | `aligner_cpu_fraction` against `fraction_remapped` |
| gl1-seq's cost to the original analysis | `original_overhead.*.overhead_fraction` (wall), `overhead_cpu_fraction` (CPU) against the control |
| an archive that keeps only CRAM needs no FASTQ for gl1-seq, and loses nothing | `cram.roundtrip_identical`; `cram.updates[].gl1seq.exact` and `reads_digest_checked` (the pairs given back from the alignment have the FASTQ files' reads digest) |
| on a CRAM-only archive gl1-seq's advantage holds, from CRAM to CRAM | `cram.updates[].speedup`, `cpu_ratio`, `cram_in_s` and `cram_out_s` of each arm |
| what gl1-seq costs an archive in storage | `cram.bytes.sidecars`, `cram.archive_bytes` (CRAM alone; with the sidecars; with the FASTQ files) |

## Statistics used

- Speedups: ratio of medians with a 95% percentile bootstrap interval (`report.ratio_ci`).
- Variation between runs: coefficient of variation of wall time per arm (`replicate_stats[].cv`).
- Failure-rate bounds: one-sided 95% Clopper-Pearson upper bound; with no failure among n trials,
  1 - 0.05^(1/n) (`report.binom_upper`), for audited pairs (E8; all, and those the vanish rule
  reused) and adversarial cases (E7).
- The planner: whether the 95% interval of the prefix estimate covers the measured share (`covered`).

## Fairness, stated once in the methods

Same machine, same original analysis, same tools (one build each), all hardware threads for every
program, the same sort memory and compression level; the baseline is the optimized full pipeline
(minimap2 piped into samtools sort, index written while sorting, tiles called in parallel; the
cost of the 25-kb tiles to a full arm is measured and the speedups are also given without it);
competitors run their own recommended workflows with their presets scaled to minimap2's scoring,
and single-threaded tools are run as parallel chunks (`README.md`, Fairness). Per-update
preparation shared by every sample is reported apart from per-sample times for every method.
