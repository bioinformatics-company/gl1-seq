# Whole-genome runs at home (3.3a6)

The benchmarks in `bench/` ran on two cores and 8 GB of memory, on chr21 and chr22. These scripts run
the same pipeline on whole genomes on one machine: a 32-GB mini PC with 20 threads is the design
target (`config_example_32gb.json`), a 48-GB workstation works with `config_example.json`. On the
mini PC the smoke stage (the whole GRCh38 reference, NA12878's first 2 M pairs, every update and
rule) has passed with 3.3a6, and NA12878's original 30x analysis took 6.9 h; the 30x comparisons are
running (bench/RESULTS.md, "Whole-genome campaign on one machine"). `wg_reuse.py --dry-run` runs
every step on B20's chr21 data and a stand-in of the whole campaign runs on chr21 before each
release (below).

**Start with [GO.md](GO.md)**: the exact sequence of commands for the mini PC.

## Files

| file | what it does |
|---|---|
| `go.sh` | the one command on the mini PC: system packages, Python environment, tests, settings and checks, then the campaign in tmux session gsq (`--resume` after a stop, `--setup-only`) |
| `run_campaign.sh` | day 0 (tools, fetch, fastq, updates, smoke), then `all` only if day 0 finished with no difference; output appended to campaign.log |
| `campaign.py` | the campaign, stage by stage (check, tools, fetch, fastq, updates, smoke, run, bio, long, cohort, report), resumable; writes each run's configuration for wg_reuse.py |
| `tools.py` | builds samtools and bcftools 1.21, minimap2 2.28 stock and ht3 (and runs the tie report's harnesses), wgsim; with `--bwa`, BWA-MEM stock and name-keyed |
| `fetch.py` | downloads the public inputs of `sources.json`, each into its own new directory, hashed the first time and checked every later time; broken transfers are removed and retried |
| `make_updates.py` | certificates and new references for the updates (FixItFelix's masks, major alleles with and without indels, a chr1 rearrangement, and successive corrections such as fixitfelix+major-snv); each certificate is verified from its file and its size and times recorded |
| `wg_reuse.py` | the two arms for each sample and update, measured step by step, and their comparison |
| `bio_readout.py` | what the false-duplication masks change in the calls: against a truth set (GIAB HG001 for NA12878), or calls gained and lost (cohort), in the masked regions' partner regions, gene by gene with GENCODE |
| `env_check.py` | the machine's cores, memory, disk and tool versions (campaign.py check does the same and more) |

## What it measures

For each update of GRCh38 and each read set (30x 1000 Genomes samples):

- **full**: map every pair to the new reference and sort in one pipe (`pipe_full`: no SAM file, as a
  production pipeline runs it), index, call every chromosome (the baseline);
- **reuse**: `gsq reuse-reads` (stationary rule; also the tie-free rule with the ht3 report for the
  updates that move coordinates), map the pairs it writes, `gsq reuse-merge` (in the reads' order),
  sort, `gsq reuse-regions`, count deep columns in the regions (samtools depth), call the compute
  regions and, whole, the sequences whose regions hold a column of more than 255 reads, `gsq
  reuse-calls`, with audits (`--audit-bound 1e-4`, 20 call windows);
- **successive** corrections (`fixitfelix+major-snv`): the reuse arm starts from the previous
  update's merged outputs, not from the original analysis, as an analysis maintained across
  corrections would;
- **lift-over** arms (LevioSAM2 when installed): lift the original BAM through one chain file for the
  whole reference, built from the verified certificates, then compared with the full arm read by read;
- equality of the merged alignments and calls with the full arm (record multisets; every field of
  every call), the time, the peak memory (largest process, and the whole process tree as
  proportional set size, so pages processes share count once) and the bytes written by every
  step, the disks' growth, the minimap2 index parameters (read from both indexes'
  headers: minimap2 takes k, w and flags from a prebuilt index, which the command lines do not show).

Updates: (1) **fixitfelix**: FixItFelix's `duplicated.bed` masked (Behera et al.; 24 intervals,
2,032,012 bases of GRCh38 that are falsely duplicated, on eight chromosomes and two unplaced contigs),
coordinates kept; (2) **fixitfelix+major-snv**: the panel's major
alleles applied after the masks; (3) **major-snv**: the 1000 Genomes 30x call set's sites (3,202 samples;
FILTER PASS, one ALT, AF > 0.5; the sites-only VCFs from AWS Open Data),
substitutions only; (4) **rearrange**: chr1 with a block moved, an insertion and a deletion; (5)
**major**: the major alleles with indels (coordinates move everywhere: the update where reuse is
expected to lose). The cohort runs fixitfelix only, with the block set cached once per update and rule.

## The caller's two stale fields

bcftools mpileup computes the INFO/MQSBZ and INFO/BQBZ tests for SNV candidates only and keeps the
last SNV candidate's values in its call structure, which it writes into the following indel records
(`bam2bcf.c`, `bcf_call_combine`, in 1.21 and the current development version). An indel record's
fields therefore depend on an earlier site at any distance, which no window covers: the campaign's
chr21 stand-in at low coverage found one such record per dense update (alignments and every other
field equal). Both arms therefore remove these two fields from indel records after calling
(`strip_stale_indel_fields`, default true; the VCF header says so); they carry no information about
the indel. With the fields removed, every call of every update and rule of the stand-in equals full
recomputation.

## Deep columns (3.3a6)

The first smoke run on the mini PC (3.3a5) found merged alignments equal to full re-mapping in every
run, and calls that differed for fixitfelix and rearrange at a few dozen records, all at columns of
61 to 329 reads (collapsed repeats: chrUn_KI270438v1, the chr3 centromere; tens of thousands of reads
at 30x). htslib makes two choices there (B31, `bench/b31_deep_columns.py`): mpileup's depth cap (`-d`,
250 by default) skips reads that start at the current column once more are held, so which reads
count depends on their order in the BAM; and above 255 bases the genotype likelihoods use a random
255 of them, from one generator per process, so a deep column's QUAL and PL depend on its reads'
order and on every earlier deep column of the run. The merged BAM held exactly the full BAM's
records, but 3.3a5's reuse-merge wrote the kept records first and the re-mapped ones after. Now
(`call/bcftools-mpileup/3`): reuse-merge writes the reads' input order, so the sorted merged BAM is the
full one in order too; both arms call with `-d 2147483647` (`call_max_depth`); and a sequence whose
regions hold a column of more than 255 reads, in the merged BAM or the old one, is called whole, as
the full arm calls it (the "deep columns" step, timed with the reuse arm; `whole_sequences_called` in
the results). Call audit windows that hold such a column are left out (`audit_windows_skipped`).
A call made with other options is redone, its per-chromosome parts too.

## Budget within 32 GB and 2.2 TB

| step | memory |
|---|---|
| minimap2 -x sr index of GRCh38 (`-d`, once per reference) | ~7 GB on disk, under 20 GB while building |
| minimap2 -ax sr -t 18 piped into samtools sort -@ 8 -m 1G (full arm) | ~20 GB together |
| samtools sort of the merged SAM -@ 8 -m 1G | ~9 GB |
| gsq reuse-reads | measured in the smoke run (it depends on the reference, not the reads): 27.3 GB for major (stationary), 28.2 GB (tie-free); 19.7 GB for major-snv and fixitfelix+major-snv; 8.0 GB for rearrange; 5.4 GB for fixitfelix. Close other programs during major |
| gsq reuse-merge / reuse-regions `--jobs 8` | ~4-5 GB for 310 M pairs |
| bcftools mpileup piped into call, one pipe per chromosome, 16 at a time on 20 threads (`call_jobs`) | ~4-8 GB |

Disk, one 30x sample (2 x 150 bp, about 310 M pairs):

| what | size | how long it stays |
|---|---|---|
| references and minimap2 indexes (old + 5 updates) | ~65 GB (NVMe) | the whole campaign |
| the 1000 Genomes 30x call set's sites (major-allele updates) | ~25 GB | until make_updates.py is done (delete by hand after) |
| the sample's CRAM, then its FASTQ (gzip) | ~16 GB, then ~60-70 GB | the CRAM until converted; the FASTQ until the sample is done (cohort) |
| original analysis: SAM text, BAM, VCF | ~300 GB, ~50-60 GB, ~1 GB | the SAM until the sample's last update |
| each update, full arm: BAM, sort scratch | ~55 GB, ~60-100 GB (NVMe) | the BAM is kept (cohort: removed after its readout) |
| each update, reuse arm: re-mapped pairs' FASTQ, their SAM, merged SAM, merged BAM | up to ~200, ~300, ~300, ~55 GB for an update that re-maps most pairs (little for the masks) | the FASTQ until mapped, the merged SAM until sorted, the re-mapped SAM until reuse-regions, the merged BAM until compared (removed when equal) |
| lift-over arms: lifted BAM, name-sorted copies | ~55 GB, ~110 GB | the copies until every arm is compared |

Peak about 1.4 TB during the dense update of the first sample (with its earlier full BAMs kept),
about 0.8 TB for a cohort sample. samtools' sort and collate scratch goes to the NVMe (`sort_tmp`).

## Checks before a release

    python3 -I bench/home/wg_reuse.py --dry-run          # every step on B20's chr21 data (B19_WORK, B20_TOOLS, B20_PYSAM, B28_MM2_HT)
    # the campaign stand-in on chr21: a downloads folder with a lock file (chr21 as the reference, B20's
    # five masks as duplicated.bed, two CRAMs of B20's pairs, HG002's chr21 truth, a GTF, a panel VCF),
    # then campaign.py check fastq updates smoke run bio long cohort report with pysam's samtools and
    # bcftools (3.3a6, from scratch: 7 smoke runs and 8 run rows, every update and rule, equal in every
    # field, audits clean; stock and ht3 minimap2 identical; bench/results/wg_standin.json; 3.3a5's
    # stand-in was cut off by a machine restart mid-mapping and finished by the same command), then
    # go.sh --resume on it (restart, already running, a second campaign refused)

## What to report, whatever the outcome

- equality of merged and full outputs per update and rule (a difference refutes a declaration on
  these data; report it with the pair);
- wall time per step for both arms, with the planner's prediction (`--plan report`) beside it;
- where reuse loses (dense updates, the moving rule's re-mapping, merge cost) as plainly as where it
  wins, and how often it falls back to re-mapping;
- the lift-over arms' differences from full re-mapping (they do not aim at equality);
- the biological readout of the masks per sample and across the cohort.

Personal genomes are personal data: run your own genome only with files that stay on your machine,
and do not publish its reads, calls or deltas.
