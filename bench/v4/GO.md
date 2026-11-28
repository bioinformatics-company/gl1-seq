# GO: the gl1-seq campaign for the paper (5.11.18, v62), and the campaigns before it

**The paper's campaign is v62, with gl1-seq 5.11.18: section N.** It is v61's campaign (section M:
the machine, the record of it, every stage once from the start) with the release that corrects the
two things v61's records showed: the comparison of CrossMap's lifted calls, which v61 never made, and
the pilot's check, which let that pass. At the end, FINAL_REPORT.md opens with the machine and the
verdict over every record of every stage: PERFECT, or what is not. On the machine that ran v61 it is
a few commands and uses the downloads, the reads and the tool builds already there; on a new machine
`bash bench/v4/fresh_start.sh` (section J) ends in v62.

## N. v62: the paper's campaign, run once from the start (gl1-seq 5.11.18)

v61 started on 16 November with 5.11.13 and was stopped on 17 November, for two reasons:

* its verdict was NOT PERFECT from its pilot on, the third hour: no CrossMap arm on the calls (as
  written or normalised, four updates) was compared with full recomputation's calls record by record
  ("the VCF records are not sorted by position"). CrossMap lists the sequences in name order (chr1,
  chr10, chr11, chr11_KI270721v1_random, chr12, ...), bcftools sort follows the file's own header,
  and compare-vcf walks both files in full recomputation's order. Every gl1-seq arm was exact (10 of
  10) and no figure the paper reports was touched (CrossMap's calls are reported as normalised
  alleles and rtg scores), but every CrossMap arm on the calls would have added the same problem.
  The pilot's own check read each arm's error only, so it let this pass instead of stopping v61 there;
* an abrupt reset of the machine cut its LevioSAM2 arm on grc-v2.

5.11.18 compares the lift-over arms' calls in the order compare-vcf walks them (a copy, outside the
arm's time; the arm itself is unchanged), and the pilot stops on everything the verdict names. The
engine is 5.11.0's source, built again in the new folder. E12's scripts are those v61check ran
perfect: no second E12 check. Everything else is section M: the machine as it is (M0 holds), no
change to the BIOS, the memory, the cooling or the time zone while it runs.

### N1. Stop v61, by its PID, with its records written (a few minutes)

    cd ~/gsq/gl1seq/gl1-seq-5.11.13
    python3 -I bench/v4/stop_campaign.py ~/gsq/v61.json

It stops campaign.py and every process it started, waits while run.sh writes v61's report and
archive, and prints where they are (`~/Downloads/gl1seq-v61-final-DATE/`): send the `.tar.gz`.

### N2. Unpack 5.11.18 and check the fix on v61's own pilot files (2 minutes)

    cd ~/Downloads && sha256sum gl1-seq-5.11.18.tar.gz
    tar -xzf ~/Downloads/gl1-seq-5.11.18.tar.gz -C ~/gsq/gl1seq && cd ~/gsq/gl1seq/gl1-seq-5.11.18
    python3 -I bench/v4/order_check.py /data/gsq/v61 ~/gsq/gl1seq/gl1-seq-5.11.13/engine/target/release/gl1seq

For each update's pilot and each CrossMap arm on the calls: how many records were out of order and
what compare-vcf says on the ordered copy. Every line must end in "compared". It reads v61's files
and writes nothing there.

### N3. Free v61's large files (a few minutes)

    bash bench/v4/free_campaign.sh ~/gsq/v61.json      # shows what goes; type YES

Its results, logs, step markers and archives stay.

### N4. v62 (about 5 days)

    sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj      # after any reboot (M0 step 5)
    bash bench/v4/go.sh

The setup builds the engine in this folder (10-20 minutes) and writes `~/gsq/v62.json`; then the
machine check and tmux session `gsq62`: every stage once, as in M4.

    bash bench/v4/go.sh --status        # "so far: PERFECT: ..." or "so far: NOT PERFECT: ..." and what
    tail -f /data/gsq/v62/campaign.log
    tmux attach -t gsq62                # leave with Ctrl-b d

After a power cut: the energy counter again, then `bash bench/v4/go.sh --resume`. If the status says
NOT PERFECT, or the pilot stops it, send the status: what it names decides whether v62 goes on.

## M. v61: the campaign run once from the start with 5.11.13 (stopped; v62 is section N)

v60 began with 5.11.0 and was completed by a final pass with 5.11.9. The verdict of 5.11.12, run
over v60's own records, names 14 things a campaign run once and right from the start does not have:

* E12's two gl1-seq arms lost 128 and 64 of 129 million records in a sort that met an earlier
  attempt's temporary files (fixed in 5.11.11), so full recomputation and both arms were run again,
  and the move after the move (E12's second step) never ran;
* BCFtools/liftover on normalised calls was never scored on grc-v2, for NA12878 nor HG002: bcftools
  norm moved one lifted record 61.7 kb back, the arm's file was out of order and compare-vcf and the
  index refused it (fixed in 5.11.12: a sort after the last normalisation, and any call set out of
  order is sorted for its index);
* E2's two replicates of the rearrangement could not score full recomputation against itself: rtg
  refused the full arm's folder, which they share (fixed in 5.11.12: the folder is read as it is);
* arms added after the start (AirLift, the lift-overs on normalised input) needed full
  recomputation's BAM made again twice and one arm run again (none are added in v61).

v60's own final report missed all but the last of these: its tables held E1 and E3, and its count of
failures the arms only. The verdict reads every record (`final_report.verdict`); it ends every run,
opens FINAL_REPORT.md and is in `go.sh --status` while the campaign runs. v60's records also show
its machine at its limit: 47 of its 53 long full-load steps reached 95 °C (the CPU's limit is 100 °C)
at an all-core clock of 3.9 GHz, and its largest step held 27.3 of its 29 GB.

5.11.13 records the whole machine. The check stage: the board and its BIOS, Ubuntu and the kernel,
the CPU's frequency driver, governor and boost, swap, and the memory modules (from the list M0 saves);
it does not start the campaign until the module list, the CPU's temperature sensor and its energy
counter are there (`complete_machine_record`). Every step: the CPU's mean and busiest clock, its
hottest moment, the disk's, the least free memory, what was swapped, and the CPU's energy.
FINAL_REPORT.md: "What ran, and where" and "The machine over the run".

### M0. The machine (before anything else)

1. Power off and unplug. Fit the two memory modules in the two slots the board's manual names for
   two channels; mount the new cooler as its instructions say.
2. In the BIOS: the memory at its default speed (no EXPO or XMP profile: an overclocked profile can
   pass a test and fail on day four); CPU power and boost at their defaults; the integrated
   graphics' memory (UMA frame buffer) at its minimum. Both modules must be listed.
3. In Ubuntu: both modules seen, at one speed, and their list saved for the campaign's record (it
   keeps size, type, speed, maker and part number; not the serial numbers):

       free -g
       sudo dmidecode -t memory | grep -E "Locator|Size|Speed" | grep -v -i "no module"
       sudo dmidecode -t memory > ~/gsq/dmidecode-memory.txt

4. The memory test, with nothing else running (1-2 hours; 85% of the free memory, twice):

       sudo apt install -y memtester
       sudo memtester $(( $(awk '/MemAvailable/ {print $2}' /proc/meminfo) * 85 / 100 / 1024 ))M 2 2>&1 | tee ~/gsq/memtester-v61.log
       sudo journalctl -k -b | grep -i -E "mce|machine check|hardware error|edac" | tail

   Every memtester line "ok" and no machine-check line. Anything else: stop here and send the log.
5. The CPU's energy counter, readable for the campaign (until the next reboot: after a reboot, this
   again before `go.sh --resume`). It lets every step record the CPU package's energy; on a machine
   for this work alone that is harmless (the counter is root-only by default because other users
   could learn something of a program's activity from it):

       sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj
       cat /sys/class/powercap/intel-rapl:0/energy_uj        # a number, read without sudo

   If the file does not exist, this kernel has no such counter: nothing to do (energy is then not
   recorded, and the check says so).
6. Nothing to change in any configuration: threads and samtools sort's budgets follow the machine at
   each start (32 GB: 6 GB of sort beside the aligner, 12 GB alone; 60 GB or more: 16 GB and 32 GB).
   v61 records its machine at its first start (`/data/gsq/v61/hardware.json`, and the check's record).

### M1. Unpack 5.11.13 (2 minutes)

    cd ~/Downloads && sha256sum gl1-seq-5.11.13.tar.gz
    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.11.13.tar.gz -C ~/gsq/gl1seq && cd ~/gsq/gl1seq/gl1-seq-5.11.13

v61's engine is built from this folder (the source of 5.11.0's engine, 5.8.0, unchanged) by the
setup of M3, for this CPU, with its tests; the check of E12 and the whole of v61 use that one build.
The folders of earlier releases can stay; nothing runs from them.

### M2. Space (a few minutes)

v61 needs about 420 GB free on the disk at its peak (its check stops it with less), and E12 alone
(M3) 180 GB. v59 (250 GB) and v60 (419 GB) are archived: their results stay in their `results/`
folders and archives; their large files (BAM files, subsamples, VCFs: every file of 100 MB or more
outside `results/`) and their sort scratch can go:

    df -h /data/gsq
    du -sh /data/gsq/* ~/gsq/* 2>/dev/null | sort -h | tail -15
    bash ~/gsq/gl1seq/gl1-seq-5.11.13/bench/v4/free_campaign.sh ~/gsq/v59.json     # shows what goes; type YES
    bash ~/gsq/gl1seq/gl1-seq-5.11.13/bench/v4/free_campaign.sh ~/gsq/v60.json     # type YES
    df -h /data/gsq

The downloads (`/data/gsq/data`), the reads (`/data/gsq/reads`: NA12878's cannot be made again
without downloading its CRAM), the references (`~/gsq/ref`) and the tools are not touched. If the
check of M4 still stops on space with at least 360 GB free, v60's own settings will do (it ran to
its end with 399 GB free): set `"min_free_gb_work": 250` and `"min_free_gb_sort_tmp": 50` in
`~/gsq/v61.json` and run `go.sh` again.

### M3. E12 alone on the real data (about 3½ hours with its setup)

    bash bench/v4/go.sh --check-e12

The setup first (the engine built and tested in the new folder, 10-20 minutes; every download and
tool build found and kept), then, in tmux session `gsq61check` and a campaign of its own
(`~/gsq/v61check.json`, `/data/gsq/v61check`): the machine check, the smoke cases, the references,
and E12: the 17% subsample, its original analysis, the rearrangement (full recomputation, gl1-seq
under both rules) and the move after the move from gl1-seq's outputs (full recomputation, gl1-seq
under both rules). The window and the log end with the verdict:

    === verdict over the stages of this run:
    PERFECT: 3 update runs, 6 arms finished; all 4 gl1-seq arms exact at their first run; nothing failed, confirmed or run again

    GSQ_CAMPAIGN=v61check bash bench/v4/go.sh --status     # any time: what is done, and the verdict so far
    tail -f /data/gsq/v61check/campaign.log

Its results go to `~/Downloads/gl1seq-v61check-final-DATE/`: send the `.tar.gz`. If the verdict is
not PERFECT, do not start v61: send the archive. When it is PERFECT, free its files for v61:

    bash bench/v4/free_campaign.sh ~/gsq/v61check.json      # type YES

### M4. v61 (about 5 days)

    bash bench/v4/go.sh

It writes `~/gsq/v61.json`, checks the machine (and stops, saying what to run, until the module list
fits the machine and the CPU's sensor and energy counter can be read: `complete_machine_record`) and
starts tmux session `gsq61`: every stage once, in
one pass, with one engine build: check, smoke, references, plans, the pilot (every arm of E1 on a 1%
subsample: an inexact gl1-seq arm, a failed arm or a failed evaluation stops the campaign there,
within its first five hours: `pilot_problems_stop`), original, reports, E9, E1, E2, E6, E5, E4, E10,
E12, E11, E3, E7, then the report, FINAL_REPORT.md with the machine and the verdict, the results
archive, and `~/Downloads/gl1seq-v61-final-DATE/`. No final pass follows.

    bash bench/v4/go.sh --status        # "so far: PERFECT: ..." or "so far: NOT PERFECT: ..." and what
    tail -f /data/gsq/v61/campaign.log
    tmux attach -t gsq61                # leave with Ctrl-b d

While it runs: nothing else on the machine (every arm is timed); no change to the BIOS, the memory,
the cooling or the time zone; no edit of the scripts; no sleep. After a power cut: the energy counter
again (M0 step 5; the check stops the campaign until it is readable), then `bash bench/v4/go.sh
--resume`, which goes on from the last finished step. If
the status says NOT PERFECT, send it: what it names decides whether v61 goes on or stops for a fix. A
v61 that stopped for a fix starts again from nothing, so that the campaign the paper reports ran once
with one release:

    tmux kill-session -t gsq61; rm -rf /data/gsq/v61 ~/gsq/sorttmp/v61; rm -f ~/gsq/v61.json
    bash bench/v4/go.sh             # from the fixed release's folder

Time: v60's stages took 4.8 days in its first pass and its final pass added about 11 hours of arms
(AirLift, the lift-overs on normalised input, E12's second step); v61 runs all of them once, about
5.2 days at v60's speed. Memory in two channels and a cooler CPU shorten the aligner's stages; by how
much, v61 measures.

### M5. What to send

`~/Downloads/gl1seq-v61-final-DATE/`: the `.tar.gz` (measurements only: no reads, alignments or
calls), with FINAL_REPORT.md (the machine, the verdict, the machine over the run), V4_RESULTS.md and
the figures beside it.

## L. v60: the campaign after the review (gl1-seq 5.11)

v59's headline update was built wrongly: it masked all 24 intervals of FixItFelix's `duplicated.bed`,
the false copies and the twelve true loci they duplicate. No published reference does that. v60
replaces it and adds what an outside review of the paper asked for (CHANGES.md 5.11.0 has every item):

* **Updates from published references.** `grc-v2` is the difference between the GRCh38 analysis set
  and GIAB's masked copy of it, second release (the T2T Variants team's 12 intervals: false
  duplications and contamination), found base by base and checked against that list; `grc-v1`, the
  first release; `grc-v1+grc-v2`, the second reached from the first (E6); `chm13-maskedY`, T2T-CHM13v2.0
  to its analysis set with chrY's pseudoautosomal regions masked (E11, another assembly). The
  rearrangement and the major-allele updates stay as constructed updates and are called so.
* **Calls reused only where the caller could not have read a changed base** (`call/bcftools-mpileup/6`,
  the reach check; DESIGN §3.2), with an arm that switches the check off beside it.
* **Reads bound to their analysis**: every update checks the read files against the original
  analysis' record of them.
* **Accuracy measured**: HG002 and HG005 in the cohort (unrelated genomes, from their published FASTQ
  files), scored against GIAB v4.2.1 and, for HG002, the medically relevant genes benchmark; scores
  over the whole benchmark and in strata (where alignments changed; the true loci of the masked
  copies); the analysis on the old reference scored beside the one on the new.
* **Stronger competitors**: region re-mapping that also takes the partner loci with 5-kb flanks
  (`region_remap_wide`), BCFtools/liftover, and lifted calls compared as normalised variants.
* **The alignment rules side by side** on the headline update (`/3`, `/4`, `/7`, `/8`), successive
  moving updates (E12), targeted cases (E7), the planner's estimate from pairs drawn across the input.
* **A CRAM-only archive** (E10; DESIGN §4.2a): the original BAM kept as CRAM, decoded and put back
  to the original's bytes (`gl1seq bam-restore`), checked against the BAM's digest at every decode;
  the pairs read from the alignment with their names' endings and their reads digest checked; both
  routes timed from CRAM to CRAM. If the CRAM does not give the BAM back, E10's arms are not run,
  the report says why, and the other stages go on (`"e10_required": true` stops the campaign there).
* **The disk in a known state before every timed arm** (L2).

### L1. Start (v59 stopped; nothing else running)

    cd ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.11.9.tar.gz && cd gl1-seq-5.11.9
    bash bench/v4/go.sh

`go.sh` sets up (about 30-60 minutes: the engine built and tested for this CPU; bcftools with the
liftover plugin, left out with a note if it does not build; about 4 GB of new references, lists and
truth sets, each into its own new folder with its SHA-256 recorded; the new updates; HG002's and
HG005's FASTQ files, 105 GB, unless `GSQ_PREFETCH=no`), writes `~/gsq/v60.json`, checks the machine
and starts the campaign in tmux session `gsq60`. Everything v59 downloaded or built is found through
`/data/gsq/data/sources.lock.json`, `~/gsq/tools/tools.json` and `~/gsq/ref/updates.json` and used
again; v59's own work folder (`/data/gsq/v59`) is not touched and can be removed when its results
are packed (`bash bench/v4/pack_results.sh ~/gsq/v59.json`, then `bash bench/v4/free_campaign.sh`).

    bash bench/v4/go.sh --status     # what is done, what runs
    bash bench/v4/go.sh --resume     # after a stop, a fix or a power cut
    tail -f /data/gsq/v60/campaign.log

About 4 days on the Ryzen (32 threads). The results archive is written at the end:
`/data/gsq/v60/gl1seq-v60-results-DATE.tar.gz` (`bash bench/v4/pack_results.sh ~/gsq/v60.json` any time).

### L4. A campaign started with 5.11.0: the final pass that completes it (5.11.7)

v60's first days on real data showed two things in 5.11.0 that the stand-in had not. Neither is
worth stopping a running campaign for; both are put right by one pass when it has ended.

* **The wide region re-mapping arm** (`region_remap_wide`) could not read FixItFelix's own
  `duplicated.bed`, whose columns are separated by spaces (the engine's reader takes tabs; the pilot
  stage warned: `bad BED line chr11 1944210 2040431`). The campaign records that arm as failed for
  NA12878 and for HG002 and goes on; no other arm reads the list through the engine (5.11.1).
* **Call sets were scored as each tool wrote them.** bcftools call writes an indel with the whole
  repeat it lies in as REF (`CAAAAAAA` to `CAAAAAA`), and rtg vcfeval takes two records whose REF
  alleles overlap for variants that cannot lie on one haplotype. BCFtools/liftover writes the trimmed
  form (`CA` to `C`), so the lifted calls, 99.96% of them full recomputation's alleles, scored F1
  0.9902 where full recomputation scored 0.9886. From 5.11.2 every call set is normalised against
  its own reference before it is scored (`bcftools norm -f REFERENCE -c x`), and the scores the
  campaign gave the files as written stay in the record beside the new ones.
* **Lifted calls that state no variant were counted as calls.** Where the new reference has the
  sample's allele, a lift-over tool swaps REF and ALT and writes the genotype 0/0; 5.11.0 counted
  those records among the lifted alleles (1.1-1.4 million "only in the arm" for `major-snv` and
  `major`). From 5.11.3 they are counted on their own, and the pass compares the finished lift-over
  arms again without running them.
* **E12's gl1-seq arms could not start.** E12 analyses the same keyed 17% subsample as E5, and E5
  removes that analysis' BAM when its runs are done; E12 found the analysis done and its BAM gone,
  and both gl1-seq arms of its first step failed at the merge (`cannot open ...NA12878.f0.17.old.bam`),
  so its second step did not run. From 5.11.4 E12 maps the subsample again when one of its arms
  still has to run from it (the same records), and the pass runs E12's missing arms: about two
  hours. Full recomputation's first step is kept as recorded.
* **The paper's second review asked for more** (5.11.5). The pass also runs three arms that v60's
  configuration does not name (the campaign adds them after the arms they vary): CrossMap and
  BCFtools/liftover on calls normalised on the old reference before the lift-over and on the new one
  after it (CrossMap 0.7.3 rebuilds an indel's REF from its first base, so the form of the input
  decides what comes out), and the wide region re-mapping with gl1-seq's own call plan, on E1's
  headline update and on HG002. The report adds the records rtg cannot assess and every method's
  scores without them, the partner loci interval by interval with their genes (setup.sh fetches
  GENCODE's annotation, about 50 MB), and the audits bounded by class. About an hour more.
* **One policy for records outside the VCF alphabet** (5.11.6, the third review). HG002's calls hold a
  record whose REF carries one of GRCh38's IUPAC codes (`chr3:16902879 TGTGBG`: bcftools call copies
  the reference's letters into REF, which the VCF specification does not allow), and BCFtools/liftover
  stopped there without output. From 5.11.6 such records are set aside before any lift-over tool reads
  the calls and before any call set is scored, counted and listed with their positions (report:
  "Records outside the VCF alphabet"), and left out of every method's evaluable subset. HG002's
  BCFtools/liftover arm runs again on that input; a lift-over arm that finished on calls holding such
  records runs again without them, and one whose input held none stands as it is. The report also
  gives what the exclusion takes out of each stratum and each partner interval.

* **AirLift** (5.11.7, the third review: its omission was justified too strongly). The pass runs
  AirLift's published pipeline (github.com/CMU-SAFARI/AirLift, commit 038a558: `run_pipeline.sh`,
  which lifts reads with FastRemap) as one more arm, after LevioSAM2, on E1's `grc-v2` and
  `rearrange` and on HG002's `grc-v2` (`airlift_updates`; AirLift asks for an exact chain, which
  splits at every changed base, so the updates of scattered substitutions are outside its design).
  setup.sh installs its programs in an environment of their own with AirLift's pinned versions
  (bwa 0.7.18, fastremap-bio 1.0.0, seqtk 1.4; `~/gsq/v4airlift`). Its region steps are written again
  in `bench/v4/airlift.py` with its scripts' arithmetic; what the campaign changes, and why, is listed
  there and in the report's section "AirLift". The update's preparation (the regions around the exact
  chain's gaps, placed on the old reference by `bwa aln -n 0.08`, the similar and retired regions) is
  shared by the samples and kept apart from each run's time, as LevioSAM2's chain index; bwa's index
  of the old reference is made once (about an hour, 5 GB of memory). For `rearrange`, whose arms all
  finished and whose full recomputation's BAM was therefore removed, full recomputation's BAM is made
  again before AirLift runs (about 1.8 hours, outside every arm's time), so that AirLift's records can
  be compared with it; the report says whether it is the first run's, record for record, by digest.

When the campaign has ended, one command does all of it (`go.sh --final`):

    cd ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.11.9.tar.gz && cd gl1-seq-5.11.9
    bash bench/v4/go.sh --final

It refuses to start while the campaign runs. It sets up what is missing (AirLift's environment,
GENCODE's annotation; no read sets are downloaded), checks, and starts in tmux session gsq60 the
stages `pilot e1 e12 e3`: the pilot first, so that every arm added since the campaign started runs
on the 1% subsample before the whole genomes (AirLift's preparation, bwa's index included, is made
there); then the arms that failed or were added, with their evaluations; every arm that finished
is kept as recorded and not run again, and what the failed arms need was kept for them (full
recomputation's BAM of an update stays while an arm of that update has failed, and so do HG002's
original analysis and reads). Every call set of E1 and E3 is normalised and scored again, which runs
rtg and nothing else. Then the report (V4_RESULTS.md), the final report for the paper
(`final_report.py`: FINAL_REPORT.md, which lists every arm that failed or was left out, with the
reason, every arm of E1 and E3 against full recomputation and the truth, AirLift, and what the pass
corrected), the results archive, and a folder `~/Downloads/gl1seq-v60-final-DATE/` with the archive,
both reports and the figures: send the archive. About twelve hours on the Ryzen (eleven to fourteen):
E12's missing arms two, the arms of 5.11.5 and 5.11.6 about three, AirLift's three runs with their
calls about two, bwa's index one to one and a half, `rearrange`'s full recomputation once more
nearly two (its mapping took 1.84 h in v60), the pilot's new arms half an hour, and the scoring of
every call set again about one.
`GSQ_FINAL_STAGES="e1 e3" bash bench/v4/go.sh --final` runs other stages the same way.

**Keep the 5.11.0 folder until then, and do not run `repoint.py`.** `~/gsq/v60.json` names the engine
that 5.11.0 built (`tools.gl1seq`), and the later scripts run that same binary, so the whole campaign
stays on one engine build. 5.11.1 to 5.11.9 change no engine source; the engine `go.sh` builds in
the new folder is not the one the campaign uses. A campaign that stops before its end is resumed
from the newest folder (`bash bench/v4/go.sh --resume`): its scripts read the same records.

### L5. What the stage after the aligner waits for (5.11.2)

When a step's aligner ends, a stage of some minutes follows that sorts, merges and writes the BAM. In
v59 it took from 3.3 to 8.9 minutes for the same CPU time, and its 72-179 MB/s were read as the rate
of a disk that had not been trimmed (L2). v60 trims the disk before every arm: its test file is
written at a median of 5.7 GB/s, and the stage is no shorter (282 s for the work that took 197 s on
v59's first day). So the cause was not found, and from 5.11.2 every pipeline step records what the
kernel says that stage waited for: the megabytes per second read and written, the time a request to
the disk took and its size, the requests in flight, the threads the machine kept busy, the share of the stage
in which tasks were stalled on I/O, the thread of the step that used the most CPU, and the kernel
threads that did (V4_RESULTS.md, "What the stage after the aligner waited for"). A stage that a
disk holds back shows requests of tens of milliseconds, many in flight and tasks stalled most of the
time; one that a single thread holds back shows requests answered at once and that thread at a
whole core.

A campaign that was started with 5.11.0 does not record this. It can be watched from outside,
without touching it, by one file that needs nothing else of the release:

    tmux new -d -s gsqwatch "python3 -I ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/stagewatch.py /data/gsq/v60"
    python3 -I ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/stagewatch.py --show /data/gsq/v60     # the stages so far

It reads a few hundred small files of /proc and /sys every two seconds while an aligner runs or a
stage is on, and every five seconds otherwise (well under a thousandth of one core), and appends one
line per stage to `/data/gsq/v60/results/stage_watch.jsonl`, which the report and the results
archive take up. It follows a campaign that is stopped and resumed; `tmux kill-session -t gsqwatch`
stops it.

What stops the campaign, and what does not. A gl1-seq arm that is not exact stops it, and so does a
failed check (an audit, a digest, the tile control): those are findings, and the files are kept to
be looked at. An error nobody planned for (a tool that fails on data the stand-in does not have, a
bug) stops it only in the stages the others build on (the setup stages, `original`, `e1`). In the
others (`e9 e2 e6 e5 e4 e10 e12 e11 e3 e7`) the error is written to `results/stage_errors.json` and
to the top of the report, the campaign goes on with the next stage, and at the end it names the
stages to run again: `bash bench/v4/go.sh --stages "e11 report"` once the cause is fixed. A competitor
that fails is recorded on its own row, as before.

### L2. The disk (once, one line)

A campaign writes and deletes about a terabyte a day. A solid-state disk that is not told which blocks
are free (TRIM) soon sees itself as full: it can lose its fast write cache and copy deleted data
around on every write. Ubuntu trims once a week, which a campaign outruns in a day. v60 puts the disk
in a known state before every timed arm, outside the arm's time and the same for every arm: it trims
the file systems it writes to, writes a 2-GiB test file with O_DIRECT to measure the write rate,
waits while the rate is below `disk_min_write_mb_s` (300), and records the rate and the disk's
temperatures with the arm (V4_RESULTS.md, "The disk under the arms").

5.11.0 said here that v59's 72-179 MB/s in the stage that writes the BAM were such a disk. v60 does
not bear that out: before its first 44 arms the trimmed disk wrote its test file at 313-6,253 MB/s
(median 5,695), and the stage took as long as it had late in v59. Trimming stays, because it gives
every arm the same measured start; what the stage waits for is measured from 5.11.2 (L5).

The trim needs root. This line lets your user run `fstrim`, and nothing else, without a password:

    echo "$USER ALL=(root) NOPASSWD: /usr/sbin/fstrim" | sudo tee /etc/sudoers.d/gsq-fstrim
    sudo chmod 440 /etc/sudoers.d/gsq-fstrim && sudo visudo -cf /etc/sudoers.d/gsq-fstrim
    sudo -n fstrim -v /        # the test: it must answer without asking for a password

Without it the campaign still measures and waits, and the check stage says that it may not trim
(`"fstrim": false` in the configuration turns the attempt off). To see a disk's cache size and its
rate once the cache is used up, on the idle machine:

    python3 -I bench/v4/disk_probe.py /data/gsq --gb 200 --trim     # 200 GB in 1-GB steps, then removed

A bare M.2 disk on an open board runs hot (v59's read 69 °C on one sensor at rest); a clip-on
heatsink is cheap insurance, and the report gives the hottest reading of every arm.

### L3. Stages and time (Ryzen 9 8945HX, 32 threads; estimates from v59's measurements)

| stage | what | time |
|---|---|---|
| check, smoke, references, plans | machine, tools and disk; a synthetic update end to end; indexes and tiles of 9 references (GRCh38's old one is reused); plans | ~2.5 h |
| pilot | every arm of every E1 update on a keyed 1% subsample | ~1 h |
| original | NA12878 on the old reference, with its reach file and reads record; the stock-minimap2 control | ~4.5 h |
| e9 | the planner's two estimates | minutes |
| e1 | NA12878: grc-v2 (full, gl1-seq, three further rules, no-reach, six competitors, accuracy by stratum), rearrange, major-snv, major | ~1.3 days |
| e2 | replicates: gl1-seq arms twice more, grc-v2's full arm twice more | ~7 h |
| e6 | grc-v1, then grc-v2 from its outputs | ~5 h |
| e5, e4 | coverage and thread scaling on keyed subsamples | ~5 h |
| e10 | the CRAM-only archive: CRAM 3.0 and 3.1 written and read, the round trip, both routes from CRAM to CRAM on grc-v2 | ~4 h |
| e12 | a move after a move, on a 17% subsample, both rules | ~1.5 h |
| e11 | NA12878 on T2T-CHM13v2.0, and its maskedY analysis set | ~5.5 h |
| e3 | HG002 (with competitors and both truth sets), HG005, HG00096, NA19240 | ~1.1 days |
| e7 | 200 adversarial updates, the targeted cases | ~3 h |
| report | `results/V4_RESULTS.md`, `v4_campaign.json`, figures | seconds |

To run part of it: `bash bench/v4/go.sh --stages "e1 report"`. To leave a stage out, name the others.

One command sets everything up and runs the whole benchmark for the paper, and can be stopped and
started again at any point: `bash bench/v4/go.sh`. This page is the exact sequence, on a new machine
from scratch (A) or on the mini PC that ran 4.1 (B); D runs engine 5.1's rule on a 5.0 campaign's data
(gl1-seq 5.3.0), E engine 5.2's (5.4.0), F engine 5.3's opt-in `/8` (5.5.0). G is the whole campaign
from scratch with gl1-seq 5.7.0 (engine 5.5) on a 32-thread, 48-GB machine with NVMe disks, and H the
mini PC's next steps with 5.7.0 once its running E1 has finished. From 5.7.0 the campaign takes its
threads and memory budgets from the machine it runs on, each time it starts (`bench/v4/hw.py`).
gl1-seq 5.8.0 adds to the genome suite only (genes compared across genomes, a local mirror of the
chain): `bench/`, the engine (5.5) and every arm are 5.7.0's, so either release runs G and H with the
same results; the commands below unpack 5.8.0, and a machine already on 5.7.0 stays on it.

What it measures, on one machine with one resource rule for every arm (README.md here and
`engine/DESIGN.md` §6-7 say why each choice is fair): for NA12878 at 30× and every update, the
time, CPU, memory and energy of full recomputation, of gl1-seq and of the competitors (LevioSAM2,
CrossMap on BAM and on VCF, FixItFelix-style region re-mapping), and whether each output equals
full recomputation record for record (gl1-seq must; the others are scored by how much they differ);
replicates, the planner, a cohort, thread and coverage scaling, successive corrections, 200
adversarial updates and every audit pooled.

**What 5.0 changes** (CHANGES.md). The alignment rule is `align/minimap2-sr/5` (`zone_rule: local`,
`engine/DESIGN.md` §2.7): a pair whose candidates have an occurrence in a zone is re-mapped only when
an occurrence near a change could join a chain, instead of whenever one exists; on NA12878 under
FixItFelix, 13.2 of the 16.7 million pairs 4.1 re-mapped were of the second kind. And merge writes
the BAM and its index itself (`merge_bam_output: true`, §4.5): old compressed blocks whose records
are unchanged are copied instead of compressed again, which was three quarters of the CPU after the
re-mapping. Every arm still ends with a comparison against full recomputation, record by record and
call by call, and now also compares the engine's index with `samtools index`. From 4.2, unchanged:
variants are called many 5-kb tiles per bcftools run (`call/bcftools-mpileup/5`, bcftools
1.21-gsq-b1, built by setup), each tile from a new process's state; the original analysis maps with
minimap2 2.28-gsq-ht4. A 5.0 campaign has its own configuration (`~/gsq/v50.json`), work folder
(`/data/gsq/v50`), sort scratch (`~/gsq/sorttmp/v50`) and tmux session (`gsq50`), and leaves the
4.x campaigns' files alone.

## K. (superseded by L: E10 is a stage of v60) After v59: a CRAM-only archive (E10)

E10 measures what an archive that keeps only CRAM gets from gl1-seq (engine/DESIGN.md §4.2a, §7;
`pilot/BIOBANKS.md`): the original BAM as CRAM 3.0 and 3.1, sizes and times, the round trip record
for record; then, for FixItFelix, gl1-seq from CRAM to CRAM (the pairs read from the alignment, the
FASTQ files' reads digest checked) against full recomputation from CRAM to CRAM (the FASTQ rebuilt
with samtools collate and fastq, as archives do). It runs on v59's work folder, after v59, with
nothing else running: about 3.5-4 hours on the Ryzen, and about 300 GB of free space at its peak
(the first pass of the pairs from the alignment writes about the reads' uncompressed size to the
sort scratch, removed as it is read).

### K1. When v59 has finished (go.sh --status: the report stage done)

    cd ~/gsq/gl1seq && tar xzf ~/Downloads/gl1-seq-5.11.9.tar.gz
    bash ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/setup.sh ~/gsq /data/gsq ~/gsq/v59.json   # the new engine; tools reused
    python3 -I ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/repoint.py ~/gsq/v59.json

### K2. Run E10 and the report (tmux, so that it survives a closed terminal)

    tmux new -s gsq59e10 "~/gsq/venv/bin/python3 -I ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/campaign.py --config ~/gsq/v59.json e10 report 2>&1 | tee -a /data/gsq/v59/campaign.e10.log"

It stops at once, before any timed arm, if the CRAM does not give the original BAM's records back in
order (results/e10_cram.json, `archive.roundtrip`). Results: the E10 section of
results/V4_RESULTS.md, figure results/figures/e10_cram.svg, and results/e10_cram.json.

### K3. The pilot kit end to end, on a 1% CRAM (about 30 minutes; after K2)

The pilot kit (`pilot/README.md`) runs the campaign's code on an institution's CRAM files. This
step runs it once before the release, on real tools. The input is a CRAM made like an archive's from
the campaign's 1% subsample, and the update is the campaign's FixItFelix update, whose indexes
already exist. It writes only into /data/gsq/pilot-test, plus the reference's calling tiles (the same
bytes again) and a small `*.gsq-seqcol.json` beside each of the two references.

    K=~/gsq/gl1seq/gl1-seq-5.11.9; PY=~/gsq/venv/bin/python3; T=/data/gsq/pilot-test; mkdir -p $T/in
    tool() { $PY -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["programs"][sys.argv[2]])' ~/gsq/tools/tools.json $1; }
    # a CRAM like an archive's: the 1% pairs aligned by stock minimap2, sorted, written against the old reference
    $(tool minimap2) -ax sr -t 32 -R '@RG\tID:T0001\tSM:T0001' ~/gsq/ref/old.fa.v4.mmi \
        /data/gsq/v59/subsamples/NA12878.f0.01_1.fq.gz /data/gsq/v59/subsamples/NA12878.f0.01_2.fq.gz \
      | $(tool samtools) sort -@ 8 -m 1G -O cram --reference ~/gsq/ref/old.fa -o $T/in/T0001.cram -
    $PY -I $K/pilot/pilot.py init --config $T/pilot.json --work $T/work --tools ~/gsq/tools/tools.json \
        --updates ~/gsq/ref/updates.json --update fixitfelix --sample T0001=$T/in/T0001.cram --institution "gl1-seq release check"
    tmux new -s gsqpilot "$PY -I $K/pilot/pilot.py run --config $T/pilot.json 2>&1 | tee -a $T/pilot.log"

When it ends, `$PY -I $K/pilot/pilot.py status --config $T/pilot.json` should show
`T0001 reads original archive update verify; fixitfelix exact`. Send $T/work/PILOT_REPORT.md and
$T/work/results/*.json: they hold NA12878's digests and times, and NA12878 is a public sample.

## J. A new machine, one command, from nothing (5.11.13: ends in v61)

With 5.11.13 the same command ends in v61 (`~/gsq/v61.json`, tmux `gsq61`, `/data/gsq/v61`); the names below are
those of 5.11.9, which ended in v60. Section M says what v61 is and what to do before it: its check
waits for the memory modules' list and the energy counter (M0, steps 3 and 5), and says so.

v60 (section L: what it measures; every arm with one engine build, a difference counted only when it
comes back), on the Ryzen mini PC (32 threads, 32 GB, one 2 TB NVMe disk), from a fresh Ubuntu, with
gl1-seq 5.11.9 (engine 5.8.0; CHANGES.md). One command does the rest: the system packages, the
tools, every download with its SHA-256 lock, the reads, the updates, the setup and the campaign.
Add the sudoers line of L2 once the system is up, so that the campaign may trim its disk.

### J0. Before you start (10 minutes)

- Ubuntu 22.04 or 24.04, your user (the same name as on the mini PC, `pc`, if you will copy data
  from it with `--copy-from`), connected to the internet, on a power supply you trust for days of
  full load.
- Cooling: the board's heatsink needs a 120 mm fan on it (a bare board has none of its own; without
  it the CPU throttles within minutes), and the setup must stay as it is for the whole campaign: the
  arms are compared by their times, and the check stage and every step record the CPU temperature.
- In the BIOS: CPU power and boost at their defaults; the integrated graphics' memory (UMA frame
  buffer) at its minimum, so that about 31 GB is free for the campaign (`free -g` shows the total).
- Space, at the campaign's peak: the downloads about 260 GB (the 1000 Genomes panel's annotated
  sites 23 GB, the references, the CRAMs: NA12878's until its reads are written, two cohort
  samples'; HG002's and HG005's FASTQ files, 105 GB), the reads 60 GB (and a cohort sample's 60 GB while it runs), `~/gsq` about 200 GB (tools,
  references, indexes, sort scratch), the runs about 450 GB (each update's BAM files go when its
  comparisons are done): about 0.9 TB. The script checks it before anything is downloaded. On one
  2 TB disk nothing needs doing. On two 1 TB disks, Ubuntu on the first: mount the second at `/data`
  (`lsblk -f` names it; a new or emptied one formatted with `sudo mkfs.ext4 -m 1 /dev/nvme1n1p1`,
  which erases it, then an `/etc/fstab` line and `sudo mount /data`) and add `--downloads ~/gsqdata`,
  which keeps the downloads on the first disk (`/data/gsq/data` links to it).

### J1. The command

Put `gl1-seq-5.11.9.tar.gz` in `~/Downloads`, open a terminal and run:

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.11.9.tar.gz -C ~/gsq/gl1seq && bash ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/fresh_start.sh --memtest

It asks for your password once (sudo) and then needs nothing from you. In order, each part skipped
when it is done, so the same command continues after any stop:

1. With sudo: the system packages; `/data/gsq` owned by you; sleep and suspend off; a 16 GB swap
   file as a safety net when there is less swap, with `vm.swappiness = 10` (the page cache gives way
   first); with `--memtest`, memtester over 24 GB twice and the kernel's machine-check log (1-2 h;
   an error stops here: such a machine cannot give days of exact runs).
2. In tmux session `gsqboot` (the command attaches to it; leave with `Ctrl-b d`, come back with
   `tmux attach -t gsqboot`; log `~/gsq/fresh_start.log`): the Python environment; the data stage
   (`bench/home/campaign.py tools fetch fastq updates`: samtools, bcftools and minimap2 built from
   source; GRCh38, FixItFelix's regions, the 1000 Genomes panel, NA12878's 30x CRAM, the GIAB truth
   and GENCODE, each download in its own new folder and its SHA-256 recorded in
   `/data/gsq/data/sources.lock.json` and checked on every later run; NA12878's pairs from the CRAM;
   the updates); hours to a day, depending on the connection.
3. `go.sh`: setup (Rust, the engine built for this CPU with its unit tests and its inflate and
   minimizer conformance checks, the competitors' environment, bcftools-gsq and the reporting
   minimap2 builds; 30-60 min), `~/gsq/v60.json` (threads, memory budgets and thread-scaling points
   from this machine at every start: 32 threads, samtools sort 6 GB beside the aligner and 12 GB
   alone, points 6, 12, 19, 25 and 32), the machine check, and the campaign in tmux session `gsq60`:
   the smoke run, the references and indexes, the original analysis, the pilot on a 1% subsample,
   then E1-E7 and the report (about 3-4 days).

To copy the downloads and the reads from the mini PC instead of downloading them (an hour or two
on a wired network instead of most of a day; nothing timed may run there meanwhile): add
`--copy-from pc@MINIPC` (its address, as `pc@192.168.1.20`; ssh asks for its password in the tmux
window). The tools, the updates and everything after them are made on the Ryzen either way. `--no-swap` leaves swap as it is;
`--energy` lets the campaign read the CPU's energy counter (until the next reboot); `--force-space`
goes on below the space estimate.

### J2. Memory: 32 GB is enough

The 5.0 campaign ran every stage on the mini PC's 32 GB: its largest steps held 21-26 GB (full
recomputation's map and sort 21.8-23.5 GB, a gl1-seq arm 20.8-22.4 GB, the major update's prep
25.9 GB, rtg vcfeval up to 26.3 GB). With 32 threads minimap2's batches and the engine's buffers
take about a gigabyte more, so 5.10 gives a 32-GB machine with more than 24 threads 6 GB of sort
beside the aligner instead of 8 (both arms alike; a sort that needs more writes temporary files),
which keeps a gl1-seq arm that re-maps nearly every pair (classify, minimap2, a full sort and merge
at once) near 27 GB. The swap file is for the unexpected; the check stage records the memory, and
every step records its peak. With 64 GB installed the same configuration takes 16 GB of sort.

### J3. Watching, stopping, resuming, results

    bash ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/go.sh --status     # what is done, what runs, free disk
    tail -f /data/gsq/v60/campaign.log                           # Ctrl-c stops only the watching
    tmux attach -t gsq60                                          # leave with Ctrl-b d
    python3 -I ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/stop_campaign.py ~/gsq/v60.json   # stop on purpose
    bash ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/go.sh --resume     # after a stop or a power cut
    bash ~/gsq/gl1seq/gl1-seq-5.11.9/bench/v4/pack_results.sh ~/gsq/v60.json          # results, any time

Nothing else should run on the machine until the report: every arm is timed. If a gl1-seq arm is not
exact, I4 below says what happens and what to send. At the end, send
`/data/gsq/v60/gl1seq-v60-results-DATE.tar.gz` (measurements only: no reads, alignments or calls).

## I. The paper's campaign with 5.9.1: v59, from scratch, one engine build

(On a new machine with 5.10.0, J above does all of I in one command.)

The paper's numbers come from one campaign run from start to end with one engine build, on one
machine: v59 (`~/gsq/v59.json`, work folder `/data/gsq/v59`, sort scratch `~/gsq/sorttmp/v59`, tmux
session `gsq59`). The 5.0 campaign (v50) stays as it is, for comparison; nothing of v59 reads its
results. The downloads, the reads, the references, the updates and the minimap2 indexes are shared
(an index is reused when it is complete and current), so v59 starts with the original analysis.

What 5.9.0 changes (CHANGES.md): a difference counts only when it comes back (a gl1-seq arm that is
not exact makes full recomputation run once more, and the arm too when the second full run agrees
with the first; the report shows every run); `gl1seq diff-reads` names the reads behind any
difference, in any order, and each inexact arm and its full arm keep their BAM files; full
recomputation's replicate is checked against its first run (the aligner's reproducibility on the
machine); classify refuses adjacent read pairs of one name (minimap2 would map them as one
fragment); with AVX2 (setup builds for the CPU) the sketch takes 39% fewer instructions. The rules,
the reporting build and every file format are 5.7.0's. 5.9.1 (engine 5.6.1) fixes one thing: an
arm's assembly opened all of its streamed calls' batch files at once, which on a whole genome is more
than the usual limit of 1,024 open files; it now keeps 64 open, and the campaign raises its own
limit at each start (I6 for a 5.9.0 run that stopped there).

### I0. Is the machine reliable? (about 2 hours, once, before the timed runs)

An arm is compared with full recomputation record for record, so a machine that corrupts a run (a
memory error under days of full load, heat) shows up as a difference. Before days of timed runs,
check the memory and the kernel's record of hardware errors, with the machine otherwise idle:

    sudo apt install -y memtester
    sudo memtester 24G 2 2>&1 | tee ~/gsq/memtester.log      # about 1-2 h on 31 GB; every line "ok"
    sudo journalctl -k | grep -i -E "mce|machine check|hardware error|edac" | tail

Any failed memtester line, or a machine-check line, means the machine is not fit for the campaign
(reseat or replace the memory, and check the cooling) — send the output for review. Then check that the fan
and vents are clear: the campaign records each step's highest CPU temperature (`provenance.py`).

### I1. Unpack 5.9.1 (2 minutes)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.9.1.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.9.1

### I2. Space (a few minutes)

v59 needs about 400 GB free under `/data/gsq` (`df -h /data`; `check` stops below the configured
minimum). If there is less, free what the 5.0 campaign's runs take, keeping its results, logs and
step markers (it cannot be resumed afterwards; its report and archives stay):

    bash bench/v4/free_campaign.sh ~/gsq/v50.json      # shows what would go; type YES to remove

### I3. Start (setup about 30-60 minutes, then about 6-7 days)

    bash bench/v4/go.sh

setup builds the engine for this CPU with its tests and checks, the tools that are missing, and
writes `~/gsq/v59.json` (threads and budgets `"auto"`, streamed calls, `zone_rule: local` (`/7`),
the confirmation runs on); `check` records the machine; the campaign starts in tmux session `gsq59`
with every stage (Stages and time). Watch it with `bash bench/v4/go.sh --status` or
`tail -f /data/gsq/v59/campaign.log`; stop it with `python3 -I bench/v4/stop_campaign.py ~/gsq/v59.json`
and resume with `bash bench/v4/go.sh --resume`. Nothing else should run on the machine until the
report. (`GSQ_CAMPAIGN=v50 bash bench/v4/go.sh --status` still shows the 5.0 campaign.)

To run E1 under another rule, set it before anything is timed: `bash bench/v4/go.sh --setup-only`,
then `python3 -I bench/v4/repoint.py ~/gsq/v59.json --zone-rule local8` (with
`--replay-max-anchors K` when the dry run names a K), then `bash bench/v4/go.sh --resume`, which
starts the campaign from its first stage.

### I4. If a gl1-seq arm is not exact

The campaign runs full recomputation again at once (about 4.5 h on the mini PC), and the arm again
if needed, and goes on; the report's "Full recomputation run again" table says which run differed.
To see where the arms and the full arm of an update ran, on which index and how hot:

    python3 -I bench/v4/provenance.py --config ~/gsq/v59.json --update UPDATE

When the difference comes back, the arm's BAM and the first full run's stay for a look, with
`/data/gsq/v59/NA12878/UPDATE/ARM.diff_reads.tsv` (the differing reads' records); when it does not,
the BAM files go and the digests and those lists stay. Send the report and the lists. The original
analysis has the same kind of check built in: its control maps the same reads with stock minimap2,
and the two BAM files must be equal record for record, or the campaign stops and names the reads
(`NA12878/original/NA12878.control.diff_reads.tsv`).

### I5. Send the results

    bash bench/v4/pack_results.sh ~/gsq/v59.json       # any time; written at the end too

### I6. A 5.9.0 run whose assembly stopped on "Too many open files" (about 5 minutes for FixItFelix)

5.9.0's `vcf-assemble` opened every batch file of an arm's streamed calls at once, and stopped at the
usual limit of 1,024 open files (`gl1seq: I/O error: Too many open files (os error 24)` in the arm's
error). The arm's classify+map+merge+calls step is finished and stays; only its assembly and the
checks after it run again. Finish it with the release that ran it, so that one engine build made the
whole arm: raise the limit in the shell that starts the campaign, in the 5.9.0 tree, and resume the
stages that stopped:

    ulimit -n 65536 || ulimit -n "$(ulimit -Hn)"
    python3 -I bench/v4/campaign.py --config CONFIG e1 report

Start anything new with 5.9.1 (I1): it needs no change to the limit.

## G. The whole campaign on the Ryzen with 5.7.0 or 5.8.0 (32 threads, 48 GB, NVMe)

(With 5.9.1, I replaces G and H on either machine: the same steps, the campaign named v59.)

The paper's numbers come from one machine running every arm under one resource rule; this is that
run on the new machine, from scratch: every tool built for its CPU, the original analyses made again
there, every arm timed there. Engine 5.5 makes 5.3's decisions for every pair (CHANGES.md 5.6.0 and
5.7.0), and the gl1-seq arms call each finished sequence while their merge writes the later ones
(`stream_calls`, `engine/DESIGN.md` §4.6). The ht5 reporting build and the footprint format are
unchanged. The configuration's threads, sort budgets and thread-scaling points are `"auto"`: each
start reads them from the machine (here 32 threads for every arm, thread-scaling points 6, 12, 19, 25
and 32, samtools sort 12 GB beside the aligner and 24 GB alone; `campaign.py` prints them), and the
work folder keeps to this machine (`hardware.json`). Let the mini PC's E1 finish: it is a second
machine for the same measurements (H).

### G1. Disks (5 minutes)

About 200 GB for `~/gsq` (tools, references, minimap2 indexes, sort scratch) and about 2.5 TB for
`/data/gsq` (downloads about 400 GB, reads about 60 GB per sample, the runs; the cohort of E3 needs
most of it), both on NVMe; with two disks, put `/data/gsq` on the larger. Check with `df -h ~ /data`.
Use the same user name as on the mini PC if you will copy data from it (G4).

### G2. System packages, the data folder, no sleep (once, 5 minutes)

As A1 (Ubuntu 22.04 or 24.04):

    sudo apt update
    sudo apt install -y build-essential zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
        libncurses-dev libdeflate-dev python3-venv tmux curl git rsync
    sudo mkdir -p /data/gsq && sudo chown "$USER": /data/gsq
    sudo systemctl mask sleep.target suspend.target hibernate.target hybrid-sleep.target

and in the firmware (BIOS) setup, leave the CPU at its default power and boost settings for the whole
campaign: arms timed under different settings are not comparable.

### G3. Unpack 5.8.0 (2 minutes)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.8.0.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.8.0
    python3 -m venv ~/gsq/venv && ~/gsq/venv/bin/pip install "numpy>=1.24" pycryptodome

### G4. Data (once; about a day of downloads, or a few hours copied)

Either download everything (A3's commands, unchanged):

    PY=~/gsq/venv/bin/python3
    $PY -I bench/home/campaign.py init --home ~/gsq --data /data/gsq
    tmux new -s gsqdata
    $PY -I bench/home/campaign.py --config ~/gsq/campaign.json tools fetch fastq updates 2>&1 | tee -a ~/gsq/data.log

or, after the mini PC's E1 has finished and before its H3 starts (copying while either runs would
slow their timed arms), copy the downloads and the reads from it first, then run the same command:
`fetch` finds every file with the SHA-256 its lock records, `fastq` finds the FASTQ files, and
`tools` and `updates` build the rest on this machine (the paths in the lock are absolute: same user
name, same `~/gsq` and `/data/gsq`):

    $PY -I bench/home/campaign.py init --home ~/gsq --data /data/gsq
    rsync -a --info=progress2 MINIPC:/data/gsq/data/ /data/gsq/data/
    rsync -a --info=progress2 MINIPC:/data/gsq/reads/ /data/gsq/reads/
    tmux new -s gsqdata
    $PY -I bench/home/campaign.py --config ~/gsq/campaign.json tools fetch fastq updates 2>&1 | tee -a ~/gsq/data.log

(`MINIPC` is the mini PC's address, as `pc@192.168.1.20`.)

### G5. Set up and start the campaign

    bash bench/v4/go.sh

This runs `setup.sh` (the engine built for this CPU with its tests and conformance checks, the
competitors, samtools, bcftools and its gsq-b1 build, minimap2 stock and the reporting builds), writes
`~/gsq/v50.json` (threads and budgets `"auto"`, streamed calls on), checks the machine (the `check`
stage records the CPU, memory, governor, the CPU temperature sensor the arms' cool-down reads —
k10temp on a Ryzen — and whether RAPL energy is readable) and starts the campaign in tmux session
`gsq50`, as B6 describes (watching, stopping, resuming, `go.sh --status`). The campaign log's first
lines name the machine and the settings it resolved. Nothing else should run on the machine until
the report.

If the mini PC's H2 has shown `/8` saving time before this machine's E1 starts, stop the campaign
(`tmux kill-session -t gsq50`), run `python3 -I bench/v4/repoint.py ~/gsq/v50.json --zone-rule local8`
(with `--replay-max-anchors K` if H2 names a K) and `bash bench/v4/go.sh --resume`; later, F4's way
(the gl1-seq arms again under `/8`, the others kept) does the same after E1.

### G6. Time

About half the mini PC's (B6, Stages and time): about 3-4 days, a day of it the cohort (E3). Send the
results archive as before (Send the results).

## H. The mini PC with 5.7.0 or 5.8.0, after its E1

The mini PC's E1 (5.4.0, E4 above) has its own day left: let it finish (F1; nothing else on the
machine until then). With 5.7.0 the mini PC then measures what the Ryzen will run, on the same data:
engine 5.5 with the calls during the merge, and whether `/8` pays (F3's question). Its configuration
keeps working as it is: 5.7.0's `"auto"` gives the same settings on this machine (20 threads, sort
8 GB beside the aligner and 16 GB alone, thread-scaling points 4 to 20).

### H1. Unpack 5.8.0, build engine 5.5, repoint (about 5 minutes)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.8.0.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.8.0/engine
    RUSTFLAGS="-C target-cpu=native" cargo build --release --offline
    RUSTFLAGS="-C target-cpu=native" cargo test --release --offline
    cd ..
    python3 -I bench/v4/repoint.py ~/gsq/v50.json --rerun-gl1seq --stream-calls --auto-hw

repoint prints each setting, what it was and what `"auto"` gives here; nothing else changes (full and
competitor arms are kept; `--rerun-gl1seq` has E1 run its gl1-seq arms again with engine 5.5, the
earlier results kept under `superseded`).

### H2. The dry run: /7 against /8, with minimap2 timed on the deferred pairs (about an hour; nothing timed runs)

F3's command, from the unpacked tree:

    python3 -I bench/v4/dryrun_rule.py --config ~/gsq/v50.json --updates fixitfelix --zones local,local8 \
        --time-minimap2 0.01 --out /data/gsq/dryrun55 2>&1 | tee /data/gsq/dryrun55.log

Send the printout: its last lines say whether `/8`, or `/8` with `replay_max_anchors K`, saves time
over re-mapping, and so which rule the Ryzen's E1 should use.

### H3. The gl1-seq arms with engine 5.5 and the calls during the merge (about half a day)

    bash bench/v4/go.sh --stages "e1 report"

(after `repoint.py ~/gsq/v50.json --zone-rule local8`, with `--replay-max-anchors K` if H2 names a K,
only if H2 shows `/8` saving time). Every gl1-seq arm of E1 runs again (under the stationary rule a
moving update re-maps almost every pair, so those arms take about as long as the full arm); each is
checked against the full arm's BAM digests and VCF as before, and its step `classify+map+merge+calls`
now holds the calls. Then `bash bench/v4/pack_results.sh ~/gsq/v50.json` and send the archive.

## A. A new machine, from scratch

Requirements: Ubuntu 22.04 or 24.04 (x86-64 or arm64), 16 or more hardware threads, 32 GB of memory
or more (from 5.7.0 the threads and sort budgets follow the machine at each start: 8 GB of sort
beside the aligner on 32 GB, 12 GB on 48 GB, 16 GB on 64 GB), and two disks or folders: about
200 GB fast storage for `~/gsq` (tools, references, sort scratch) and about 2.5 TB for
`/data/gsq` (downloads, reads, runs; the cohort of E3 needs most of it). Internet access for the
downloads (about 400 GB).
Prefer x86-64: every competitor is packaged for it. On arm64 minimap2 is built with its NEON
option, and a competitor that bioconda does not package for that CPU (LevioSAM2, possibly) is
left out (setup and the check say so; its arm is skipped). Use the machine alone while the
campaign runs, as every arm is timed.

### A1. System packages, the data folder, no sleep (once, 5 minutes)

    sudo apt update
    sudo apt install -y build-essential zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
        libncurses-dev libdeflate-dev python3-venv tmux curl git
    sudo mkdir -p /data/gsq && sudo chown "$USER": /data/gsq
    sudo systemctl mask sleep.target suspend.target hibernate.target hybrid-sleep.target

### A2. Unpack the bundle (2 minutes)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.0.0.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.0.0
    python3 -m venv ~/gsq/venv && ~/gsq/venv/bin/pip install "numpy>=1.24" pycryptodome

### A3. Tools, downloads, reads and updates (once; about a day, mostly downloads)

These are the 3.3 campaign's data stages (`bench/home`), which build the same tools and fetch the
same files (each download's SHA-256 is recorded the first time and checked later):

    PY=~/gsq/venv/bin/python3
    $PY -I bench/home/campaign.py init --home ~/gsq --data /data/gsq
    tmux new -s gsqdata
    $PY -I bench/home/campaign.py --config ~/gsq/campaign.json tools fetch fastq updates 2>&1 | tee -a ~/gsq/data.log

`tools` builds samtools and bcftools 1.21, minimap2 2.28 (stock, ht3 and ht4) and wgsim; `fetch`
downloads GRCh38 (the analysis set), FixItFelix's files, NA12878's 30× CRAM, the GIAB truth and the
annotation; `fastq` turns the CRAM into the two FASTQ files of pairs; `updates` builds the updates
(FixItFelix's masks, the rearrangement, the major-allele updates). When it ends (`Ctrl-b d` leaves
tmux running; `tmux attach -t gsqdata` comes back), go on.

### A4. Set up and start the campaign

    bash bench/v4/go.sh

as in B6 below.

## B. The mini PC: after 4.1 (and its recheck), run 5.0 from start to end

The 4.1 campaign (`~/gsq/v41.json`, `/data/gsq/v41`) is stopped and kept: its original analysis and
plans are what the dry run (B3) reads. 5.0 reuses the downloads, reads, references, updates, tool
builds, minimap2 indexes and the competitors' environment. Nothing else runs while it runs (every
arm is timed: `check` refuses to start while another campaign holds its lock, and a recheck holds
none, so let it finish first).

### B1. Unpack 5.0 and build its engine (5 minutes; any time)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.0.0.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.0.0/engine && cargo build --release --offline && cargo test --release --offline && cd ..

### B2. Nothing else running

    python3 -I bench/v4/progress.py ~/gsq/v41.json          # should say: not running
    ps -eo pid,etime,args | grep -E '[r]echeck_arm|[c]ampaign.py|[m]inimap2'   # should print nothing

### B3. The dry run: what 5.0 re-maps on this machine's data (about 1 hour; recommended)

    tmux new -s dryrun
    python3 -I bench/v4/dryrun_rule.py --config ~/gsq/v41.json --updates fixitfelix,rearrange \
        --zones local,vanish --out /data/gsq/dryrun

It runs prep and classify only (no aligner, no merge, nothing of 4.1 written) with 5.0's engine,
on 4.1's plans, reads and original analysis, and prints for each update and rule the share of pairs
5.0 (`local`) and 4.1's rule (`vanish`) re-map, by reason, next to the 4.1 campaign's own run (on
NA12878 under FixItFelix, 4.1 re-mapped 4.42%). Send the printed lines (and `/data/gsq/dryrun/
dryrun.json`). The share is the dial of the speed-up: re-mapping was 2,551 of the 4,037 seconds
gl1-seq took on FixItFelix in 4.1.

### B4. Free space

    df -h /data/gsq ~/gsq
    du -sh /data/gsq/* ~/gsq/* 2>/dev/null | sort -h | tail -15

5.0 needs what 4.1 needed: about 450-500 GB free on `/data/gsq` and about 70 GB on `~/gsq` at the
peak (NA12878's original analysis for the whole campaign, about 70 GB; one E1 update's BAM files at
a time, about 60 GB each; one cohort sample at a time in E3). `check` stops before it starts below
350 GB and 70 GB free. What can be freed, from the largest: `/data/gsq/diag_rearrange` once the
recheck has printed its verdicts (two BAMs, about 130 GB), 4.1's sort scratch
(`rm -r ~/gsq/sorttmp/v41`), the dry run's folder (`/data/gsq/dryrun`, small), and with
`bash bench/v4/clean_old.sh ~/gsq /data/gsq` the 3.3 campaign's old outputs (it asks first and
keeps everything of 4.x and 5.0). Keep `/data/gsq/v41`: its results are in the paper.

### B5. Set up and start 5.0

    cd ~/gsq/gl1seq/gl1-seq-5.0.0
    bash bench/v4/go.sh

Reused as they are: `/data/gsq/data`, `/data/gsq/reads`, `~/gsq/ref` (references, updates, the
`*.v4.mmi` indexes), `~/gsq/tools` (setup adds the bcftools-gsq build when missing, about 3
minutes), `~/gsq/v4env`, `~/gsq/venv`. 5.0's own: `~/gsq/v50.json`, `/data/gsq/v50`,
`~/gsq/sorttmp/v50`, the 5-kb tiles (`REF.t5000.tiles`, made once), tmux `gsq50`, the engine built in
this tree. The 4.x configurations, work folders, tiles, sort scratch and engines are not written.

### B6. Setup, the guards, watching (once; then about 6-7 days on the mini PC)

`go.sh` runs `setup.sh` (the Python environment's packages and gl1-seq's plan-export tests; the
engine built for this CPU with its unit tests and its inflate and minimizer conformance checks; the
tool builds, adding bcftools-gsq when missing; the configuration `~/gsq/v50.json`), checks the
machine (it stops if the reporting minimap2 is not ht4 or fails its report's harnesses, if
`call_batch` is on and bcftools-gsq is missing, or if another campaign runs), and starts the
campaign in tmux session `gsq50`. Three stages guard the days of runs:

- `smoke` (right after `check`): two small synthetic updates end to end on this machine's tools,
  every rule, compared record by record; if they are not exact the campaign stops there.
- `pilot` (after the references and plans): every arm of every E1 update, with every evaluation, on
  a keyed 1% subsample of NA12878. Its original analysis is the first to check the batched calls
  against tiles called alone (`tile_control`): a single differing line stops the campaign within
  its first hour or so. A gl1-seq arm that is not exact (records, calls, or its index against
  `samtools index`) stops the campaign; an arm that fails is printed as `PILOT WARNING` and the
  campaign goes on.
- `original`: NA12878's original analysis checks the batched calls the same way, at 30×.

    python3 -I bench/v4/progress.py ~/gsq/v50.json   # stages, the step running now, E1 so far
    bash bench/v4/go.sh --status              # results files, steps, free disk, end of the log
    tail -f /data/gsq/v50/campaign.log        # Ctrl-c stops only the watching
    tmux attach -t gsq50                      # leave with Ctrl-b d (Ctrl-c does nothing there)
    python3 -I bench/v4/stop_campaign.py ~/gsq/v50.json    # stop on purpose
    bash bench/v4/go.sh --resume              # after a stop, a fix or a power cut: finished steps are kept

Keep the machine as it is for the whole campaign (BIOS, cooling, power limits, room): every arm is
timed, and comparisons between arms that run days apart rest on equal conditions.

To read the configuration before anything runs: `bash bench/v4/go.sh --setup-only`, look at
`~/gsq/v50.json`, then `bash bench/v4/go.sh --resume`. To run some stages only:
`bash bench/v4/go.sh --stages "e1 report"`. Settings worth knowing in `v50.json`: `threads` (every
program gets them all), `tiles_mean` (5000), `call_batch` (true), `zone_rule` (`local`; `vanish` is
4.1's rule), `merge_bam_output` (true; false pipes merge to `samtools view` as before 5.0),
`cohort` (fewer samples for a shorter E3).

Optional, before starting: `sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj` lets every
step record package energy; the CPU frequency governor is recorded either way (keep it the same for
the whole campaign). Close large programs: the 30× steps use up to about 27 GB.

### B7. The pilot stopped on the index: 5.0.1, then resume (about 15 minutes)

5.0.0's pilot stops with `pilot: gl1-seq is not exact in fixitfelix gl1seq ...` and the arm's
exactness shows `index_equals_samtools: false` with `reference N: bin 0` differences: on a
chromosome longer than 64 Mb the engine's BAI lost chunks of bin 0 (CHANGES.md 5.0.1). The records
were exact; the index, and so the arm's own calls, were not. Wait until the campaign has stopped
(`bash bench/v4/go.sh --status` says it is not running), then, from the folder you downloaded to:

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.0.1.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.0.1/engine
    RUSTFLAGS="-C target-cpu=native" cargo build --release --offline
    RUSTFLAGS="-C target-cpu=native" cargo test --release --offline
    cd ..
    # the merge's index against this machine's samtools (htslib 1.21), byte for byte: both lines
    # must say True and True (about 3 minutes, 0.5 GB; the test is built in that folder)
    python3 -I bench/v4/check_bai.py --config ~/gsq/v50.json --work /data/gsq/check_bai --bytes
    rm -rf /data/gsq/check_bai
    # the configuration: this tree and its engine (the old file is kept as v50.json.before-5.0.1)
    python3 -I bench/v4/repoint.py ~/gsq/v50.json
    bash bench/v4/go.sh --resume

The pilot runs again: finished arms are kept, and each gl1-seq arm that was not exact with 5.0.0
runs again from nothing with 5.0.1 (the 1% subsample is mapped again first, a few minutes, since
its BAM was removed). Its earlier result stays in the run's record under `superseded`, and the
report names it. Expect `pilot: every gl1-seq arm exact`, then the campaign goes on with E1.

### B8. The pilot's four `calls accuracy (rtg)` warnings: move 4.0's SDF folders aside (1 minute)

The pilot passes (`pilot: every gl1-seq arm exact`) with four `PILOT WARNING ... calls accuracy
(rtg): Try '--help' for more information` lines: `rtg format` refused to write each reference's SDF
because 4.0 left one in the same place, so no call evaluation against full recomputation or the
GIAB truth ran (4.1's E1 lost them the same way). Exactness is not affected. While the campaign
runs, check the folders named, then move them aside; E1 makes them again in its own steps, a few
minutes each, outside every timed arm:

    grep -h "already exists" /data/gsq/v50/logs/ref_*_sdf.0.rtg.err
    mv /home/pc/gsq/ref/fixitfelix/new.fa.sdf /home/pc/gsq/ref/fixitfelix/new.fa.sdf.from-v4
    mv /home/pc/gsq/ref/rearrange/new.fa.sdf  /home/pc/gsq/ref/rearrange/new.fa.sdf.from-v4
    mv /home/pc/gsq/ref/major-snv/new.fa.sdf  /home/pc/gsq/ref/major-snv/new.fa.sdf.from-v4
    mv /home/pc/gsq/ref/major/new.fa.sdf      /home/pc/gsq/ref/major/new.fa.sdf.from-v4

From 5.1.1 the SDFs are made in the campaign's work folder (`WORK/sdf/`), so this cannot recur.

## Send the results

At the end (and at any point, for what is done) the campaign writes
`/data/gsq/v59/gl1seq-v59-results-DATE.tar.gz`:

    bash bench/v4/pack_results.sh ~/gsq/v59.json     # any time (v50.json for the 5.0 campaign)

It holds measurements only (result records, step markers, reports, logs, the configuration without
its audit key): no reads, alignments or calls. Send that file back for the paper, and the 4.1
campaign's (`/data/gsq/v41/gl1seq-v41-results-DATE.tar.gz`; or
`bash bench/v4/pack_results.sh ~/gsq/v41.json` any time).

## Stages and time

Times scale with the machine; on the mini PC (i9-12900HK, 20 threads, about 3.0 GHz sustained after
its new thermal paste) full recomputation of fixitfelix took 5.1 h in 4.1 (map and sort 4.1 h, calls
0.96 h at 25-kb tiles, of which 0.56 h process starts) and gl1-seq 1.1 h.

| stage | what | mini PC (estimated from 4.1's measurements) |
|---|---|---|
| check, smoke | machine and tools; two synthetic updates end to end, both rules | ~20 min |
| references | minimap2 indexes (`*.v4.mmi`: an existing complete, current one is reused, else built) and the 5-kb calling tiles of every reference | ~15 min with the existing indexes, ~1 h without |
| plans | per update: certificates verified, plan exported, block, near, vanish and moved sets | ~30 min |
| pilot | every arm and evaluation of every E1 update on a keyed 1% subsample (with its tile control) | ~2-3 h |
| original | NA12878's original analysis on the old reference (minimap2-ht4, tee with footprints, sort, sidecar, batched tiled calls, tile control), then the controls (stock minimap2 and sort on the same reads, timed and compared record by record; the original BAM called again at 250-kb tiles, timed and compared call by call) | ~9 h |
| e9 | the planner's prefix estimates | minutes |
| e1 | NA12878, four updates: full, gl1-seq (both rules where coordinates move), LevioSAM2, CrossMap BAM and VCF, region re-mapping; exactness, read-level accuracy, rtg vcfeval against full and GIAB | ~1.5-2 days |
| e6 | two successive corrections (full and gl1-seq) | ~15 h |
| e2 | replicates: gl1-seq arms twice more, one full arm twice more | ~1 day |
| e5 | 5× and 15× subsamples | ~10 h |
| e4 | 4-20 threads on a 2× subsample | ~6 h |
| e3 | four more samples (downloads reused or fetched, ~16 GB each), FixItFelix | ~2.5 days (2 samples: set `cohort`) |
| e7 | 200 adversarial synthetic updates (both rules) | ~10-15 h |
| report | `results/V4_RESULTS.md`, `results/v4_campaign.json`, `results/figures/*.svg` | seconds |

Memory: one large step at a time (minimap2 with all threads about 12 GB, samtools sort 8 GB in
total beside it, the engine's merge about 2-3 GB at 30×, classify about 2 GB).

## If something stops

- The campaign prints the failing step and the end of its stderr; every step's command and stderr
  are in `/data/gsq/v59/logs/`. A failed arm is recorded and the campaign goes on with the next one;
  fix the cause and `bash bench/v4/go.sh --resume`: finished steps (markers in
  `/data/gsq/v59/state/`) are skipped, a step cut off midway runs again from its start.
- A step whose processes use no CPU at all for an hour is stuck; it is stopped by PID, recorded
  as `stalled` with the end of its stderr, and the campaign goes on with the next arm.
- `PILOT WARNING` lines (also shown by `go.sh --status`) name an arm that failed on the 1%
  subsample; its E1 runs would fail the same way. The campaign goes on; send the lines and the
  results archive (`pack_results.sh`), and after the fix `go.sh --resume` runs only what failed.
- A difference from full recomputation in a gl1-seq arm, or an audit that finds one, is a result:
  it is recorded with the first differing record and the differing reads, never tuned away. From
  5.9 the campaign runs full recomputation (and the arm) again at once to see whether it comes back
  (I4). Report it.
- One campaign at a time per work folder: a second `campaign.py` on it stops (the lock
  `/data/gsq/v59/campaign.lock` names the running one's PID; a power cut or a kill releases it).

## F. Engine 5.3 on the 5.0 campaign: chaining replayed, opt-in (gl1-seq 5.5.0)

Engine 5.3 adds `zone_rule: local8`, `align/minimap2-sr/8` (`engine/DESIGN.md` §2.10; CHANGES.md 5.5.0):
the pairs `/6` re-maps for `local_cluster` or `local_duplicate` are decided by replaying minimap2's
chaining and `chain_post` in both runs and comparing the regions that go on to alignment. It re-maps far
fewer pairs, but its replay costs about what minimap2 spends on those pairs, so whether it saves time
depends on these data; F3 measures that before any timed run. `local` stays `/7`. The prep, the ht5
reports and the minimap2 builds are 5.3's.

### F1. Let E4 finish

Do not stop it: `python3 -I bench/v4/progress.py ~/gsq/v50.json` says `E1 is DONE` at the end. Then
`bash bench/v4/pack_results.sh ~/gsq/v50.json` and send the archive (or the FixItFelix line of
`progress.py`).

### F2. Unpack 5.5.0, build engine 5.3, repoint (about 5 minutes)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.5.0.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.5.0/engine
    RUSTFLAGS="-C target-cpu=native" cargo build --release --offline
    RUSTFLAGS="-C target-cpu=native" cargo test --release --offline
    cd ..
    python3 -I bench/v4/repoint.py ~/gsq/v50.json

This only points the configuration at the new tree (zone rule and finished arms unchanged).

### F3. The dry run: /7 against /8, with minimap2 timed on the deferred pairs (about an hour; nothing timed runs)

    python3 -I bench/v4/dryrun_rule.py --config ~/gsq/v50.json --updates fixitfelix --zones local,local8 \
        --time-minimap2 0.01 --out /data/gsq/dryrun53 2>&1 | tee /data/gsq/dryrun53.log

prep runs again (78 s), then classify reads all pairs under `/7` and under `/8` (the replay now runs in
batches during the read pass; the `/8` replay takes longer: it chains every deferred pair). For each it prints the share re-mapped and a `replay` line (for
`/8`: pairs deferred and reused by reason, why the others were re-mapped, the replay's CPU per deferred
pair); with `--time-minimap2 0.01` classify also writes 1% of the deferred pairs, one pair of files per
anchor bucket, minimap2 maps each with the new index (once more with no reads, for its index load), and
the last lines weigh the replay against re-mapping, bucket by bucket: `saved over re-mapping them all: N
CPU s (M s on 20 threads)`, or `a loss`, and, where only lighter pairs pay, `with replay_max_anchors K:
… CPU s`. Send the printout.

### F4. Only if F3 shows /8 saving time: the gl1-seq arms with /8

    python3 -I bench/v4/repoint.py ~/gsq/v50.json --zone-rule local8      # add --replay-max-anchors K if F3 names a K
    bash bench/v4/go.sh --stages "e1 report"

Every gl1-seq arm made under `/7` runs again under `/8` (its `/7` result stays under `superseded`), the
full and competitor arms are kept, and exactness is checked against the full arm's digests and VCF as
before. `repoint.py ~/gsq/v50.json --zone-rule local` goes back.

## E. Engine 5.2 on the 5.0 campaign: the seed merge replayed (gl1-seq 5.4.0)

Engine 5.2's `local` rule is `align/minimap2-sr/7` (`engine/DESIGN.md` §2.9; CHANGES.md 5.4.0): `/6`,
and the pairs whose ties `/6` cannot order (`local_duplicate`, 0.476% of FixItFelix's pairs with the
ht5 reports) are decided after classify's read pass by replaying minimap2's seed merge in both runs,
from the old index the prep read. Nothing else changes: the prep, the ht5 reports, minimap2-ht5 and
the full and competitor arms stay as they are; only the gl1-seq arms run again.

### E1. Stop the campaign (if one runs)

    python3 -I bench/v4/stop_campaign.py ~/gsq/v50.json                          # now (the step cut off runs again later)
    python3 -I bench/v4/stop_campaign.py ~/gsq/v50.json --after-update fixitfelix # or once fixitfelix is done

### E2. Unpack 5.4.0, build engine 5.2, repoint (about 5 minutes)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.4.0.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.4.0/engine
    RUSTFLAGS="-C target-cpu=native" cargo build --release --offline
    RUSTFLAGS="-C target-cpu=native" cargo test --release --offline
    cd ..
    python3 -I bench/v4/repoint.py ~/gsq/v50.json --rerun-gl1seq

`repoint.py` points the configuration at this tree and its engine, keeps the ht5 build, and sets
`rerun_gl1seq_before_engine` to 5.2.0 (the old file stays as `v50.json.before-5.2.0`).

### E3. The dry run (about 10 minutes; nothing timed runs)

    python3 -I bench/v4/dryrun_rule.py --config ~/gsq/v50.json --updates fixitfelix --zones local \
        --out /data/gsq/dryrun52 --diagnose 2>&1 | tee /data/gsq/dryrun52.log

prep runs again (78 s), then classify reads all pairs under `/7`. Besides 5.3.1's lines it prints a
`replay:` line: how many pairs were deferred, how many the replay reused, why the others differ, and
how long reading the old index and replaying took (the old index is read once more, in full, after the
read pass; its SHA-256 must be the prep's). `/7`'s share is `/6`'s 1.272% less the pairs the replay
reused. The `foot.order` and `foot.only_order` lines split the footprint case's order bits (8192,
16384, 32768) for the next rule. Send the printout.

### E4. The gl1-seq arms again with 5.2

    bash bench/v4/go.sh --stages "e1 report"

As D5: every gl1-seq arm runs from nothing with 5.2, the 5.3.x and 5.0.1 results are kept under
`superseded`, exactness is checked against the full arm's digests and VCF. The deferred pairs the
replay re-maps are written after all others; `gl1seq merge` puts each pair's records back in the
order full recomputation gives (records at one position by ordinal).

## D. Engine 5.1 on the 5.0 campaign: dry run, ht5 report, gl1-seq arms again (gl1-seq 5.3.0)

Engine 5.1 decides reuse on anchors (`align/minimap2-sr/6`, `engine/DESIGN.md` §2.8; CHANGES.md 5.3.0).
It runs on the 5.0 campaign's own work folder: the full and competitor arms are kept as they are, and
only the gl1-seq arms run again, each 5.0.1 result kept in its record under `superseded` (the report
prints both, with their times and speed-ups). Nothing here needs a new original analysis: the ht5
report is added to the existing one by mapping its reads again (D4).

### D0. What a sharper rule could save at most (now, while 5.0.1 runs; seconds)

    python3 -I ~/Downloads/remap_floor.py --config ~/gsq/v50.json

(or `bench/v4/remap_floor.py` once 5.3.0 is unpacked). For each finished gl1-seq arm it reads the
merge report, which compares every re-mapped pair with its old records: pairs whose records changed
are needed by any exact rule, the others are all that 5.1 or any later rule can save, by reason. It
reads only small reports, so it does not disturb the timed runs. On the 5.0 campaign's FixItFelix
run only 0.086% of pairs changed of the 1.64% re-mapped (`local_duplicate` 0.83% re-mapped, 1.4% of
them changed; `local_cluster` 0.72%, 1.1%; `local_standing` 0.09%, 72%): nearly all of the re-mapping,
which bounds the gl1-seq arm's time (minimap2 on those pairs), is what 5.1's rules go after, and D3
measures how much of it they save.

### D1. Stop 5.0.1 where you want it (any time)

Stop the campaign once E1's fixitfelix has every arm and evaluation (`--after-update` waits for
that; without it the campaign stops now and the step cut off runs again on resume), then pack what
is done:

    python3 -I bench/v4/stop_campaign.py ~/gsq/v50.json --after-update fixitfelix
    bash bench/v4/pack_results.sh ~/gsq/v50.json

### D2. Unpack 5.3.0, build engine 5.1 and minimap2-ht5 (about 10 minutes)

    mkdir -p ~/gsq/gl1seq && tar -xzf ~/Downloads/gl1-seq-5.3.0.tar.gz -C ~/gsq/gl1seq
    cd ~/gsq/gl1seq/gl1-seq-5.3.0/engine
    RUSTFLAGS="-C target-cpu=native" cargo build --release --offline
    RUSTFLAGS="-C target-cpu=native" cargo test --release --offline
    cd ..
    bash bench/v4/setup.sh ~/gsq /data/gsq ~/gsq/v50.json   # builds minimap2-ht5 and runs its harnesses; the rest is skipped
    python3 -I bench/v4/repoint.py ~/gsq/v50.json --rerun-gl1seq

`setup.sh` builds only what is missing (minimap2 2.28-gsq-ht5 from `bench/minimap2_ht`) and runs the
tie-report harnesses on it: `~/gsq/tools/tools.json` must show `"ht5_harnesses": "all flagged in both
orders"`. `repoint.py` points the configuration at this tree, its engine and the ht5 build, and sets
`rerun_gl1seq_before_engine` to 5.1.0 (the old file stays as `v50.json.before-5.1.0`).

### D3. The dry run: what 5.0 and 5.1 re-map on these reads (about 1-1.5 hours; nothing timed runs)

    python3 -I bench/v4/dryrun_rule.py --config ~/gsq/v50.json --updates fixitfelix \
        --zones local5,local --out /data/gsq/dryrun51 --ht5-first 4000000

prep runs again with this engine (its zone map now carries strands, distances on both sides of each
change and divergence predecessors), then classify reads all 379 million pairs without writing any,
once per rule. First a line on what the 5.0.1 run's re-mapped pairs became (from its merge report):
changed pairs, whose records differ from the old mapping's, are needed by any exact rule; unchanged
ones are all that a sharper rule can save. Then two lines per rule: the share re-mapped and its
reasons. `local5` must equal the 5.0.1 run's share (it prints the campaign's beside it); `local` is
5.1 without ht5 ties yet: its `local_duplicate` share is what D4 can still save. `--ht5-first
4000000` estimates that in minutes: the first 4 million pairs (about 1%, in sequencing order, so
from all over the genome) are mapped again with minimap2-ht5 on the old reference, reports only
(their name fingerprints must be the original analysis' first 4 million), and classified under
`local` with the original's ht4 footprints and with the ht5 ones; two more lines give both shares
and the pairs whose ties ht5 orders (about 10 minutes, 3 GB of temporary FASTQ under `--out`, removed
after). Send the printout: it decides whether D4 and D5 are worth their hours.

### D4. The ht5 report for the original analysis (about as long as minimap2's part of the original: no sort, no BAM)

    bash bench/v4/go.sh --stages "reports"

The reads are mapped again on the old reference with minimap2-ht5, keeping only its reports
(`original-tee --reports-only`); `gl1seq foot-compare` checks that they carry the original's report
for every pair and the name fingerprints and tie bits must be the same bytes; then `NA12878.foot`
becomes the ht5 one (the ht4 one stays as `NA12878.ht4.foot`). Result: `results/reports_NA12878.json`.
Then run D3 again with the ht5 footprints and the diagnostic (5.3.1, about 7 minutes), and send the
printout before D5:

    python3 -I bench/v4/dryrun_rule.py --config ~/gsq/v50.json --updates fixitfelix --zones local \
        --out /data/gsq/dryrun51b --diagnose 2>&1 | tee /data/gsq/dryrun51b.log

### D5. The gl1-seq arms again with 5.1 (E1: about the gl1-seq arms' own times)

    bash bench/v4/go.sh --stages "e1 report"

Each update's prep runs again (its zone map is 5.0's), then every gl1-seq arm runs from nothing with
5.1; full and competitor arms are read back as they were. Exactness is checked against the full arm's
kept digests (its BAM was removed after 5.0.1's run), calls against its VCF. The report lists each
superseded 5.0.1 result with its rule, time, re-mapped pairs and speed-up beside 5.1's. The later
stages (`e9 e6 e2 e5 e4 e3`) take the same path when you run them: their gl1-seq arms run again with
5.1 (originals removed after their runs are mapped again first, now with ht5), the rest is kept.

## C. Check a fix on a campaign's own data (4.2.1)

When a gl1-seq arm differs from full recomputation, keep the full arm's BAM aside before the
campaign removes it (a hard link costs no space or time while both names exist):

    mkdir -p /data/gsq/diag_rearrange && cd /data/gsq/v41/NA12878/rearrange && \
        ln full.bam full.bam.bai /data/gsq/diag_rearrange/

Then, with the campaign stopped (`stop_campaign.py`; its original analysis stays on disk), re-run
the arm with the fixed engine and compare, record for record (about the arm's own run time each):

    cd ~/gsq/gl1seq/gl1-seq-4.2.1/engine && cargo build --release --offline && cd ..
    tmux new -s recheck
    python3 -I bench/v4/recheck_arm.py --config ~/gsq/v41.json --update rearrange --arm gl1seq.stationary \
        --full-bam /data/gsq/diag_rearrange/full.bam --out /data/gsq/diag_rearrange/recheck
    python3 -I bench/v4/recheck_arm.py --config ~/gsq/v41.json --update rearrange --arm gl1seq.tie-free \
        --full-bam /data/gsq/diag_rearrange/full.bam --out /data/gsq/diag_rearrange/recheck

Each prints EXACT or NOT EXACT, the first differing record, and the pairs re-mapped against the
campaign's run; the report is `--out/ARM.exact_bam.json`. It refuses to run while a campaign runs.
