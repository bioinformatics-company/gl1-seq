# GO: the whole-genome campaign on the mini PC (3.3a6)

One command runs everything, from building the tools to the report, and can be stopped and started
again at any point: `bench/home/campaign.py`. This page is the exact sequence for the Kodlix GD90
(i9-12900HK, 20 threads, 32 GB, Ubuntu 22.04) as it was set up: the internal NVMe (encrypted, about
480 GB free) for the tools, references and sort scratch, and the Samsung 870 QVO 4 TB at `/data`
(about 2.2 TB free) for downloads, reads and the runs.

What the campaign establishes, for the paper: on real 30x genomes and the whole GRCh38 reference,
(1) reused alignments and calls equal full reprocessing, record for record, for a realistic sparse
correction (FixItFelix's false duplications), a successive correction on top of it, dense updates,
and updates that move coordinates; (2) the time, memory and disk of both arms, including where
reuse loses; (3) what the correction changes biologically, against the GIAB truth for NA12878 and
across a cohort; (4) the lift-over competitor (LevioSAM2) on the same data, when installed.

## The short way

Copy `gl1seq-home-kit-3.3a6.tar.gz` to `~/Downloads` on the mini PC, then:

    mkdir -p ~/gsq && tar -xzf ~/Downloads/gl1seq-home-kit-3.3a6.tar.gz -C ~/gsq
    bash ~/gsq/gl1seq/gl1-seq-v3.3a6/bench/home/go.sh

`go.sh` does steps 1, 3, 4 and 5 below in order (sudo asks for your password once, for the system
packages), stops on the first problem with the reason, and starts the campaign in tmux session
`gsq`: day 0 (tools, downloads, reads, updates, the smoke run), then, only if the smoke run found no
difference from full recomputation, everything else, at once (to look at the smoke results first,
stop it then: `tmux kill-session -t gsq`). Watch it with `tail -f ~/gsq/campaign.log` (Ctrl-c there
stops only the watching) or `tmux attach -t gsq` (leave with `Ctrl-b d`; Ctrl-c does nothing in that
window, so a stray key cannot stop days of work). After a stop,
a fix or a power cut, `bash ~/gsq/gl1seq/gl1-seq-v3.3a6/bench/home/go.sh --resume` starts it again
where it was, or says that it is still running; `--setup-only` stops after the checks. A failed test
run leaves its whole output in `~/gsq/tests.log`. Claude Code (step 2) is optional and separate.
The steps below are what go.sh runs, to do by hand or to read.

## 1. System packages, the data folder, no sleep (once, 5 minutes)

    sudo apt update
    sudo apt install -y build-essential zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
        libncurses-dev libdeflate-dev python3-venv tmux curl
    sudo mkdir -p /data/gsq && sudo chown "$USER": /data/gsq
    sudo systemctl mask sleep.target suspend.target hibernate.target hybrid-sleep.target

The last two lines are harmless if already done: the campaign writes to `/data/gsq` as you, and a
machine that suspends during a 10-hour mapping loses it.

## 2. Claude Code (once, 2 minutes; the native installer, no Node.js)

    curl -fsSL https://claude.ai/install.sh | bash
    # open a new terminal, then:
    claude --version

## 3. The kit and Python (once, 5 minutes)

    mkdir -p ~/gsq && cd ~/gsq
    tar -xzf ~/Downloads/gl1seq-home-kit-3.3a6.tar.gz   # -> ~/gsq/gl1seq/ (CLAUDE.md, gl1-seq-v3.3a6/, make_release.py,
                                                      #    bcftools_issue_draft.md)
    python3 -m venv ~/gsq/venv
    ~/gsq/venv/bin/pip install "numpy>=1.24" pycryptodome
    G=~/gsq/gl1seq/gl1-seq-v3.3a6; PY=~/gsq/venv/bin/python3
    cd $G && $PY -m unittest discover -s tests        # 3-5 minutes; a few skips (optional EVM, Go, browser)

pycryptodome matters: without it gsq hashes a genome in pure Python, which takes hours.

## 4. Settings and checks (once)

    $PY -I $G/bench/home/campaign.py init --home ~/gsq --data /data/gsq
    $PY -I $G/bench/home/campaign.py --config ~/gsq/campaign.json check

`init` writes `~/gsq/campaign.json` from this machine (18 threads, samtools sort -m 1G, gsq
--max-memory-gb 20; paths: `~/gsq/{tools,ref,sorttmp}`, `/data/gsq/{data,reads,work}`). Read it
once: the samples (`NA12878`, with its GIAB truth), the updates, the cohort (`NA12891`, `NA12892`,
`HG00096`, `NA19240`), audits on (`audit_bound` 1e-4, `audit_windows` 20). `check` stops on what
would make the runs fail (Python packages, memory, build headers) and notes what would slow them.

## 5. Day 0: tools, data, updates, smoke run (in tmux)

    tmux new -s gsq
    PY=~/gsq/venv/bin/python3; G=~/gsq/gl1seq/gl1-seq-v3.3a6
    $PY -I $G/bench/home/campaign.py --config ~/gsq/campaign.json tools fetch fastq updates smoke 2>&1 | tee -a ~/gsq/campaign.log

(`go.sh` runs `bench/home/run_campaign.sh ~/gsq/campaign.json` in tmux instead, which is this
line followed by step 6 when it succeeds.)

Leave tmux with `Ctrl-b d` (the run goes on); come back with `tmux attach -t gsq`. The smoke stage
runs the whole reference with the first 2 million pairs of NA12878, every update and rule, both arms,
with audits; compares stock minimap2 with the ht3 build on the whole reference; and prints a rough
projection of each arm for the full sample (an upper bound: fixed costs such as loading an index or
building a block set are scaled with the pairs). If any merged output differs from full
recomputation, the smoke stage stops: look before spending days (ask Claude to look), and report a
difference with the pair, never tune it away. When it passes, `run_campaign.sh` (go.sh) goes straight
on to step 6; read the projections and the peak memory of each step in `bench/results/wg_smoke.json`
while the full runs start, and stop them (`tmux kill-session -t gsq`; finished steps keep their
markers) if something looks wrong.

## 6. Days 1-10: everything else

    $PY -I $G/bench/home/campaign.py --config ~/gsq/campaign.json all 2>&1 | tee -a ~/gsq/campaign.log

`all` skips what is done and runs `run` (NA12878, five updates), `bio`, `long` (B28, B30), `cohort`
and `report`. Any time:

    $PY -I $G/bench/home/campaign.py --config ~/gsq/campaign.json status
    tail -f /data/gsq/work/logs/campaign/run_NA12878.log
    df -h /data ~; free -g

## 7. With Claude on the mini PC

    cd ~/gsq/gl1seq/gl1-seq-v3.3a6 && claude

Claude Code loads `~/gsq/gl1seq/CLAUDE.md` (the handoff: rules, state, what to do) from the folder
above. A first message: "Read ../CLAUDE.md and bench/home/GO.md. The campaign runs in tmux session
gsq (the full runs start as soon as the smoke stage passes): check its status, read the smoke results,
projections and peak memory, and tell me whether anything should stop it." To steer from the laptop or
phone: type `/remote-control` in that session (Pro or Max plan); start `claude` inside tmux too, so
that it keeps running when the terminal closes.

## What runs, how long, how much disk (estimates for this machine)

| stage | time | disk |
|---|---|---|
| tools | ~15 min | ~1 GB (NVMe) |
| fetch | ~1-2 h at 20-50 MB/s: GRCh38 0.9 GB, the CRAMs' reference 3.2 GB, NA12878's CRAM ~16 GB, GIAB, GENCODE | ~25 GB (/data) |
| fastq | ~1-2 h a sample | +60-70 GB of FASTQ; the CRAM is deleted after (`keep_cram`) |
| updates | ~1-3 h, plus the 1000 Genomes 30x call set's sites for the major-allele updates (~25 GB from AWS) | ~20 GB of references and certificates (NVMe) |
| smoke | ~3-5 h (measured: 5 h with 3.3a5, 2.9 h with 3.3a6; reuse-reads of the dense updates is most of it) | ~45 GB of indexes (NVMe), ~50 GB (/data) |
| run NA12878 | ~4-5 days: per update ~7 h for the full arm (the original analysis, measured: mapping 5.6 h, sort 38 min, index 4 min, calls 38 min), 2-12 h for the reuse arm, 1-2 h of comparisons | peak ~1.4 TB during the dense update (re-mapped pairs' FASTQ, SAMs, BAMs) |
| bio | ~30 min a sample | small |
| long | ~6-10 h | ~50 GB |
| cohort | ~1 day a sample (fixitfelix only) | peak ~0.8 TB a sample; its reads and BAMs are removed after its readout |
| report | seconds | |

Memory stays within 32 GB because one big step runs at a time: minimap2 -t 18 ~11 GB, plus samtools
sort -m 1G -@ 8 in the same pipe ~9 GB; gsq reuse-reads, measured in the 3.3a5 smoke run (it depends
on the reference, not on the reads): 27-28 GB for major, 19.7 GB for major-snv, 8 GB for rearrange,
5.4 GB for fixitfelix, so close Firefox and other large programs while the runs go; reuse-merge and
reuse-regions with 8 workers ~4-5 GB; bcftools 16 chromosomes at a time (`call_jobs`), with no depth
cap since 3.3a6, ~4-8 GB, more at deep repeats. Every step's peak (largest process, and the whole
process tree as proportional set size) is in the results.

## If something stops

- The campaign prints `STOPPED`, the stage, the reason and its log. Fix the cause and run the same
  command again: finished stages and steps are skipped, and a step cut off midway is redone (each
  output counts only with the marker written after its step succeeded; a step whose input changed
  since is redone as well).
- Power cut: boot (the disk passphrase), check `df -h /data` (mounted by UUID with nofail), then
  `bash ~/gsq/gl1seq/gl1-seq-v3.3a6/bench/home/go.sh --resume` (or start tmux and run the same command).
- Disk: every run checks the free space it needs first (`min_free_gb` in campaign.json).
- A broken download resumes where it stopped (HTTP ranges, up to five times; EBI's FTP trees are
  read over HTTPS first); one that still fails is removed with its new directory and started again
  in a fresh one (three attempts); a file whose SHA-256 differs from the one recorded the first time
  is refused.
- Up to the smoke stage the first failure stops everything. After it, `all` records a failed stage
  and goes on with the independent ones (`bio` waits for its sample's `run`); a cohort sample that
  fails does not stop the next one; the report is written whatever happened, and the command exits
  with status 1 if anything failed. `status` lists what failed, with the start of its error.
- A difference from full recomputation in the `run` stage (or an audit that finds one) is recorded,
  not hidden: the stage prints a NOTE and `bench/results/wg_reuse_NA12878.json` names the update,
  the rule and the first differing call. Do not tune it away; find the mechanism (ask Claude) and
  report it. (In the smoke stage the same finding stops the campaign, before the days of runs.)
- Rarely, a re-mapped read and a reused read share their 64-bit name hash (at most about 0.1% per
  dense update and rule, far less for the masks); `gsq reuse-merge` then refuses (the merged reads
  no longer match the read set) instead of writing a wrong file. The full arm of that update stands;
  report the reuse arm as refused.
- One campaign at a time: a second `campaign.py` on the same work folder stops and names the first
  one's PID (a lock in `/data/gsq/work/campaign.lock`, which a power cut or a kill releases). `status`
  says whether a campaign is running; a stage shown as `running` or `interrupted` while none runs was
  cut off, and the next run redoes it.
- To run a finished stage again: `--redo STAGE` (e.g. `--redo bio:NA12878 bio`).

## Moving from 3.3a5 to 3.3a6 (after the first smoke run)

3.3a5's smoke run stopped on differing calls at deep columns (bench/home/README.md, "Deep columns").
3.3a6 changes the merge order and the calls, so the smoke run starts again from scratch; everything
before it (tools, downloads, reads, updates) is kept:

    tmux kill-session -t gsq 2>/dev/null                     # if a session is still open
    tar -xzf ~/Downloads/gl1seq-home-kit-3.3a6.tar.gz -C ~/gsq   # adds ~/gsq/gl1seq/gl1-seq-v3.3a6/, new CLAUDE.md
    mv /data/gsq/work/smoke /data/gsq/work/smoke.3.3a5       # the first smoke run, kept for the record
    mkdir -p /data/gsq/work/smoke && mv /data/gsq/work/smoke.3.3a5/block-cache /data/gsq/work/smoke/
    GSQ_SKIP_SYSTEM=1 bash ~/gsq/gl1seq/gl1-seq-v3.3a6/bench/home/go.sh

go.sh runs 3.3a6's tests, keeps `~/gsq/campaign.json`, checks, and starts day 0 again: the finished
stages are skipped and the smoke stage runs, then the full runs if it passes. The block sets cached
by the first smoke run (unchanged in 3.3a6: same certificates, k, window and rule) save most of
reuse-reads' time, so the second smoke run takes about 3 h instead of 5; its reuse-reads times are
then those of a cached block set, and the first run's, in `gl1-seq-v3.3a5/bench/results/`, are the
uncached ones (the full runs build and time their own).

## Optional: the LevioSAM2 arm (the lift-over competitor)

    curl -L -o ~/gsq/Miniforge3.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash ~/gsq/Miniforge3.sh -b -p ~/gsq/miniforge3
    ~/gsq/miniforge3/bin/mamba create -y -n leviosam2 -c conda-forge -c bioconda leviosam2

Then set `"leviosam2": "/home/<you>/gsq/miniforge3/envs/leviosam2/bin/leviosam2"` in
`~/gsq/campaign.json` before the `run` stage. To add it after `run` finished:

    $PY -I $G/bench/home/campaign.py --config ~/gsq/campaign.json --redo run:NA12878 run report

Finished steps are skipped and the arms are added to the updates that start from the original
analysis, whose BAM is kept; fixitfelix+major-snv started from fixitfelix's merged BAM, removed once
it equalled the full one, so its arm is skipped and the results say so. The arm built in is
LevioSAM2's index and lift; its full workflow with re-mapping of deferred reads goes in
`"liftover_extra"` (Claude on the mini PC can write it from `leviosam2 --help` and LevioSAM2's
README, then test it on the smoke data).

## What to send back

`bench/results/*.json` and `bench/RESULTS.md` (the report stage writes both), or a whole release:
`python3 ~/gsq/gl1seq/make_release.py ~/gsq/gl1seq/gl1-seq-v3.3a6 OUT.tar.gz gl1-seq-v3.3aN`. The
1000 Genomes samples are public and consented for open research; never add a personal genome to
what is shared.
