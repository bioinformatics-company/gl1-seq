# The gl1-seq pilot kit

This kit is for a biobank, sequencing centre or hospital laboratory that wants to test gl1-seq on its
own genomes, on its own machine. When the reference changes, gl1-seq gives results identical to
re-analysing everything, for a fraction of the compute. Each result can also be committed publicly
without revealing anything about it.

The kit runs the same code that produced the paper's measurements (`bench/v4`): the same commands,
steps, timings and checks. Nothing is sent anywhere. Reads, alignments, calls, records and salts all
stay in the institution's environment. A public chain receives something only if the institution
decides to commit, and then only the root of a Merkle tree of salted commitments.

## What a pilot establishes, and how

| Claim | How the pilot tests it on your genomes | The paper's evidence |
|---|---|---|
| gl1-seq's result *is* full recomputation's result | stage `verify`: full recomputation on the new reference from the same pairs. Then `gl1seq compare-bam` checks every record in order, every field and tag, and the header lines. `gl1seq compare-vcf` checks every call in every field | E1 (four updates of GRCh38), E2 (replicates), E7 (200 adversarial updates), E8 (audits pooled) |
| An archive of CRAM files needs no FASTQ | stage `update` reads the pairs from the archive's CRAM in the aligner's order, with the names' endings (/1, /2) put back where the FASTQ had them. It checks their reads digest against that of the FASTQ the original analysis read, and a difference stops the run | E10 |
| The CRAM is the original analysis | stage `archive`: the CRAM is decoded, restored (`gl1seq bam-restore`: the RG tag's place, the header's @SQ lines) and compared with the BAM record by record before the BAM is removed. Every later decode is checked by the restore step against the BAM's ordered digest, and a difference stops the run | E10 |
| Recording changes nothing in the original analysis | stage `original`, first sample: stock minimap2 on the same reads, its BAM compared with the recorded one record by record, both timed | the original analysis' control (v59) |
| It costs a fraction of the compute | every step is timed: wall time, CPU time, memory, and package energy where the counter is readable. Both routes are timed from the archive to a CRAM | E1: 8.6× in wall time and in CPU time for FixItFelix on NA12878 30× (gl1-seq 5.9) |
| Commitments reveal nothing, and prove what they claim | stage `records`: a batch of salted commitments. `commitments.py prove` and `check` work offline and on chain | `tests/test_pilot_commitments.py`: RFC 9162 trees, and the registry contract in an EVM through this client |

## What you need

**A machine.** Linux, x86-64 or aarch64, with 16 or more hardware threads and 32 GB of memory. One
30× genome in flight needs about 300 GB free for the work folder and about 70 GB of scratch for
`samtools sort`. Samples are processed one after another, and each sample's intermediate files are
removed before the next one starts.

**Time.** On the paper's 32-thread machine (Ryzen 9 8945HX), the original analysis of NA12878 at 30×
took 2 h 5 min:

- alignment and sorting: 1 h 51 min (193,558 CPU-s)
- the sidecar: 3 min
- the calls: 10 min

The verification is another full alignment, on the new reference, and takes about as long. gl1-seq's
own run of an update that masked 2.0 Mb of GRCh38 took 31 min where full recomputation took 4 h 29 min
(20-thread i9-12900HK, gl1-seq 5.9). In total, plan for about 5 h per 30× sample on a 32-thread machine, and
about 7 h for the first sample, which also runs the control. (These are estimates from those
measurements; your pilot measures its own.)

**Software.** `setup.sh` builds all of it from published sources:

- samtools and bcftools 1.21
- bcftools 1.21-gsq-b1, the batched caller
- minimap2 2.28 stock, and gsq-ht5 (the tie-reporting build)
- gl1-seq's engine

Python needs numpy and pycryptodome only. Signing transactions locally needs `eth-account`, which is
optional.

**Data.**

- **A few genomes.** Use genomes your governance allows for method validation, as CRAM files (or
  FASTQ pairs).
- **A code for each genome.** File names, logs and records name each sample by a code of letters,
  digits, `.`, `_` and `-`. Use your institution's pseudonymous codes, never names or other
  identifiers.
- **The reference FASTA the CRAMs were written against.** Decoding needs it, and it is the pilot's
  old reference.
- **An update.** This is a BED of intervals to mask, a table of edits, or a VCF of substitutions and
  indels. The paper's main update is GIAB's masked GRCh38, second release: the 12 intervals of
  [`GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed`](https://giab.s3.amazonaws.com/release/references/GRCh38/GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed)
  (false duplications and contamination) masked on the
  [GRCh38 no-alt analysis set](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/),
  which gives GIAB's published
  [`..._maskedGRC_exclusions_v2.fasta.gz`](https://giab.s3.amazonaws.com/release/references/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set_maskedGRC_exclusions_v2.fasta.gz).
  Do not mask FixItFelix's `duplicated.bed` as a whole: it lists both members of each duplicated
  pair, the false copies and the true loci they duplicate. This guide suggested that up to 5.10,
  wrongly; no published reference masks the true loci.

## Step by step

The commands below use `PH` for the pilot's folder and `K` for the unpacked release:

```
PH=/data/gsq-pilot; K=~/gl1-seq-5.11.10; PY=$PH/venv/bin/python3
```

### 1. Build the tools (once; about half an hour)

```
tar xzf gl1-seq-5.11.10.tar.gz
bash $K/pilot/setup.sh $PH
```

`setup.sh` makes a Python environment, builds the engine for this CPU and runs its unit tests. It
builds the external programs into `$PH/tools` from source archives, each checked against the SHA-256
recorded the first time, and runs the tie-reporting build's harnesses. Running it again skips what
is already done.

### 2. Make the update (minutes)

```
$PY -I $K/pilot/make_update.py --reference GRCh38_no_alt_analysis_set.fa --out $PH/updates \
    --name grc-v2 --mask GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed
```

This writes the following into `$PH/updates`:

- `old.fa`: the reference as the engine and the aligner read it, in upper case with every sequence
  in its order
- `grc-v2/new.fa`: the new reference
- one certificate per changed sequence, each read back from its file and verified holding nothing
  but the certificate
- `updates.json`

The same `old.fa` serves the original analysis, every update, and the decoding of CRAMs written
against the reference. CRAM checks each sequence's MD5 over its upper-case letters, which `old.fa`
keeps. `--edits TSV` takes one edit per line: sequence, 0-based position, bases deleted, bases
inserted. `--vcf` takes PASS records with one ALT.

### 3. Configure

```
$PY -I $K/pilot/pilot.py init --config $PH/pilot.json --work $PH/work \
    --tools $PH/tools/tools.json --updates $PH/updates/updates.json \
    --sample P0001=/archive/P0001.cram --sample P0002=/archive/P0002.cram --sample P0003=/archive/P0003.cram \
    --institution "Example Biobank"
```

`pilot.json` is a file to read and edit. The settings that matter most:

| Setting | Default | What it does |
|---|---|---|
| `verify` | `"all"` | the samples whose results are compared with full recomputation: `"all"`, `"first"`, or a list of codes |
| `control` | `"first"` | stock minimap2 on the same reads: `"first"`, `"all"` or `"none"` |
| `moving_rule` | `"stationary"` | for updates that move coordinates. `stationary` rests on a certified condition (THEORY.md Proposition 22). `tie-free` re-maps fewer pairs but rests on a condition the aligner reports about its own run (Proposition 21) |
| `cram_reference` | the old reference | another FASTA with the same sequences, if the CRAMs were written against one |
| `keep_fastq`, `keep_bams` | `false` | keep the intermediate files instead of removing them once they are no longer needed |
| `prices`, `cohort_size` | spot to on-demand cloud prices; 100,000 | the report's cost table: replace them with your own |
| `threads`, `sort_mem_total_mb` | `"auto"` | this machine's threads and memory |
| `disk_settle`, `fstrim` | `false` | the disk before each timed step. `"disk_settle": true` writes a short test file to measure the write rate and waits while it is below `disk_min_write_mb_s`; `"fstrim": "auto"` also trims the file system first, which needs `sudo` for `fstrim` (bench/v4/GO.md L2). Worth turning on where timings are taken on a solid-state disk that the run fills and empties: in the paper's second campaign the trimmed disk wrote its test file at a median of 5.7 GB/s. It does not shorten the stage that writes the BAM, which the paper's first campaign had put down to an untrimmed disk; what that stage waits for is in the report (section 5) |

The arm settings (`tiles_mean`, `call_batch`, `zone_rule`, the audit fractions) are the paper's.
Changing them leaves a pilot's results valid, but they can no longer be compared with the paper's.

### 4. Run (hours; resumable)

```
tmux new -s pilot "$PY -I $K/pilot/pilot.py run --config $PH/pilot.json 2>&1 | tee -a $PH/pilot.log"
$PY -I $K/pilot/pilot.py status --config $PH/pilot.json        # any time, from another terminal
```

Every step is timed, so run nothing else heavy on the machine meanwhile. After a stop (a power cut, a
full disk, `tmux kill-session`), the same command keeps the finished steps and goes on. `run` accepts
stage names (`check references plans reads original archive update verify records report`) to run
only some of them.

What happens to the files:

| File | Kept until |
|---|---|
| FASTQ rebuilt from a CRAM | the original analysis, its control and every verification of the sample are done |
| FASTQ named in the configuration | always kept: the pilot never removes your files |
| the original BAM | the CRAM has given it back record by record (the `.gord` sidecar, the header text and the BAM's digest stay) |
| gl1-seq's BAM and full recomputation's BAM | they are found identical. When they differ, both stay to be examined |
| the archive: CRAM, sidecars (`.gord`, `.names`, `.ties`, `.foot`), calls, and three small records (the BAM's header text, the reads record, the original analysis' digests) | kept |
| each update's CRAM and VCF, digests, results | kept |

### 5. Read the report

The `report` stage writes `$PH/work/PILOT_REPORT.md`, with the same data in
`$PH/work/results/pilot_report.json`. It contains:

- the verdict
- time and CPU per update, from the archive to a CRAM, for gl1-seq and for full recomputation
- what the stage after the aligner waited for (5.11.2): for each run, from the kernel's counters, the
  rates and the time a request to the storage took, the share of the stage in which tasks were stalled
  on I/O, and the busiest thread. This is where a site's storage shows. Requests of tens of
  milliseconds with tasks stalled most of the time mean the times are the storage's, and local scratch
  space will be faster; one thread at a whole core means they are the programs'
- the original analysis, with what recording costs against stock minimap2
- the archive's size per genome, against the FASTQ it replaces
- the cost per genome and per cohort at your prices
- the records and commitments
- what was checked and what it rests on

A pilot **succeeds** when all of the following hold:

1. Every verified sample-update pair is identical (the verdict line).
2. The control on the first sample found the same BAM.
3. Every CRAM gave its BAM back, and every later decode had the BAM's digest.
4. No run stopped on a check:
   - the restored BAM's digest
   - the reads digest
   - an audit (a keyed sample of reused pairs re-mapped in every run)
   - the tile control (a keyed sample of tiles called alone and compared with the batched calls)

Any other outcome is a finding, and the run records it. The result files (`results/*.json`) and the
logs (`work/logs`) hold counts, times, digests and paths, and may name the first differing record
and its position. The `*.diff_reads.tsv` files hold alignment records. Share them only as your
governance allows.

### 6. Records and their salted commitments (the `records` stage; seconds)

The `records` stage writes one record per object to `$PH/work/records/records.jsonl` (readable by
its owner only). A record holds the institution's code and digests:

| Object | Its record |
|---|---|
| `CODE/reads` | the reads digest (`gl1seq-reads/1`), the number of pairs, the SHA-256 of the source files |
| `CODE/original` | the reads digest; the reference by its GA4GH sequence-collection digest and SHA-256; aligner, caller and engine versions (the engine's SHA-256 too); the alignment's ordered and multiset digests; the calls' header and body digests; the SHA-256 of the CRAM, the VCF and each sidecar; the control's verdict |
| `CODE/UPDATE` | the hash of the original-analysis record it derives from; the update's certificates (SHA-256) and both references' digests; the moving rule; the semantics it ran under (`align/minimap2-sr/N`, `call/bcftools-mpileup/N`); the engine; the result's digests and CRAM SHA-256; the verification's verdict |

The stage then makes the batch of their commitments in `$PH/work/records/batch`:

- `batch.json` is the public part: schema, size, root, public references.
- `book.jsonl` is private, readable by its owner only. Per object it holds the record, the salt and
  the leaf.

For each record:

    leaf = keccak256("gl1seq-commit/1" ‖ salt ‖ keccak256(canonical JSON of the record))

The salt is 32 random bytes drawn for that record. The batch commits the head of an RFC 9162 Merkle
tree over its leaves (keccak256, with 0x00 before a leaf and 0x01 before a pair of nodes).

What this gives:

- **Hiding.** Without the salt, a leaf says nothing about its record, even a record that could take
  only a few values: a guess cannot be checked without the salt (2^256 possibilities).
- **Binding.** Another record, or another salt, with the same leaf would be a keccak256 collision.
- **One transaction per batch, of any size.** The measured commit cost is about 147,800 gas for a
  batch with five public references, whether it holds 12 leaves or 100,000.
- **Erasure.** Destroying a record's salt (`unlink`) leaves nothing that can tie its leaf to it,
  for the institution too. `withdraw` also marks the leaf on chain, and `verify` then reports it as
  no longer current.

The book is what ties commitments to records, so protect and back it up like the archive itself.

You can run the records stage again, for example after more samples finish:

- While a batch is not committed, it is made again with new salts.
- Once `commit` has put a batch on chain (its `batch.json` then names its id), that batch is kept for
  good. Records that are new or changed since go into `batch-2`, `batch-3` and so on. Each of these
  names the last committed batch as its parent.
- An object unlinked for erasure in a committed batch is never committed again.

### 7. On chain (optional)

`contracts/GsqCommitments.sol` (Solidity 0.8.28) is the registry. It handles:

- institutions, with an owner, operators (keys for automated pipelines) and a two-step hand-over
- curators who mark the institutions whose identity they checked
- batches that name their public references and their parent batches
- revocation of a batch, withdrawal of a leaf, attestations by third parties, and `verify`

`contracts/build/GsqCommitments.json` holds the bytecode that the client deploys. Running
`python3 -I $K/pilot/contracts/compile.py --check` compiles the source again with solc 0.8.28
(`--evm-version cancun`, optimizer on with 200 runs) and compares the result with that bytecode. The
registry runs on any EVM chain of the Cancun generation. gl1-seq's other contracts are on GenesisL1
(chain id 29).

```
C="$PY -I $K/pilot/commitments.py"; NODE=https://your-node; ME=0xYourAddress; KEY=/secure/key.hex
$C deploy   --rpc $NODE --from $ME --key-file $KEY                         # once per registry: about 2.0 M gas
$C register --rpc $NODE --registry 0xREG --name "Example Biobank" --meta '{"country":"..."}' --from $ME --key-file $KEY
$C operator --rpc $NODE --registry 0xREG --institution N --operator 0xPIPELINE --from $ME --key-file $KEY
$C commit   --batch $PH/work/records/batch --rpc $NODE --registry 0xREG --institution N --from 0xPIPELINE --key-file KEY2
```

A key file holds the sending account's private key in hex, and the client signs with it locally
(`pip install eth-account` in the venv). Without a key file, the node signs for an account it
manages. `commit` takes the batch folder that the records stage named (`batch`, then `batch-2` and
so on). It writes the batch's id, registry, chain and transaction into that folder's `batch.json`. The
institution's name and meta are public and stay on chain for good, so put in them only what the
institution means to publish.

### 8. Disclose, and check what was disclosed

```
$C prove --batch $PH/work/records/batch --object P0001/grc-v2 --out P0001-grc-v2.proof.json
$C check --proof P0001-grc-v2.proof.json                      # offline: the record gives the leaf, the leaf the root
$C check --proof P0001-grc-v2.proof.json --rpc $NODE          # and on chain: committed, by whom, when, still current
```

A proof bundle holds one record, its salt and its audit path. Give it only to the party you mean to
show that record to. That party then checks the files it was given against the record's digests:

- `sha256sum` for the CRAM
- `gl1seq digest --bam` for an alignment (decoded from CRAM and restored first: `samtools view -u
  --no-PG -T old.fa --input-fmt-option decode_md=0 X.cram | gl1seq bam-restore --in - --out X.bam
  --header X.bam.header`, whose report gives the same digest) and `gl1seq digest --vcf` for calls
- `gl1seq reads-digest --r1 --r2` for reads

An auditor records its conclusion on chain:

```
$C attest --rpc $NODE --registry 0xREG --batch-id B --statement-file audit.pdf --from 0xAUDITOR --key-file KEY3
```

### 9. Erasure

```
$C unlink   --batch $PH/work/records/batch --object P0001/reads            # the salt and record destroyed; prints the leaf
$C withdraw --batch $PH/work/records/batch --leaf LEAF --rpc $NODE --from $ME --key-file $KEY
```

## What is where

| What | Where | Who can read it |
|---|---|---|
| reads, alignments, calls (FASTQ, CRAM, BAM, VCF), sidecars | the work folder and the archive | the institution |
| records (codes, digests, versions, verdicts) and salts | `records.jsonl`, `batch/book.jsonl`, both owner-only | the institution, and any party it gives a proof |
| roots, sizes, schema ids, public references (GA4GH digests of the public references, the engine's version), parent batches, times; the institution's name and meta | the chain, if the institution commits | everyone, permanently |

No sample code, record or digest of personal data goes on chain. A batch's number of leaves is
public, so batch objects in groups whose size you are content to publish.

## Scope: what a pilot does not cover

- **Aligner.** The reuse conditions are stated and tested for minimap2 `-ax sr` and bcftools
  mpileup/call.
  - BWA-MEM breaks ties by each read's position in the input. It needs the name-keyed build and a
    fixed insert size (B29), which this kit does not include.
  - DRAGEN is closed, so its conditions cannot be stated or checked from outside.
- **The original analysis is run anew.** The pilot aligns with minimap2 again. It does not reuse an
  existing BWA-MEM or DRAGEN alignment.
- **After alignment.** Duplicate marking, base-quality recalibration and joint genotyping have no
  reuse contract yet.
- **One update at a time.** Each update is applied to the original analysis. Successive corrections
  are measured in the paper (E6), but the kit does not chain them.
- **Storage.** The sidecars take 14.1 GB per 30× genome, uncompressed (BIOBANKS.md §5).

## The files of the kit

| File | What it is |
|---|---|
| `setup.sh` | builds the engine and the external programs (step 1) |
| `make_update.py` | the new reference and its certificates from a BED, a TSV or a VCF (step 2) |
| `pilot.py` | the pilot: `init`, `run`, `status` (steps 3 to 6) |
| `commitments.py` | salted commitments and the registry's client (steps 6 to 9); standard library and gl1-seq only |
| `contracts/GsqCommitments.sol`, `contracts/compile.py`, `contracts/build/GsqCommitments.json` | the registry, how it is built, what is deployed |
| `BIOBANKS.md` | what biobanks keep, what a reference update costs them, what is proven, costs, scope |
| `../tests/test_pilot_kit.py`, `../tests/test_pilot_commitments.py` | the kit's tests: updates accepted by the engine's plan, every stage with stand-ins, the batch round trip, the contract in an EVM through this client |
