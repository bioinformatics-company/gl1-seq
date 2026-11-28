# The whole genome, on top of the chr21 pilot

`genome/whole_genome.sh` (gl1-seq 5.11.19) writes GRCh38 in full and the pilot's 12 genomes over
every chromosome the 1000 Genomes panel covers, to the pilot's GenomeStore and GenomeRegistry, with
the pilot's key. Everything the pilot wrote for chr21 is reused: those objects are on chain already
and are not sent again.

## What it writes

| | The pilot (on chain) | The whole genome (new entries) |
|---|---|---|
| Assembly | `GRCh38 chr21 (pilot)`: chr21 | `GRCh38`: every sequence of the UCSC no-alt analysis set but chrEBV: chr1-chr22, chrX, chrY, chrM and the unlocalized and unplaced scaffolds |
| Layers | chr21's soft mask, overview and genes | every sequence's soft mask and overview; the genes of every sequence (GENCODE 50, HGNC names, UniProt reviewed proteins) |
| Genomes | 12 entries, chr21, two haplotypes each | 12 new entries, the same samples: chr1-chr22 with two haplotypes each, chrX with two for a woman and one for a man |

The samples, their families, populations and sex come from the IGSR pedigree file, as in the pilot.
The panel has no genotypes for chrY, chrM or the scaffolds, so the genomes carry no haplotypes
there: a reader sees those sequences as not called, not as the reference.

**A man's chrX.** The panel writes a man's chrX genotypes as diploid, heterozygous ones among them.
A man carries one X, so his chrX is one haplotype: an allele is taken where every allele of the
genotype is that allele, and a heterozygous genotype is skipped and counted (`heterozygous_haploid`
outside the pseudoautosomal regions, `heterozygous_par` inside them, where the second allele is the
Y's copy). The counts are in each genome's metadata (`vcf_stats`).

**chr21.** Objects are content-addressed, and chr21 comes out byte for byte as the pilot wrote it:
the same reference file, the pilot's own chr21 subset of the panel, the same rules. `prepare` checks
this against the chain before anything is sent (`work/compare.log`), and `push` sends only the
objects the store does not hold.

**The pilot's entries** stay as they are; the new entries' metadata name the entry each supersedes
(`supersedes`). After the push, `supersede` marks the pilot's 13 entries superseded (status 2), so
that lists show the whole genome only. Their data stays readable, and the status can be set back
(`deploy.py status ... --status active`).

## Before you start

* The machine and folder of the pilot (`PILOT`, the pilot's `W`: its `inputs/`, `work/` and
  `contracts.json` are reused), and this release unpacked beside the pilot's.
* `bcftools`, `curl`, and Python 3 with `pycryptodome` (checked: without it Keccak is pure Python and
  the whole genome would take days) and `eth-account` (signing). `pyrevm` only for `rehearse`.
* Space: the panel's 23 files (`fetch` shows their size from the directory listing and checks the
  free space first) and about 25 GB more for the samples' subsets, the work files and the pack.
* Memory: each build job holds one haplotype of the sequence it builds (chr1: about 1.5 GB) and the
  main process the pack's index and the plan (a few GB). 32 GB with `JOBS=8`, 16 GB with `JOBS=4`.
  `JOBS` is half the CPUs unless set.
* The pilot's account and key: `FROM=0x4dd43a38be45670a3FbDF57da1F00f05c9534F6B` and its key file,
  which is never printed. The registry's owner is a curator, so it may add the new entries.
* tmux: the stages run for hours, and the push for about a day.

## Steps

```sh
tar -xzf ~/Downloads/gl1-seq-5.11.19.tar.gz -C ~/gsq/gl1seq && cd ~/gsq/gl1seq/gl1-seq-5.11.19
tmux new -s grch38
export W=~/gsq/grch38                           # this run's folder (made if missing)
export PILOT=~/gsq/pilot21                      # the folder that was W for the pilot
export FROM=0x4dd43a38be45670a3FbDF57da1F00f05c9534F6B KEY=~/.gsq/owner.key   # the pilot's account and key file

genome/whole_genome.sh fetch       # 1. inputs and checksums
genome/whole_genome.sh prepare     # 2. pack and plan, every id checked, chr21 compared, cost (nothing sent)
genome/whole_genome.sh push        # 3. write it (asks yes; run again to go on after any stop)
genome/whole_genome.sh check       # 4. read the chain back against the pack
genome/whole_genome.sh supersede   # 5. mark the pilot's entries superseded (asks yes)
genome/whole_genome.sh atlas       # 6. how to give the pack to the atlas server
```

Each stage can be run again; a stage that stops says why and what to do.

1. **fetch** links the pilot's inputs (the reference, genes, proteins, names, pedigree and chr21's
   panel file) and checks them against the pilot's `SHA256SUMS`; downloads what the pilot's folder
   lacks; reads the panel directory's listing and takes each sequence's file, its latest version
   where there are several (`.v2`, ...); shows their size against the free space
   (`SPACE_OK=1` goes on anyway); downloads them, with their indexes where the directory has them
   (resumable: run it again after a cut); checks that every gzip file is whole; writes
   `inputs/SHA256SUMS`; and checks that the files the pilot used are the same.
2. **prepare** takes the 12 samples' columns of each panel file (`bcftools view -s ... -a -c 1`,
   `VCF_JOBS` files at once; chr21: the pilot's own subset); reads the pilot's entries from the
   chain, every object checked against its id (`work/pilot.json`); writes the genomes' metadata
   from the pedigree file (`work/genomes.json`, with which sequences a genome carries once and the
   pseudoautosomal regions), the assembly's and the genes'; runs `prepare.py` (the plan entry by
   entry, up to 4096 objects and 380 kB a transaction) with the pilot's account, and checks that the
   plan's contracts are the pilot's; rebuilds every haplotype and every reference sequence from the
   pack and checks every id (`work/verify.log`); checks each man's chrX against his own genotypes
   (`work/sexcheck.log`: outside the pseudoautosomal regions a man's are homozygous or haploid, so
   heterozygous ones in a share a woman's chrX has would mean the sample or the pedigree file is not
   what it says); compares chr21 with the pilot's on chain (`work/compare.log`, which must end
   "chr21 as the pilot wrote it"); and shows the cost, part by part, with the account's balance
   (`work/cost.txt`). Read `cost.txt` before pushing.
3. **push** shows the balance and the base fee, refuses unless the last prepare run passed every
   check (`work/prepared.ok`, no difference in `compare.log`, no suspect in `sexcheck.log`), and
   asks yes after showing the calls, the gas, the L1 and the time. It writes entry by entry: the
   reference with its layers and the `GRCh38` assembly first, then each genome's objects and its
   entry, so that every entry written is whole and readable as soon as it is in the registry.
   Transactions go out at exactly `GWEI` (50) with several in flight (their gas limits up to
   `INFLIGHT`, 400 million: two to four a block, below the block's 1 billion). When the base fee
   rises above `GWEI` it waits for it to come down (an hour at most) with fewer in flight. A line
   every 10 minutes gives the progress and the time left; everything is also in `work/push.out` and
   `pack/push.log`.
4. **check** reads the chain back: every object's word, the code of 2000 data contracts spread
   evenly over the pack, the sequences and the entries, against the pack.
5. **supersede** first checks that the registry holds every new entry, active and as the pack has
   it, then sets the pilot's 13 entries to superseded (13 small transactions).
6. **atlas** prints how to give the pack to the atlas server, which then takes the objects from the
   pack (each checked) instead of reading hours of them from the chain.

`rehearse` (between prepare and push, optional) writes the pilot and then the whole genome to a
local test chain (pyrevm) and checks it. It holds the whole chain state in memory: a large machine
only. The release's tests run both scripts stage by stage on mock downloads and a local chain
(`tests/test_whole_genome_script.py`), and the same writes on a node that mines blocks, refuses
transactions ahead of the nonce it has seen, raises its base fee for a while and lets an account
run out of funds (`tests/test_whole_genome.py`).

## Cost and time

From the contracts' measured costs (`genome/README.md`, Costs): the reference with its layers about
66 gas a base, some 200 billion gas for the 3.1 billion bases; a genome about 7,500 gas a haplotype
allele. The pilot's children carry 82,509 to 103,603 haplotype alleles on chr21, so some 5 to 6.5
million over the genome: about 38 to 48 billion gas a genome. In all about 700 billion gas, some
35,000 L1 at 50 gwei (between 30,000 and 42,000), less chr21's part, which is on chain already.
`work/cost.txt` gives the plan's own figure before anything is sent.

* fetch: the download of the panel's files.
* prepare: a few hours (bcftools reads each panel file in full, and every haplotype is built twice,
  once for its id and once to check it).
* push: some 700 billion gas at up to 300 million gas a block of 13.5 s: about 9 hours when every
  block takes the transactions in flight; allow a day.
* check: an hour or two, depending on the endpoint.

## If something goes wrong

* **A push stops** (Ctrl-C, the network, the endpoint, a reboot): run `push` again. It waits for the
  account's pending transactions, asks the store which objects it holds and the registry which
  entries, and goes on; nothing is written twice. To stop a push, press Ctrl-C in its window, or stop
  its process by its PID.
* **The balance runs out**: the push waits for its transactions in flight, then stops and says so.
  What it wrote stays: every entry before the stop is whole. Fund the account and run `push` again.
* **The base fee stays above `GWEI` for an hour**: the push stops; run it again later, or with a
  higher `GWEI`.
* **compare.log shows DIFF**: do not push. chr21 would be written again, differently: find out why
  (another panel file, another subset) first.
* **verify.log shows a failure**: prepare stops there, and push refuses until a prepare run passes
  every check; keep `work/verify.log` and the pack.
* **sexcheck.log shows SUSPECT**: a man's chrX has as many heterozygous genotypes as two copies give.
  Do not push before finding out why; `SEX_OK=1` goes on only once you know the counts are right.
* **Another program sends from the same account** while the push runs: the push stops at the first
  nonce it finds taken. Let nothing else send from this account until the push has finished.

## Settings

`W` (required), `PILOT`, `FROM` and `KEY` (prepare's plan, push, supersede); `RPC` (default
`https://rpc.genesisl1.org`), `GWEI` (default 50), `JOBS` (default half the CPUs), `VCF_JOBS` (panel
files subset at once, default 4), `INFLIGHT` (push: the gas limits of the transactions in flight,
default 400000000; 0 sends one at a time), `MAXTX` (call data a transaction, default 380000),
`STORE` and `REGISTRY` (default: the pilot's `contracts.json`, else GenesisL1's genome contracts),
`SAMPLES` (default the pilot's 12), `SPACE_OK=1` (go on with less free space than asked),
`OFFLINE=1` (prepare without reading the pilot from the chain: the new entries then name nothing
they supersede, and chr21 is not compared; not for the real run), `SEX_OK=1` (prepare and push go
on although `sexcheck` found a suspect), `EXCLUDE` (sequences left out where the reference file
holds them, default `chrEBV`; prepare says which it left out).

Only open-access genomes are written: chain state is permanent.
