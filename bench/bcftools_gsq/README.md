# bcftools 1.21-gsq-b1: many tiles per mpileup run, each as if alone

gl1-seq calls variants tile by tile (`call/bcftools-mpileup/4`, engine/DESIGN.md §3): a tile's
records are what `bcftools mpileup -r TILE | bcftools call -mv` writes, so a tile whose reads did
not change keeps its old records. One process per tile costs about 0.4 s of process start and index
loading per tile: on a whole genome at 25-kb tiles (116,414 tiles) that was 0.56 h of the full arm's
0.96 h of calling, and most of gl1-seq's calling time (4.1 campaign, NA12878).

`call/bcftools-mpileup/5` (4.2) calls many tiles in one run (`mpileup -R TILES`), with the
requirement that each tile's records are exactly the records it gets when called alone. Stock
bcftools does not meet it.

## What leaks from one region to the next

`mpileup` keeps one `bcf_call_t` for the whole run. `bcf_call_combine` (bam2bcf.c) returns before it
computes the bias z-scores at a site without an alternate allele (`if (!has_alt) return 0;`), and for
an indel it computes RPBZ, MQBZ and SCBZ but never BQBZ and MQSBZ, which `bcf_call2bcf` prints all
the same. So an indel record carries the BQBZ and MQSBZ of the last earlier site, in the same run,
that had an alternate allele. A tile called alone starts from the zeroed configuration, so an indel
before its first such site prints `BQBZ=0;MQSBZ=0`; called after other regions, it prints whatever
the previous region left (or nothing, when that was "not computed").

The second leak is a random generator. A column of more than 255 bases is sampled to 255
(htslib `errmod_cal`, `ks_shuffle` with `hts_drand48`), and mpileup seeds the generator once, when it
starts (`hts_srand48(0)`, or `--seed`): a region called after others draws where they stopped. On a
whole genome at 30x such columns occur (deep repeats); the chr21 stand-in, at low coverage, has none.

Found on the chr21 stand-in (`bench/bcftools_gsq/batch_test.py`, pysam's bcftools 1.24): of about
1,250 tiles of 5 kb, 2 differed between batched and single-tile calls in batches of tiles at least a
tile apart, and 2 others in batches of adjacent tiles; each in one indel record within a few hundred
bases of the tile's start, and only in BQBZ and MQSBZ. With those two fields removed from indel
records, about 3,200 tiles (15,902 records) were identical, every field of every record. The genotypes never differ (`bcftools call`
reads the likelihoods, not these annotations).

## The patch

`apply_batch_patch.py` adds `gsq_reset_call_state()` to mpileup.c, which sets the scalars
`bcf_call_combine` can leave behind (VDB, RPBZ, MQBZ, BQBZ, MQSBZ, SCBZ, NM, SGB, FS) to zero, their
value in a new process, and seeds `hts_drand48` again with mpileup's seed (0, or the `--seed` given,
which the patch keeps), and calls it before each region of `-R`; and sets the version to
`1.21-gsq-b1`. Called with one region, the output is bcftools 1.21's byte for byte; with several, each
region starts from a new process's state, and its records are the records it gets alone. The stale
values themselves stay as bcftools prints them: they are bcftools' output, and the tiles must equal
it.

`bench/home/tools.py` builds it from the bcftools 1.21 release (the same archive as the stock build,
checked against its recorded SHA-256) into `TOOLS/bcftools-gsq`, beside the stock build.

## How it is checked

- `tests/test_v42_batches.py`: the patch applies to the two places it edits and refuses a tree it
  has already edited.
- Every original analysis of a 4.2 campaign (the pilot's first, within its first hour) calls a keyed
  sample of 2,000 tiles, and up to 1,000 of the tiles with a record of raw depth over 255 (where the
  generator samples columns), again one per process with stock bcftools, and compares each with the
  batched calls' records of the tile, line for line (`arms.Ctx.tile_control`); a single difference
  stops the campaign.
- Every reused tile that the call audit draws is called too, in another batch than the original's,
  and compared with the reused records (vcf-assemble, exit status 3), as in 4.1.
- Full recomputation and gl1-seq call different sets of tiles in different batches; their VCFs must
  be identical, every field, in every arm (exactness).
