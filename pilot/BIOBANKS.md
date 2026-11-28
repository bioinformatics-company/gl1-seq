# gl1-seq for biobanks: CRAM archives, existing pipelines, costs

This note states what gl1-seq offers an organisation that holds tens or hundreds of thousands of
sequenced genomes, what is proven, what is measured, what it costs, and where its scope ends. Every
number is either measured by the campaign (`bench/v4`, cited by experiment) or quoted from a source
listed at the end. Numbers marked *E10* come from the CRAM experiment and are filled in from
`results/e10_cram.json` when it has run.

## 1. What biobanks keep, and how they made it

| Resource | Genomes | Sequencing | Alignment and calling | What is kept for users |
|---|---|---|---|---|
| UK Biobank | about 500,000 | Illumina NovaSeq 6000, S4 flow cells; Wellcome Sanger Institute and deCODE | two versions: BWA-MEM/GATK (the 200k pipeline, GraphTyper joint calls) and Illumina DRAGEN 3.7.8, the canonical release | lossless CRAMs with unmapped reads ("original FASTQs can be re-created from the lossless CRAMs"), gVCFs, VCFs; about 18 million individual-level files; access only on the UKB Research Analysis Platform [1, 2] |
| All of Us | 414,830 short-read genomes | Broad, University of Washington, Baylor | aligned to GRCh38; DRAGEN 3.7.8 named for the genotyping step | one CRAM and index per participant in the Controlled Tier; egress charged [3] |
| 1000 Genomes, high coverage | 3,202 (602 trios) | NovaSeq, 30x (NYGC) | BWA-MEM and GATK under the functional-equivalence standard; reanalysed since with DRAGEN 3.5, 3.7, 4.0, 4.2 and 4.4 | CRAMs (the campaign's input), and each reanalysis as a new public data set [4] |

The functional-equivalence (FE) standard that most large programmes follow fixes BWA-MEM 0.7.15
with `-K 100000000` "for deterministic results", the GRCh38 reference with alternate, decoy and HLA
contigs, duplicate marking, base-quality recalibration, quality scores binned to four values, and
lossless CRAM as the output [5].

Two facts follow. The reads of these programmes exist only as CRAM: a reference update means
decoding every CRAM back into reads before anything is re-aligned. And each programme has already
re-run whole cohorts more than once (UK Biobank released two alignments of the same genomes; the
1000 Genomes cohort has five DRAGEN reanalyses), at the full cost of alignment each time.

## 2. What a reference update costs today

GRCh38 carries known errors. FixItFelix (Behera et al., 2023) counts about 1.2 Mbp of falsely
duplicated sequence and 8.04 Mbp of falsely collapsed regions, which together affect variant calls
across 9.24 Mbp, 33 protein-coding genes and 12 medically relevant ones; its corrected reference
masks the false copies and adds decoys from T2T-CHM13 [6]. Applying such a correction to an
archive has two known routes:

* **Re-align everything.** FixItFelix quotes "~24 CPU hours" for re-mapping a 30x genome [6]; the
  5.9 campaign measured 84.1 CPU-hours for alignment, sorting and tiled calls of NA12878 at 30x on
  GRCh38 with 2.0 Mb masked (E1, 302,751 CPU-s, 4 h 29 min on 20 threads of a laptop-class CPU).
* **Re-align the reads of the affected regions.** FixItFelix's own suggestion: "around 4~5 min CPU
  time" per genome [6]. It is not exact: reads outside the regions whose alignments change are not
  re-aligned, and the result differs from full re-alignment. E1 measures this arm
  (`region_remap`) read by read and call by call.

## 3. What gl1-seq does instead, and what is proven

gl1-seq re-aligns exactly the read pairs whose alignment can change, and gives every other pair its
old records. The result is **identical, record for record and call for call, to re-aligning
everything** with the same aligner and caller, and every run checks it:

| Evidence | What it shows |
|---|---|
| E1 (NA12878 30x, four updates) | each gl1-seq arm compared with full recomputation: the BAM records in the same order and the VCF records equal in every field |
| E2 (replicates) | the same, run after run, by content digest; and full recomputation reproduces itself |
| E7 (200 adversarial synthetic updates) | repeat families, segmental duplications, tandem arrays, N runs, masks, moves and deletions of copies: every case exact |
| E8 (audits pooled) | a keyed random sample of the reused pairs re-aligned in every run: 0 differing, with a one-sided 95% bound on the per-pair failure rate |
| The original analysis' control | the tie-reporting minimap2 build gl1-seq records with writes the same BAM as stock minimap2 |
| Targeted cases (5.11, E7) | cases built where a rule could fail, among them an indel in a long imperfect repeat whose REF allele reaches kilobases past its calling tile: exact with the reach check that 5.11 adds (DESIGN §3.2), and not without it |

The reuse contracts for minimap2 and bcftools are derived from those programs' source and tested in
every run; they are not proven as the certificates are. 5.11 closes a gap an outside review found
in the calls' contract (5.10 could have reused a call whose REF allele spans a changed base far
outside the tile; no run showed it), binds every update to the reads the analysis was made from by
their content, and requires an update to keep the set and order of the reference's sequences (a
reference that adds decoy sequences is not supported yet).

Measured speed (NA12878 30x, Kodlix i9-12900HK, 20 threads; gl1-seq 5.9; an update that masked
2.0 Mb of GRCh38): full recomputation 16,147 s and 302,751 CPU-s; gl1-seq 1,876 s and 35,165 CPU-s;
**8.6x in wall time and in CPU time**. That update masked all 24 intervals of FixItFelix's
`duplicated.bed`, the false copies and the true loci they duplicate, which no published reference
does: it is a measurement of speed and exactness on a constructed update. The Ryzen campaign of
gl1-seq 5.11 (v60) measures GIAB's published masks (12 intervals, the false copies and
contamination only), with replicates, intervals and accuracy against GIAB's benchmarks.

### CRAM-only archives (5.11, E10)

gl1-seq reads the pairs from the alignment itself (`classify --reads-bam`, `gl1seq
reads-from-bam`): the original analysis' BAM, or its CRAM, and the ordinal sidecar give back every
pair in the order the aligner read it. **No FASTQ is needed after the original analysis.** Two
things a CRAM does not hold as the original files held them are put back, and both are checked at
every use rather than assumed:

* **The records' bytes.** htslib decodes a CRAM with the read-group tag after a record's other
  tags and with two added fields on the header's sequence lines. `gl1seq bam-restore` puts both
  back and compares the ordered digest of the BAM it writes (SHA-256 over every record) with the one
  the original analysis recorded; another digest stops the run. So an archive that keeps the CRAM,
  the sidecars and about a kilobyte of records knows at every decode, with whatever htslib it has
  by then, that it holds the alignment its sidecars were made for.
* **The read names' endings.** The aligner prints a pair's name without a trailing /1 or /2 but
  draws its choice among equally good places from the name as it stood. The reads record notes the
  endings, they are put back, and the reads digest of the pairs given back (names, bases,
  qualities) is checked against that of the FASTQ files they came from.

Both were found by running the route on the campaign's stand-in before release, where the first
version failed its own checks (engine/DESIGN.md §4.2a). E10 measures both routes from CRAM to CRAM:

| Route | Steps | Wall | CPU | Exact |
|---|---|---|---|---|
| full recomputation | FASTQ rebuilt (samtools collate, fastq), align, sort, call, write CRAM | *E10* | *E10* | records as multisets *E10* |
| gl1-seq | CRAM decoded and restored (digest checked), pairs from the alignment (reads digest checked), gl1-seq, write CRAM | *E10* | *E10* | in order *E10* |

## 4. Scope, and how a biobank enters

**Exact reuse is a property of an aligner, not of a file format.** gl1-seq states, for each program,
the conditions under which an old result equals recomputation (its declared semantics) and checks
them. Today they are stated and tested for minimap2 `-ax sr` and bcftools mpileup/call.

* **BWA-MEM**, which the FE standard and UK Biobank's first pipeline use, cannot be reused exactly as
  released: a read's alignment depends on where it sits in the input. bwa mem breaks ties between
  equally good alignments with a hash of the read's ordinal in the input stream, and estimates the
  insert-size model from each batch of reads. B29 measures it on chr21, with no change of reference
  at all: 483 of 9,985 pairs map differently alone than among all the others, with the insert size
  estimated or fixed. A build that keys the tie-breaking on the read's name instead
  (`bench/bwa_nk`, a 20-line patch that changes nothing else), with `-I` fixing the insert size,
  makes every pair independent of the others; with both, and with the block set modelling how bwa's
  index replaces ambiguous bases, reuse after five masks gave alignments identical to full
  re-alignment. A whole-genome reuse contract for BWA-MEM is work still to do.
* **DRAGEN** is closed source; its conditions cannot be stated or checked from outside.
* Steps after alignment that the FE standard adds (duplicate marking, base-quality recalibration,
  joint genotyping across a cohort) have no reuse contract yet; gl1-seq's measured pipeline is
  alignment, sorting and per-sample calling.

A biobank therefore enters by **one original analysis with gl1-seq's recording**: minimap2 with the
tie-reporting build piped through `gl1seq original-tee`, which writes the same BAM as stock
minimap2 plus the sidecars. Its cost is one full alignment, which the next reference change would
cost anyway. What the recording adds is small and measured. The tie report alone changes minimap2's
time by 0.2% in wall time and −0.3% in CPU time, within run-to-run noise (B27, 500,000 pairs, three
runs each). The sidecar step after the sort took 191 s and 557 CPU-s against 6,656 s and 193,558
CPU-s for alignment and sorting (v59, NA12878 30×, 0.3% of the CPU). The whole recording against
stock minimap2 on the same reads is the original analysis' control (*v59 control*). From then on
every reference or annotation update costs what gl1-seq costs, and each result is checked against
the declared semantics in every run.

## 5. Storage: what an archive keeps per genome

Measured on NA12878 at 30x (E1's original analysis; CRAM sizes *E10*):

| File | Size | Purpose |
|---|---|---|
| BAM (coordinate-sorted) | 35.1 GB | the original analysis |
| CRAM 3.0 of the same records | about 16 GB (*E10*) | what archives keep |
| footprints (`.foot`, ht5) | 8.8 GB | the conditions gl1-seq checks per pair |
| ordinals (`.gord`) | 3.05 GB | each record's pair: restores the aligner's order |
| name fingerprints (`.names`) | 1.52 GB | checks that pairs and records match |
| tie bits (`.ties`) | 0.76 GB | the tie-free rule for updates that move coordinates |
| **sidecars together** | **14.1 GB** | everything gl1-seq needs beside the alignment |
| FASTQ (gzip, both mates) | about 65 GB | no longer needed once the sidecars exist |

A gl1-seq-ready CRAM archive holds about 30 GB per genome, against about 16 GB for CRAM alone and
about 81 GB for CRAM and FASTQ. The sidecars are uncompressed binary today; reducing them (the
footprints above all) is planned work.

## 6. Costs per genome and per cohort

Compute is billed by the CPU-hour, storage by the GB-month. The arithmetic below uses the campaign's
measured CPU time and quoted cloud prices (us-east-1, verified October 2026 [7, 8]); prices vary by
provider and contract, so the table gives a range and its inputs.

| Item | Per genome | Per 500,000 genomes |
|---|---|---|
| full recomputation per update, 84.1 CPU-h at $0.013 to $0.051 per vCPU-hour (spot to on-demand, c7a.16xlarge) | $1.08 to $4.31 | $0.54M to $2.16M |
| gl1-seq per update, 9.8 CPU-h | $0.13 to $0.50 | $0.06M to $0.25M |
| saved per update | $0.95 to $3.81 | $0.48M to $1.90M |
| sidecars kept a year in S3 Glacier Deep Archive ($0.00099 per GB-month), 14.1 GB | $0.17 | $84,000 |
| the same in S3 Glacier Instant Retrieval ($0.004) | $0.68 | $339,000 |
| bringing them back for an update from Deep Archive (bulk, $0.0025 per GB) | $0.035 | $17,700 |

In archival storage the sidecars cost a few percent of what one update saves; in standard storage
($0.021 to $0.023 per GB-month) they cost about as much a year as one update saves, so they belong
in an archive tier, brought back when an update comes. The CPU figures are hardware threads of the
campaign's machines; a cloud vCPU of the c7a family is a whole core, so the dollar figures are
illustrative and the CPU-hours are the measurement.

## 7. Provenance without moving data

Private genomes stay with the institution. What can go on a public chain is a **salted commitment**:
a hash of the institution's record of an object (a genome, an alignment, an update's result) and a
secret random salt. It proves later that the record existed and has not changed, without revealing
it; destroying the salt unlinks the commitment from the data. A commitment can name the public
objects it depends on (the reference's id, the update's certificate) and the commitments it was
derived from, so that an update's provenance (which original analysis, which certified reference
change, which engine and semantics, which result) is auditable by anyone the institution shows
the records to.

The parts of this mechanism:

| Part | What it does | Measured |
|---|---|---|
| leaf | keccak256("gl1seq-commit/1" ‖ salt ‖ keccak256(record)), with 32 random bytes of salt per record and the record as canonical JSON | hiding without the salt; binding up to keccak256 collisions |
| batch | the head of an RFC 9162 Merkle tree over a batch's leaves, with its size, schema id, public references (GA4GH sequence-collection digests of the references, the engine's version) and parent batches | about 147,800 gas per batch with five references, the same for 12 leaves as for 100,000 |
| inclusion | the audit path of one leaf, checked offline by `pilot/commitments.py` and on chain by `verify` (a view call) | path of 17 hashes for 100,000 leaves |
| erasure | the salt destroyed in the institution's book (`unlink`); the leaf marked withdrawn on chain (`withdraw`), which `verify` then reports as not current | about 48,000 gas for one leaf |
| registry | `pilot/contracts/GsqCommitments.sol`: institutions with an owner, operators and a two-step hand-over; curators who mark checked institutions; batches that can be revoked; attestations by third parties | 8,775 bytes of runtime code; about 2.0 M gas to deploy |

Gas was measured on the compiled contract in an EVM (revm, Cancun) by the client's own commands
(`tests/test_pilot_commitments.py`). The pilot kit (`pilot/README.md`) writes the records of every
object it makes: the reads, the original analysis and each update's result. It builds their batch
and takes an institution from registration to disclosure and erasure.

## 8. Starting a pilot

`pilot/README.md` is the procedure. `pilot/setup.sh` builds the tools. `pilot/make_update.py` turns
a BED of masks, a table of edits or a VCF into a certified update. `pilot/pilot.py` then runs on the
institution's machine, sample by sample, everything this note claims:

- the FASTQ rebuilt from each CRAM
- the original analysis with recording, and its control
- the CRAM archive, with its round trip checked by digest and record by record
- gl1-seq from the CRAM, with the restored BAM's digest and the reads digest checked
- full recomputation, with the comparison record by record and call by call
- the records and their batch of salted commitments
- a report with the verdict, the times, the storage and the costs at the institution's own prices

Nothing leaves the machine unless the institution commits a batch's root.

## Sources

1. UK Biobank, Final whole genome sequencing release, FAQs v1.0 (30 November 2023): https://www.ukbiobank.ac.uk/media/dovbae03/uk-biobank-final-whole-genome-sequencing-release-faqs_v1-0.pdf
2. UK Biobank Data Showcase, Category 185, DRAGEN WGS: https://biobank.ctsu.ox.ac.uk/ukb/label.cgi?id=185
3. All of Us Research Program, short-read WGS data in the Researcher Workbench: https://support.researchallofus.org/hc/en-us/articles/29475228181908
4. AWS Public Sector Blog, The 1000 Genomes Project reanalyzed: https://aws.amazon.com/blogs/publicsector/the-1000-genomes-project-reanalyzed-a-new-analytical-baseline-for-human-genomics/
5. CCDG pipeline standardization (functional equivalence): https://github.com/CCDG/Pipeline-Standardization/blob/master/PipelineStandard.md; Regier et al., Nat Commun 2018: https://pmc.ncbi.nlm.nih.gov/articles/PMC6168605
6. Behera et al., FixItFelix: improving genomic analysis by fixing reference errors, Genome Biol 2023: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-02863-7
7. c7a.16xlarge prices, us-east-1: https://calculator.holori.com/aws/ec2/c7a.16xlarge/us-east-1
8. Amazon S3 prices (verified October 2026): https://www.manageengine.com/cloudspend/articles/s3-pricing-guide.html
