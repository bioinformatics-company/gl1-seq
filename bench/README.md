# Benchmarks

Thirty-one reproducible benchmarks on public or synthetic data (B13 has a repository part, B13r; B26 a re-analysis with planner v2), and a runbook for whole genomes (`home/`). Each script writes `results/<name>.json`;
`summarize.py` turns them into [RESULTS.md](RESULTS.md), the tables quoted in the README, THEORY
and the manuscript. B9, B10 and B14 also write their own `results/<name>.md`, which RESULTS.md
includes.

| Script | What it measures | Runtime (one core) |
|---|---|---|
| `b1_storage.py` | bytes per symbol of chr21, chr22 and the human proteome against FASTA, gzip, xz, zstd, .2bit and GL1ENCv2 | ~6 min |
| `b2_cohort.py` | chr21 haplotypes drawn from gnomAD allele frequencies: deltas, bases shared with the reference (content-defined leaves vs fixed chunks), collection-compressor and VCF baselines, diff and merge | ~40 min |
| `b3_proofs.py` | range-proof size and verification time against GL1 chunk proofs and a binary Merkle tree | ~1 min |
| `b4_gas.py` | on-chain costs in revm (Cancun rules, no precompiles): upload, register, reads, commits, refget, claims, a disputed true claim, a refuted false claim, and materializing the same haplotype instead | ~5 min |
| `b5_speed.py` | latency of the repository API used by the CLI and MCP server: import, reads, proofs, edits, diff, merge, export (positions uniform over the chromosome) | ~3 min |
| `b6_theory.py` | leaf and node statistics against the model, edit locality (uniform positions, N runs and the centromeric satellite arrays reported apart), batch edits, leaf-aligned layers against absolute, gap-encoded and span-augmented layers, history independence with indels | ~4 min |
| `b7_panel.py` | 6,398 real phased haplotypes (1000 Genomes panel, chr21:16.6-16.8 Mb): cohort growth of gl1-seq objects, fixed chunks (same leaf codec, flat manifests or a content-defined index), deltas and zstd, sharing with the reference, and the same cohort without linkage | ~15 min |
| `b8_ports.py` | the ids `gsq add` computes for chr21 from the Python reference and the Go, C++ and JavaScript ports (Chromium, through Playwright when installed): equal ids, and time per implementation | ~2 min |
| `b9_baselines.py` | matched baselines with the same leaf codec and chunk sizes: AMST against prolly/Noms-style trees (16- and 64-symbol windows, no minimum or maximum), POS-tree-style trees (ForkBase), fixed chunks, and AMST ablations; storage, worst-case objects in runs of N, certification context, edit locality, proof sizes, sharing, write-time verification cost | ~40 min |
| `b10_species.py` | whole chromosomes and genomes of human, mouse, kiwifruit, yeast, bacteria and viruses: storage, leaf statistics, anchor density against the model, anchor-free stretches, and edit locality per repeat class (unique, interspersed, simple/satellite, anchor-free, N) against Theorem 7 | ~30-45 min |
| `b11_locality.py` | edit locality under the random-anchor model, computed exactly (THEORY Thm 7) for DNA, proteins, bytes and internal levels, checked by an independent Monte Carlo simulation and by the splice engine on 32 Mb of random DNA | ~5 min |
| `b12_formats.py` | range proofs and splice certificates on chr21: object bytes, binary encoding (SPEC §6.1) and JSON; certificates for SNVs, indels, insertions, scattered edits, slices, a concatenation, a translocation and a duplication | ~3 min |
| `b13_scaling.py` | time and objects per point edit from 1 Mb to 1 Gb: the splice engine against the list-copying editor of v3.0 | ~10 min, 2 GB RAM at 1 Gb |
| `b13_repo.py` | repository edits (SQLite, soft mask) from 1 Mb to 1 Gb: the 3.2 path (splice engine, skeletons and masks derived from its segments) against the 3.1 path, cold against cold (nothing cached) and warm against warm (the old item lists in memory), ids checked equal on every edit | ~10 min, 3 GB RAM at 1 Gb |
| `b14_splice_gas.py` | certified receipts on chain (`GsqSplice`) on 2 Mb and 16 Mb of synthetic DNA and on chr21: gas for edits (1 to 64 scattered records), slices, concatenations, translocations and duplications, the cost per seam, the crossover with undisputed optimistic claims, and direct attestation; every statement also checked by the Python verifier | ~10 min |
| `b15_workflow.py` | the operations at scale on chr21 (a systems test, not a test of biological accuracy): two branches edit by gnomAD allele frequencies, merge with conflicts, GENCODE CDS migrated through the edits, proteins derived with certificates, everything verified by a third party; and the same change checked from its delta by a recipient that holds the original | ~2 min |
| `b16_assembly_sv.py` | GRCh38 chr22 as a certified piece table over GRCh37 chr22, and 40 simulated structural variants on chr21 with lifted GENCODE CDS | ~3 min |
| `b17_auth.py` | splice certificates (compact and plain) and the AMST engine's replay against authenticated execution (Miller et al. 2014) of fixed-chunk and content-defined-leaf trees grouped by index (`adsbase.py`: real provers and verifiers), on chr21 edits, slices, moves, batches, range reads and the GRCh37 to GRCh38 revision of chr22, every proof charged the same compact statement; how often an edit changes the number of leaves | ~40 min |
| `b18_cases.py` | biological case studies with independent curation and criteria stated in advance: the GRCh38 false duplication that hides U2AF1 hotspot mutations (certified correction, unique 150-mers, simulated mutant reads), certified protein derivations against Swiss-Prot (chr22, Ensembl 111; chr21 GENCODE subset; the third-party check also verifies that each derivation's steps chain to the compared protein), and what GRCh37 to GRCh38 changed in chr22's coding sequence (collinear proven copies of every CDS interval) | ~3 min |
| `b19_reuse.py` | certified reuse against full recomputation: every reuse decision of protein/1, promoter/1, uniq/1 and conseq/1 checked by recomputing on the new sequence and record, on GRC false-duplication corrections of chr21 (one locus, five loci), GRCh37 + Ensembl 75 to GRCh38 + Ensembl 111 on chr22 in four conditions (unchanged, reference changed, annotation changed, both), and 40 simulated structural variants; check, recomputation and certification costs | ~25 min |
| `b20_reads.py` | a three-arm reference correction (original GRCh38 chr21, the five false duplications masked from a BED, the same correction delivered as a certificate) with HG002 reads (wgsim from GIAB v4.2 + CMRG truth haplotypes), minimap2 and bcftools: identical outputs of the two corrected arms, certified reuse of alignments and of calls checked record for record against full reprocessing, truth comparison (GIAB, CMRG), mapping quality at the true loci, injected faults, and the certificate verified by the Go and C++ ports | ~80 min at 15x, 2 cores |
| `b20_timing.py` | B20's timed steps repeated one after another on an idle machine, from the files B20 leaves: full mapping and calling against deciding reuse, re-mapping the rest and calling the regions; a probe of where bcftools' records come from (300 low-depth sites, runs starting 100 or 3,000 bases before); and, in `merge` mode, the steps of the command-line tools (`gsq reuse-reads`, `reuse-merge`, `reuse-regions`, i.e. `gl1seq.pipeline`), whose call regions are checked equal to B20's; in `regions` mode, the region-restricted calls against the whole-chromosome calls, record by record (no caller run); in `cache` mode, `gsq reuse-reads` end to end twice, writing and then reading its k-mer cache, and its steps timed one by one; in `e2e` mode the two complete workflows command by command (full recomputation: minimap2, samtools sort and index, bcftools; certified update: `gsq reuse-reads`, minimap2 on the pairs it writes, `reuse-merge`, sort and index, `reuse-regions`, bcftools on the compute regions, `reuse-calls`), three times each, alternating, with wall time and peak memory of every command, the files each keeps, and the outputs compared; in `audit` mode the certified workflow with and without the audits a user would switch on (`--audit-bound 1e-4`, `--audit-windows 20`), twice each, alternating, against the full workflow once, outputs compared | ~15 min + ~6 min (merge) + seconds (regions) + ~4 min (cache) + ~35 min (e2e) + ~35 min (audit), 2 cores |
| `b21_atlas.py` | a pilot atlas across GRCh37, GRCh38 and CHM13 (chr21, chr22): certified maps and where changes concentrate; certified lifting against CrossMap with the Ensembl chains, every lifted interval checked for identical content; protein discrepancies decomposed into reference- and annotation-driven parts (chr22, Ensembl 75 vs 111) and reference-driven ones adjudicated with CHM13 (chr21); false duplications found from CHM13; k-mer uniqueness changes across GRCh38 to CHM13 | ~40 min |
| `b22_family.py` | the canonical content-defined family: the AMST certificate against model estimates of the witness of optimized replay for the AMST, windowed prolly-style grouping (w = 2, 4, 8) and positional grouping over the same leaves, on B17's workloads and the chr22 revision; stratified tails (gap, low complexity, leaf end, repeat, unique x seven edit types, 200 certificates per cell) with bootstrap intervals | ~20 min |
| `b22_replay.py` | executable content-defined competitors (B22x): trees canonical under prolly-style windows (w = 2, 4) over the AMST's leaves, a generalized splice engine that builds them from the seams (checked against a full rebuild on every update), replay certificates (statement + every old object the engine reads) and a verifier that reruns the engine on the witness alone; against the AMST's compact certificate, its own replay and B22's model, on B17's workloads, the chr22 revision and a sample of B22's strata | ~30 min |
| `b23_liftover.py` | certified reuse against alignment lift-over: LevioSAM2's selection rules (lift through the certificate's chain with no gap allowed, commit thresholds on MAPQ, AS and NM, pair collation, reconcile), implemented from its source, applied to B20's reads at four thresholds; deferred pairs re-mapped with minimap2; every pair compared with full re-mapping on core fields and placement, with the kind of each difference; `compare OUT.bam` compares any final alignments (LevioSAM2's own output, say) the same way; `crossmap` runs CrossMap 0.7.4 `bam` (an executable lift-over, no re-mapping) through the certificate's chain | ~5 min, 2 cores |
| `b24_heldout.py` | the declared aligner and caller semantics on three held-out updates of chr21 (U2AF1 masked alone, 1,000 point corrections, 27,013 gnomAD major alleles) with B20's simulated reads and real NA12878/NA19401 reads: reuse (the 3.3a3 default, align/minimap2-sr/2), re-mapping and merged calls against full reprocessing, record for record; the 3.3a2 rule with the frequent-k-mer exemption as an ablation on every update (its reused pairs compared too) and on B20's | ~70 min, 2 cores |
| `b25_assembly.py` | a two-sequence reference (chr21 + chr22) with four held-out updates, three moving coordinates (homopolymer indels, gnomAD major alleles with indels, a deletion, an insertion and a moved block on chr22) and one changing both sequences; reused records moved into the new coordinates, pairs whose placement was not unique re-mapped; alignments and calls against full reprocessing, record for record; five rules for the pairs to re-map rather than move measured on the same pairs (none; chain ties; ties; any other chain; unique placement, the one used), with what a 1% audit would find under each; simulated and real reads | ~60 min, 2 cores |
| `b26_plan.py` | reuse or recompute: the shipped planner, `gsq reuse-reads --plan auto`, run on B20's, B24's and B25's 22 cases with the original analysis' manifest, every command timed (decision, block set and sample included; mapping and merging measured too), against always reusing, always re-mapping and the measured optimum; rates from the original mapping's wall time; the calling rule on B20/B24/B25's measured calling and the uniq/1 helper on B19's | ~75 min, 2 cores |
| `b27_ties.py` | minimap2 with gsq's tie report (`minimap2_ht/`, `B27_MM2_HT`): byte identity with stock minimap2 once the `ht` tag is removed; on B25's moving updates (development) and on untouched data (GRCh38 chr20:1-2 Mb + chr21 + chr22, three new updates, four 1000 Genomes individuals never used before, 600,000 fresh wgsim pairs, the nf-core normal and tumor pairs), moving old records against full re-mapping under the rules none, unique, tie-free (hash ties only), tie-free and both, with 1% audits; calls after reuse under rule tie-free against full recalling; with the ht3 build (`B27_MM2_HT`, `B27_OUT=b27_ties_ht3`) the same tests with the reviewed report and the stationary rule, calls under stationary or tie-free (results/b27_ties_ht3.json) | ~70 min, 2 cores (each build) |
| `b26_replan.py` | B26's 22 measured cases decided by planner v2 (fixed costs, the re-mapped pairs' difficulty, the merge step's cost; reuse chosen only if it wins at the hardest difficulty seen), every free parameter fitted leaving the case out; no new run | seconds |
| `b27_overhead.py` | the tie report's cost: minimap2 2.28 against the patched aligner on 500,000 of B20's pairs, three runs each, alternating, wall and CPU time; outputs compared without the tag | ~8 min, 2 cores |
| `b28_adversarial.py` | the rules for certificates that move coordinates against an adversarial search: synthetic references built to make ties (repeat family, segmental duplications, tandem arrays, a satellite), five moving certificates each (prepended kilobase, indels, a moved block, two exchanged blocks, a duplication), two libraries (one with overlapping mates), minimap2 ht3; for every pair the k-mer test allows, old records moved against the new mapping under none, unique, tie-free (ht2 bits), tie-free (ht3), stationary and stationary-or-tie-free; in `identity` mode, stock minimap2 against the ht3 build (tags and @PG lines removed) on these references, old and moved, and on B20's pairs | ~60 min (3 seeds) + ~12 min (identity), 2 cores |
| `b29_bwa.py` | the reuse contract on a second aligner: bwa mem 0.7.19 and its name-keyed build (`bwa_nk/`); A: a keyed 10% subset mapped alone against every pair mapped together (no change of reference); B: B20's certified update with gsq's block set for k = 19, with and without bwa's reference model (its pseudorandom replacement of ambiguous bases), insert size estimated or fixed (-I); merged alignments against full re-mapping | ~40 min, 2 cores |
| `b30_scale.py` | memory and time of `reuse-merge` and `reuse-regions` (library calls, every check on) on synthetic SAM files of 125,000 to 1,000,000 pairs, in one process and with worker processes (`--jobs`): peak memory of the step and its workers, time per pair, and what a 30x genome (310 million pairs) would take | ~15 min, 2 cores |
| `b31_deep_columns.py` | bcftools at deep columns (3.3a6): the same reads in two orders of the reads that start at one position, with the default depth cap and with none; the same BAM called from its start and from a region; 600 records merged as 3.3a5 wrote them (kept, then re-mapped) and in read order, sorted and called whole; pysam's bcftools (`B20_PYSAM`) | ~10 s |
| `reproduce.py` | reproduction entry point: `fetch DIR` (every pinned input, checked by SHA-256), `tools` (outside programs' versions), `quick` (unit tests, B24 and B25 on the real reads and, with `B27_MM2_HT`, B27 on its real reads, compared with the recorded results; any missing field or failing test fails), `compare NEW.json OLD.json` | ~15-25 min (quick) |
| `minimap2_ht/` | the tie-report patch to minimap2 2.28 (`minimap2-2.28-gsq-ht3.patch`, or `apply_ht_patch.py SRC`; `--ht2` for the 3.3a3 report that B27 used), its bits, how to build it, and `harness/`: one C program per tie the independent review found, linked against the patched library, each checking that the report flags it in both orders (README) | ~1 min to build |
| `bwa_nk/` | `apply_nk_patch.py SRC`: bwa 0.7.19 with ties keyed on the read name instead of its ordinal in the input (0.7.19-r1273-gsq-nk1; B29) | ~1 min to build |
| `home/` | whole genomes on one machine (32 GB, 20 threads is the design target): `GO.md` (the exact commands), `go.sh` (one command: set-up, tests, checks, then the campaign in tmux; `--resume` after a stop), `campaign.py` (every stage from building the tools to the report, resumable: check, tools, fetch, fastq, updates, smoke, run, bio, long, cohort, report), `tools.py` (samtools, bcftools, minimap2 stock and ht3 with its harnesses, wgsim, from source), `fetch.py` (each download in its own directory, length-checked and resumed over HTTP ranges, SHA-256 locked), `make_updates.py` (FixItFelix masks, 1000 Genomes major alleles, a rearrangement, successive corrections; each certificate verified from its file), `wg_reuse.py` (both arms step by step: equality of alignments and calls, time, whole-process-tree memory (PSS), bytes and disk; audits; lift-over arms through a chain for the whole reference built from the verified certificates; `--dry-run` on B20's chr21 data), `bio_readout.py` (what the masks change in the calls, against GIAB or across a cohort, gene by gene) | hours to days |
| `data_manifest.py` | the pinned inputs of B15-B22: source repository, branch, path, commit where recorded, size and SHA-256 (`results/data_manifest.json`) | ~1 min |
| `agc_compare.py` | AGC 3.2.5 and gl1-seq on the same collection (chr21 and simulated haplotypes): storage, build, adding a sample, extracting ranges; for gl1-seq also proofs. AGC is run as a separate program, for benchmarking only | ~10 min |

## Data

All inputs come from [nf-core/test-datasets](https://github.com/nf-core/test-datasets), branch
`modules` (checked out at commit `56591d0`):

| File (under `data/`) | Content | SHA-256 |
|---|---|---|
| `delete_me/glimpse/hs38DH.chr21.fa.gz` | GRCh38 (hs38DH) chr21, soft-masked | `695308258228c5190c1993183c0e997c120bf8b3bc1f10883eeac5f73dd83f13` |
| `genomics/homo_sapiens/genome/chr22/sequence/hg38.chr22.fasta` | hg38 chr22, all uppercase (no soft mask) | `1c5a882247bc78584b586c951624daf42bc549fb2690ee141d790b26b8f3fa24` |
| `proteomics/database/UP000005640_9606.fasta` | UniProt human reference proteome | `c82d1ae409b55548d54a251b76713a040e2409bc0bbb74c55f28e94736066016` |
| `genomics/homo_sapiens/genome/chr21/germlineresources/gnomAD.r2.1.1.vcf.gz` | gnomAD r2.1.1 chr21 sites with allele frequencies | `2a003b515958a07a3e026a7f32809ac1f144865d24cf8efa2970be2002da9d0b` |
| `delete_me/glimpse/1000GP.chr21.noNA12878.s.bcf` | 1000 Genomes high-coverage phased panel, chr21:16.6-16.8 Mb, 3,199 samples (GLIMPSE test data; read by B7 with a small built-in BCF reader) | `a5ae951a81bdf2248922035b5cc6b1d6b40b419395899fb145cb99fc886ec359` |

B10, B15, B16 and B18 also read (same checkout; extract with `git show HEAD:<path>` into a directory
of their own, or extend the sparse checkout):

| File (under `data/`) | Content | SHA-256 |
|---|---|---|
| `genomics/homo_sapiens/genome/chr21/sequence/chr21_gencode.gtf` | GENCODE annotation of chr21 (83 protein-coding transcripts with complete CDS) | `41372960a6f4d57bd41249f85051e16615ccb5f48dfe50a41aa9082d6f07c0a0` |
| `genomics/homo_sapiens/genome/GRCh37_chr22.fasta.gz` | GRCh37 chr22 | `9eab41e160d8fca3ff3fd161a7e747e476752b61faacaefa0752af730a6c018d` |
| `genomics/homo_sapiens/riboseq_expression/price/Homo_sapiens.GRCh38.111_chr19_22.pc.gtf.gz` | Ensembl 111 protein-coding genes of chr19-22 (B18 uses chr22: 2,329 transcripts with CDS) | `7532bd886ae97fe0f3266067d1ca3e18a0bed97ad0590220a5a513de4096aa80` |
| `genomics/homo_sapiens/genome/chr1/genome.fasta.gz` | Human chr1, GRCh38, soft-masked (248,956,422 bp) | `f2b88e89f22770f07ab199cc9c2a25f2bb53b8741d21f5d38349b1cac5cc1b6c` |
| `genomics/homo_sapiens/genome/chr20/sequence/GRCh38_chr20_1_2000000.fasta.gz` | Human chr20:1-2,000,000, GRCh38 | `003aee207e4788f468eb42a60f51ad3dbb3c8043674d863d183ec709a4d2ef95` |
| `genomics/homo_sapiens/genome/chr20/resources/homo_sapiens_ancestor_chr20_1_2000000.fasta.gz` | Inferred ancestral chr20:1-2,000,000 (lowercase = low-confidence call, `-` = no ancestral base; not a repeat mask) | `0657f2cc4f48cbeac21e0a32d0bd564970dce8044e27599bd15becad6bd083aa` |
| `genomics/homo_sapiens/genome/chr21/sequence/GRCh38_GENCODE_rmsk_TE_chr21.gtf` | RepeatMasker transposable elements of chr21, a 5,000-record subset (4.18 Mb) | `8d18d03b152769cb53489ec96575cdc6e31b22bda6dfa9e17761add5312906d7` |
| `genomics/mus_musculus/genome/chr19.fa.gz` | Mouse chr19, soft-masked. **GRCm39**, not mm10 (61,420,004 bp) | `aa64f5018981c0cb1463ce1bbc33ed86317d25aa611abde34fe52ed068975ada` |
| `genomics/mus_musculus/rna_velocity/mm10_rmsk.chr19.gtf` | RepeatMasker mm10 chr19 (116,729 records, names only); B10 places it onto GRCm39 with estimated piecewise offsets (95.8% of repeat bases then fall in the soft mask) and assigns classes from the names | `00f60b16b251e83e7673745a9e468bf497bef49ad3e3635a77703592e07111f5` |
| `genomics/eukaryotes/actinidia_chinensis/genome/chr1/genome.fasta.gz` | Kiwifruit chr1, a 7.0-Mb excerpt starting at the telomere | `2b0acfe77a8dd80a84b18c0b1fd7f8bec4d7deee390989282bd1fbb78b6a4d40` |
| `genomics/eukaryotes/saccharomyces_cerevisiae/genome/genome.fa` | *S. cerevisiae* chromosome I only | `df70973809f672aa58a414fef3f01e0e465bf26f10159174a616b0dee2d458e1` |
| `genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz` | *B. fragilis* FDAARGOS_1225, chromosome and plasmid | `983b00ab06545493d620ae8f3e2ae960a45e41b7e9072c57206e259747a43f57` |
| `genomics/prokaryotes/haemophilus_influenzae/genome/genome.fna.gz` | *H. influenzae* NCTC13377 | `f4ad6cf38445caf90f4eaa3503cee7515d497f3670112493ab9e8fe1ceba15be` |
| `genomics/prokaryotes/candidatus_portiera_aleyrodidarum/genome/genome.fasta` | *Ca.* Portiera aleyrodidarum | `daba6e7d3db1ab2907d50a71e12cc78ac2ac5f0ea2dc223d0c7e4f454b6651ac` |
| `genomics/prokaryotes/escherichia_coli/genome/genome.fa` | 48,502 bp: despite the path, phage lambda (length and sequence), not an *E. coli* chromosome | `52a320d932e0d873141d5a326d80a7d811653cf2d782d07f8926f6c0e1ceb21e` |
| `genomics/prokaryotes/plasmids/pUTI89/pUTI89.fna.gz` | *E. coli* UTI89 plasmid | `a942f95ed12289fe6e30abe7d75626ea5bb266df76bff74b9c1ad67ece9e7379` |
| `genomics/sarscov2/genome/genome.fasta` | SARS-CoV-2 MT192765.1 | `1833c8720be7a62a4f132beefb68d2cbc32c3e20bd85a8939dba178850ba1ba4` |
| `genomics/virus/influenza/fasta/H5N1_2.3.4.4b_Italy.fa` | Influenza A H5N1, 8 segments | `d1f81168954c3c956150f9409e207d24dadc6c96a4a5b4226de7528bc7805d29` |

`results/b10_species.md` repeats this table with file sizes.

B19-B22 also read files from other branches of nf-core/test-datasets and the Ensembl chain files
distributed with CrossMap; `results/data_manifest.json` (written by `data_manifest.py`) lists each
with its repository, branch, path, size and SHA-256. They need outside programs, used for
benchmarking only and never by gl1-seq itself: minimap2 2.28 and wgsim (B20, B21), pysam 0.24.1 for
samtools and bcftools 1.24 (B20), CrossMap 0.7.4 (B19, B21) and AGC 3.2.5 (`agc_compare.py`), each
installed in a directory of its own (`B20_TOOLS/bin`, `B20_PYSAM`, `B19_CROSSMAP_PY`).

| Variable | File | Used by |
|---|---|---|
| `B19_ENS75_GTF` | hicar: `data/genomics/homo_sapiens/annotation/chr22.gtf.gz` (Ensembl 75, GRCh37) | B19, B21 |
| `B19_REFSEQ21_GTF` | references: `references/GRCh38_chr21/GRCh38_chr21.gtf` (RefSeq, GRCh38) | B19, B20, B21 |
| `B19_HG002_38`, `B20_BED38` | variantbenchmarking: `testdata/hg38/truth/germline/HG002_GRCh38_1_22_v4.2_benchmark_chr21.{vcf.gz,bed}` | B19, B20 |
| `B20_CMRG`, `B20_CMRG_BED` | variantbenchmarking: `testdata/hg38/truth/germline/HG002_GRCh38_CMRG_smallvar_v1.00_chr21.{vcf.gz,bed}` | B20 |
| `B19_CHAIN_37_38`, `B19_CHAIN_38_37` | liguowang/CrossMap: `chain_files/human/GRCh3{7_to_GRCh38,8_to_GRCh37}.chain.gz` (Ensembl) | B19, B21 |
| `B21_GRCH37_21` | covid19: `reference/hg19_chr21.fa` | B21 |
| `B21_CHM13_21` | nascent: `reference/chm13v2.0.chr21.fa.gz` (T2T-CHM13 v2.0) | B21 |

```bash
git clone --filter=blob:none --no-checkout --branch modules https://github.com/nf-core/test-datasets.git td
cd td && git sparse-checkout set --no-cone \
    data/delete_me/glimpse/hs38DH.chr21.fa.gz \
    data/genomics/homo_sapiens/genome/chr22/sequence/hg38.chr22.fasta \
    data/proteomics/database/UP000005640_9606.fasta \
    data/genomics/homo_sapiens/genome/chr21/germlineresources/gnomAD.r2.1.1.vcf.gz \
    data/delete_me/glimpse/1000GP.chr21.noNA12878.s.bcf
git checkout modules && cd ..
export GSQ_DATA=$PWD/td/data
```

## Run

```bash
pip install -e ".[evm,bench]"
cd bench
for b in b1_storage b2_cohort b3_proofs b4_gas b5_speed b6_theory b7_panel b8_ports \
         b9_baselines b10_species b11_locality b12_formats b13_scaling b14_splice_gas; do python3 -I $b.py; done
B15_GTF=$GSQ_DATA/genomics/homo_sapiens/genome/chr21/sequence/chr21_gencode.gtf python3 -I b15_workflow.py
B16_GRCH37=$GSQ_DATA/genomics/homo_sapiens/genome/GRCh37_chr22.fasta.gz B15_GTF=... python3 -I b16_assembly_sv.py
# B19-B22 (outside programs installed apart, see Data)
python3 -I b19_reuse.py masks21 chr22 sv21
python3 -I b20_reads.py 15
python3 -I b20_timing.py && python3 -I b20_timing.py merge && python3 -I b20_timing.py regions && python3 -I b20_timing.py cache
python3 -I b20_timing.py noexempt
python3 -I b23_liftover.py && python3 -I b23_liftover.py crossmap
B24_REAL=<dir with NA12878.chr21_22.bam, NA19401.chr21_22.bam> python3 -I b24_heldout.py
B24_REAL=... python3 -I b25_assembly.py
python3 -I b21_atlas.py A B C D E
python3 -I b22_family.py 200 40
python3 -I b22_replay.py 20
python3 -I b26_plan.py
python3 -I b20_timing.py e2e
python3 -I b20_timing.py audit
# B27: minimap2 2.28 patched with minimap2_ht/ (see its README), the nf-core chr20 segment, four
# 1000 Genomes BAMs and the nf-core normal/tumor pairs (each fetched into its own directory)
B27_MM2_HT=<patched minimap2> B27_CHR20=<GRCh38_chr20_1_2000000.fasta.gz> B27_1KG=<bam>:<bam>:<bam>:<bam> \
  B27_SYN_NORMAL=<test_1.fastq.gz>:<test_2.fastq.gz> B27_SYN_TUMOR=<test2_1.fastq.gz>:<test2_2.fastq.gz> \
  python3 -I b27_ties.py                                      # with the ht2 build: results/b27_ties.json (3.3a3)
#   the same with B27_MM2_HT=<ht3 build> B27_OUT=b27_ties_ht3: the reviewed report and the stationary rule (3.3a4)
B27_MM2_HT=<patched minimap2> python3 -I b27_overhead.py     # the report's mapping time, runs alternating
python3 -I b26_replan.py                                      # planner v2 on B26's measured cases
# 3.3a4: B28 needs minimap2 built with minimap2_ht/minimap2-2.28-gsq-ht3.patch; B29 bwa 0.7.19 and its
# name-keyed build (bwa_nk/); B30 nothing outside gl1-seq
B28_MM2_HT=<ht3 minimap2> python3 -I b28_adversarial.py
B28_MM2_HT=<ht3 minimap2> python3 -I b28_adversarial.py identity
B29_BWA_NK=<bwa-nk1> python3 -I b29_bwa.py
python3 -I b30_scale.py
python3 -I minimap2_ht/harness/run_harnesses.py <ht3 source tree, built>   # every review case flagged in both orders
B28_MM2_HT=<ht3 minimap2> B20_PYSAM=... python3 -I home/wg_reuse.py --dry-run
python3 -I data_manifest.py
python3 -I agc_compare.py --agc $B20_TOOLS/bin/agc --simulate 16
python3 summarize.py
```

To reproduce from nothing, `python3 -I reproduce.py fetch DIR` fetches every pinned input into its
own directory under DIR, checks it against `results/data_manifest.json` and writes `DIR/env.sh`;
`python3 -I reproduce.py quick` then runs the unit tests and B24 and B25 on the real read sets and
compares every decision and difference count with the recorded results (times are reported, not
compared); `reproduce.py compare NEW.json OLD.json` does the same for any full rerun.

The scripts read downloaded files, so they are run with `python3 -I` (isolated mode: nothing is
imported from the current directory or the environment); each adds only its own directory and the
repository to the import path. `b7_panel.py` finds the panel under `GSQ_DATA` or at `GSQ_PANEL`.

`b2_cohort.py` reads `HAPLOTYPES` (default 8) from the environment. The GL1ENCv2/SeqNFT numbers in
B1 are the sizes measured in the review of v2 (identical 1 Mb chunks stored once).

## Notes on fairness

* Whole-file compressors (gzip, xz, zstd) are reported as lower bounds on size; they give no
  random access, no ids and no proofs.
* B2 and B7 measure sharing the same way for every chunking: the share of a haplotype's bases that
  lie in pieces identical to a piece of the reference, over all bases and over non-N bases with one
  per-base N mask for every chunking (numerators and denominators are in the JSON). Fixed chunks
  are stored with gl1-seq's own leaf codec and hash, so storage comparisons compare chunkings, not
  encodings; their index is counted both as flat manifests and as a content-defined tree. B2 draws
  each variant independently (no linkage); B7 uses real phased haplotypes, and also the same
  frequencies without linkage, to show what linkage does. In B7 fixed chunks are framed at the
  region's start, which favours them: on a whole chromosome every upstream indel shifts the frame.
  The collection
  compressor baseline (zstd -19 --long, 128 MB window) is given one byte per base, which suits it
  far better than 2-bit packing (both are reported); it is the smallest representation of an
  extra haplotype, but it has no random access, no ids and no verification.
* Upload gas in B4 uses batches of 64 leaves and 200 nodes per call (the planner allows up to 256
  nodes); per-base gas hardly depends on the batch size beyond a few dozen objects.
* `.2bit` is the size `faToTwoBit` writes (2 bits per base, N blocks, mask blocks, index).
* gl1-seq sizes count every stored object once: unique leaves, internal nodes and the soft-mask
  layer — what a node, a repository or the chain actually keeps.
* Gas comes from revm with Cancun rules; GenesisL1 runs an EVM of that generation. No precompile
  is used anywhere.
* B19 checks every reuse decision against recomputation, so its zero is a count of errors, not an
  estimate; refusals of unchanged results are reported as the price of conservatism. Cheap local
  semantics can cost about as much to check as to recompute (conseq/1 on chr21); reuse pays where
  recomputation is global (uniq/1, alignment).
* B20's reads are simulated (wgsim, uniform errors) because no real chr21 reads at depth are
  reachable from the benchmark environment; the reference, the truth sets and the tools are real.
  The reuse comparisons are exact (record for record), so they do not depend on read realism; the
  truth comparison does, and is reported as a reproduction of the published effect, not a new one.
* B21's CrossMap comparison uses the Ensembl chain files and CrossMap's defaults; an interval
  counts as lifted when CrossMap returns one piece of the same length. Content is compared on the
  two assemblies' bases (reverse complemented when the strand flips).
* B23 applies LevioSAM2's selection rules as implemented from its source (version 0.5.0, commit 90cebe1c), not the tool: building LevioSAM2 (htslib and SDSL from source) was refused by the benchmark environment's policy. Its lift, commit, collate and reconcile rules are followed as written; ties in reconcile, broken at random by LevioSAM2, go to the re-mapped pair, which can only reduce the differences counted against it. Tags are not compared, since a lift-over rewrites some.
* B23's CrossMap run compares CrossMap's own output, so two of its conventions count as differences:
  it clears the proper-pair bit (0x2), and it writes its own TLEN, unsigned and computed from each
  record's own span (mates of a read with an indel get different values). The result is also
  reported with both ignored on both sides (`normalized`; positions and CIGARs, which determine
  TLEN, are still compared), split into placement, mapping quality alone and anything else.
* B25 measures the weaker tie rules on the pairs the rule used re-maps, by moving those pairs' old
  records as well and comparing them with full re-mapping; the merged output and its calls use the
  rule used. Its audit figures apply the audit's selection (a keyed hash, here with a fixed key) to
  the pairs each rule moves; a real run draws the key at random. B25 helped choose rule "unique",
  so it is development data for it; B27's part B is not.
* B27 takes the re-mapped pairs' records from the full re-mapping, since minimap2 maps each pair on
  its own (B24 and B25 re-mapped the subsets and found every re-mapped pair equal to full
  re-mapping). Its real reads are regional subsets (1000 Genomes low coverage, chr20:1.40-1.50 Mb,
  3,300-5,100 pairs per individual); the nf-core "normal" and "tumor" pairs are simulated by another
  tool (their names give chromosome 21 positions). Neither is a whole genome.
* B26 times each command in a fresh process and takes the mapping and merging the planner's choice
  needs from the same case's measurements (re-mapping the same pairs, checked by SHA-256, or every
  pair); its decisions use a keyed random sample, so a rerun can choose differently near the
  break-even point.
* B22's model witnesses assume a verifier that asks for exactly the objects it needs and reuses
  every shared subtree: an estimate of what replay over each structure must read, from a model,
  not a measured verifier and not a bound. A window of w <= G_MIN children never reaches across a
  group start, so it adds no neighbour context (the first 3.3 run charged neighbours for every
  w > 1, overstating the prolly-style witnesses). The AMST certificate is a real certificate
  checked by the verifier. Edit positions are drawn from non-N bases only, so no stratum holds
  edits inside gaps.
