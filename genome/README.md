# Whole genomes on chain

The human reference in full, in chain state, in gl1-seq's ~2-bit leaves; every other genome as
deltas against it; a browser that reads both from the chain, compares genomes, and rebuilds any
haplotype to check it against the id the chain records. Everything here is public data: chain
state cannot be erased, so only open-consent genomes are written, and personal genomic data never
goes on chain (a biobank keeps it, and the chain may hold commitments to it).

| Part | What it is |
|---|---|
| `contracts/GenomeStore.sol` | Content-addressed gl1-seq v3 objects (leaves, record pages, nodes), each the code of a data contract at the CREATE2 address salted with its id |
| `contracts/GenomeRegistry.sol` | Curated reference assemblies and public genomes (manifests of haplotype deltas), open sequence registration, status (active, withdrawn, superseded) and an assembly's list of layers, set by the entry's curator or the owner |
| `contracts/build/GenomeContracts.json` | The compiled contracts (solc 0.8.28, cancun, optimizer 200), what `deploy.py` deploys; `contracts/compile.py --check` compares it with a fresh compile |
| `prepare.py` (`gl1seq.genome.prepare`) | FASTA + phased VCFs to every object, entry and transaction, run on a Python mirror of the contracts: the pack, the plan, the state |
| `verify.py` (`gl1seq.genome.reader`) | Rebuild haplotypes from a pack and check every id; export a haplotype as FASTA |
| `deploy.py` | Deploy the contracts, push a plan (resumable), verify the chain against the pack |
| `mirror.py` (`gl1seq.genome.mirror`) | A verified local copy of the chain's genome data, as a pack: everything the registry's entries reach, every object checked, updated incrementally |
| `compare.py` (`gl1seq.genome.compare`) | A gene across genomes: every variant with HGVS, consequence terms, impact and frequencies; the distinct proteins with their carriers, aligned; TSV, VCF, FASTA, Clustal, JSON |
| `pilot_chr21.sh` | The chr21 pilot, from the downloads to the chain read back |
| `whole_genome.sh`, `whole_genome.py` | The whole genome on top of the pilot, to the pilot's contracts with its key (`WHOLE_GENOME.md`) |
| `ui/` | The genome browser: one HTML file (`ui/dist/gl1seq-genome.html`) that reads a pack or the chain |
| `serve.py` | A local static server that answers range requests (packs of a gigabyte open at once) |

## Quick start

```sh
# 1. prepare (the inputs are downloads: run with -I)
python3 -I genome/prepare.py --reference GRCh38.fa --name "GRCh38" --assembly-meta grch38.json \
    --genomes genomes.json --out OUT --jobs 16
python3 -I genome/verify.py verify OUT/genome.gsqpack          # every haplotype rebuilt, every id checked

# 2. browse: open genome/ui/dist/gl1seq-genome.html (double-click) and choose OUT/genome.gsqpack,
#    or serve it: python3 -I genome/serve.py --dir . and open
#    http://127.0.0.1:8000/genome/ui/dist/gl1seq-genome.html?pack=/OUT/genome.gsqpack

# 3. deploy and write (asks for "yes" before it sends; --key-file, or an account the node manages;
#    --gas-price-gwei 50 sends at exactly that price and shows the cost in L1 first; push sends
#    transactions of at most 384 kB of call data, --max-tx-bytes, smaller if the endpoint refuses one)
python3 -I genome/deploy.py deploy --rpc URL --from 0xYOU --gas-price-gwei 50
python3 -I genome/deploy.py push   --rpc URL --from 0xYOU --gas-price-gwei 50 --out OUT --store 0xSTORE --registry 0xREGISTRY
python3 -I genome/deploy.py verify --rpc URL --out OUT --store 0xSTORE --registry 0xREGISTRY --codes all
#    then browse the chain: gl1seq-genome.html?rpc=URL&registry=0xREGISTRY
```

A whole one-chromosome pilot, from the downloads to the chain read back, is `genome/pilot_chr21.sh`
(GRCh38 chr21, GENCODE 50 genes, UniProt proteins and four 1000 Genomes trios; run it without
arguments for its stages). The whole genome on top of it, to the same contracts with the same key,
chr21's objects reused, is `genome/whole_genome.sh`: `genome/WHOLE_GENOME.md` takes it step by step.

`genomes.json` lists the genomes and where their genotypes are:

```json
{"genomes": [
  {"name": "HG00096", "sample": "HG00096", "vcf": ["chr1.vcf.gz", "chr2.vcf.gz"],
   "meta": {"dataset": "1000 Genomes Project (IGSR), high-coverage phased", "population": "GBR",
            "consent": "open access (IGSR data reuse policy)"}}]}
```

`sample` is the VCF column (default: the name); several genomes may share files, which are then read
once. Paths are relative to the JSON file. `meta` is stored as given (canonical JSON), with what the
preparer adds: the VCF file names, how phase and normalization were done, and what was skipped.

## What a pack, a plan and a state are

`prepare.py` writes four files to OUT:

- `genome.gsqpack`: every object the contracts will hold and every registry entry
  (`gl1seq/genome/pack.py`: magic, objects, an index sorted by id, a JSON header, a trailer). The
  browser reads the trailer, header and index, then only the objects it shows.
- `plan.jsonl`: the transactions in order: `putLeaves` and `putPages` batches, `putNodes` level
  by level (children first), `registerSequences`, `addAssembly`, `addGenome`; per call the object
  ids or arguments, the keccak of its calldata (`--calldata` writes the calldata too) and a gas
  estimate from the contracts' measured costs. `deploy.py push` sends a call's objects in
  transactions of at most `--max-tx-bytes` of call data (default 384,000; a call holds up to 900 kB,
  and GenesisL1's endpoint refused the chr21 pilot's first whole), splits one that the endpoint or the
  node refuses for its size, gas or fee and lowers the limit, asks an endpoint that fails for a moment again (a signed
  transaction as the same bytes, taken once at most), and leaves out what the chain holds
  already: stored objects, registered sequences and entries. An entry the registry holds with
  other layers gets the pack's (`setLayers`, sent by its curator or the owner); one with another
  name, metadata or assembly stops the push, since an entry's records are fixed once added.
  `deploy.py verify` compares every object's word (and the code of as many as asked), every
  registered sequence and every field of every entry, status included, looking each entry up by id.
- `state.json`: the contracts' state after the plan, from `gl1seq.genome.onchain`, a Python mirror
  of both contracts that applies their checks in their order and keeps their storage exactly: each
  object's word in the slot Solidity gives `obj[id]`, each data contract's CREATE2 address and code,
  the counters, the registry's entries, and a digest of all of it. `tests/test_genome_evm.py` runs a
  plan on the compiled contracts in revm and compares every storage word, address, code, view and
  event with the mirror, and every gas figure with the estimate.
- `report.json`: per sequence and genome: sizes, variants by class, what the VCF reader skipped,
  objects, bytes and gas by part.

## What goes on chain

Objects are gl1-seq v3 objects (SPEC.md §3-§7), stored as they are: a leaf's id is `K(0x00 | leaf)`,
a page's `K(0x00 | page)`, a node's `K(node)`. The records the trees hold:

| Tree | Kind | Record |
|---|---|---|
| reference sequence | sequence (DNA) | the leaves: 2 bits a base (N2R), runs of N and other codes listed |
| assembly | ASSEMBLY (1) | SPEC §7: `name_len | name | sequence id | n | soft-mask layer id` |
| soft-mask layer | MASK (4) | SPEC §7: the lowercase runs of each leaf, one record per leaf |
| overview layer | LIST (6) | 64 leaves a record: `count:u8 | count × (L:u16 | gc:u16 | non_acgt:u16 | masked:u16)` |
| layers list | LIST (6) | per sequence and layer: `0x01 | name_len:u8 | name | layer:u8 (1 overview, 2 soft-mask, 3 genes, 4 gene index, 5 proteins) | count:u64 | top:32`; the assembly's own layers (4, 5) under the name `*` |
| gene layer (3) | LIST (6) | per gene, then each of its transcripts: `0x01 | start:u40 | end:u40 | strand:u8 | s8 id | s8 symbol | s8 biotype | s16 description | ntx:u16`, `0x02 | s8 id | s8 name | s8 biotype | tags:u16 | s8 protein id | start:u40 | end:u40 | cds_start:u40 | cds_end:u40 | phase:u8 | code:u8 | flags:u8 | nexon:u16 | nexon × (uvarint gap, uvarint length) | nsec:u8 | nsec × uvarint offset` |
| gene index (4) | LIST (6) | `0x00 | JSON` (sources and their SHA-256), then per gene by symbol: `0x01 | s8 symbol | s8 sequence | start:u40 | end:u40 | s8 gene id | record:u32` |
| proteins (5) | LIST (6) | `0x00 | JSON`, then per UniProt entry: `0x01 | s8 accession | s8 entry | s8 gene | reviewed:u8 | s16 name | n:u32 | top:32`, `top` the head of the protein's sequence tree (profile 3, A5 leaves) |
| haplotype delta | DELTA (5) | SPEC §8.1: `pos:u40 | uvarint(del) | zvarint(shift_before) | tag | inserted codes, an inline leaf, or the id of a sequence` |
| genome manifest | LIST (6) | per sequence and haplotype: `0x01 | name_len:u8 | name | hap:u8 | base_n:u64 | delta_count:u64 | delta_top:32 | result_n:u64 | result_id:32 | snv:u32 | ins:u32 | del:u32 | complex:u32` |

A reader computes every id from what it reads: the sequence ids of the assembly from the registered
tops (`K(0x02 | profile | 0x03 | n | top)`), the record-tree ids of the assembly, the layers (the
soft-mask layer's against the id its assembly record names) and the manifests
(`K(0x03 | kind | 0x03 | count | top)`), and a haplotype's id by rebuilding it. Layers are placed
by the leaves of the sequence tree, read from its nodes: a soft-mask layer is used only when the
assembly's record names it, and an overview only when its leaf lengths are the tree's; its G+C and
non-ACGT counts are compared with the bases whenever the whole sequence is read (the browser's
Verify the reference). The list of layers is registry data that the assembly id does not cover,
so its curator can set it again (to correct it, or to add a layer); readers never rely on it alone. A manifest records
what its VCF says: where the file has no genotypes (outside a panel's region or a benchmark's
regions), the haplotype keeps the reference, and the genome's metadata says so.

## What the contracts guarantee, and what readers check

GenomeStore computes every id from the bytes, checks each leaf's and page's framing (codec tag,
length field, byte count, record lengths) and stores a node only after all its children, one level
below, of one family, with the lengths the node records. So every stored object heads a complete
tree in chain state whose length is known, and a sequence id the registry records is a function of
stored objects. What it does not check is canonical form (content-defined cuts and grouping), which
costs about 230 gas a base in GsqStore's verify-on-write (contracts/README.md); without it a genome
costs about a quarter as much. Readers check canonical form by rebuilding: Rebuild (or
`verify.py`) builds the canonical tree of a whole haplotype or reference from its bases and compares
its id with the recorded one, which holds only if every cut and every grouping is canonical.
Browsing checks less: every object's id, strict decoding (the JavaScript port's decoders), node
levels and lengths, but not where the cuts fall. A tree that needs canonicality on chain (certified
receipts, GsqSplice) is put into GsqStore as well, with the same ids.

GenomeRegistry: only curators (set by the owner) add assemblies and genomes; anyone registers a
sequence id, since it follows from stored objects. An entry's records (its tree, name, metadata and,
for a genome, its assembly) are fixed once added. The curator who added it, while still a curator,
or the owner can mark it withdrawn or superseded (the data stays, and readers hide it) and can set
an assembly's list of layers again; no other curator can. A withdrawn assembly takes no new genome.
Passing ownership on (`setOwner`) changes no curator's role: the new owner appoints curators,
itself included, with `setCurator`.

What the ids do not prove is which entries the registry holds. The browser takes the registry's
entries (names, ids, metadata) from its JSON-RPC endpoint as the endpoint reports them, and checks
everything under those ids; an endpoint that lies can hide entries or present invented ones with
their own consistent objects, but cannot change the genome under an id the registry really
records. So read through an endpoint you run or trust, or check an id against a second endpoint
or a block explorer; `genome/deploy.py verify` compares a whole chain with a pack. A pack is the
same: its objects are checked, and its entries are those of the plan that prepared it.

## Genes and proteins (`gl1seq/genome/genes.py`)

`prepare.py --genes ANNOTATION [--gene-names hgnc_complete_set.txt] [--proteins UniProt.fasta]
[--genes-meta meta.json]` adds an assembly's genes. The annotation is a GTF (GENCODE, Ensembl, or
a UCSC-style GTF without stop codon lines, such as RefSeq's) or an Ensembl GFF3, plain or gzip;
sequence names are matched with and without `chr` (and `chrM` with `MT`). Coordinates are 0-based
and half-open; a transcript's coding sequence is its exons within `[cds_start, cds_end)`, stop
codon included: from the GTF's `stop_codon` lines, inside the GFF3's CDS, or, when the annotation
has none, the reference's next codon if it is a stop (flag 4). Transcripts are ordered MANE Select
first, then Ensembl canonical; tags (`basic` 1, `MANE_Select` 2, `MANE_Plus_Clinical` 4,
`Ensembl_canonical` 8, `CCDS` 16, `RefSeq_Select` 32, `appris_principal*` 64, `gencode_primary`
128, in either case) and flags (start not found 1, end not found 2, stop from the sequence 4,
coding 8) are bit sets. The genetic code is NCBI's table number, 2 on a mitochondrion, else 1;
selenocysteine codons (`Selenocysteine` features) are listed as offsets in the coding sequence and
read as U. Where no transcript is tagged, the browser shows a gene by its coding transcript with the
longest coding sequence.

Descriptions come from the GFF3's `description`, else the HGNC set (by Ensembl id, then symbol,
CC0), else, for coding genes, the reviewed UniProt entry of the symbol. The proteins layer holds
every UniProt entry (CC BY 4.0) whose gene is a coding gene of the annotation, each a protein
sequence tree whose id the reader recomputes; the browser compares each transcript's translation
with it residue by residue. Gene layers are curated data, as the list of layers names them: every
object is checked, but what the records say is the annotation's, so the index records the
annotation's file name and SHA-256.

The browser reads only a gene's exons (three bases each side) to translate it, and only the edits
of a haplotype within three bases of an exon to find what it does to a transcript; `genome/ui/check.py`
checks on every designed gene and haplotype that this gives the same answer as the whole sequence
and every edit, and that the browser's proteins, consequences and six-frame translations equal
`genes.py`'s. Consequences (`consequence`) are those of the haplotype as a whole on one transcript:
its coding bases are rebuilt from the edits and translated, and the first difference is named
(missense, stop gained or lost, start lost, frameshift, in-frame deletion, insertion or
duplication, splice site within two bases of an exon, UTR, non-coding exon), with an HGVS-style
protein change such as `p.(Trp7Ter)`. They describe sequence, not effect: no prediction of
nonsense-mediated decay, splicing outcome or pathogenicity is made.

## Genes and proteins across genomes (`gl1seq/genome/cohort.py`, `compare.py`)

```sh
python3 -I genome/compare.py --pack genome.gsqpack --gene BRCA1                  # a summary
python3 -I genome/compare.py --pack genome.gsqpack --gene TP53 --format vcf -o tp53.vcf
python3 -I genome/compare.py --pack genome.gsqpack --gene CFTR --format clustal --genomes HG00096,HG00097
python3 -I genome/compare.py --rpc URL --registry 0xREGISTRY --gene MYH7 --format json  # straight from the chain
```

One transcript of a gene (by symbol or Ensembl id; by default its MANE Select, else Ensembl
canonical, else first coding transcript; `--transcript` picks another) across every genome, or those
`--genomes` names. The region is the exons with 20 intronic bases each side (`--mode exons`, the
default; `--flank` changes the 20), the whole transcript (`transcript`) or the gene with 5 kb each side
(`gene`). For each haplotype it takes the edits in the region; for each distinct variant:

- descriptions in HGVS: `chr17:g.43094464C>T`, `c.3401G>A` (or `n.` on a non-coding transcript),
  `p.(Arg1134Gln)`; substitutions, deletions, duplications, insertions, deletion-insertions and
  inversions, each shifted as far 3' as the bases allow (within its exon or intron for `c.`),
  intronic positions from the nearer exon (`c.40+5G>A`, `c.41-12del`), UTRs and flanks as `c.-N`
  and `c.*N`; a frameshift's new stop and a lost stop's extension found by reading into the 3' UTR
  (`p.(Lys5SerfsTer53)`, `p.(Ter42GlnextTer4)`), a synonymous change named at its residue
  (`p.(Leu7=)`), a deleted stop codon named as the stop's loss;
- consequence terms and impact as Ensembl VEP uses the Sequence Ontology, in VEP's order of
  severity: splice donor and acceptor, donor 5th base, donor region, splice region,
  polypyrimidine tract, intron, 5' and 3' UTR, coding terms from the predicted protein
  (stop gained or lost, start lost or retained, frameshift, in-frame insertion or deletion,
  missense, protein altering, synonymous, stop retained, incomplete terminal codon), non-coding
  exon, NMD transcript, upstream and downstream, with VEP's exclusions (a donor-region or 5th-base
  variant is not also a splice-region one; the 5th base is not also donor region; an insertion
  touches a region when the bases on both sides of it lie in it);
- where it is: exon or intron number, cDNA, CDS and protein positions, codons with the changed
  bases in capitals (`cGt/cAt`) and amino acids (`R/H`), as VEP's fields;
- who carries it: the haplotypes, allele count, number and frequency, homozygous, heterozygous and
  hemizygous genomes, and each genome's phased genotype.

And for each haplotype, its consequence (as genes.py names it, its changes refined as above) and
the protein all its edits make together, read through the 3' UTR when the stop is lost or the frame
shifts. Haplotypes whose edits act together (two changes in one codon; a frameshift and the edit that
restores the frame) are marked `in_cis`: their protein is not what each variant alone makes, which
per-variant annotation cannot show (`p.(Arg8Cys)` and `p.(Arg8=)` on one haplotype make
`p.(Arg8Ter)`). Haplotypes with an edit on a splice site or across an exon's edge are marked
`uncertain`: how they splice is not predicted. The distinct proteins are listed with their carriers
and frequency, compared with the gene's UniProt entry and named by their gl1-seq protein id (the id
the proteins layer gives UniProt's), and aligned to the reference protein from the edits themselves,
not by an alignment search: substitutions in place, in-frame insertions and deletions as gaps where
HGVS puts them (the 3'-most position), a new frame in the columns it replaces, an extension after the
last residue.

Formats: `summary` (the default), `json` (everything, with the alignment), `tsv` (a variant a line,
every genome's genotype), `vcf` (VCF 4.3, phased genotypes, `AC`/`AN`/`AF`, and a VEP-style `CSQ`
field: `Allele|Consequence|IMPACT|SYMBOL|Feature|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|EXON_INTRON`,
special characters percent-encoded as VCF 4.3 asks), `fasta` (the distinct proteins, carriers in the
headers), `aln` (them aligned, FASTA) and `clustal`. Agents get the same through the MCP server
(`gsq_gene_compare`, `gsq_genome_info`; AGENTS.md), with bounded output.

Only the region is read. A delta's records are sorted by position, so `reader.region_edits` finds
the first edit of a region by interpolation search over the delta's pages (alternating with
bisection, so never more than O(log pages) reads), then reads on to the region's end: in a delta of
94,000 edits a gene takes about 12 objects (3-5 pages and the nodes above them), in place of the whole
delta's 5,000; the reference is read as the leaves under the region. Comparing a gene across a
thousand genomes so reads a few megabytes from a pack or a node. The browser does the same, with one
batched read per step for every haplotype at once.

What this is and is not: a description of sequence, each change named by the standard that applies
to it, every input checked against its id. No prediction of pathogenicity, splicing outcome or
nonsense-mediated decay is made; a change on a splice site is named as such, and its protein is the
one the remaining exons would make. The rules were checked against designed cases on both strands
(`tests/test_genome_cohort.py`, every expected description written out) and the browser against
Python on every case, cohort, alignment and export (`ui/check.py`).

## A local copy on your laptop (`gl1seq/genome/mirror.py`)

```sh
python3 -I genome/mirror.py --rpc URL --registry 0xREGISTRY --out ~/gl1/genome.gsqpack      # the first copy
python3 -I genome/mirror.py --rpc URL --registry 0xREGISTRY --out ~/gl1/genome.gsqpack --update   # later: only what is new
python3 -I genome/mirror.py --rpc URL --registry 0xREGISTRY --check ~/gl1/genome.gsqpack   # compare with the chain, nothing downloaded
python3 -I genome/serve.py --dir ~/gl1 --port 8000 &                                        # then open
#   http://127.0.0.1:8000/gl1seq-genome.html?pack=/genome.gsqpack   (copy genome/ui/dist/gl1seq-genome.html into ~/gl1)
python3 -I genome/compare.py --pack ~/gl1/genome.gsqpack --gene BRCA2
```

The mirror walks everything the registry's entries reach: each assembly's records and reference
sequences (by their registered ids), its layers (overview, soft mask, genes, gene index, proteins and
their protein sequences), each genome's manifest, its deltas and the sequences a delta inserts by
reference. It reads objects from the store (`getMany`, with their words from `infoMany`) and writes an
object only after its bytes hash to its id, its word says the store holds it at the level the tree
has and in the family the tree's kind gives, a node's children add up to its length, and a leaf or
page holds the units its parent says; every entry's id is recomputed from its top and count and
every sequence's from its profile, length and top. The node answering is trusted for nothing but
answering. The result is a genome pack like `prepare.py`'s, with the registry's entries as the chain
holds them and a `mirror` section (chain id, block, store, registry, the store's object count, a
digest of the ids), so the browser, `verify.py` and `compare.py` read it as they read a prepared pack:
`verify.py verify` rebuilds every haplotype to its recorded id. Objects never change (an id names its
content), so `--update` keeps what the pack holds and fetches only new objects; the new pack replaces
the old one when it is complete. `--check` compares a pack with the chain without downloading
objects: every entry's fields, and every object's word. The report gives the store's object count
beside the mirror's: an object stored but named by no entry (an upload never registered) is not
genome data and is left out. Sizes: the reference with its layers about 0.8 GB for GRCh38, genes and
proteins about 0.1 GB, about 70 MB a whole public genome; a laptop's disk holds the launch state many
times over.

## VCF rules (`gl1seq/genome/vcf.py`)

A sample's genotype gives one allele per haplotype: `0|1` keeps the reference on haplotype 1 and
takes the first ALT on haplotype 2. An unphased genotype (`0/1`) is taken in the order written, as
`bcftools consensus -H 1` and `-H 2` take it, and counted; a haploid one (`1`) gives one haplotype.
Skipped and counted, never guessed: FILTER other than PASS or `.` (unless allowed), symbolic and
spanning alleles (`<DEL>`, `*`), missing alleles, a REF that differs from the reference, contigs the
reference lacks, and an allele whose REF span starts inside an earlier applied one on the same
haplotype (as bcftools consensus skips it). Each haplotype's edits are then normalized (SPEC §8.2:
trimmed, indels left-aligned inside repeats, never into the previous edit), so two files that
describe one haplotype give one delta. Adjacent substitutions on a haplotype become one edit, which
the counts call complex (any edit other than one SNV, a pure insertion or a pure deletion): in the
chr21 example below, all 84 complex edits of the 1000 Genomes samples, whose sites are all SNVs,
are two adjacent SNVs.
Insertions longer than 4,000 bases are stored as sequences of their own and named by id.

A sequence a genome carries once (`"haploid": ["chrX"]` in its `genomes.json` entry, 5.11.19: a
man's chrX) gives one haplotype whatever the file writes: an allele is taken where every allele of
the genotype is that allele (`1`, `1|1`), a heterozygous genotype is skipped and counted
(`heterozygous_haploid`, or `heterozygous_par` inside the pseudoautosomal regions that
`genomes.json`'s `"par"` lists, 0-based and half-open, where the second allele is the Y's copy).

## The browser (`ui/`)

One HTML file, no server needed (a pack opens from disk with the file chooser), no third-party code:
the gl1-seq JavaScript port (`ports/js`) linked in by `ui/build.py`. Sources: a pack (file, or URL
with range requests) or the chain (`?rpc=URL&registry=0x…`: read-only `eth_call`s to the registry
and `GenomeStore.getMany`, each call its own request, never a batch, 64 objects to a call and up to
6 requests in flight; a request slower than four times the recent median answer, 2 s at least, is
sent again beside the first, and one that fails for a moment is asked again; reads that do not
depend on each other start at once, the objects asked for in one turn are read together, the view's
reads go before bulk ones, and what was read from a chain is kept in the browser between visits,
IndexedDB, and checked again when read back). Every object is hashed and compared with its id before
use. A genome's edits are read for what a view shows (5.11.17): Browse reads the window's, and as much
again on each side, from the pages of the delta that hold them (`Model.hapRegion`, a search by
position, as `reader.region_edits`, that first looks where the sequence's sequenced bases put the
region and reads its pages together), each edit with its shift and the shift before the first, so that
haplotype coordinates come out as from the whole delta, and after the view's reads those of four
windows on each side, so that moving the window seldom waits; a window wider than about 3,000 of a
haplotype's records says so in its row instead of reading them, with a button that reads the whole
deltas. A gene's consequences read the gene's exons; Compare, the Genes tab's list of what the shown
genomes change, Rebuild, a motif search over a whole haplotype and a liftover from haplotype
coordinates read whole deltas, when asked for.

- **Browse**: the chromosome ideogram, banded from the overview layer's G+C (AT-rich dark, as
  Giemsa bands are), unsequenced stretches hatched, repeats under it; the window's reference
  (bases, or G+C per pixel), soft-masked runs, content-defined leaves, and one row per haplotype of
  each ticked genome (SNVs by base, insertions, deletions, complex changes; counts when dense); how
  many shown haplotypes differ per position. Drag, wheel, keys, or a locus. A click lists the
  alleles of every shown genome at that base, the haplotypes that differ first, with the base's
  position in each haplotype, in a panel that stays in view (Esc closes it). With genes: a genes
  track (exons, coding parts thick, strand chevrons; gene density when zoomed out), the locus box
  takes a gene's symbol or id with suggestions, a click on a gene lists what each shown haplotype
  does to it, and at base resolution a row of residues under their codons.
- **Genes** (packs with gene layers): a map of every gene of the sequence by strand, with the genes
  the shown genomes change marked by the worst change; a list to search (symbol, id, words of a
  description, across the assembly through the gene index), filter by biotype or by change, and
  order by position, symbol, consequence or protein length; and a gene's page: description, links
  (Ensembl, NCBI Gene, HGNC, UniProt), transcripts with their tags, the chosen transcript's exons
  with the shown genomes' edits on them, its protein (numbered, compared with its UniProt entry
  residue by residue), each shown haplotype's consequence with its HGVS protein change, and a plot
  of the changed residues along the protein; protein, coding sequence, transcript and gene FASTA,
  and the proteins of the shown haplotypes. **Across genomes**: the transcript compared across the
  shown genomes or all of them, over its exons, the whole transcript or the gene (the comparison of
  `compare.py`, from the browser's port of `cohort.py`, read by region): the distinct proteins with
  their carriers and share, the proteins aligned (dots for the reference's residues, or only the
  columns that differ), the coding variants along the protein by frequency, every variant with its
  HGVS, consequence, impact, frequency and each
  genome's genotype (a grid for up to 40 genomes, a canvas of every haplotype beyond), filters by
  impact, and the variants as TSV or VCF, the proteins as FASTA, aligned FASTA or Clustal, all as JSON.
- **Compare**: per genome (window or whole sequence): SNVs, insertions, deletions, complex
  changes, sites, heterozygous and homozygous sites, private sites, Ts/Tv; Jaccard similarity of
  site sets; indel lengths; every site with each genome's genotype (all, in every genome, in one);
  VCF and table downloads.
- **Rebuild**: a haplotype rebuilt from the reference and its delta, its tree built in a
  background thread (about 20 Mb/s; on the page's thread where the host forbids workers), its id
  compared with the manifest's; every genome's haplotypes of a sequence at once; the reference
  against its sequence id; FASTA download.
- **Tools**: IUPAC motif search on both strands (window or sequence, reference or haplotype),
  composition and CpG observed/expected, k-mer counts, liftover between reference and haplotype
  coordinates, FASTA and VCF of the window, and a range proof of the window (SPEC §6), verified
  in the page before it is saved, which anyone can check against the sequence id alone. Translate:
  six frames of the window (reference or a haplotype), of a transcript's coding sequence or cDNA,
  or of a pasted DNA or RNA sequence, in any of NCBI's genetic codes, one- or three-letter, with
  Met and stops marked and open reading frames shaded and listed (FASTA of each).
- **Chain**: the source, the upload plan (calls, objects, bytes, gas), the registry's entries and
  their metadata, and what the page has verified.

`python3 genome/ui/check.py [--pack PACK]` builds the page and checks it headlessly (Playwright's
Chromium, no Node.js): the data layer, then the built page driven as a user would on the pack and
on a chain (a revm node over JSON-RPC, written by `deploy.py`): alleles under a click, comparison,
every haplotype rebuilt to its recorded id, the reference to its sequence id, a motif search, a
verified range proof, and a pack with one changed byte refused; with genes, a gene found from the
locus box, clicked in its track and opened, its protein, consequences, plot, UniProt comparison,
list filters, FASTA and translations, and the browser's genes engine against `genes.py` on every
designed gene; the comparison across genomes (proteins, alignment, variants, impact filters, exports,
all genomes), and the browser's port of `cohort.py` against Python on every designed case on both
strands, two cohorts, and every gene of two packs (one of five genomes), export for export, with its
region reads against whole deltas; a region's edits (random regions, regions that start or end at an
edit, empty ones) against the whole delta's, with the same coordinates, and the page opening on the
window's edits without reading a whole delta. Then hostile packs: HTML in every
text field of the header and in a sequence's own name is shown as text and never runs, a header
with a malformed field is refused, and an overview whose leaves are not the sequence tree's is set
aside while soft-masked runs stay where the tree puts them.

## Tests

```sh
python3 -m unittest tests.test_genome_prepare                    # ids, haplotypes, VCF rules, pack, plan
python3 -m unittest tests.test_genome_genes                      # annotations, proteins, gene layers, consequences
python3 -m unittest tests.test_genome_cohort                     # HGVS, terms, impact, cohorts, alignment, exports
python3 -m unittest tests.test_genome_compare                    # region reads, compare, the agent tools, the mirror
python3 -m unittest tests.test_whole_genome                      # the whole genome on a pilot: one copy of a man's chrX,
                                                                 # the plan by entry, chr21 reused, a mining node, funds
python3 -m unittest tests.test_whole_genome_script               # pilot_chr21.sh, then whole_genome.sh, stage by stage
GSQ_SOLC=/path/to/solc-0.8.28 python3 -m unittest tests.test_genome_evm tests.test_genome_deploy
python3 genome/ui/check.py                                       # the browser, on a pack and on a chain
```

The EVM tests need `pyrevm` and `eth_abi` (`pip install -e '.[evm]'`); without them they are
skipped. With solc 0.8.28 (`GSQ_SOLC`, or `solc` on `PATH`) they compile the sources and check that
`contracts/build/GenomeContracts.json` is what solc makes of them; without solc they run the
shipped bytecode, after checking that the sources' SHA-256 are those it was compiled from.

## Costs (GRCh38 chr21, measured)

GRCh38 chr21 (hs38DH, 46,709,983 bases) with 13 public genomes: the 12 samples of the 1000 Genomes
phased panel that the GLIMPSE tutorial ships (chr21:16.6-16.8 Mb only, 4,719 sites) and GIAB HG002
(v4.2 benchmark, 78,263 haplotype alleles: 64,434 SNVs, 6,729 insertions, 6,444 deletions, 656
complex). Gas from the contracts' measured costs (`report.json` parts; every estimate is at least
the gas revm measures; here every call's is 0.7-6% above it, and the plan's total 0.9%):

| Part | Objects | Bytes | Gas |
|---|---|---|---|
| reference sequence | 10,739 | 10,509,909 | 2.98 billion (63.8 a base) |
| soft-mask layer | 591 | 263,067 | 0.10 billion |
| overview layer | 20 | 86,996 | 0.02 billion |
| HG002's deltas (2 haplotypes) | 4,546 | 1,130,597 | 0.59 billion |
| a panel sample's deltas | 12-36 | 3,000-8,000 | 0.002-0.004 billion |
| all, with the registry (82 transactions) | 16,174 | 12.1 MB | 3.73 billion |
| with genes (`--genes`: RefSeq's 387 genes and 707 transcripts of chr21; `--proteins`: 206 UniProt entries) | +308 | +193,166 | +0.062 billion |

So the whole reference with its layers comes to about 66 gas a base, about 200 billion gas for
GRCh38 (GsqStore's verify-on-write: 251-293 a base). A genome as deltas costs about 14.5 bytes and
7,500 gas per haplotype allele, most of it the per-object cost of the content-defined record pages
(about 250 bytes each for delta records): for a whole genome of about 5 million alleles, some 70 MB
and 35-40 billion gas. A homozygous variant is written once per haplotype; a shared delta of both
haplotypes plus per-haplotype rest, or several small objects per data contract, would cut that
(a format change, not done here).

All 26 haplotypes rebuild from the objects to their recorded ids in Python (`verify.py`, 2.5
minutes) and in the browser, from the pack and from a revm chain over JSON-RPC (`ui/check.py`: the
whole run in under two minutes; one haplotype of chr21 in about 3 s, its tree at about 20 Mb/s).
