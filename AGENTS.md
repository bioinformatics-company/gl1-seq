# gl1-seq for AI agents

Agents need three things from a sequence system that file formats do not give them: **names that
cannot drift** (the same id for the same sequence on every machine and on chain), **answers they
can check without trusting the tool that produced them** (proofs and receipts), and **safe
concurrency** (many agents editing one genome without silently overwriting each other). gl1-seq
provides all three through one JSON service layer, exposed as an MCP server and a JSON CLI.

## Connect

```json
{"mcpServers": {"gsq": {"command": "python3", "args": ["-m", "gl1seq", "mcp"],
                        "env": {"GSQ_REPO": "/path/to/repo/.gsq", "GSQ_ALLOW": "/path/to/fasta"}}}}
```

`gsq_add` reads FASTA files, and `gsq_gene_compare` and `gsq_genome_info` genome packs, only under
`GSQ_ALLOW` (directories separated by `:`; by default the directory that holds the repository), so a
prompt-injected agent cannot make the server read other files on its host. Several servers (one per agent) may share one repository.

The server speaks MCP over stdio (protocol 2025-06-18, also 2025-03-26 and 2024-11-05); its
protocol layer is plain Python standard library, and the package itself needs only numpy (and
pycryptodome for fast Keccak). Every result comes back both as `structuredContent` and as JSON
text. Errors come back as tool results with `isError: true` and a message the agent can act on.
The CLI gives the same results: `gsq --json <command>`.

## Revisions

Anywhere a tool takes `ref`: a branch (`main`), a full or prefix hex id, `REV~N` (N-th first
parent), `REV^N` (N-th parent), `REV:NAME` (one sequence of an assembly, e.g. `main:chr21`).

## Tools

| Tool | What it does | Writes |
|---|---|---|
| `gsq_add` | store a sequence (letters) or a FASTA file; optionally commit | ✓ |
| `gsq_get` | letters of `[start, end)` (soft-masked runs lowercase) and the commit they were read at; `proof: true` adds a range proof | |
| `gsq_info` | kind, length, profile, members, parents, provenance of any id | |
| `gsq_edit` | apply `[{pos, del, ins}]` to a sequence, a view or an assembly member (`REV:NAME`); optionally commit on top of the edited commit; `certify: true` returns a certificate of the change | ✓ |
| `gsq_diff` | per-sequence added/removed/changed with normalized edit scripts | |
| `gsq_merge` | three-way merge of two commits from their merge base; conflicts listed | ✓ |
| `gsq_merge3` | three-way merge of sequence versions | ✓ |
| `gsq_commit` | commit a tree with provenance `meta`; on an existing branch the first parent must be its head | ✓ |
| `gsq_log` | first-parent history | |
| `gsq_branch` | list, show, or move a branch by compare-and-swap (`expected`) | ✓ |
| `gsq_prove` | range proof against the sequence id | |
| `gsq_verify_proof` | verify any range proof; returns the proven letters | |
| `gsq_derive` | slice, concat, revcomp, translate, convert, apply (edits) with a receipt; `certify: true` adds a certified receipt | ✓ |
| `gsq_verify_receipt` | recompute a derivation and compare ids | |
| `gsq_certify` | a certificate that a sequence is an edit, slice, concatenation or rearrangement of others (from a receipt, or a base and edits); `binary: true` for the compact form | |
| `gsq_history` | a verifiable history bundle: anyone holding only the root sequence id checks that a branch head is that root plus exactly the certified changes, commit by commit (ids recomputed, provenance bound) | |
| `gsq_verify_certificate` | check a splice certificate, certified receipt or history from anyone, JSON or binary hex, without the sequences; `lift` / `origin` return intervals mapped through the verified certificate (a liftover that carries its own proof); `chain: true` returns the verified map as a UCSC chain file for liftOver or CrossMap | |
| `gsq_liftover` | map intervals between versions through the exact edit script | |
| `gsq_blame` | which commit (author, time, message, provenance) last changed each base of a range | |
| `gsq_search` | motif positions on both strands; IUPAC codes in the pattern (R, Y, N, ...) | |
| `gsq_aliases` | gsq id, GA4GH refget `SQ.` id, MD5 | |
| `gsq_reuse` | certified reuse: from a splice certificate and [old record, new record] pairs (transcripts or variants), which results of cds/1, protein/1, promoter/1, uniq/1 or conseq/1 still hold on the new sequence without recomputing; the checker derives every dependency from the records | |
| `gsq_seqcol` | GA4GH sequence-collection digests (seqcol 1.0.0) of an assembly or commit: names, lengths, refget ids, level-1 attribute digests and the level-0 identifier (names and sequences inherent) | |
| `gsq_find` | resolve a refget id, name, branch or prefix | |
| `gsq_export` | FASTA text of a sequence, view or assembly | |
| `gsq_stats` | repository status | |
| `gsq_chain_plan` | transactions, bytes and gas to put a tree on chain | |
| `gsq_genome_info` | assemblies, sequences, genomes and gene count of a genome pack (a prepared pack, or a mirror of the chain) | |
| `gsq_gene_compare` | one transcript of a gene across the genomes of a genome pack: every variant with HGVS g./c./p., consequence terms and VEP impact, frequencies and genotypes; every distinct protein with its carriers, its change and whether it equals UniProt's; or TSV, VCF, FASTA, aligned FASTA, Clustal | |

## Workflows

**Read a region and prove it.** `gsq_get {ref: "main:chr17", start: 43044294, end: 43125483,
proof: true}`. Hand the `proof` to another agent or a user; `gsq_verify_proof` (or
`gsq verify p.json`, or the `verify_symbol` contract call) checks it against the id alone. Ask for
ranges, not genomes: results above one million symbols are refused to protect your context.

**Several agents, one genome.** Every read names the commit it saw (`gsq_get` returns `commit`).
A write that commits passes that id back as `expected`:
`gsq_edit {ref: "main:chr21", edits: [...], message: "...", branch: "main", expected: "0x<commit>",
meta: {...}}`. The edit is applied to that commit, so your coordinates mean what you read, and
the branch moves only if it still points there. If another agent moved it, nothing is committed;
the error names the new head and the tree you computed, so you can commit it to your own branch
and `gsq_merge {ours: "main", theirs: "agent-a", branch: "main", expected: ...}`. A call repeated
after a timeout finds its own commit on the branch (equal tree, parents, author and `meta`, even if
others committed on top since) and returns it with `retried: true` instead of committing twice.
Naming a commit id as `ref` gives the same protection without `expected`. An edit of a content id
(a sequence or assembly id rather than a commit) is committed only where that content is the
branch's version: otherwise committing it would undo what changed since, and the call fails with
the branch's head, so you can redo the edit on it. Long-running work can
also live on a branch per agent (`gsq_branch {name: "agent-a", commit: "<commit>"}`), merged when
ready. The same compare-and-swap holds on chain (`GsqHistory.update_ref`).

**Record provenance.** Put what produced a change in `meta`: `{"agent": "...", "model": "...",
"tool": "gsq/3.3.0", "prompt_sha256": "...", "evidence": ["PMID:..."]}`. Metadata is hashed into
the commit id (canonical JSON: text in any language, integers within ±(2^53 - 1), no floats, no
repeated keys, nested at most 32 deep), so a log is a tamper-evident record of who changed which
base and why. A message with a key given twice is refused rather than guessed at.

**Derive, don't copy.** `gsq_derive {op: "translate", inputs: ["main:cds"], to_stop: true}` stores
the protein and a receipt `K(op, inputs, params, output)`. Anyone can rerun
`gsq_verify_receipt`; on chain, `GsqDerive.attest` checks a stored output and `GsqDerive.claim`
lets a large output (a personal genome as reference + delta) be accepted optimistically and
refuted, if false, along one path of its tree.

**Certify instead of asking to be trusted.** A receipt names a derivation; a certificate proves
it. `gsq_edit {..., certify: true}` and `gsq_derive {op: "slice" | "concat" | "apply", ...,
certify: true}` return a certificate (SPEC §9.1) whose size follows the change, not the genome:
about 5-6 kB for an SNV in chr21 in the compact binary form (`binary: true`), 7-9 kB for a 5-Mb
slice. Any other agent, a browser, the Go or C++ tools or a contract checks it with
`gsq_verify_certificate` (or `gsq verify cert.json`)
holding nothing but the input ids: valid means the output is exactly the stated edit, slice or
concatenation of the inputs and, if the inputs are registered, their canonical tree (a certified
receipt returns `assumes_canonical`, the ids this rests on: its inputs, plus any sequence an edit
inserted by reference that the bundle does not certify from its letters). No challenge
window, challenger or re-execution is involved. For a protein, certify the CDS as a slice/concat
of the chromosome and the translation by recomputation (`gsq_certify {receipt: ...}` on a
translate receipt returns whole-range proofs, a few hundred bytes for a gene). Dense changes (a
haplotype with thousands of variants) give large certificates (about 1.9 kB per scattered SNV,
mostly the leaves they touch): if the recipient already holds the original, send the edit script
instead (`gsq_edit` stores it as a delta) and let it rebuild the result with the splice engine and
compare ids; on chain, publish an optimistic claim (THEORY §9, §13).

**Reuse results after a reference or annotation update.** Do not recompute everything, and do not
trust a list of what changed: ask the checker. `gsq_reuse {certificate: ..., semantics:
"protein/1", pairs: [[old_record, new_record], ...]}` answers, for each transcript or variant, whether
its result (protein, promoter composition, 32-mer uniqueness, variant consequence) still holds on
the new sequence, deriving every dependency from the records itself; recompute only the refused
ones. uniq/1 reads the sequences themselves: pass the certificate's own input and output (`old`
and `new` repository refs whose ids the certificate names; any other pair is refused). For reads,
`gsq reuse-reads CERT [CERT ...] --old OLD.fa --reads r_1.fq r_2.fq --remap redo` writes the pairs
that must be re-mapped (declared semantics align/minimap2-sr/2, minimap2 -x sr with an index of one part; OLD.fa holds every
sequence of the old reference, each certificate applies to the sequence with its input id and is
refused if none has it; sequences without a certificate are unchanged) and a reuse record,
`redo.reuse.json`, that the later steps check. Add `--manifest run.json` (written once after the
original analysis with `gsq manifest make --reference OLD.fa --reads ... --alignments old.sam
--calls old.vcf --program minimap2 --program-version ... --args "-ax sr" --semantics
align/minimap2-sr/2 -o run.json`) to have the reference, reads and parameters checked against it.
When a certificate moves coordinates (insertions, deletions, moved pieces), the default rule
(`stationary`, THEORY Proposition 22) moves a reusable pair only when none of its k-mers lies in a
piece that moved, so the aligner sees the same anchors at the same positions; every other pair is
re-mapped. This needs nothing from the old run, and it re-maps every pair downstream of the first
indel of a sequence. If the old alignments were written by minimap2 with gsq's tie report
(`bench/minimap2_ht`, version 2.28-r1209-gsq-ht3, which adds `ht:i:N` to every record and nothing
else), `--moving-rule tie-free --old-sam old.sam` also moves pairs whose report shows no tie that
matters under the certificates (a condition the aligner states about its own run, THEORY
Proposition 21 and §14.6; not a cryptographic proof, and absent from alignments made without the
patch). `--moving-rule unique --old-sam old.sam` reads unique placement from the records, a rule
that B25 and B28 refuted; it must be asked for, and the record says so. The reuse record states
which kind of condition each rule rests on (`moving_rule_condition`: certified, reported or
assumed). Every later step checks that the old and new SAM files come from the same aligner,
version, options and read groups (the program lines; `--unchecked-tools` for files without them,
which never waives read groups or samples), and `reuse-calls` that the VCFs have the same samples,
in order (or `--rename-sample OLD=NEW`), the same header definitions, the same caller options and,
by content, the same files that define the calls (a ploidy or samples file: record it in the
original analysis' manifest with `--file caller-file=PATH`); program lines are metadata, so this
catches mistakes and mismatched files, not a forged run; `reuse-merge` refuses files with a missing or
repeated mate or inconsistent mate fields, and writes nothing then. For a cohort,
`--block-cache blocks.npz` builds the block set once; `reuse-merge` and `reuse-regions --jobs N`
share their passes among N processes with identical output. `reuse-merge` writes the old SAM's read
order, each re-mapped read's new records in place of its old ones (`--order appended`: old records,
then new), so that the sorted merged file equals full re-mapping's in record order too: bcftools'
depth cap and its 255-base sample at deep columns read that order. For bcftools
(`call/bcftools-mpileup/3`), call with `-d 2147483647` in both arms, and call whole each sequence whose
regions hold a column of more than 255 reads (count with `samtools depth` over `r.bed` in the merged
and old BAMs), passing them to `reuse-calls --whole-sequences`; `--audit-skip BED` leaves audit
windows holding such a column out of the call audit.
With `--manifest`, an old reference whose FASTA file has the SHA-256 the manifest records is not
re-identified (its ids come from the manifest), which saves 5-10 s per run.
`--audit 0.01` re-maps 1% of the reusable pairs too, chosen by a keyed hash, and `reuse-merge` then
reports how many differ from their moved records (each pair's records compared as a multiset, so a
coordinate-sorted old file is fine) and a 95% upper bound on how often reuse differs
in this run (exit status 3 if any differs: the declaration failed on these data); `--audit-bound
0.0001` instead audits exactly as many pairs as bound the rate below 10⁻⁴ at 95% when none differs
(29,956; all of them when there are fewer), and `reuse-regions --audit-windows 20` has the caller
recompute 20 random windows where calls are reused, which `reuse-calls` compares. Map the
pairs to re-map, then `gsq reuse-merge --reuse redo.reuse.json --old-sam old.sam --new-sam redo.sam
-o merged.sam` (old records of reused reads, moved into the new coordinates) and `gsq reuse-regions
--reuse redo.reuse.json --old-sam old.sam --new-sam redo.sam --regions r.bed --compute c.bed`; run
the caller on `c.bed` and `gsq reuse-calls --reuse redo.reuse.json --old-vcf old.vcf --new-vcf
c.vcf --regions r.bed -o merged.vcf`. Every step refuses SAM files whose read names or `@SQ` lines
are not the ones the record names (a SAM file without a header only when the manifest names it).
`--plan report` predicts reuse against recomputation (`--plan auto` re-maps everything, or calls
everything, when that is predicted cheaper; the result is the same). The prediction (planner v2)
counts the aligner's fixed cost, the re-mapped pairs' difficulty and the merge step, and chooses
reuse only when it wins at the hardest difficulty seen: on B26's 22 measured cases it chose right in
21; alignment reuse paid only after updates confined to a few loci with large read sets, while
restricting the caller to the regions paid in every case. `--max-occ 5000` restores
the 3.3a2 rule (align/minimap2-sr/1: frequent k-mers exempt; needs the k-mer counts, which
`--kmer-counts FILE` caches; the cache is trusted local state, checked by its label and digest). Aligner and caller reuse rest on declared properties of
those programs (THEORY §14), tested record for record in B20 (every field of every call; the
caller runs on `c.bed`, 2 kb wider than `r.bed`, because bcftools computes a few records near the
start of a restricted region differently). A recipient who holds the old
reference builds the new one from the certificate: `gsq verify CERT --apply OLD.fa --output-fasta
NEW.fa` (refused unless OLD.fa is the sequence the certificate names).

**Move annotations between versions.** `gsq_liftover {source: "main~1:chr21", target:
"main:chr21", intervals: [[31000000, 31002000]]}` maps intervals through the exact edit script;
strict mode refuses intervals whose interior changed. To hand the mapping to someone who does not
trust you, send the certificate instead: `gsq_verify_certificate {certificate: ..., lift:
[[31000000, 31002000]]}` verifies it and returns the images, each proven to hold the same bases
(for a history bundle, from the root to the head); `origin: [[a, b]]` says where output bases came
from: an input range (proven) or letters the certificate supplies. Only the images and input
origins are proven; "no image" or "letters" describes the change as certified, not proof that the
bases are absent or new. What this proves is identity under the recorded change, not homology.
Tools that expect a chain file get one: `chain: true, names: ["chr21", "chr21"]` (one name per
input, then the output's) returns the verified map in the UCSC chain format, every block a proven
copy, so liftOver, CrossMap or a pipeline lift through it unchanged (`gsq verify cert.gsq --chain
map.chain --names chr21,chr21` writes the file, with `map.chain.gsq`, the certificate, and
`map.chain.json`, the sequence ids and the digests that bind the two: a chain file alone carries no
proof, so pass all three along; `gsq verify map.chain.gsq --check-chain map.chain` checks that the
chain is exactly the certificate's map). A plain chain file lifts intervals whose bases changed
without saying so (B21: CrossMap with the Ensembl chains lifts 29 CDS intervals of chr21 and chr22
whose sequence differs between GRCh37 and GRCh38); a strict lift through a certificate refuses them.
Verification refuses certificates that would need more than 4 million walk steps (about ten seconds)
or 50 million symbols compared, and compact certificates whose decoding would build more than 50
million bytes (refused in about 2 s at worst), whatever their size: in long runs of one repeated
base a small certificate can stand for a huge amount of work, and a few bytes of a compact
certificate can stand for a 16-kb leaf. `gsq verify` and the four reuse commands take `--max-steps`
and `--max-symbols` to allow more (a dense update, such as 27,013 major alleles of chr21, needs 54
million symbols compared).

**Ask who changed a base, and why.** `gsq_blame {ref: "main:chr21", start: 30000000, end:
30001000}` returns segments with the commit that last wrote them, and each commit's message,
author and `meta` (agent, model, evidence). Commits made by `gsq_edit` record the edit script as
made (`meta.edit_script`), and blame follows it; for other commits it follows the diff, which
picks one of the scripts that explain a change (inside a repeat, which copy of a base was
inserted is a choice, not a fact). Deleted bases do not appear, as in `git blame`; merges follow
the first parent. Metadata is tamper-evident (hashed into the commit id), not authenticated: an
off-chain `author` is a claim unless the commit id is signed.

**Find sites.** `gsq_search {ref: "main:chr21", pattern: "GAATTC"}` lists every occurrence on both
strands (palindromes once); `RGCNY`-style IUPAC patterns match their bases, and a sequence `N`
matches only a pattern `N`. Follow up with `gsq_get ... proof: true` to hand over verifiable hits.

**Compare a gene across public genomes.** Mirror the chain once (`python3 -I genome/mirror.py --rpc
URL --registry 0x.. --out ~/gl1/genome.gsqpack`; every object checked, `--update` later fetches only
what is new) and put the pack's folder in `GSQ_ALLOW`. `gsq_gene_compare {pack: "~/gl1/genome.gsqpack",
gene: "BRCA2"}` returns the variants most severe first (`max_variants` bounds them), each with
`hgvs_g`, `hgvs_c`, `hgvs_p`, Sequence Ontology `terms`, VEP `impact`, `ac`/`an`/`af`, hom/het, and the
distinct proteins with their carriers (`in_cis` haplotypes: edits that act together, whose protein
per-variant annotation would misstate; `uncertain`: an edit on a splice site). `format: "vcf"` gives a
VCF with phased genotypes and a VEP-style CSQ field. It reads only the gene's region. It describes
sequence: no pathogenicity, splicing outcome or NMD is predicted.

**Publish.** `gsq_chain_plan {ref: "main:chr21"}` gives the number of transactions, bytes and gas;
`gsq chain-plan main:chr21 -o plan.jsonl` writes the calldata, which `gl1seq.chain.push` sends
with a local key (`eth-account`) or a node-managed account. Registration is O(1) after upload.

## Latency

Work scales with the size of the change, not of the genome (B5, chr21 in a repository, one core,
positions drawn uniformly): a 1-kb read with its soft mask 0.09 ms, a range proof 0.06 ms to
build and 0.22 ms to verify, editing an assembly member 8-14 ms including its soft-mask layer and
the assembly record (an indel inside a long run of N up to 0.16 s, because the run has no anchors
to resynchronize on), a commit 1.1 ms, a diff after 60 edits 0.12 s, a three-way merge 13 ms,
1,000 SNVs in one call 0.43 s. A diff between whole genomes that differ at tens of thousands of
sites takes seconds (about 23 s for a chr21 haplotype with 46k variants). The server keeps the
internal nodes of recently used sequences in memory (about 40 bytes per leaf); everything is
named by content, so caches never go stale.

## Rules of thumb

* Ids are content: equal ids mean equal sequences; a changed base changes the id. The Go, C++ and
  JavaScript ports in `ports/` compute the same ids and verify the same proofs.
* Content writes (storing, editing or deriving without a commit) are pure: a retry returns the
  same ids. Commits carry a time, so make committing writes retry-safe with `expected` (or a
  commit id as `ref`): a retry then returns the commit it already made. A committing edit that
  changes nothing commits nothing (`unchanged: true`).
* Coordinates are 0-based, end-exclusive; edits replace `[pos, pos + del)` by `ins`.
* Personal genomes are personal data. Do not publish them, or deltas that encode them, without
  the consent their owners gave.
