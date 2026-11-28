# Changes

## 5.11.21

The repository as published on GitHub: what is deployed and how to check it, how the project is
run, and continuous integration. It implements draft standard 3.3 of the specification, as 5.11.20
does: every id, object, proof and result is as in 5.11.20, and the whole-genome steps run as 5.11.19
wrote them.

* **`DEPLOYMENTS.md`**: GenomeStore and GenomeRegistry on GenesisL1 (chain id 29), with their
  addresses, sources, compiler settings, metadata hashes and the registry's owner; what the registry
  holds (GRCh38 with its layers and 12 open-access genomes, and the chr21 pilot's entries); how to
  check the code, the build and the data.
* **`genome/check_contracts.py`** checks the contracts on chain against the build record with the
  standard library alone: the sources' SHA-256, the chain id, the registry's store and owner, the
  store's runtime code byte for byte, and the registry's once its four immutable slots, which hold
  the store's address, are set to zeros again. Tested on a local JSON-RPC node serving the build's
  code, then with one change at a time (`tests/test_check_contracts.py`).
* **`SECURITY.md`**: private reporting through GitHub, what is in scope, what applies to deployed
  contracts, and good-faith research. **`GOVERNANCE.md`**: what is normative, versions, how the
  specification changes, data on chain.
* **Continuous integration** (`.github/workflows/ci.yml`): the suite on Python 3.13 with the EVM
  extras and solc 0.8.28 (the official build, checked against its published SHA-256), the Solidity
  builds against their sources, the committed pages against their build, and Studio in a headless
  browser; the suite on Python 3.10 without optional packages; the engine's tests. Issue forms for
  bug reports and specification changes, and a pull-request checklist. `.gitattributes` keeps every
  file byte for byte, with no end-of-line conversion on any platform.
* **The Go port's module path** is `github.com/bioinformatics-company/gl1-seq/ports/go` (it was
  `gl1seq.org/gsq`), so that another module can fetch it with `go get`; the package is still `gsq`.
* `compile.py --solc PATH` (genome and pilot contracts) takes a path relative to where it is run.
* Studio saves files through download links on every host (a host-specific way of saving is gone);
  where a host blocks downloads, Copy JSON gives the same content. `ui/check.py` catches the
  downloads it checks before the browser saves them. The single-file builds carry no host-specific
  tag.
* `pyproject.toml` names Bioinformatics LLC and Decentralized Science Labs LLC as authors, and the
  project's links; the licence is an SPDX expression (`Apache-2.0`, PEP 639, setuptools 77 or
  later), as current setuptools requires.
* The README opens with what gl1-seq is, where each part is and a quick start, in a virtual
  environment. `NOTICE` and the README say where each Solidity contract is deployed. The README's
  counts are the release's: the MCP server's 29 tools and the JavaScript port's 9,301 checks; its
  results table is marked as the development benchmarks, with the paper's campaign in gl1-seq-paper.
  `bench/home/GO.md` is the runbook of the 3.3-series runs on one machine, and points to
  `bench/v4/GO.md` for the paper's campaign. The working directory recorded in four results files
  (`bench/results/b10_species.json`, `b15_workflow.json`, `b23_liftover.json`, `wg_dry_run.json`) is
  written as `/work`.
* `pilot/README.md`, section 7: "On chain". The tests close the files and sockets they open.

## 5.11.20

Licensed as a standard: the code under the Apache License 2.0, the specification under CC BY 4.0,
the conformance vectors under CC0, a royalty-free patent pledge, a policy for the name, contributions
signed off under the DCO, and a citation file. No code changes: every id, object, proof and result is
as in 5.11.19, and the whole-genome steps run as 5.11.19 wrote them.

* **Apache License 2.0** (`LICENSE`, `NOTICE`) for the code: the Python package, the Go, C++ and
  JavaScript ports, the engine, the Vyper contracts, the UI, the genome and pilot tools and the
  benchmarks. Releases up to 5.11.19 were released into the public domain (Unlicense) and stay so.
* **The specification** (`SPEC.md`, `THEORY.md`) under CC BY 4.0, and the conformance vectors
  (`tests/vectors/`, the data in `ports/js/fixtures/`) under CC0 1.0, so that any implementation, under
  any licence, can carry them.
* The Solidity contracts deployed on GenesisL1 (`genome/contracts/`, `pilot/contracts/`) keep their MIT
  SPDX lines, byte for byte, so that their source still matches the bytecode on chain.
* **`REUSE.toml`** and **`LICENSES/`** state the licence of every file, in the form REUSE tools read
  (https://reuse.software).
* **`PATENTS.md`**: a royalty-free, worldwide pledge not to assert patents against implementations of
  the specification, suspended for anyone who sues over one.
* **`TRADEMARKS.md`**: "gl1-seq compatible" for implementations that reproduce the conformance
  vectors of the version they name; a fork that changes how ids are computed takes another name.
* **`CONTRIBUTING.md`**: contributions under the same licences, each commit signed off under the
  Developer Certificate of Origin 1.1.
* **`CITATION.cff`**: how to cite gl1-seq.
* `pyproject.toml` and `engine/Cargo.toml` name Apache-2.0 (the engine's said MIT).

## 5.11.19

The whole genome on top of the chr21 pilot: GRCh38 in full and the pilot's 12 genomes over chr1-chr22
and chrX, to the pilot's GenomeStore and GenomeRegistry with the pilot's key, chr21's objects reused
(`genome/whole_genome.sh`, step by step in `genome/WHOLE_GENOME.md`), and what writing some 700
billion gas takes. The engine is 5.11.0's; the campaign scripts are 5.11.18's (v62 runs as it is).

* **`genome/whole_genome.sh`**: fetch (the pilot's inputs linked and checked against its
  SHA256SUMS; each panel file as the directory lists it, its latest version, its size against the
  free space), prepare (the 12 samples' columns, chr21 the pilot's own subset; chrEBV left out where
  the reference file holds it; the pilot's entries read from the chain; metadata from the IGSR
  pedigree file; the pack and plan; every haplotype and reference sequence rebuilt; each man's chrX
  checked; chr21 compared with the chain's; the cost), rehearse, push (only after a prepare run that
  passed every check), check, supersede (the pilot's 13 entries, once the registry holds every new
  one) and atlas.
  `genome/whole_genome.py` holds its steps: `pilot`, `inputs`, `compare`, `cost`, `entries`, and
  `sexcheck`, which checks each man's chrX against his own genotypes (a share of heterozygous ones
  outside the pseudoautosomal regions as two copies give stops prepare and push; `SEX_OK=1` goes on).
* **A sequence a genome carries once** (`"haploid": ["chrX"]`, `"par"` in `genomes.json`;
  `VcfReader(haploid=, par=)`): one haplotype whatever the file writes. The 1000 Genomes panel writes
  a man's chrX as diploid genotypes, heterozygous ones among them: an allele is taken where every
  allele of the genotype is that allele, a heterozygous genotype skipped and counted
  (`heterozygous_haploid`, `heterozygous_par`), and the genome's metadata says so.
* **prepare**: `--exclude` (chrEBV; checked to be in the reference, recorded in the assembly's
  metadata), `--plan-by-entry` (the reference's objects, sequences and assembly, then each genome's
  objects, inserted sequences and entry: an entry is readable as soon as it is written, and a push
  stopped by the balance leaves whole entries; the same objects, entries and state as the plan by
  kind), `--max-call-objects` (default 256 as before; the suite 4096, so that a transaction carries
  up to 380 kB). A genome listed twice is refused. For millions of objects: the mirror keeps no
  events, takes back a failed call without copying the store, and finds an object already put in a
  set; the pack is read with `pread` (one handle, safe across the build processes).
* **verify** `--jobs N` rebuilds the haplotypes N at a time, sequence by sequence (the reference
  sequence read once), and `--reference` rebuilds every reference sequence to its id.
* **deploy.py push**: `--inflight-gas G` keeps several signed transactions in flight (consecutive
  nonces, their gas limits up to G; the suite 400 million, two to four a block of 1 billion); an
  endpoint whose node has not yet seen the transactions in flight (a balancer's other node) is
  waited for and the transaction sent again; `--base-fee-wait M` waits up to M minutes for the base
  fee to come down below `--gas-price-gwei`, with half as much in flight (default 0: stop at once, as
  before); before sending, the registry's store and the sender's right to add entries are checked
  and the balance is shown beside the cost; a line every 10 minutes gives the progress and the time
  left; an account that cannot pay the next fee stops the push once the transactions in flight are
  mined, with what to do. `deploy.py status --status active|withdrawn|superseded --ids ...` sets
  entries' status (asks yes; reads each back).
* Tested: `tests/test_whole_genome.py` (a synthetic assembly with chrX's pseudoautosomal regions,
  chrY, chrM, a scaffold and chrEBV, four genomes, two of them men, one with diploid chrX genotypes:
  the one-copy rule and its counts, the whole pack rebuilt in parallel, the plan by entry against
  the plan by kind, the pilot then the whole genome pushed to the same contracts on a node that mines
  blocks, refuses transactions ahead of the nonce it has seen and raises its base fee for a while,
  chr21 not sent again, the pilot's entries superseded; and an account that runs out of funds in the
  middle of the genomes, then goes on); `tests/test_whole_genome_script.py` (both scripts, stage by
  stage, as they are run: mock downloads behind curl and bcftools stand-ins, a local chain that mines
  blocks; the pilot, then the whole genome to its contracts: chr21's subset and objects reused, the
  men's chrX carried once, the pilot's 13 entries superseded). `tests/genome_rpc.py` mines blocks
  from a mempool, with balances.

## 5.11.18

The campaign's comparison of the lift-over arms' calls, and the pilot's check, from what campaign
v61's records showed; v62 becomes the paper's campaign. The engine is 5.11.0's (its source
unchanged), the arms run as in 5.11.13, and the genome tools are 5.11.17's.

* **The lift-over arms' calls are compared in the order compare-vcf walks them**
  (`bench/v4/evaluate.py` `order_as`, which `campaign.py` runs for the arms that lift the old calls in
  a process of its own, `order_calls.py`, so that a whole genome's calls held to be ordered leave no
  memory behind in the campaign's process).
  compare-vcf reads full recomputation's calls and an arm's together, ranks the sequences by the
  first file's ##contig lines (the new reference's order) and stops at a record that goes back.
  CrossMap writes its ##contig lines in name order (chr1, chr10, chr11, chr11_KI270721v1_random,
  chr12, ...) and bcftools sort follows a file's own header, so in v61's pilot not one CrossMap arm
  on the calls, as written or normalised, on any of the four updates, was compared record by record:
  "the VCF records are not sorted by position (at (11, 13488))", chr12's first call after the random
  sequence of chr11 that name order puts before it. The comparison now reads a copy of the arm's calls
  ordered by sequence as full recomputation's header lists them (then the sequences only the arm's
  header lists, then any other, by first appearance) and by position, records at one position in the
  order the tool wrote them, header and records as written; the copy is removed after the comparison
  and what it took is recorded beside it (`exactness.order`: records, how many were out of that order,
  the first of them). A file already in that order (BCFtools/liftover's) is compared as it is. The
  arm's own file, its time, its normalised comparison and its scores are as before: the paper's
  figures for CrossMap's calls (alleles reproduced, rtg) were never affected. v60's records hold no
  such comparison either: 5.11.0 to 5.11.11 passed over a comparison that failed.
* **The pilot stops on everything the final verdict names.** Its own rules read each arm's error; a
  comparison or an evaluation that does not finish is kept inside the arm's record, which the verdict
  (5.11.12) reads and the pilot did not. In v61 the eight CrossMap comparisons passed the pilot that
  way, and the campaign ran on for a day although its verdict said NOT PERFECT from its third hour.
  The pilot now adds the verdict's problems over the records so far (each once: an arm's own error is
  not named twice, and the final verdict does not repeat what the pilot took from it), and with
  `pilot_problems_stop` (every configuration since 5.11.12) any of them stops the campaign there.
* **v62 is the paper's campaign** (`go.sh`, `campaign.py init`, `setup.sh`, `fresh_start.sh`:
  `~/gsq/v62.json`, `/data/gsq/v62`, tmux `gsq62`), run once from the start with this release
  (`bench/v4/GO.md` N). v61 stopped: besides the comparison above, an abrupt reset of the machine cut
  its LevioSAM2 arm on grc-v2. Its records stay (`/data/gsq/v61/results`, its archive); every gl1-seq
  arm it ran was exact (10 of 10). E12's scripts are v61check's, which ran perfect: no second E12 check.
* New: `bench/v4/order_check.py WORK ENGINE`, the same comparison on a campaign's own files (GO.md N2:
  v61's pilot), writing nothing beside them.
* Tested: `tests/test_v51118.py` (the order on a CrossMap-style file and with sequences neither header
  lists, a file already in order left alone, a line without a position left for compare-vcf to name;
  with the engine, compare-vcf refusing CrossMap's order and reading the ordered copy, and a lift-over
  arm through `run_update` compared and recorded with its copy removed; the pilot stopping on a
  comparison that did not finish, naming an arm's own error once, and going on when all is perfect).

## 5.11.17

The genome browser reads a genome's edits for what it shows (`genome/ui`). Opening a sequence read
the shown genomes' whole deltas before their rows were drawn: on chr21 about 2,400 objects a
haplotype, some 19,600 for the four genomes the first view shows, where the window needs a few dozen
each. Nothing else changes: the engine is 5.11.0's, the campaign scripts are 5.11.13's and the
deployment tool is 5.11.14's.

* **The window's edits, not the whole delta.** Browse reads each shown haplotype's edits of the
  window, and as much again on each side (rounded out to a power of two, so that nearby windows share
  a read), from the delta pages that hold them: a search by position, as `reader.region_edits` does
  (`Model.hapRegion`). Then, after the view's reads, those of four windows on each side, so that
  moving the window seldom waits. A window of more than about 3,000 of a haplotype's records (some
  3 Mb at chr21's density) says so in its row instead of reading them, and the note under the tracks
  reads the whole deltas, saying how many objects that is. The genomes the first view shows are read
  while the assembly is: their manifests, then their edits of the window it opens on.
* **A region in fewer steps.** The search's first probe goes where the sequence's sequenced bases put
  the region's start (its overview layer: records lie only where there are bases; read for this
  without waiting for its check against the sequence tree, since it only guides where to look), the
  next three where the density of records in the page just read puts it, then interpolation and
  bisection in turn, as before. The region's pages after the first are read together, as many as the
  rest of the region needs at that page's density and a quarter more (5.11.16 read eight at a time):
  a step for their level-1 nodes and one for the pages.
* **Coordinates from a region.** Each edit of a region keeps its shift (the net length the edits
  before it add), and the region the shift before its first edit, taken from the record where the
  search stops (a region without an edit, or past the last one, takes it from the next record or from
  the manifest's lengths): a base's position in a haplotype comes out as from the whole delta.
* **Whole deltas when a view asks.** A gene's consequences (Browse's drawer, the gene's page, the
  proteins of the shown haplotypes) read the edits on its exons; Compare reads the window's edits, or
  the whole deltas when its scope is the whole sequence; the Genes tab finds what the shown genomes
  change when asked (a button, or the filter "Only genes the shown genomes change"), saying how many
  objects that reads; Rebuild, a motif search over a whole haplotype and a liftover from haplotype
  coordinates read the whole delta. A whole delta read once serves every view after it.
* Measured on a test chain of chr21's size whose endpoint takes 400 ms a request and 2 ms an object (a
  46.7 Mb sequence starting with 5 Mb of N, 10,454 leaves; eight genomes with about 41,000 edits a
  haplotype; 5.11.16, now): opening, until the first view has its four genomes' edits, 24.8 s and
  19,260 objects, 6.8 s and 898 (the view itself is drawn after 4.0 s in both); moving the window by
  three widths after five seconds' look, 0.2 s in both (now with 165 objects read ahead meanwhile);
  jumping 10 Mb, 0.2 s and 3.0 s (5.11.16 had read everything on opening); all eight genomes, 23.2 s
  and 18,889 objects, 4.0 s and 391; objects read in all, 38,153 and 1,886.
* `genome/ui/check.py`: the data layer compares a region's edits with the whole delta's (random
  regions, regions that start where an edit ends or end where one starts, one base at an edit, empty
  regions between edits, before the first and after the last): the same edits with the same shifts,
  and the same coordinates both ways. The page opens without reading a whole delta, its window's edits
  are the whole deltas' there, a window too wide says so and reads the whole deltas when asked, and
  the Genes tab waits to be asked.

Run before release: the browser checks (`genome/ui/check.py`: on a pack, on a chain, through the
failing endpoint, a second visit), the 5.11.14 and deployment tests, and the whole suite.

## 5.11.16

The genome browser's reading (`genome/ui`), again: 5.11.15 sent a step's reads side by side, but the
page was still slow on GenesisL1, because its reads ran in steps one after another, each a round trip
to the endpoint (about 25 to the first view). Nothing else changes: the engine is 5.11.0's, the
campaign scripts are 5.11.13's and the deployment tool is 5.11.14's.

* **What does not depend on something else starts at once.** The assembly's records with its layers';
  the overview's records with the sequence tree's nodes; when a sequence opens, its overview, its
  genes, the shown genomes' haplotypes and the window's bases and soft-mask together (the view draws
  as each arrives); a genome's haplotypes side by side; the sequences that insertions name side by
  side. The genomes the view will show (the `genomes=` of the link, or the first four) are read
  while the assembly is: their manifests, then their deltas of the sequence shown first. The
  registry's first 50 entries are asked for with its counts, in one step instead of two; the block
  number and the store's counters, shown only in the Chain tab, are not waited for.
* **Reads gathered.** The objects that all readers ask for in one turn of the page are read together,
  in as few requests as they fit, and an object that is being read is read once, whoever else asks
  for it meanwhile.
* **The view's reads first.** Bulk reads (a genome's whole delta; the other genomes' manifests, read
  once the first view is drawn, when an assembly has at most 16 genomes) go 128 objects to a call,
  wait while a read the view needs is waiting, and leave one request free for it. The page keeps at
  most 6 requests in flight (5.11.15: 8), what a browser opens to one host over HTTP/1.1: more would
  queue in the browser, where the order of reads is no longer the page's.
* **A region of a genome's delta in fewer steps.** The delta tree's nodes are read ahead, a level at a
  time, while a level holds at most 64 (a probe of the search for the region's first record then
  costs one read, its page), and the pages after the first are read ahead together, as many as the
  rest of the region needs at the first page's density of records (8 at most).
* **Objects kept between visits.** The objects the page reads from a chain are kept in the browser
  (IndexedDB) and read back on the next visit, each checked against its id again (a copy that fails
  is read from the chain); objects are named by their content, so a kept copy never goes stale. The
  registry's entries are always read from the chain. The Chain tab says how many objects came from
  the kept copies and has a button to clear them; a browser that gives the page no storage (some
  private windows) reads everything from the chain, as before.
* Measured on a test chain whose endpoint takes 400 ms a request, 30 ms a call and 2 ms an object (a
  3 Mb sequence, eight genomes of 6,000 SNVs each; 5.11.14, 5.11.15, now): opening, to the first view
  with four genomes drawn, 10.4 s, 9.4 s, 4.4 s; opening again in the same browser 10.3 s, 9.4 s,
  1.4 s; all eight genomes 4.5 s, 4.9 s, 3.8 s; the whole sequence 2.9 s, 1.2 s, 1.2 s. At 150 ms a
  request and 4 ms an object: opening 5.9 s, 4.9 s, 3.4 s; again 5.9 s, 4.9 s, 1.0 s. With a node
  holding one call in 40 for 20 s (400 ms a request): opening 29.9 s, 11.5 s, 6.1 s.
* `genome/ui/check.py`: the page through the failing endpoint now holds four calls for 10 s, and a
  new check opens the page twice in one browser (`kept_checks`): the second visit reads every object
  back from the kept copies but one changed by hand, which it reads from the chain, with fewer
  requests, and rebuilds the haplotype with the id recorded on chain.

Run before release: the browser checks (`genome/ui/check.py`: on a pack, on a chain, through the
failing endpoint, a second visit), the 5.11.14 and deployment tests, and the whole suite.

## 5.11.15

The genome browser's reading of a chain (`genome/ui`). Nothing else changes: the engine is 5.11.0's,
the campaign scripts are 5.11.13's and the deployment tool is 5.11.14's.

* **Reads side by side, never as a batch.** The page asked for objects as JSON-RPC batches of eight
  `getMany` calls (384 objects), each reader one request at a time, waiting for each answer before
  sending the next. A balancer sends a batch to one node, which answers its calls in turn, and
  GenesisL1's sends batches only to its heavy tier. The page now sends each call as its own request,
  64 objects to a `getMany` call, up to 8 requests in flight, which a balancer spreads over its
  nodes; it reads the registry's entries in two steps of requests side by side instead of four in
  turn.
* **A node that hangs costs seconds, not minutes.** The page had no time limit: a request that a node
  held (rpc.genesisl1.org held some for 60 s during the chr21 push) held the view until the browser
  gave up. A request not answered in four times the recent median answer time (2 s at least) is now
  sent again beside the first, and the first answer is used; each try ends after 30 s; a request that
  fails for a moment (the network, HTTP 408, 425, 429 or 5xx, an endpoint saying it is busy) is asked
  again after pauses of 0.5, 1, 2, 4 and 8 s, and HTTP 429 halves the requests in flight (2 at
  least). An object that a node behind the chain's head does not have yet is asked for twice more
  before the page says it is missing. These are reads, so asking twice is harmless, and every object
  is still checked against its id.
* The Chain tab gives the answer time (mean and slowest) and how many requests were asked again after
  a failure or sent again when slow.
* Measured on a test chain whose endpoint takes 150 ms a request, 30 ms a call and 4 ms an object (a
  3 Mb sequence, eight genomes of 6,000 SNVs each, each step on a fresh page): opening 5.9 s before,
  4.9 s now; all eight genomes 3.2 s, 2.9 s; the whole sequence 3.9 s, 1.1 s. With a node holding one
  call in 40 for 20 s: opening 25.7 s, 7.4 s; all eight genomes 23.0 s, 4.2 s.
* `genome/ui/check.py` also reads a chain through an endpoint that fails requests (HTTP 502 before
  and after answering them) and holds two for 10 s (`genome/ui/test/chain.html`): the page asks
  again, sends the held requests again, keeps to its limit of requests in flight, and rebuilds a
  haplotype with the id recorded on chain. The test node (`tests/genome_rpc.py`) can delay requests,
  calls and objects and hold chosen calls.

Run before release: the browser checks (`genome/ui/check.py`: on a pack, on a chain, through the
failing endpoint), the 5.11.14 and deployment tests, and the whole suite.

## 5.11.14

The genome deployment tool (`genome/deploy.py`, `genome/pilot_chr21.sh`). Nothing else changes: the
engine is 5.11.0's and the campaign scripts are 5.11.13's, so campaign v61 runs on 5.11.13.

* **Transactions that the endpoint takes.** The chr21 pilot's push stopped at its first transaction:
  GenesisL1's JSON-RPC endpoint (rpc.genesisl1.org) answered HTTP 413 (Request Entity Too Large) to
  its first `putLeaves` call, sent whole (a plan's calls hold up to 900 kB of call data, and a
  transaction travels as hex, twice its size); nothing was sent. A push now sends each call's objects
  in transactions of at most `--max-tx-bytes` of call data (default 384,000 bytes: 0.77 MB as hex,
  under CometBFT's 1 MiB transaction limit). When the endpoint (HTTP 413), the node's mempool (`tx
  too large`, `tx size is too big`), a fee cap (`exceeds the configured cap`) or a gas limit refuses
  one, the transaction is split and the limit becomes three quarters of its call data, for it and
  every later one, until one is taken (each refusal costs a request, no fee); an object refused alone
  stops the push with what to do. The plan is the same (each call's call data is still checked against
  it); a call's objects keep their order, and each transaction is mined before the next is sent, so
  a node's children are always stored before it. `push.log` has a line per transaction (`part`,
  `objects`, `bytes`). The confirmation gives the number of transactions and, from the chain's last
  500 blocks, how long they take at one a block.
* **An endpoint that fails for a moment.** A read is asked again after pauses of 2, 4, 8, 15 and
  30 s (ten tries, about three minutes) when the network fails, the answer times out or is cut
  short, the endpoint answers HTTP 408, 425, 429, 500, 502, 503, 504 or 520-524, or its error says
  so (rate limit, unavailable, mempool is full). A signed transaction whose sending failed is sent
  again as the same bytes: the chain takes it once at most, and a try that is told the transaction
  is known, or that its nonce is used, waits for its receipt instead, so nothing is written twice (a
  duplicate would cost on GenesisL1 at least half its gas limit, Ethermint's minimum gas
  multiplier). A transaction's nonce is never below the run's last plus one (an endpoint behind a
  balancer may lag). When the endpoint has not answered for minutes, the push stops and says so; run
  it again and it goes on where it stopped (a transaction that ten tries could not send also
  suggests smaller transactions, in case an endpoint drops large requests instead of refusing them).
  Reads asked again are said at most every 30 s, the others counted, so that a busy endpoint
  answering HTTP 429 does not fill the screen.
* **A push run again is safe.** It first waits until the account has no pending transaction (one
  that a stopped push left would otherwise be sent again, its objects not yet stored), and two
  pushes of one folder do not run at once (`push.lock`).
* **verify** reads the data contracts' code 8 at a time (`--jobs`), asks again as push does, and
  says every minute how far it is: the pilot's `check` reads 71,219 codes.
* **pilot_chr21.sh**: `MAXTX` passes `--max-tx-bytes`; the rehearsal's local endpoint refuses
  requests of more than 512 KiB with HTTP 413, so the rehearsal splits transactions and lowers the
  limit as a push to an endpoint that refuses large requests does; prepare's cost summary counts
  calls, not transactions.
* Checked on GenesisL1 for the pilot's two contracts, deployed by 5.11.13: their code holds one
  Cancun instruction (MCOPY, in Solidity's memory copy), and GenomeStore's `get` of an absent id,
  which executes it (it fails when that instruction is made invalid), answers on chain. In
  Ethermint's source, `eth_sendRawTransaction` applies no fee cap (`txfee-cap` is checked for
  transactions the node signs or resends); an endpoint that applied one would be met the same way.

Run before release: `tests/test_v51114.py` (each transaction's call data as predicted and within the
limit; refusals told apart from failures; a push through an endpoint answering HTTP 413, a mempool
refusing large transactions and a fee cap, each finished with every object sent once and the chain
read back; an object refused alone; an endpoint failing before and after taking transactions and
reads, with the node answering a transaction sent again as known or by its nonce, and nothing sent
twice; an endpoint down for minutes, and the push run again; retries said at most every 30 s;
waiting for pending transactions; the lock; the confirmation's count; verify in parallel finding a
wrong code; the pilot's rehearsal stage), the deployment, browser (`genome/ui/check.py`, with the
chain) and contract tests, and the whole suite.

## 5.11.13

Campaign scripts (engine 5.8.0, 5.11.0's source) for campaign v61: the whole machine in the record.

* **The machine** (`hw.platform_info`, the check stage, check.json): the board and its BIOS (DMI, as
  Linux shows it without root; the serial numbers, which it does not, are not read), Ubuntu and the
  kernel, the physical cores, the CPU's frequency driver, amd-pstate mode, governor, energy
  preference, boost, SMT and highest clock, swap and swappiness, transparent huge pages, and the
  memory modules: size, type, form factor, slot, speed and configured speed, maker and part number
  (not the serial numbers), from the output of `sudo dmidecode -t memory` saved once as
  `~/gsq/dmidecode-memory.txt` (dmidecode needs root), checked against the machine's memory so that a
  list saved before the memory was changed is not taken for the new one. The release of the scripts
  is recorded too, and every pass names it in campaign.log.
* **A complete record before the campaign starts** (`complete_machine_record`, in every
  configuration init writes): the check stops the campaign, with the command that fixes it, until
  the module list fits the machine, the CPU's temperature sensor is there and its energy counter, when
  it has one, can be read (`sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj`, again after a
  reboot). An earlier configuration takes the same as notes.
* **Every step** records, besides its time, CPU time, memory, mean CPU clock, hottest CPU and disk
  moments and energy: the busiest CPU's clock (under a light load the idle CPUs pull the mean down;
  a thermal limit lowers both), the least memory the kernel had available, and the pages swapped in
  and out during the step (`runner.Sampler`); an arm's record adds them up over its steps.
* **FINAL_REPORT.md** opens with the machine ("What ran, and where": CPU, cores and threads, memory
  and its modules, board and BIOS, system, CPU policy, swap, the disk, the engine build, the
  programs, the passes and the release) and gives "The machine over the run" from every step's
  marker: under full load (steps of ten minutes or more that kept 75% of the threads busy) the
  all-core clock and the CPU's hottest moments; over every step the hottest CPU and disk moments,
  the time at 95 °C or more, the busiest CPU's clock, the largest step's memory, the least free
  memory, what was swapped, and the energy. Over v60's markers: 53 such steps (72 hours) at
  3,916 MHz, 47 of them at 95 °C or more (the 8945HX's limit is 100 °C), the hottest 101 °C; 65% of
  all step time at 95 °C or more; the largest step 27.3 GB of 29 GB; energy not recorded.
* The verdict also reads every key that ends in `_error` (a comparison's `bam_error` and
  `vcf_error`, `index_check_error`, `truth_error`), a gl1-seq BAM whose index differs from samtools',
  and the engine build of every arm.
* GO.md section M for 5.11.13: the module list and the energy counter (M0), the space (v59 and v60
  freed), and every command from the unpacked release.

Run before release: `tests/test_v51113.py` (the module list with and without serial numbers, in GB
and MB, fitting and saved before a change; the platform record; a real step's marker with the new
measurements; an arm's sums; the check stopping until the list fits, and only noting it for an older
configuration; the report's machine, passes and run sections; the verdict's new keys), the final
report over v60's archived records and markers, and the whole suite.

## 5.11.12

Campaign scripts (engine 5.8.0, 5.11.0's source) for campaign v61: the paper's campaign run once,
from the start, with nothing failed, confirmed or run again, and a verdict that says whether it was.

* **Fixed: the lift-over arms on normalised calls could write a file out of order.** bcftools norm
  re-sorts only the records it moves within its window (1 kb). On grc-v2 it moved one lifted record
  61.7 kb back (chr22, to 6,377,258) in NA12878's calls and in HG002's: the arm's VCF was out of order,
  compare-vcf and the index for rtg refused it, and in v60 BCFtools/liftover on normalised input was
  never scored on that update (its comparison with full recomputation was empty and nothing said
  why). Both `*_norm` arms now sort after their last normalisation (`LIFT_NORM_RULE`; the records
  out of order before the sort are counted in the step's marker), every call set found out of order
  is sorted for its index (`evaluate.rtg_input`, `sorted_for_index` in its record: none of v60's
  other call sets needed it), and a comparison that fails is kept in the arm's record.
* **Fixed: a replicate's evaluation failed in its full arm's folder.** E2's replicates of an update
  whose full arm runs once evaluate full recomputation against itself in that arm's rtg folder,
  under step names of their own; 5.11.0 to 5.11.11 ran rtg again into the folder, which rtg refuses,
  and in v60 that evaluation failed for both replicates of the rearrangement. The folder is now read
  as it is when it holds rtg's evaluation of the same inputs, and made again only when they changed
  or a run was interrupted (`evaluate.vcfeval`).
* **The verdict** (`final_report.verdict`): every record of every stage read for what a campaign run
  once and right does not have: a stage that stopped or has no result, an arm that failed or was left
  out for want of a tool (the arms left out by the configuration's design are listed apart), a
  gl1-seq arm not exact at its first run (as `campaign.gl1seq_inexact` decides), a confirmation, a run
  again, full recomputation's BAM made again, an evaluation or comparison that did not finish, an E12
  step that did not run, the smoke cases, the pilot and E7, more than one machine or engine build.
  Over v60's records it names 14 problems: the two E12 arms and their confirmation, E12's second step
  under both rules, the two lift-over call sets above, the two replicate evaluations above, two BAM
  files made again and one arm run again for arms added after the start. v60's FINAL_REPORT.md had
  said "every stage and arm of the configuration finished": its tables held E1 and E3 and its count of
  failures the arms only. FINAL_REPORT.md now opens with the verdict and lists what did not finish
  among what the paper cannot cite; every run ends with the verdict over its stages
  (`final_report.py CONFIG --verdict [--stages ...] [--so-far]`, exit status 0 when perfect); and
  `go.sh --status` shows it so far.
* **v61 is the default campaign** (`campaign.py` CAMPAIGN, `go.sh`, `setup.sh`, `fresh_start.sh`):
  `~/gsq/v61.json`, `/data/gsq/v61`, tmux `gsq61`. The whole campaign (`go.sh`, run.sh with no stage
  list) ends as v60's final pass did: the report, FINAL_REPORT.md, the archive and a folder in
  `~/Downloads`. `go.sh --final` stays for a campaign begun with 5.11.0.
* **`go.sh --check-e12`**: E12 alone on the real data before v61 (about 3½ hours), in a campaign of
  its own (`v61check`: the machine check, the smoke cases, the references, E12, with 150 GB and 30 GB
  of free space asked for instead of 350 and 70); E12 makes the plans of its two updates when no plans
  stage has (`st_e12`). Its second step, the move after the move, did not run in v60.
* **v60's E12 run again** (`campaign.py request-rerun e12`; `GSQ_CAMPAIGN=v60 go.sh --rerun-e12`, for
  v60 only): the request is written into the configuration (a copy kept beside it); the listed run's
  inexact gl1-seq arms run again once (`rerun_reason`), their earlier result kept under `superseded`
  with its reports and logs copied aside (`keep_superseded`, `Runner.keep_logs`); the report says
  why each ran again and what the run again gave.
* GO.md section M: the memory in two channels and the new cooler (BIOS, `dmidecode`, memtester over
  85% of the free memory, the machine-check log), the space, E12 alone, v61, what to send.

Run before release: `tests/test_v51112.py` (stand-in bcftools and rtg: v60's record moved 61.7 kb
back sorted and counted, the index refusing it otherwise; a replicate reading its full arm's
evaluation with rtg run once, and again when the inputs change or a run was interrupted; the verdict
on a perfect campaign and on each kind of problem; E12's plans made once; go.sh's modes; run.sh's
ending; each new test checked to fail on 5.11.11's code), the verdict over v60's archived records
(the 14 problems above), and the whole suite.

## 5.11.11

Campaign scripts (engine 5.8.0, 5.11.0's source) after campaign v60's final pass: what made two of
its gl1-seq runs inexact can no longer pass unnoticed, and E12's chain goes on after a confirmation.

* **Fixed: a sort that met an earlier attempt's temporary files lost records and still succeeded.**
  In v60's first pass both gl1-seq arms of E12's first step (the rearrangement on the 17% subsample)
  failed at the merge (5.11.4: E5 had removed the subsample's BAM), and the runner stopped the
  pipeline's samtools sort after it had written temporary files under the step's fixed prefix
  (`sort_tmp/LABEL.0000.bam`...). In the final pass the same steps ran again: samtools sort 1.21 could
  not create files of those names (4 and 2), wrote `failed to create ...: File exists`, went on to
  merge files of those names and exited 0. The two arms' alignments lacked 128 and 64 of 129,478,152
  records (one record each of 128 and 64 reads); their calls were identical to full recomputation's.
  The campaign counted both arms as not exact, and they stand as failures in the results; full
  recomputation run once more gave its first BAM and calls again, and the two arms, run again from
  nothing, were exact. Now:
  - **every attempt sorts in a new folder** (`Ctx.tmp`): LABEL.attempt-XXXXXXXX under the sort
    scratch, for samtools sort, samtools collate and classify's reads scratch alike. What earlier
    attempts of the same label left (their folders, and the LABEL.NNNN.bam files of versions before
    5.11.11) is removed first; other labels are left alone, so the chunks of one step that sort at
    the same time keep theirs.
  - **a failure reported on standard error fails the step whatever the exit status**
    (`runner.silent_failure`): samtools sort's "failed to create", in pipelines and in pools of jobs.
  - **the gl1-seq arm checks that merge took every record tag passed to the sort**: tag.json's
    `records` equals merge.json's `remapped_records` + `audit_records`, or the step fails without a
    marker (`Runner.pipeline(check=...)`, a check run after the processes and before the marker). In
    v60's archive the two counts agree in 652 of the 654 runs (region re-mapping arms included); the
    other two are the E12 arms above.
* **Fixed: E12's second step did not run after its first step had to be confirmed.** The
  confirmation of an inexact arm (full recomputation once more, then the arm once more) removed the
  arm's first-run outputs when its difference did not come back, and the second run's outputs as
  well, so in v60 the move after the move (rearrange+rearrange2) found nothing to start from and was
  skipped under both rules. The first step of a chain now keeps an arm's second run when that run is
  exact (`confirm_cleanup(keep_again=...)`), and the next step starts from it (`chain_source`; its
  record says `started_from`). A chain never starts from an output that differs from full
  recomputation.
* `stop_campaign.py` no longer says that a resumed step writes the sort scratch's files again: it
  sorts in a new folder and removes them.

Run before release: `tests/test_v51111.py` (a stand-in samtools that writes v60's message and exits
0: the pipeline and the pool fail, without a marker; a clean sort passes; v60's E12 counts fail the
check and its confirmation's pass; every attempt gets a new empty folder and removes only its own
label's leftovers; the confirmation keeps an exact second run for a chain and nothing else, and the
chain starts from it) and the whole suite.

## 5.11.10

Campaign scripts (engine 5.8.0, 5.11.0's source) for the paper's fifth review; the genome deployment
tool and a chr21 pilot for GenesisL1; documents and contract-source checks.

* **Fixed: signing with a key file failed for an address in lower case.** `genome/deploy.py
  --key-file`, `pilot/commitments.py --key-file` and `gl1seq.chain.push(private_key=...)` handed
  eth-account the target address as text, and eth-account takes text only when it is checksummed:
  a store, registry or institution address as receipts and command lines give it (lower case) was
  refused before anything was sent. They now pass the address as bytes. The signed path, which no
  test had taken, is now tested end to end: a test node that accepts raw transactions (signed for
  chain 29, EIP-155; the sender recovered from the signature) for deploy, push and verify, and for the
  commitment registry's deploy and register.
* **`genome/deploy.py --gas-price-gwei P`** (deploy and push): every transaction at exactly P gwei,
  and none while the chain's base fee is above P (the run stops with how to go on; a push resumes
  where it stopped). Without it, the node's `eth_gasPrice`, which on GenesisL1 includes a tip over
  the 50 gwei base fee. The confirmation now gives the cost in L1 at that price (a deployment of the
  two contracts measures 3,408,253 gas, `DEPLOY_GAS`), and the fees paid are counted from the
  receipts: `push.log` records each call's `paid_wei`, a push ends with the gas and L1 it spent, and
  `deploy` prints them with the addresses.
* **`genome/pilot_chr21.sh`**: GRCh38 chr21 (the no-alt analysis set, soft-masked) with its layers,
  GENCODE 50's genes, the reviewed UniProt human proteins and HGNC names, and 12 open-access genomes
  (four parent-child trios of the 1000 Genomes 30x phased panel, their populations and families read
  from IGSR's pedigree file), in stages: `newkey`, `fetch` (downloads, published checksums, SHA-256
  of every input into the metadata), `prepare` (the pack and plan, every haplotype rebuilt offline,
  the cost at 50 gwei), `rehearse` (the whole write on a local revm chain), `deploy`, `push`, `check`.
* **The alphabet rule checks literal sequence only** (`evaluate.literal_allele`). REF and the ALT
  alleles that are sequence must hold only A, C, G, T or N; '.', '*', symbolic alleles (`<DEL>`,
  `<*>`, `C<ctg1>`), breakends and single breakends (`C.`, `.C`) are valid VCF and pass. 5.11.6
  already passed all of these but the single breakends, which bcftools call never writes, so no
  record of campaign v60 changes side; the policy tag of the copies made for rtg stays 5.11.6.
* **The shared exclusion comes from the source and the baseline alone**
  (`campaign.common_exclusion`). The intervals of records outside the VCF alphabet that are left
  out of every method's evaluable subset now come from the original analysis' calls and full
  recomputation's (`COMMON_EXCLUSION_SETS`); 5.11.6 took those of every call set of the update. A
  method's own such records are set aside from its call set and listed against it ("in the shared
  exclusion: no, against the method"), as its rejected records and those whose REF is not the
  reference's already were, so a benchmark variant there counts against that method alone. Where no
  method wrote such a record of its own, the two policies give the same scores.
* **GenesisL1's block gas limit is 1 billion** (README, SPEC §12, THEORY, `contracts/README.md`),
  as the chain reports at heights 13,500,000 (August 2026) and 14,039,426 (16 November 2026); the
  documents said 2-3 billion. Nothing else changes: every planned call stays under 900M gas and
  every dispute move under 6M. The adversarial APPLY leaf that a whole-leaf check would take about
  1.6 billion gas for (already to be claimed, not attested) is now said to exceed a GenesisL1 block.
* **The Vyper sources keep clear of Vyper's October 2026 advisories** (`tests/test_contract_sources.py`).
  Six advisories published on 21-22 October 2026 cover Vyper 0.4.x up to 0.5.0b1, the `evm` extra's
  0.4.3 among them. Each needs a pattern in the source: a module import whose constants or default
  arguments a local name shadows (CVE-2026-114663), `msg.value | K` or `len(msg.data) | K` in a
  ternary (CVE-2026-114117), a ternary that selects a nested array (CVE-2026-114115),
  `create_from_blueprint` (CVE-2026-114118), multi-byte characters, a byte-order mark or odd line
  breaks (CVE-2026-114114, CVE-2026-114116). None is in `contracts/*.vy` but two `§` in GsqSplice's
  docstrings; compiled with and without them, the runtime bytecode is the same (only the source hash
  in the deploy code's metadata differs), and they are now ASCII. The test checks the text and, with
  vyper at hand, the annotated AST (every ternary yields an integer or a bool, no imports,
  `msg.value` and `len(msg.data)` never or-ed), so a change that brings one of these in fails.
* **The Solidity builds are clear of solc's Yul optimizer bug of October 2026** (the "Yul Optimizer
  Knowledge Base Stale Bookkeeping Bug", announced 22 October: stale knowledge in LoadResolver and
  EqualStoreEliminator, solc 0.8.19-0.8.37, fixed in 0.8.38). With
  the build's settings, GenomeStore, GenomeRegistry and GsqCommitments compile to the same runtime
  code with and without those two steps, so they change nothing there and the shipped bytecode
  stands as it is; `test_contract_sources.SolidityBuilds` repeats this when solc 0.8.28 is at hand.
  solc's other alerts of 2025-2026 that reach 0.8.28 need the via-IR pipeline, transient storage,
  custom errors in `require`, `delete` on a memory byte array, a custom storage layout or a
  fixed-length storage array; the builds use the legacy pipeline and none of these.

Tests: `tests/test_v51110.py` (6); `tests/test_contract_sources.py` (9: the Vyper sources, the
Solidity builds, `SignedPush`); `tests/test_genome_deploy.GasPrice` (2) and `.SignedLocally` (2);
`tests/test_pilot_commitments.TestClientSignedLocally` (1). The three signed tests fail on 5.11.9's
code. The test node (`tests/genome_rpc.py`) can now serve a base fee and balances, records each
transaction's price, and takes signed transactions. The contract suites (`test_pilot_commitments`,
`test_genome_evm`, `test_genome_deploy`, `test_evm_*`, `test_sha512_evm`, `test_chain`) pass with
solc 0.8.28, and both `compile.py --check` find the shipped builds identical to a fresh compile.

## 5.11.9

Campaign scripts only (engine 5.8.0, 5.11.0's source). From a review of the AirLift arm and the
final pass before either has run on the campaign machine.

* **FastRemap's records take the new reference's header by name** (`airlift_chunk.py emit`).
  FastRemap writes the old BAM's header, and 5.11.7 gave its records the new reference's header
  with `samtools reheader`, which keeps each record's sequence number: right only while the old and
  new references list their sequences in the same order (the chunk refused to go on otherwise).
  The records now go as SAM text after the arm's header, so that samtools reads each record's
  sequence by its name, whatever the two orders. The stand-in's two AirLift runs gave the same
  records as before.
* **The final pass's settings reach its tmux session** (`go.sh --final`): a tmux server that is
  already running (another session, such as the stage watch) gives a new session its own
  environment, so `GSQ_FINAL_STAGES` and `GSQ_DOWNLOADS` are now passed on the session's command line.
* GO.md's estimate of the final pass: about twelve hours (AirLift's three runs about two, the
  rearrangement's full recomputation once more nearly two).

Run before release: the whole suite (602 tests, 2 skipped; 1 new in `tests/test_v5117.py`), and both
of the stand-in's AirLift runs again (GIAB-style correction and rearrangement, each after full
recomputation's BAM had been removed and was made again, equal to the first run's): read groups and
sequence lists equal to full recomputation's, the same pairs and calls as before.

## 5.11.8

Campaign scripts only (engine 5.8.0, 5.11.0's source). AirLift's exact chain is grouped into chains
as a chaining tool groups aligned blocks (`airlift.colinear_groups`): the heaviest set of pieces that
follow each other in both coordinates first, then the heaviest of the rest. 5.11.7 took the pieces in
output order, as the other lift-over tools' chain does, and for v60's rearrangement (200 kb of chr1
moved from 50.0 Mb to 79.8 Mb, 20 kb deleted, 5 kb inserted) the rest of chr1 then hung on the moved
piece's chain: the 29.8 Mb of unchanged old bases between them became one gap of that chain, which
AirLift's `2_get_updated_regions_bed.py` reads as changed. The rearrangement's regions for AirLift are
now 221,248 bases in four regions (the moved piece's old place, the deletion, and the two places where
bases were inserted, each widened by the read length and the errors allowed), not 30.0 Mb; AirLift's
own chain builder (BLAT, then axtChain) would group them so. The GIAB correction, whose pieces all
follow each other, has the same chain as before (ten regions, 975,521 bases). AirLift's index is kept
under the chain's version (`updates/NAME/airlift/c2/`), so that an index made from the earlier
chain is never read again. No 5.11.7 AirLift run had been made on the campaign machine.

Run before release: the whole suite (601 tests, 2 skipped; 3 new in `tests/test_v5117.py`), and the
stand-in's rearrangement run again with AirLift alone (four regions, 42,351 bases where the stand-in's
moved piece had made 5.8 Mb; full recomputation's BAM made again, equal to the first run's).

## 5.11.7

Campaign scripts only (engine 5.8.0, 5.11.0's source). From the paper's third review, which found
the omission of AirLift justified too strongly; and one command after the campaign that does
everything that is left (`bash bench/v4/go.sh --final`, GO.md L4).

* **AirLift as an arm** (`airlift`, after LevioSAM2; `bench/v4/airlift.py`, `arms.arm_airlift`,
  `airlift_chunk.py`). AirLift's published pipeline (github.com/CMU-SAFARI/AirLift, commit 038a558,
  `src/run_pipeline.sh`, which lifts reads with FastRemap), with its programs at the versions its
  own environment pins (bwa 0.7.18, fastremap-bio 1.0.0, seqtk 1.4: setup.sh makes `~/gsq/v4airlift`
  with micromamba). Its region scripts are written again with their arithmetic and quirks kept, each
  function naming its script: the gaps of the chain widened by the read length plus the errors
  allowed (`2_get_updated_regions_bed.py`), their sequence on the old reference placed by
  `bwa aln -n 0.08` and `samse` (`align_gaps.sh`), the similar regions (`extract_regions.sh`), the
  retired regions (`get_retired_regions.py`), and the reads they choose (`extract_reads.sh`: inside
  a similar region with MAPQ at most 10 or a CIGAR other than `<read length>M`;
  `extract_reads_noprune.sh`: inside a retired region). Then FastRemap through the chain, the pairs
  to map again taken from the FASTQ files with `seqtk subseq`, mapped, and merged. The chain is the
  exact one AirLift asks for (its own chain builder aligns at 100% identity; its 2021
  `1_build_exact_chain_file.py` cuts UCSC's chains to one): made from the update's certified plan,
  every unchanged base in a block, every changed base in a gap (`airlift.exact_chain`). What the
  campaign changes, each written in `airlift.py` and the report: 4% of the read length as the errors
  allowed (`align_gaps.sh` calls its 8% twice the default; the README's example passes no value, and
  `2_get_updated_regions_bed.py` then exits without writing its regions); FastRemap with the
  library's insert size, as CrossMap gets in the campaign (its default, 200 +- 30, would leave most
  pairs improper, and bcftools mpileup skips improper pairs); FastRemap in chunks of the old
  reference, as many at a time as there are threads (AirLift runs one process); a pair chosen by
  either mate mapped again whole, with the campaign's minimap2 command (AirLift maps a lone mate as
  a single read, with BWA-MEM, the aligner of its old alignments); the records mapped again in place
  of the lifted ones, under their own names (AirLift renames them and keeps both, for Picard
  MarkDuplicates). The update's preparation is shared by its samples and kept apart from each run's
  time, as LevioSAM2's chain index; bwa's index of the old reference is made once. It runs on E1's
  `grc-v2` and `rearrange` and on HG002's `grc-v2` (`airlift_updates`: an exact chain splits at every
  changed base, and the updates of scattered substitutions are outside AirLift's design), with its
  evaluations as every arm that writes alignments; the report adds the section "AirLift".
* **Full recomputation's BAM made again** for an arm added after it was removed (`restore_full`,
  `restore_full_bam`, default on): the same `minimap2 | samtools sort` as the full arm's, outside
  every arm's time, into `full_restored/`; its digest is compared with the first run's, and the
  report says whether the records are the first run's. `rearrange`'s arms all finished in v60, so
  its BAM was removed; AirLift is compared with the BAM made again. An arm whose comparison BAM is
  not there at all is compared by digest, and its pair comparison is recorded as not made, instead
  of failing the arm.
* **One command after the campaign** (`go.sh --final`; `run.sh --final`). It refuses to start
  while the campaign runs; sets up what is missing (AirLift's environment, the annotation; no read
  set is downloaded); runs the pilot, so that every arm added since the campaign started runs on its
  1% subsample first, then E1, E12 and E3, where arms failed or were added (`GSQ_FINAL_STAGES`
  changes the list); writes the report, the final report for the paper (`final_report.py`:
  FINAL_REPORT.md, what ran and on what, every arm that failed or was left out with its reason,
  every arm of E1 and E3 against full recomputation and the truth, AirLift, what the pass corrected,
  and what the paper cannot cite) and the results archive; and copies the archive, both reports and
  the figures to `~/Downloads/gl1seq-v60-final-DATE/` (`GSQ_DOWNLOADS`).

Run before release: the whole suite (598 tests, 2 skipped, on Python 3.13; 504 on Python 3.10 without
the EVM packages; 18 new in `tests/test_v5117.py`, and 5.11.5's test of the later arms now expects
AirLift after LevioSAM2). A stand-in campaign on chr21, resumed on the finished work of 5.11.6's
stand-in, with AirLift's three programs replaced by stand-ins (`bench/v4/standin_airlift.py`: bwa,
FastRemap and seqtk cannot be built or run in the test environment, so nothing the stand-ins produce
measures AirLift; the campaign machine runs the real ones). On `grc-v2`, whose full recomputation's
BAM had been removed, full recomputation was mapped again (its digest the first run's) and AirLift
compared with it pair by pair and call by call; the rearrangement ran whole, AirLift on an exact chain
of three chains. Every step of the arm ran in both (the chain, the regions, their placement, the
selection, FastRemap in chunks, the pairs taken from the FASTQ files and mapped again, the filter, the
merge, the calls, every evaluation), and the final report listed every arm, AirLift's section and the
corrections. The stand-in found two faults, fixed before release: `samtools merge` without `-c` gave
the lifted records' read group a second ID (AirLift's merge now joins the read groups and programs
both sides name, `-c -p`; v60's LevioSAM2 and CrossMap arms merge without `-c` too, and their BAMs'
read-group lines differ from full recomputation's, `rg_equal` false in their records, which changes
no call: every read group names the sample); and a BAM made again, then removed once its
update's arms had finished, was not made again for an arm added later (its step counted the removed
files as done).

## 5.11.6

Campaign scripts only (engine 5.8.0, 5.11.0's source). From the paper's third review; everything
runs in the pass that completes campaign v60 (`--stages "e1 e12 e3 report"`, GO.md L4).

* **One policy for call records outside the VCF alphabet** (`evaluate.outside_alphabet`,
  `alphabet_filter`, `ALPHABET_RULE`). HG002's calls hold a record whose REF carries one of the
  IUPAC ambiguity codes of GRCh38 (`chr3:16902879`, REF `TGTGBG`): bcftools call copies the
  reference's letters into REF, although the VCF specification (4.2 and 4.3, section 1.6.1) allows
  only A, C, G, T and N there. BCFtools/liftover stopped at that record without output (v60, the
  first pass), and `bcftools norm -c x` leaves such a record out without naming it. Now a record
  whose REF or ALT holds another character (symbolic, breakend, `*` and `.` alleles pass) is:
  - set aside before any lift-over tool reads the calls (`arms.alphabet_input`: every lift-over arm
    reads the original calls less these records; the arm's record says how many, with examples);
  - set aside before any call set is scored (`rtg_input`, before the existing genotype check and
    normalisation), counted and listed with its position (`outside_alphabet` in each call set's
    `rtg_input`), the same for every method; a copy for rtg made under another policy is made again
    (`RTG_POLICY`);
  - set aside from both files before lifted calls are compared with full recomputation's as
    normalised variants (`norm_compare`), so that norm's REF check leaves out only records whose REF
    is not the reference's;
  - left out of every method's evaluable subset: the intervals such records cover in any call set
    of the update join the exclusion of the records rtg cannot assess (`unassessable(extra_spans)`).
  Equality of complete records (exactness) still compares the files as written, these records
  included. A lift-over arm that finished before this rule is checked against its input: if the
  sample's original calls held no such record, the result stands (`input_policy`, checked after the
  run); if they held some (HG002), the arm runs again without them and the earlier result is kept
  beside it (`superseded`). HG002's BCFtools/liftover arm, which failed, runs on the filtered input.
* **What the evaluable subset leaves out** (`accuracy_detail`): per truth set and stratum, the bases
  the exclusion takes out and the benchmark's variants there (full recomputation's TP and FN, every
  variant evaluated) and full recomputation's calls; per partner interval, and so per gene, the
  benchmark variants and evaluated bases left out (`per_interval_counts(exclude)`). The report shows
  both in "What the accuracy scores rest on", and lists every record set aside in "Records outside
  the VCF alphabet".

Run before release: the whole suite (580 tests, 2 skipped; 11 new in `tests/test_v5116.py`). Two
stand-in campaigns: 5.11.6 resumed on the finished work of 5.11.5's stand-in (lift-over arms that
finished before the rule were checked against their input, which held no record outside the
alphabet, and kept; every call set scored again under the new policy); and a fresh stand-in whose
reference had two bases set to `B`, so that bcftools call wrote two REF alleles outside the alphabet
(`AB`, `GAABAAA`), as in HG002. There all four lift-over arms ran on the original calls less those two
records, full recomputation's, gl1-seq's, the region arms' and the original call sets each set the
same two aside before scoring, the evaluable subset left out their 49 bases and the two benchmark
variants there, gl1-seq stayed exact on the files as written, and the report listed every record.

## 5.11.5

Campaign scripts only (engine 5.8.0, 5.11.0's source). From the paper's second review; everything
here runs in the pass that completes campaign v60 (`--stages "e1 e12 e3 report"`, GO.md L4), which
runs only what has not run.

* **The lift-over tools also get normalised input** (`bench/v4/arms.py`: arms `crossmap_vcf_norm`,
  `bcftools_liftover_norm`). Each runs, in this order: `bcftools norm -f OLD -c x -m -any` on the old
  calls, the lift-over, a sort, and `bcftools norm -f NEW -c w -m -any` on the lifted calls; the
  records in and out of each normalisation are kept. The review pointed out that normalising after
  the lift-over cannot repair what the tool did with an extended allele, and it is so: CrossMap
  0.7.3 (`cmmodule/mapvcf.py`, as 0.7.4) rebuilds REF from the record's first base alone and ALT as
  that base and ALT[1:]. On four test records it rejected a deletion in its shortest form (CA to C:
  REF equal to ALT), wrote one A deleted from a run of six (CAAAAAA to CAAAAA, as bcftools writes
  it) as five inserted (C to CAAAAA), and lengthened an insertion written with its repeat (CAAAAAA to
  CAAAAAAA became C to CAAAAAAA); an insertion in its shortest form came through. The raw-input
  arms stay, to show what each tool does with the calls as bcftools writes them.
* **Wide region re-mapping with gl1-seq's call plan** (arm `region_remap_wide_evidence`): the regions
  of `region_remap_wide` (the changed intervals and their partner loci, 5 kb on each side) re-mapped,
  and the calls planned as gl1-seq plans its own: every tile within 1 kb of a record that changed as
  the caller reads it or of a changed base, and every tile whose indel reach meets a change
  (`call/bcftools-mpileup/6`), without audits. The arm then differs from gl1-seq only in which pairs
  it re-maps.
* **A configuration written by an earlier release gets the three arms** (`campaign.add_later_arms`):
  each is listed after the arm it varies, wherever that arm is (`competitor_arms`, `cohort_arms`), so
  that v60's own configuration runs them on E1 and on HG002 without being edited. `"later_arms": false`
  keeps a configuration's lists as they are.
* **What the accuracy scores rest on** (`campaign.accuracy_detail`, `evaluate.unassessable`,
  `vcfeval_counts`, `per_interval_counts`, `genes_in`; read from the files rtg vcfeval already wrote,
  no evaluation runs again):
  - the records rtg vcfeval does not match when full recomputation's calls are compared with
    themselves (why that F1 is below 1), by kind and by whether they overlap another record of the
    call set, and the intervals they cover (REF spans widened by `evaluable_pad`, default 10),
    written as `strata/unassessable.bed`;
  - every method's TP, FP, FN, precision, recall and F1 against each truth set and stratum without
    those intervals: the evaluable subset, the same for every method;
  - the partner loci interval by interval: each listed partner interval less the changed bases,
    the protein-coding genes in it (GENCODE 46, now fetched by `setup.sh` as source `annotation`, about
    50 MB; without it the intervals are named by position), the benchmark's variants there, and per
    method TP, FN and FP; the intervals actually evaluated are listed.
* **Audits bounded by class** (`report60.audit_classes`). The two classes of audited pairs are sampled
  at different rates (1 in 10,000 of the pairs reused with no listed minimizer, 1 in 1,000 of those
  reused although a listed minimizer occurs in them), and one binomial bound over their pooled count
  assumes one failure rate for both. The report now gives, for every gl1-seq run, each class's
  population, audited and differing pairs and one-sided 95% bound, and a bound on all of the run's
  reused pairs from the sampling design (each class's bound at 97.5%, weighted by its size). Pooled
  counts per class are given with the assumption they need; E8 no longer draws a bound from the total.

Run before release: the whole suite (569 tests, 2 skipped; 16 new in `tests/test_v5115.py`); a
stand-in campaign whose configuration lists 5.11.0's competitors, with a truth set, through E1 and
the report (12 min 51 s). In it the three arms were added after their bases and ran; both
normalisations of each lift-over arm counted their records (40,714 old calls in, 40,964 after
splitting; CrossMap kept 37,884 of them, BCFtools/liftover 40,959); the wide arm with gl1-seq's call
plan called 45 tiles, checking indel reach, as the wide arm did for its regions; and the report
gave both new sections. The stand-in's bcftools (pysam's) writes no closing "Lines" summary, so the
records kept there come from counting alone; the parser reads bcftools 1.21's line as its
`vcfnorm.c` writes it ("Lines   total/split/joined/realigned/removed/skipped").

## 5.11.4

Campaign scripts only (engine 5.8.0, 5.11.0's source). From v60's E12 on the campaign machine.

* **E12 maps its subsample again when E5 has removed the BAM** (`bench/v4/campaign.py` `st_e12`).
  E12 and E5 analyse the same keyed 17% subsample of NA12878 (`moves_fraction` is one of
  `coverage_fractions`). E5 removes the subsample's original BAM when its runs are done; E12 then
  found the original analysis done, without its BAM, and both gl1-seq arms of its first step failed
  at the merge (`cannot open .../NA12878.f0.17.old.bam`), so its second step was not run. The
  stand-in had not shown it: its two fractions differ. E12 now maps the subsample again when an arm
  of its first step has still to run (minimap2 and samtools sort give the same records; the
  original calls are kept). The pass that completes v60 runs E12 too:
  `--stages "e1 e12 e3 report"` (GO.md L4); only its missing arms run.
* **E12 run again after it has finished keeps its second step.** The first step's outputs are
  removed once both steps are done; a later run of the stage marked the second step as skipped
  instead of taking its records. It now takes them.

Run before release: v60's state reproduced on the stand-in (the subsample's BAM removed, the first
step's gl1-seq arms failed, the second step never run): 5.11.3 fails as v60 did; 5.11.4 maps the
subsample again and runs the missing arms, every gl1-seq arm exact, in 8.7 minutes, and running the
stage once more runs nothing.

## 5.11.3

Campaign scripts only, as 5.11.1 and 5.11.2 (engine 5.8.0, 5.11.0's source). From campaign v60's
first day of E1 results on the campaign machine.

* **Lifted calls compared as variants count only records that state a variant**
  (`bench/v4/evaluate.py` `_norm_records`). For `major-snv` and `major`, BCFtools/liftover's file
  held 4.98 and 5.00 million alleles against full recomputation's 4.10 and 3.92 million, and the
  report counted 1.13 and 1.39 million as "only in the arm". The lift-over tool carries every old
  record over; where the new reference has the sample's allele, it swaps REF and ALT and writes the
  genotype 0/0, a record that states no variant (rtg vcfeval skips such records, so the F1 scores
  were not affected). Such records are now left out of both files' counts and counted on their own
  ("0/0 records"). The completing pass (`bash bench/v4/go.sh --stages "e1 e3 report"`, GO.md L4)
  compares the finished lift-over arms again, in seconds each, without running them, and keeps the
  earlier comparison beside the new one (`normalized_before_5113`).

Run before release: the new test and the campaign's tests; the completing pass on the complete
stand-in campaign that 5.11.0 had made (28 s; every lift-over arm compared again, nothing else run).

## 5.11.2

Campaign scripts only, as 5.11.1: the engine is 5.8.0 with the source 5.11.0 shipped, so that a
campaign started with 5.11.0 is completed on one engine build (bench/v4/GO.md L4). Both items come
from campaign v60's first whole-genome results on the campaign machine.

* **Every call set is normalised before it is scored** (`bench/v4/evaluate.py` `rtg_input`). v60's
  first accuracy table gave the calls that BCFtools/liftover had lifted an F1 of 0.9902 against the
  truth, and full recomputation's 0.9886. The lifted calls are the old calls: compared as normalised
  variants they held 99.959% of full recomputation's alleles with the same genotype, and the analysis
  they were lifted from scored 0.9886 itself. The difference is the form of the file. bcftools call
  writes an indel with the whole repeat it lies in as REF (`CAAAAAAA` to `CAAAAAA`), rtg vcfeval
  takes two records whose REF alleles overlap for variants that cannot both lie on one haplotype, and
  BCFtools/liftover writes the trimmed form (`CA` to `C`). On the stand-in's call set the
  normalisation rewrites 5,368 of 6,037 indel records.
  - Before rtg reads it, every arm's VCF, full recomputation's and the original analysis' go through
    `bcftools norm -f REFERENCE -c x`, each against its own reference: indels left-aligned, alleles
    trimmed, multi-allelic records left whole, a record whose REF is not the reference's left out
    and counted. Exactness is not touched: it compares the files as written, record for record.
  - A record made by an earlier pass keeps what that pass scored (`calls_accuracy_as_written`), and
    the report shows both in "The same call sets, scored as written and after normalisation".
    Until the pass is run, the accuracy section says in bold that its rows are as written and not
    comparable between tools that write different forms.
  - `score_as_written` (off) scores the files as the tools wrote them.
  - For v60: `bash bench/v4/go.sh --stages "e1 e3 report"` after the campaign (GO.md L4) normalises
    and scores every call set of E1 and E3 again; no arm that finished is run again.
* **What the stage after the aligner waits for** (`bench/v4/stagewatch.py`, used by `runner.py`).
  5.11.0 said that v59's 72-179 MB/s in the stage that writes the BAM were the write rate of a disk
  that had not been trimmed, and trimmed the disk before every arm. v60 does not bear that out.
  Before its first 44 arms the trimmed disk wrote its 2-GiB test file at 313-6,253 MB/s (median
  5,695), and the stage took 252 and 282 s in the two whole-genome recomputations: for the one whose
  work is the same as a run of v59, 282 s against 197 s on v59's first day and 253-293 s later in
  it. So the stage runs far below the rate at which the disk takes data, trimming does not restore
  its shortest times, and the cause 5.11.0 named is withdrawn (GO.md L2 and the report's wording are
  corrected; trimming stays, because it gives every arm the same measured start).
  - Every pipeline step with an aligner and something after it now records what the kernel says the
    stage waited for, from the aligner's exit to the end of the step's pipeline: per block device
    the megabytes per second read and written, the mean time and size of a request and the requests
    in flight; the threads the
    machine kept busy and those waiting for a disk; the share of the stage in which some task, and
    every task with work, was stalled on I/O and on memory (pressure stall information); the
    threads of the step that used the most CPU; the kernel threads above 5% of a core (the one that
    writes dirty pages to a disk among them). The readings are a few small files of /proc and /sys
    at the aligner's exit, every two seconds for the threads, and at the end; an error in them
    leaves the measurement out and never fails a step.
  - The report has it per arm ("What the stage after the aligner waited for"), and the pilot kit's
    report has the same table, where a site's own storage is the unknown.
  - A campaign that was started with 5.11.0 is watched from outside by the same file run on its own
    (`python3 -I bench/v4/stagewatch.py /data/gsq/v60`, GO.md L5): it follows the campaign's process
    tree, writes one line per stage to `results/stage_watch.jsonl`, and the report takes those
    stages up for the steps that did not record their own.
* **The report**: the planner's table names the campaign's rule instead of printing `None`, and
  says yes or NO where it printed True or False.

What was run before release, and what could not be. The whole test suite passes: 553 tests on
Python 3.13 with the EVM packages, 459 with 17 skipped on Python 3.10 without them; 22 are new
(`tests/test_v5112.py`). The pass that completes a campaign was run on the complete stand-in
campaign that 5.11.0 had made, every arm and both truth sets: `e1 e3 report` took 89 s, normalised
29 call sets and scored them again in 129 evaluations, ran no arm, kept the earlier scores beside
the new, and a second pass ran nothing (1.5 s). The same pass was run with a configuration that
names 5.11.0's folder and engine binary, as v60's does. A small campaign was run from scratch with
the watch beside it: the four stages its steps recorded themselves were the four the watch wrote
from outside, with the same rates and the lengths within the watch's interval. The release as
unpacked was compared with 5.11.1 file by file (fourteen files changed, two new), its engine source
is 5.11.0's byte for byte, its tests pass, and its pilot kit ran from scratch on two samples: 2 of 2
identical, 2 of 2 decodes checked, the new table in its report.

Not run here: rtg vcfeval and BCFtools/liftover. The stand-in's rtg compares records as text, and
the plugin is not built on the machine these checks ran on, so the size of the change in real
scores is not known yet. v60's pass will show it, and it carries its own check: after
normalisation the lifted calls and the analysis they were lifted from must score alike. Nor has
the watch read a whole-genome stage on the campaign's machine yet; what it shows there is the
answer to what that stage waits for, which this release does not claim to know.


Campaign scripts only. The engine is 5.8.0 with the source 5.11.0 shipped: a campaign that was
started with 5.11.0 and is completed with 5.11.1 stays on one engine build (bench/v4/GO.md L4).
Both items were found by campaign v60 on the campaign machine, in its first hours on real files.

* **The wide region re-mapping arm reads a published partner list** (`bench/v4/arms.py`
  `bed_for_engine`). FixItFelix's own `duplicated.bed` separates its columns with spaces. The
  engine's BED reader takes tabs, and `region_remap_wide`, which hands it that list, stopped at its
  first step: `bad BED line chr11 1944210 2040431`. The pilot stage reported it on 1% of NA12878,
  as it is there to do, and the campaign went on; no gl1-seq arm and no other competitor reads the
  list through the engine (the accuracy strata read it in Python, which took it). The stand-in had
  not shown it because its own list was written with tabs.
  - The arm now writes the list in the engine's form before its first step: columns separated by
    any blanks, header and comment lines left out, intervals clipped to the reference, sorted and
    merged; what it read is recorded with the arm (`partners`).
  - The engine's reader is left as strict as it was, so that the fix changes no engine build.
  - The stand-in's list is now written as the real one is, with spaces.
  - Reproduced first: the stand-in with 5.11.0 and a space-separated list fails with the same
    error, keeps full recomputation's BAM for the arm, and goes on. The same work folder run again
    with 5.11.1's scripts and 5.11.0's engine binary runs only that arm and its evaluations (19 s
    for the stage; the update had taken 6 minutes), removes the BAM that was kept for it, and
    reports one engine build. There the wide arm leaves 0.06% of full recomputation's calls
    different where the narrow one leaves 0.88%.
* **Finished evaluations are not repeated when a campaign is resumed** (`bench/v4/evaluate.py`
  `bed_write`). An evaluation runs again when one of its inputs is a newer file. The stratum lists
  (changed alignments, partner loci) were written anew at every pass over an update, with the same
  intervals and a new time, so every arm's evaluation in every stratum ran again at each resume:
  about two minutes each with rtg on a whole genome, some dozens of them. A list whose intervals
  have not changed now keeps its file and its time. Results were never affected.

## 5.11.0

What an outside review of the paper found, fixed; the paper's campaign rebuilt on published
reference releases (v60); archives that keep only CRAM; and a kit for institutions to pilot gl1-seq
on their own genomes, with salted commitments on chain. Engine 5.8.0.

**Corrections after the review.** Each was checked against the 5.10.0 release before anything was
changed (the review's two probes are now tests, `engine/tests/targeted.py`).

* **v59's headline update was built wrongly.** `fixitfelix` masked all 24 intervals of FixItFelix's
  `duplicated.bed`: both members of each of twelve pairs, the false copies and the true loci they
  duplicate (among them chr21:43,043,889-43,173,753, the valid copy of *U2AF1*, *CBS* and *CRYAA*).
  No published reference does that. The speed and exactness measured on it stand as measurements of
  that constructed update; it is not GIAB's or the GRC's correction, and v60 replaces it.
* **Call reuse could be wrong in long imperfect repeats** (found by the review; not seen in any
  run). bcftools' indel caller scans the reference from an indel along its repeat with no bound,
  twice (`est_indelreg` for the REF allele, `bcf_cgp_l_run` for the indel's quality), so a tile's
  calls can depend on bases outside its 1-kb pad. New declared semantics `call/bcftools-mpileup/6`
  (DESIGN §3.2): `gl1seq reach` records, per tile, the reference interval those scans can read, and
  `call-plan --old-reach` reuses a tile only when that whole interval was copied in one piece with
  the tile's shift. The reach file is kept beside the BAM and maintained through an update from the
  tiles called. On the fixture (a one-unit deletion in a 12-kb imperfect tract, 5-kb tiles, the
  reference changed 4.9 kb past the deletion's tile): with the check, exact; without it, the VCF's
  first record differs (a 12-kb REF allele that spans the changed base).
* **The read files were checked by name only.** The original analysis now records its reads
  (`gl1seq reads-digest`, format `gl1seq-reads-digest/2`: the digest over names, bases and qualities,
  and each file's digest, method and size), and `classify --expect-reads` refuses other files.
* **Chains under the tie-free rule read stale tie bits.** A pair an earlier step re-mapped has no
  tie report; classify now treats it so under every rule, and the campaign hands each step the
  union of the pairs all earlier steps re-mapped (DESIGN §2.6).
* **DESIGN §2.2's filter argument was misstated**: a read whose only matching seed is above the
  occurrence limits keeps that seed (`mm_seed_select` returns early). The conclusion holds, because
  the number of matching seeds is the same in both runs for a pair that is reused; the text now says
  that, and the review's fixture is a test.
* **A unit test that could hang** (`util::byte_queue_tests::order_budget_and_end`): one sender's
  chunk was sent after the other sender had started and before the receiver read, so on a machine
  whose cores were all busy both senders could wait for room for ever. Seen once here; the queue
  itself was right, and classify starts its receivers first.
* **Named plainly**: the reuse contracts for minimap2 and bcftools are derived from their source
  and tested, not proven; `rearrange`, `major-snv` and `major` are constructed updates, not
  published releases; an update must keep the set and order of the reference's sequences (no added
  decoys yet); the planner's estimate came from the first pairs of the input only.

**Campaign v60** (`bench/v4/GO.md` L; `bash bench/v4/go.sh`). It runs from nothing and uses again
every download, read set and tool build that is already on the machine.

* **Documented updates** (`bench/home/make_updates.py`): an update is the difference between the old
  reference and a published file, found base by base, with names, order and lengths required to be
  the same, and checked against the publisher's own list of intervals (every changed base listed,
  every listed base N). `grc-v2`: the GRCh38 analysis set to GIAB's masked copy, second release (12
  intervals: false duplications and contamination), the headline. `grc-v1`, the first release, and
  `grc-v1+grc-v2` (E6: documented history). `chm13-maskedY`: T2T-CHM13v2.0 to its maskedY analysis
  set (E11, another assembly). `rearrange2` after `rearrange` (E12, a move after a move). Each
  update's record holds the files' URLs and SHA-256 and the counts of the difference.
* **Accuracy.** The cohort is four unrelated genomes: HG002 and HG005 from their published FASTQ
  files (`bench/home/fetch.py reads:HG002`, written again as BGZF), HG00096 and NA19240 from CRAM.
  Truth sets: GIAB v4.2.1 for NA12878, HG002 and HG005, and the medically relevant genes benchmark
  for HG002. Scores are given over each benchmark and in two strata (where alignments changed; the
  partner loci of the changed intervals), for every arm and for the analysis on the old reference.
* **Competitors**: `region_remap_wide` (the changed intervals and their listed partner loci, 5-kb
  flanks), `bcftools_liftover` (BCFtools/liftover, built by `bench/home/tools.py` when it compiles
  against bcftools 1.21; skipped with a note otherwise), and lifted calls compared with full
  recomputation's as normalised variants, with rejected records counted.
* **The rules side by side** on the headline update: arms `gl1seq.block` (`/3`), `gl1seq.vanish`
  (`/4`), `gl1seq.local8` (`/8`) beside `gl1seq` (`/7`), and `gl1seq.noreach`.
* **The disk** (`bench/v4/disk_probe.py`). v59's disk was trimmed once a week while the campaign
  wrote and deleted about a terabyte a day, and wrote at 72-179 MB/s. Before every timed arm the
  campaign now trims the file systems it writes to (when `sudo -n fstrim` is allowed: one sudoers
  line, GO.md L2), measures the write rate with an O_DIRECT test file, waits while it is below a
  floor, and records the rate and the NVMe temperatures; every step records the hottest disk
  sensor. The script also measures a disk over a long write on its own.
* **The planner** (E9) is also estimated from a keyed subsample drawn across the whole input
  (`classify --no-output` now reports the estimate for every pair it read).
* **E7** adds the targeted cases; **E11** and **E12** are new stages; E10 is a stage of v60.
* **A run of days goes on past an unplanned error** in a stage nothing else builds on (`e9 e2 e6 e5
  e4 e10 e12 e11 e3 e7`): the error is recorded (`results/stage_errors.json`, the top of the report),
  the next stage starts, and the campaign names the stages to run again when it ends. An inexact
  gl1-seq arm and a failed check still stop it at once.
* **The report** (`bench/v4/report60.py`): where each update comes from, the disk under the arms,
  the reach check, the rules side by side, the reads check, what gl1-seq keeps per genome, accuracy
  by stratum, lifted calls as variants, E11, E12, the targeted cases.
* `bench/v4/standin.py` builds a small campaign in the real one's layout (a lock file of
  "downloads", documented updates from masked FASTA pairs, a FASTQ-sourced genome, a second
  assembly), on which every stage was run before release.

**What was run before release, and what could not be.** On the chr21 stand-in (590,205 pairs; a
two-thread cloud machine; real minimap2 builds; samtools and bcftools 1.24 as pysam carries them,
bcftools-gsq and BCFtools/liftover emulated, rtg a stub): every stage of v60, with every one of 38
gl1-seq arms equal to full recomputation in every alignment record and every call, 100,691 audited
pairs with none differing, 3 adversarial updates and 11 targeted cases; the pilot kit end to end on
two samples, one entering from a CRAM and one from FASTQ files whose names end in /1 and /2, both
identical to full recomputation; the release unpacked into an empty folder, built, tested (98 engine
tests; 526 Python tests) and run from nothing through `check smoke references plans original e1 e10
report`. Not run, because the cloud machine cannot: the real downloads (GIAB, T2T, the Google read
sets), so that the difference between the real masked FASTA files and their lists is first computed
on the campaign machine, where a mismatch stops the setup with the intervals named; the build of
BCFtools/liftover against bcftools 1.21 (left out with a note if it fails); samtools 1.21's CRAM
decode (the stand-in's was 1.24's; E10 checks the round trip by digest and record for record, and a
difference leaves its arms unrun without stopping the campaign); `sudo fstrim`; anything at the
scale of a whole genome.

**Archives and pilots.** The route from a CRAM-only archive was written before the review and
first run end to end, with a real samtools, on the stand-in of v60. That run found three defects,
none of which a release ever carried, and each is now closed by a check that runs every time.

* **The pairs from the alignment** (engine/DESIGN.md §4.2a; `engine/src/alnreads.rs`). An archive
  keeps the original analysis' CRAM and its sidecars, and the FASTQ can go.
  - `classify --reads-bam BAM --reads-ord BAM.gord --expect-reads SAMPLE.reads.json` reads the pairs
    from the original BAM (or its CRAM, decoded and restored) in the order the aligner read them.
    - In a first pass it spreads the primary records over bucket files by pair ordinal (2^18 pairs a
      bucket).
    - In a second pass it gathers bucket by bucket, reading the next one ahead.
    - It gives classify the canonical FASTQ text: the name as the aligner read it, reverse-strand
      records complemented back, and qualities reversed. So every later step sees the same bytes.
  - **The names' endings (corrected).** minimap2 writes a pair's name without a trailing /1 or /2,
    but draws its choice among equally good hits from a hash of the first read's name as it stood
    in the file. The first version gave the names back without their endings, and on the stand-in
    (wgsim names x/1 and x/2; a duplicated sequence in the reference) the audit found 1,368 of 10,455
    audited pairs re-mapped to other records. The reads record now notes how each file's names end
    (`name_suffix`), the canonical text and the reads digest keep the endings, the pairs given back
    get them back, a record that does not say is refused, and full recomputation from the archive
    rebuilds the FASTQ with `samtools fastq -N` where the names had endings. The campaign's real
    read sets carry none, so the defect would not have shown there.
  - What cannot come back is refused: a primary record without bases or qualities, a hard clip, a
    read not marked first or second of a pair, two primary records of one read, a read without one,
    an ordinal sidecar that is not the BAM's, and read files whose names end in more than one way.
  - The pairs are checked against the FASTQ files' reads digest (`gl1seq reads-digest`, method
    `gl1seq-reads/1`): BLAKE2b-256 of each 16,384-pair batch of each mate's text, then SHA-256 over
    the method, the number of pairs, the batch size and the batch digests.
  - `gl1seq reads-from-bam` writes the pairs as FASTQ.
  - On the stand-in, the pairs given back equal the canonical FASTQ byte for byte. classify's outputs
    are identical from either source:
    - masks: 24,856 pairs re-mapped
    - substitutions: 45,515
    - a rearrangement under the stationary rule: 573,638
  - On the stand-in, the alignment path held about 0.4 GB more memory than the FASTQ path.
* **From CRAM back to the original BAM** (`gl1seq bam-restore`, `engine/src/restore.rs`; new).
  - **The decode command (corrected).** The first version passed a compression level as `samtools
    view -l 1`; `-l` selects a library, and the decoded file was empty. Its tests had checked the
    command line against what its author believed samtools did.
  - **The RG tag and the header (corrected).** CRAM keeps a record's read group apart from its tags,
    and htslib writes `RG` after every other tag when it decodes, where minimap2 wrote it first;
    samtools adds `M5` and `UR` to a CRAM's `@SQ` lines. Every record's bytes differed from the
    original's, so every reused record would have differed from full recomputation's. The decode is
    now `samtools view -u --no-PG --input-fmt-option decode_md=0 | gl1seq bam-restore`, which puts
    the tag back first and writes the original's header text (`X.bam.header`, kept by the original
    analysis; without it `M5` and `UR` are dropped).
  - **Checked at every decode.** `bam-restore` computes the ordered digest of the BAM it writes
    (`gl1seq digest --bam`) and, given the original's (`--expect-digest`), removes a result that
    differs and fails. An archive keeps the CRAM, the sidecars, the header text, the reads record
    and that digest, and knows at every decode that it holds the records its sidecars were made
    for, with no BAM left to compare with. `--check-only` computes and checks the digest without
    writing a BAM.
  - The CRAM's version is named in the command that writes it: samtools' default moved from 3.0 to
    3.1 between releases 1.21 and 1.24, and the stand-in's "CRAM 3.0" had been a 3.1.
  - SHA-256 uses the CPU's SHA instructions where it has them (found when the program runs): the
    digest of the stand-in's BAM takes 1.0 s where it took 2.5 s.
* **E10, a CRAM-only archive** (`bench/v4/campaign.py e10`, a stage of v60). It works on the main
  sample's original analysis:
  - The original analysis as CRAM 3.0 and 3.1 (NM and MD kept as they are), with sizes, times to
    write and read, and the round trip checked by digest and compared record by record (3.1: by
    the digest). A round trip that is not equal leaves the arms unrun, the report says so, and the
    campaign goes on (`e10_required` stops it there).
  - Then, for the headline update, both routes timed from CRAM to CRAM against E1's full arm:
    - gl1-seq reading the pairs from the decoded and restored CRAM
    - full recomputation from a FASTQ rebuilt by samtools collate and fastq
  - The report has an E10 section and figure F13 (`e10_cram.svg`).
  - Run end to end on the stand-in with real samtools (htslib 1.24, the one pysam 0.24.1 carries):
    1,180,433 records restored, each with its RG tag moved, equal to the original by digest and by
    comparison; gl1-seq from the CRAM exact against E1's full arm (alignments in order, every call).
* **The pilot kit** (`pilot/README.md`). An institution runs on its own machine what the paper
  measured, with the campaign's code, and nothing leaves it:
  - `pilot/setup.sh` builds the engine and the external programs.
  - `pilot/make_update.py` makes a new reference and its certificates (each verified from its file)
    from a BED of masks, a table of edits or a VCF.
  - `pilot/pilot.py` runs sample by sample, with every step resumable and timed:
    - the FASTQ rebuilt from the institution's CRAM
    - the original analysis with recording, and stock minimap2's control on the first sample
    - the archive as CRAM, with its round trip checked by digest and by comparison, after which
      the BAM goes
    - each update by gl1-seq from the CRAM: the decode checked against the original BAM's digest
      (there is no BAM left to compare with), the reads digest checked, the names' endings put back
    - full recomputation and the record-by-record comparison
    - the records and their batch of salted commitments
    - PILOT_REPORT.md: the verdict, times and CPU per route, the archive per genome, and costs at the
      institution's prices
  - References are named by their GA4GH sequence-collection digest.
* **Salted commitments on chain** (`pilot/commitments.py`, `pilot/contracts/GsqCommitments.sol`,
  Solidity 0.8.28, 8,775 bytes of runtime code).
  - Each record is committed as keccak256("gl1seq-commit/1" ‖ salt ‖ keccak256(record)). A batch
    commits the head of an RFC 9162 tree over its leaves in one transaction (about 147,800 gas,
    whatever the batch's size).
  - The registry has institutions with operators and a two-step hand-over, curators, batches with
    public references and parents, revocation, withdrawal of a leaf for erasure, attestations by
    third parties, and `verify`.
  - The client builds batches, proves and checks offline and on chain, unlinks, and sends every
    call.
  - Tested by the RFC's own recursive definitions and on the compiled contract in an EVM through the
    client's commands (`tests/test_pilot_commitments.py`). `compile.py --check` rebuilds the
    bytecode from the source.
* `pilot/BIOBANKS.md` is the paper's section on biobanks, with sources:
  - what UK Biobank, All of Us and the 1000 Genomes Project keep, and how they made it
  - what a reference update costs them
  - what is proven and measured
  - the scope: BWA-MEM, DRAGEN, and the steps after alignment
  - the storage and the costs per genome and per cohort

## 5.10.0

Less CPU in the engine's own steps, and an arm's streamed calls in fewer, larger batches; the paper's
campaign (v59) runs with it from scratch on the Ryzen (bench/v4/GO.md J). Engine 5.7.0: the rules,
every decision, every output byte for byte and every file format are 5.9.1's (checked on the stand-in:
classify's streams, reasons, audit and re-map sets and report, on plain and BGZF reads; merge's BAM,
whose @PG line names the engine's version, its index, ordinals, regions, finished-sequence
announcements and report; every arm end to end against full recomputation). On FixItFelix
under 5.9 (v50, i9-12900HK) the step that 10x turns on was 35,165 CPU-s: minimap2 23,305 (fixed by
the rule: 4.42 million pairs re-mapped), classify 5,652, the calls 4,011, merge 2,163.

* **A faster inflate** (`engine/src/inflate.rs`). Two-level tables (11 bits for literals and
  lengths, 9 for distances, longer codes in subtables; an entry no code reaches refuses the stream),
  and a fast loop that checks no bound while 8 input bytes and the longest match fit: one refill of
  at least 56 bits per symbol, up to three literals per refill, matches copied 16 or 8 bytes at a
  time (a match of period 2-7 from the multiple of its distance at or above 8, which holds the same
  bytes). On one core of the build machine: 867 MB/s against the 5.6 decoder's 655 on a merged BAM,
  777 against 524 on BGZF FASTQ (zlib level 6). The 5.6 decoder stays as the reference
  (`inflate_ref`), and now checks the declared size at every literal: `fast_inflate_equals_reference`
  gives both 2,775 zlib streams (every level, strategy, window and memory level), every member of
  four BGZF files (two BAMs, two FASTQ) and 200,000 corrupted streams, and requires the same bytes or
  a refusal from both; `engine/tests/inflate_check.py` passes as before (551 checks).
* **CRC-32 by carry-less multiplication** (`hash.rs`; PCLMULQDQ and SSE4.1, which every x86-64 CPU
  since 2010 has and the campaign's build for the CPU uses): 15.6 GB/s against 1.7 GB/s for
  slicing-by-8, which stays for short inputs and other CPUs. Every BGZF block read (classify's reads,
  merge's old BAM) and written is checked with it. Tested against the table on every length and
  alignment up to 4 kB and on the check value 0xCBF43926.
* **Read names hashed four at a time** (classify): with AVX2, the BLAKE2b-64 name hash and the keyed
  audit hash of four pairs run in the four lanes of one compression (`B2Key::hash64_x4`), the same
  values (12,000 random sets of four messages, keyed and unkeyed, every length to past one block).
* **classify runs ahead of an aligner that does not read yet** (`--fifo-buffer-mb`, default 64):
  each output stream queues up to that many bytes (`util::ByteQueue`; the ordinal stream a quarter)
  instead of four chunks. minimap2 loads the GRCh38 index for about 13 s before it reads, and 5.9's
  classify waited for it with every thread idle; at FixItFelix's 1.2% re-mapped that is about 30 MB of
  reads.
* classify: 13% less CPU on the stand-in (590,205 pairs, BGZF reads, one thread: 4.85 against 4.22
  CPU-s); merge: 21-24% less (two stand-in arms on two threads, 2.6 against 2.0 and 2.1 against 1.7
  CPU-s), with a run of kept old records below the next re-mapped one written in one piece (the same
  checks and steps per record, one copy of their bytes).
* **The `/8` replay's chaining with AVX2** (`chain.rs`): `mg_lchain_dp`'s scan eight predecessors at
  a time, the same scores and predecessors bit for bit (tests against the scalar port, with the
  penalty and score functions alone too); `/8` only (opt-in), about 5% of its replay.
* **Streamed calls in fewer batches** (`bench/v4/arms.py` `StreamCalls`): about one batch per job
  slot and announcement (`stream_calls_per_job`, default 1), each of at least 32 tiles
  (`stream_calls_batch_min`); 5.7-5.9 made six per slot of at least 16, which on FixItFelix was
  2,597 batches of about 21 tiles (5.2's calls after the merge cost 3,037 CPU-s, 5.9's streamed ones
  4,011). Each tile's records are its own in any batch (bcftools-gsq, checked by the original
  analysis' tile control), so the calls are the same; vcf-assemble reads the batch list as before.
  `stream_calls_per_job: 6` and `stream_calls_batch_min: 16` restore 5.9's batches.
* **`gl1seq replay-bench`**: the `/7` or `/8` replay alone on a set of deferred pairs, timed per
  anchor bucket, with a digest of the verdicts; `bench/v4/dryrun_rule.py --perf DIR` records `perf`
  profiles of the dry run's steps (for the next round of work on the replay, a fifth of classify).
* The engine's non-AVX2 build no longer warns about the AVX2-only functions.
* **`bench/v4/fresh_start.sh`: a new machine in one command** (GO.md J). With sudo: the system
  packages, `/data/gsq`, no sleep, a 16 GB swap file as a safety net when there is less swap
  (`vm.swappiness = 10`), and with `--memtest` memtester over 24 GB; then in tmux session `gsqboot`
  the Python environment, the data stage (tools built from source, every download into its own new
  folder with its SHA-256 locked, the reads, the updates; `--copy-from USER@HOST` copies the
  downloads and reads from a machine that has them first), and `go.sh` (setup, the configuration,
  the check, the campaign in tmux session `gsq59`). Before any download it checks the free space
  against the campaign's peak (about 0.9 TB on one disk; `--downloads DIR` keeps the downloads on
  another disk than `/data/gsq`). Run again, it goes on from where it stopped.
* **Memory on a 32-GB machine with more than 24 threads** (`hw.py`): samtools sort gets 6 GB beside
  the aligner (12 GB alone) instead of 8 (16): with 32 threads minimap2's batches and the engine's
  buffers take about a gigabyte more than on the 20-thread mini PC, where the 5.0 campaign's largest
  steps held 21-26 GB. Both arms alike; other machines keep their budgets.

## 5.9.1

A fix for the gl1-seq arms' assembly on a whole genome. Engine 5.6.1; the rules, the decisions for
every pair, the reporting build and every file format are 5.9.0's, so a 5.9.0 arm's finished steps
stand and only its assembly runs again. Measured with 5.9.0 on v50's data and machine (i9-12900HK,
20 threads), its assembly finished under a raised limit: the FixItFelix arm took 1,876 s against full
recomputation's 16,147 s, 8.61× (5.2.0: 2,136 s, 7.56×), exact by digest, its index equal to
`samtools index`'s and 0 of 109,113 audited pairs differing.

* **vcf-assemble keeps at most 64 batch files open** (`engine/src/vcf.rs`). With streamed calls
  (`stream_calls`) an arm's calls run in a few batches per announced run of sequences, which is
  thousands of batch VCFs on a whole genome. 5.9.0's vcf-assemble opened every one before reading
  any. On v50's data the FixItFelix arm stopped at the usual limit of 1,024 open files (`Too many
  open files (os error 24)`), after its classify+map+merge+calls had finished. Now a batch file is
  opened when one of its tiles is read, and the least recently used of 64 is closed; the bytes read,
  and so the VCF, are the same. Test: 300 tiles in 150 batch files, each read twice, under a limit
  of 100 open files, equal to the per-tile assembly (5.9.0 fails it with the same error).
* **The campaign raises its limit on open files** (`campaign.py` `raise_open_file_limit`), at each
  start, to 65,536 or the hard limit if that is lower, for itself and every step it starts. The start
  line gives the limit, and a note says when the hard limit keeps it below 4,096.
* **The report**: the tools line says that it lists what the check stage recorded (a campaign
  resumed with a newer engine names the builds of its runs in the note below it), and the merged
  BAM's table no longer labels its merge-step column in seconds (its cells give their unit).

## 5.9.0

The paper's campaign, from scratch with one engine build (v59: `bench/v4/GO.md` I), with every
difference from full recomputation either reproduced or explained. Engine 5.6: the rules, the
reporting build and every file format are 5.7.0's, and so are the decisions for every pair.

* **A difference counts when it comes back** (`campaign.py` `confirm_full`; settings
  `confirm_inexact`, `confirm_rerun_arm`, on in new configurations). On the 5.0 campaign the
  rearrangement's gl1-seq arms were not exact: their BAM had 761,718,891 records, full
  recomputation's 761,718,431, and the first differing record was a read pair at the telomere of
  chr1 (9,992) that both arms, and minimap2 given the pair alone on the new index, placed where the
  original analysis had it, and full recomputation placed elsewhere; every call was identical. In the
  4.1 campaign the same update's merged BAMs had 761,718,891 records too. Now, when a gl1-seq arm is
  not exact, full recomputation runs once more on the same machine;
  its BAM and VCF are compared with the first run's (by digest; `diff-reads` names the reads when they
  differ) and each such arm with the second run; an arm that differs from both runs runs once more
  itself and is compared with the first full run and with its own first run. A difference every run
  repeats is gl1-seq's; one that does not says the machine or the aligner did not reproduce a run.
  The arm's result in the tables stays its first run against the first full run; the report's "Full
  recomputation run again" table shows the rest.
* **`gl1seq diff-reads`** (`engine/src/diffreads.rs`): the reads whose records differ between two
  BAM files, in any order, by name: every record's name and content hashed into 256 buckets on disk
  per file, joined bucket by bucket (multisets per read), then one more pass writes the records of
  up to 10,000 such reads as TSV. compare-bam compares record i with record i, so one extra record
  makes every later position differ; diff-reads gives the reads that differ, those in one file only
  and the records only one file has. The exactness check runs it whenever the BAM files differ
  (`exactness.reads`, `ARM.diff_reads.tsv`); a gl1-seq arm that is not exact keeps its BAM, and the
  update keeps its full arm's.
* **The report** names, for a gl1-seq arm that is not exact, which checks failed (records in order,
  record multiset, @SQ, @RG, calls, VCF header, index), the record counts, the first difference and
  diff-reads' counts and first reads; and checks full recomputation's replicate (E2's
  `replicate_full_update`) against its first run by digest: the aligner's own reproducibility on this
  machine, in E2's "every run exact" column.
* **The original analysis' control** (stock minimap2 on the same reads, compared record for record)
  keeps its BAM and names the differing reads (diff-reads) when the two runs differ, before the
  campaign stops: two runs of the same reads that disagree.
* **`bench/v4/provenance.py`**: for an update, every step that ran minimap2 (full recomputation, each
  gl1-seq arm, the competitors): when, which minimap2, index and reads, what minimap2 itself logged
  about the index (version, k, w, distinct minimizers, total length), the step's highest CPU
  temperature, mean clock and memory, and whether any of those files changed after a step that read
  them had started. `bench/v4/context_test.py` maps a pair alone, in its mini-batch of full
  recomputation (on as many threads and on one, in reverse), and with every kalloc allocation
  filled with a pattern; `bench/v4/pair_facts.py` gathers what the engine and the indexes say about a
  pair.
* **Adjacent pairs of one name are refused** (classify). minimap2 groups consecutive reads whose
  names are equal without a trailing `/1`-like suffix (`mm_qname_same`) into one fragment, so two
  adjacent pairs of one name are mapped together in full recomputation, which gl1-seq does not model;
  classify now stops with both pairs' numbers (test `minimap2_read_names`, and a run on the mate-gap
  test's reads with one name repeated).
* **The sketch with AVX2** (`kmer.rs` `scan_ladder`, `engine/DESIGN.md` §2.3): each window's minimum
  from a ladder of minima over 1, 2, 4 and 8 positions, and each position's largest counted minimum
  the same way, in whole-array passes the compiler vectorizes when the engine is built for a CPU with
  AVX2 (setup.sh's `-C target-cpu=native`; without AVX2 the 5.6 code runs). The same candidates in the
  same order (tests against 5.6's scan, the deque and the general scan on 40,000 random reads and on
  every length with ties; `engine/tests/sketch_check.py` against minimap2's sketch.c, 1,560,012
  checks, no failure); 39% fewer instructions in the sketch, classify 12-15% faster on the stand-in;
  every stand-in arm under `/7` and `/8` gives the full arm's BAM.
* **v59**: `go.sh`, `setup.sh` and `campaign.py init` name the campaign after its configuration
  (`~/gsq/v59.json`: work `/data/gsq/v59`, sort scratch `~/gsq/sorttmp/v59`, tmux `gsq59`;
  `GSQ_CAMPAIGN=v50` for the 5.0 one). `bench/v4/free_campaign.sh CONFIG` frees an earlier campaign's
  large files (100 MB or more, outside `results/`) and its sort scratch, after showing them and
  asking.

## 5.8.0

Genes and proteins compared across genomes, and a verified local copy of the chain's genome data.
The genome suite only: the campaign (`bench/`), the engine (5.5) and every arm are 5.7.0's.

* **A gene across genomes** (`gl1seq/genome/cohort.py`, `compare.py`; `genome/compare.py`;
  genome/README.md, "Genes and proteins across genomes"). One transcript (MANE Select by default)
  across every genome of a pack or the chain, over its exons with 20 intronic bases, the whole
  transcript or the gene with 5 kb: every variant described in HGVS (`g.`, `c.`/`n.` 3'-shifted
  within its exon or intron, intronic offsets from the nearer exon, UTRs and flanks as `-N`/`*N`,
  del, dup, ins, delins, inv; `p.` predicted, with a frameshift's new stop and a lost stop's
  extension read from the 3' UTR and a deleted stop codon named as its loss), its Sequence Ontology
  consequence terms and impact as Ensembl VEP gives them (splice donor and acceptor, donor 5th base,
  donor region, splice region, polypyrimidine tract, with VEP's exclusions; the coding terms from
  the predicted protein; start and stop retained; NMD and non-coding transcripts), VEP's positions,
  codons and amino acids, and its carriers: allele count, number and frequency, homozygous,
  heterozygous and hemizygous genomes, phased genotypes. Every haplotype's protein from all its edits
  together, read through the 3' UTR when needed; haplotypes whose edits act together marked `in_cis`
  (their protein is not what each variant makes alone), those with an edit on a splice site
  `uncertain`. The distinct proteins with carriers, frequency, gl1-seq protein id and UniProt
  comparison, aligned to the reference from the edits (no alignment search: substitutions in place,
  in-frame indels as gaps at HGVS's 3'-most position, new frames in the columns they replace). Exports:
  a summary, JSON, TSV, VCF 4.3 (phased genotypes, AC/AN/AF, a VEP-style CSQ field, percent-encoded),
  protein FASTA, aligned FASTA, Clustal. Tests: a three-exon transcript designed base by base with
  every expected description, term, codon and position written out (62 cases: substitutions,
  frameshifts by deletion and duplication, in-frame insertion and deletion, MNV, inversions, stop
  lost, retained and deleted, start lost, UTRs, upstream, every splice region, insertion overlap
  rules), the same transcript mirrored onto the minus strand (identical annotation), a cohort with
  carriers, frequencies, genotypes, distinct proteins and coding sequences and edits in cis, the
  alignment, the exports.
* **Reads of a region** (`reader.region_edits`, `Genomes.window`, `Genomes.edits_in`). A delta's
  records are sorted by position, so the first edit of a region is found by interpolation search over
  the pages, alternating with bisection: a gene in a delta of 94,000 edits reads about 12 objects of
  the delta's 5,000. Checked against whole reads on 400 windows of a 90,000-edit delta and on every
  haplotype of the test packs. The reader also reads layers, the gene index and proteins, finds genes,
  picks an assembly, and caches objects (thread-safe).
* **The local mirror** (`gl1seq/genome/mirror.py`, `chain_source.py`; `genome/mirror.py`;
  genome/README.md, "A local copy on your laptop"). Everything the registry's entries reach, read
  from the store with batched `getMany`/`infoMany` calls and written to a genome pack only after each
  object hashes to its id, sits at the level and family its tree gives and holds the units its parent
  says, every entry and sequence id recomputed; `--update` fetches only new objects, `--check`
  compares a pack with the chain without downloading objects. Tests: a pack deployed on a revm node,
  mirrored back to exactly the prepared pack's objects, levels, families, entries and sequences;
  every haplotype rebuilt from the mirror; genes compared from the mirror, the prepared pack and the
  chain directly, alike; a sixth genome pushed and the update fetching its objects only.
* **The browser's "Across genomes"** (`genome/ui/src/cohort.mjs`, `cohort_ui.mjs`,
  `Model.regionEdits`). The comparison on a gene's page, for the shown genomes or all of them: the
  distinct proteins, the alignment (dots for the reference's residues, or only the columns that
  differ), the coding variants along the protein by frequency, every variant with its genotypes (a
  grid up to 40 genomes, a canvas beyond), impact filters, the exports. Region reads of every haplotype go out together, one batched read per step.
  `genome/ui/check.py` compares the browser's port with Python on every designed case on both
  strands, two cohorts, and every gene of two packs, export for export, and drives the view on a pack
  and on a chain.
* **Agents**: `gsq_gene_compare` and `gsq_genome_info` in the MCP server (packs only under
  `GSQ_ALLOW`; bounded output).
* Python and the browser round frequencies alike (six decimals, half up, in integer arithmetic) and
  write them alike (`0.454545`, `0.000001`).

## 5.7.0

Engine 5.5: the merge announces each finished sequence, so the campaign calls it while the merge
writes the later ones; the same BAM, call plan and VCF. The campaign follows the machine it runs on.
The decisions are 5.4's for every pair; the prep, the ht5 reports and the minimap2 builds are 5.3's,
so original analyses made for 5.5 or 5.6 serve 5.7. The Python package and the genome suite are
unchanged apart from the version.

* **Calls during the merge** (`engine/DESIGN.md` §4.6; campaign setting `stream_calls`, on in new
  configurations, `repoint.py --stream-calls` for older ones). On the measured FixItFelix arm the merge
  (220 s, 1,727 CPU-s: its main loop and writer are serial, most threads idle) and then the calls
  (201 s, 3,037 CPU-s) ran one after the other. A tile's call reads only the records over the tile and
  the merged BAM is in coordinate order, so a sequence's tiles can be called as soon as the merge has
  written its last record. `merge --ready DIR` writes each sequence's regions when its main loop
  passes the sequence and announces in `DIR/ready.json` the sequences whose records are all in the
  file, with a link to the BAM and an index of those sequences (the final index's sections for them,
  `bai.rs` `partial_bytes`); `call-plan --seqs` plans the tiles of some sequences (the parts, in
  sequence order, are the plan made at once); the campaign plans each newly announced run of
  sequences and calls its tiles with bcftools-gsq on the announced BAM, below the merge's priority
  (`nice -n 10`), and vcf-assemble assembles the VCF as before. The calls' CPU is counted in the
  step. Tests: the partial index is the final one for its sequences; the writer announces exactly the
  finished sequences (three references, one of them empty, and an unmapped tail); the stand-in arm
  and `engine/tests/stream_calls.py` (six sequences, the calls planned in several parts) give full
  recomputation's BAM, and the call plan and VCF of the calls after the merge byte for byte;
  `tests/test_v57_stream.py` drives the campaign's loop with announcements written by hand. The
  six-sequence test found, before release, that a final announcement repeating the last sequence
  (every sequence closes when the unmapped records begin, and the file ends after them) left the loop
  waiting: fixed, and a merge that ends without its final announcement now fails the step. The step's
  sampler (memory, frequency, temperature, energy) runs until the last streamed call ends. The region
  re-mapping competitor, merged by the same engine, calls during its merge the same way (its fixed
  regions, no audits; the same call plan, VCF and records as after its merge), so both arms built on
  the engine get the same engineering; full recomputation's calls still wait for `samtools sort`,
  which writes its BAM and index only at its end.
* **The campaign follows the machine** (`bench/v4/hw.py`). `campaign.py init` writes the threads, the
  sort budgets and E4's thread counts as `"auto"`, resolved each time the campaign starts on the
  machine it starts on: all hardware threads; samtools sort 8 GB beside the aligner on 32 GB, 12 GB
  on 48 GB, 16 GB on 64 GB or more, alone twice that. A number stays a number (`repoint.py --auto-hw`
  turns an older configuration's settings to `"auto"`; the campaign notes settings made for another
  machine). One campaign, one machine: its arms are compared by their times, so the work folder
  records the machine of its first run (`hardware.json`) and a run on another machine stops, unless
  `--other-hardware` (the report then names both machines). The arms' cool-down reads a desktop
  Ryzen's k10temp (Tdie, else Tctl) through hwmon when no thermal zone names the CPU; `check` records
  the sensor it found.
* `engine/tests/adversarial.py` runs its cases only as a script; its synthetic genomes and updates
  can be imported (`stream_calls.py` does).

## 5.6.0

Engine 5.4: the same decisions as 5.3 for every pair, faster to reach. The Python package and the
genome suite are unchanged apart from the version; the prep, the ht5 reports and the minimap2 builds
are 5.3's, so original analyses made for 5.5 serve 5.6.

* **Where the arm's time goes, measured.** On the 5.0 campaign's FixItFelix arm (5.4.0, 2,136 s on the
  mini PC) the processes' own accounting shows the arm CPU-bound, not disk-bound: until minimap2's last
  batch (1,709 s) 19.1 of 20 threads are busy, minimap2 with 23,294 CPU-seconds (62% of the arm's) and
  classify with 9,271 (the read pass about 5,500, the replay about 3,600); the merge (1,727 CPU-s,
  220 s) and the calls (3,037 CPU-s, 201 s) then run one after the other. minimap2's index loads in
  11 s. The re-mapped pairs cost minimap2 5.3 ms each, 6.6 times the average pair.
* **Sketching without a deque** (`kmer.rs`, `engine/DESIGN.md` §2.3). Sketching was 44% of classify's
  instructions on the stand-in (123 per base). For reads of A, C, G and T only, each window's minimum
  now comes from block prefix and suffix minima (van Herk, Gil and Werman) and a position is a
  candidate when its hash equals the largest minimum of the counted windows that hold it: the same
  candidates in the same order, with no branch that depends on the data, in about half the time
  (tests against the deque and the general scan; `engine/tests/sketch_check.py` against minimap2's
  own `sketch.c` on 1.56 million sequences, no failure).
* **BLAKE2b-64 without allocating, the audit key absorbed once.** The per-pair name digest and the
  keyed audit hash no longer build a vector each, and the audit key's block is compressed once per run
  instead of once per pair (test: equal to `blake2b` for every message length around the block size
  and every key length).
* **Classify on the stand-in**: the same `reasons.bin`, audit and re-map sets as 5.5 for every pair,
  under `local` with audits, 24-30% less time (two threads, BGZF reads).
* **A new machine.** The campaign's samtools sort budget follows the memory (8 GB beside the aligner
  on 32 GB, 12 GB on 48 GB, 16 GB on 64 GB or more; alone twice that); threads and the thread-scaling
  points already follow the CPU. `bench/v4/GO.md` G: the whole campaign from scratch on a 32-thread,
  48-GB machine with NVMe disks.
* Tried and left out: a libdeflate-style inflate loop ran at the speed of the existing decoder (about
  420 MB/s with the CRC on one thread, zlib's class) on BAM and FASTQ blocks.

## 5.5.0

Engine 5.3: `align/minimap2-sr/8`, minimap2's chaining and `chain_post` replayed (`engine/DESIGN.md`
§2.10), as an opt-in rule (`zone_rule: local8`); `local` stays `/7`. The Python package and the genome
suite are unchanged apart from the version; the prep, the ht5 reports and the minimap2 builds are 5.3's.

* **`align/minimap2-sr/8`** (`classify --zone-rule local8`). A pair `/6` would re-map for
  `local_cluster` or `local_duplicate`, with no candidate in a moved piece, is deferred to the replay,
  which computes both runs up to the end of `chain_post`: §2.9's seed path, then a port of minimap2
  2.28's chaining (`mg_lchain_dp`, `comput_sc`, `mg_log2`, `mg_chain_backtrack`, `mg_chain_bk_end`,
  `compact_a`, ksort.h's `radix_sort_128x`), the re-chaining test and pass, and `mm_gen_regs` (with the
  fragment hash from read 1's name), `mm_set_parent`, `mm_select_sub_multi` and `mm_sync_regs`
  (`chain.rs`). The pair is reused when both runs' final passes have the same `rep_len` and the same
  regions at the end of `chain_post` (in order, scores, anchors) and no anchor of them is inner in
  either run; otherwise it is re-mapped with `/6`'s reason. Everything `mm_map_frag` does after
  `chain_post` reads only those regions, `rep_len`, the reads and the reference within the regions'
  alignment windows. `local_standing` is not deferred (the replay reused 23 of 8,222 such pairs on the
  stand-in). A pair whose current report shows a region that went on to alignment with a change within
  an alignment's reach is re-mapped without a replay (`--no-replay-prefilter` turns this filter of work
  off); the original run is replayed first, and a pair with an inner anchor there is re-mapped without
  replaying the new run; with `--replay-max-anchors N` (campaign: `replay_max_anchors`) a pair whose
  original first pass makes more than N anchors is re-mapped without a replay.
* **The replay during the read pass.** `/7`'s (and `/8`'s) replay runs in batches of `--replay-batch`
  deferred pairs (500,000) while classify reads the pairs: the old index's bucket directory is read at
  the start and, per batch, only the buckets of the hashes the batch holds (lists checked against the
  zone map as before; the SHA-256 of the whole index, computed on a thread from the start, is checked
  before the first batch's verdicts are used). 5.4.0 read the whole index again after the read pass.
  The decisions are the same: `/7` on the stand-in gives 5.4.0's for every pair (masks, substitutions).
* **The DP by cluster, the radix sort without idle levels.** `mg_lchain_dp`'s values in a cluster of
  anchors (each within `max_dist_x` of the one before, one strand and sequence) depend on the cluster
  alone, so the port computes them cluster by cluster and the new run copies every cluster of at
  least 16 anchors that the original run computed with the same anchors (tests
  `clusters_are_independent`, `dp_loop_equals_port`). ksort.h's radix sort skips the levels at which
  every key has the same byte, which move nothing (test `radix_sort_skips_exactly`: the same
  permutation of equal keys as ksort.h's).
* **The port checked against minimap2.** `bench/minimap2_ht/minimap2-2.28-gsq-dump.patch` now also
  prints, per pass, the chains (`GSQC`) and, after `chain_post`, the regions kept with `rep_len` and a
  digest of their scores, counts, hashes, parents and anchors (`GSQR`); `gl1seq replay-dump --chains`
  prints the same and `engine/tests/replay_check.py` compares regions too. 100,000 chr21 stand-in pairs
  (14,972 with more than one region) and 45,000 pairs of the repeat-rich synthetic reference on the old
  index, the new one and the derived lists (51,086 and 51,238 chaining passes, 6,086 and 6,238
  re-chaining; 26,780 and 26,931 pairs with more than one region): every pass and every pair equal.
* **What it costs.** The replay computes one full chaining (the original run's) and two seed merges per
  deferred pair; for repeat-rich pairs chaining is most of minimap2's own time, so the replay costs
  about as much as the re-mapping it saves. On the chr21 stand-in all 16 runs under `/8` give the full
  arm's BAM record for record, and `/8` re-maps 1.24% of the pairs under the substitutions (`/7`: 7.71%)
  and 3.35% under the masks (`/7`: 4.21%; without reports 3.84% and 8.86% against 16.26% and 18.48%),
  but its replay took 1.71 ms of CPU per deferred pair where minimap2 took 1.34 ms per pair on half of
  them (0.15 against 0.15 ms below 1,000 anchors, 3.07 against 2.36 above 10,000). The adversarial
  cases of a masked duplicated copy and of substitutions in repeats are exact under `/8` too (5.40% and
  0.39% re-mapped; `/7`: 5.57% and 0.88%). Whether it saves time
  on a campaign is measured on the campaign's own data: `bench/v4/dryrun_rule.py --zones local,local8
  --time-minimap2 0.01` (classify `--deferred-sample F` writes a share of the deferred pairs by name
  hash, one pair of files per anchor bucket; minimap2 maps each with the new index, its index load
  timed apart) prints both CPU times per bucket, what the rule saves over re-mapping every deferred
  pair, and the anchor cap that saves most where only lighter pairs pay.
* **classify.json** `replay`: `compares` (`anchors` for `/7`, `regions` for `/8`), `by_reason`,
  `differ_regions`, `inner_anchor` and `inner_in_original_run`, `dp_anchors_reused` and
  `dp_anchors_computed`, `replay_cpu_seconds` (the replay threads' CPU time, beside the read pass),
  `by_anchors` (per anchor bucket: deferred, reused, the replay's wall time), `max_anchors`,
  `over_max_anchors`, `sample`. Every 5.4.0 key is kept.
* **Campaign tooling** accepts `local8` (`arms.py`, `campaign.py`, `report.py`, `dryrun_rule.py`);
  `repoint.py --zone-rule local8 [--replay-max-anchors N]` sets the rule, and a gl1-seq arm made under
  another rule than the configured one runs again (its result kept under `superseded`).
  `engine/tests/adversarial.py --zones` runs chosen zone rules.

## 5.4.0

Engine 5.2: `align/minimap2-sr/7`, minimap2's seed merge replayed (`engine/DESIGN.md` §2.9). The
Python package and the genome suite are unchanged apart from the version; the prep (`gl1seq-prep/5`),
the ht5 reports and minimap2-ht5 are 5.3's, so a campaign moves to it without a new prep or report.

* **`align/minimap2-sr/7`** (`classify --zone-rule local`; `local6` keeps `/6`, `local5` keeps `/5`).
  `/6` orders ties from a proxy, the report's last tie against the divergence predecessors of the
  changed lists, and re-maps every pair the proxy cannot clear (`local_duplicate`: 0.476% of
  FixItFelix's pairs with ht5 reports, 0.467% with the tie on a later sequence than the first
  difference). `/7` defers such a pair when the rest of `/6` holds (standing, inner anchors alone, no
  candidate in a moved piece) and, after the read pass, computes what the proxy stands for: classify
  reads the old index the prep read (`prep.json`, or `--old-mmi`; its size is checked at the start
  and its SHA-256 as it is read), derives the new index's lists through the zone map (counts checked
  against it), and replays minimap2 2.28's seed path for both runs (`replay.rs`: `collect_minimizers`,
  `mm_seed_mz_flt`, `mm_seed_collect_all`, `mm_seed_select` or the `max_occ` filter, `rep_len`,
  `collect_seed_hits_heap` with ksort.h's heap). The pair is reused when, in each pass the original
  run ran, both runs keep the same seeds and `rep_len` and the same anchors in the same order, apart
  from anchors at positions the update removes or adds (checked to be alone) and groups at one
  position with no other anchor within chaining distance. Otherwise it is re-mapped, after every other
  pair. classify.json: `replay` (deferred, reused, why the others differ, hashes and positions held,
  seconds) and `local_reused_by_replay`; replayed pairs are audited at `audit_vanish_fraction`.
* **The port checked against minimap2.** `gl1seq replay-dump` prints, per pair and pass, the anchors'
  count, an FNV-1a digest of them in order and `rep_len`; `bench/minimap2_ht/minimap2-2.28-gsq-dump.patch`
  makes minimap2 print the same (`GSQ_DUMP_ANCHORS`); `engine/tests/replay_check.py` compares them.
  100,000 chr21 stand-in pairs on the old index and, with the lists derived through the zone map,
  on the new indexes of the masks and substitutions; 40,000 pairs of a 3.5-Mb synthetic reference
  with repeat families at about 1,000, 2,000, 4,500 and 5,500 copies and a tandem array, under 658
  substitutions (45,425 passes on the old index, 5,425 of them re-chaining and 35,544 with seeds
  filtered; 45,561 on the new, from its own lists and from the derived ones): every pass equal.
* **merge: records of one position in ordinal order.** samtools sort keeps the input order of
  records with one sort key, and the merge relied on classify writing pairs in ordinal order. `/7`
  writes the pairs the replay re-maps last, so `gl1seq merge` now puts each run of re-mapped records
  with one key in ordinal order (stably: one pair's records keep the aligner's order). The chr21
  stand-in's masks arm stopped with "output out of order" before this; it is exact with it.
* **`classify --diagnose`**: `foot.order.*` and `foot.only_order.*` split the footprint case's order
  bits (ht tag 8192 `regs_sort`, 16384 `stale_parent`, 32768 `z_paths`), for all pairs that fail on
  them and for those that fail on them alone; `dup.deferred` counts the `local_duplicate` pairs of `/6`
  that `/7` replays, `dup.cluster` those that fail condition 3 too. `bench/v4/dryrun_rule.py` prints the
  replay's outcome (`replay:`) and these groups.

## 5.3.1

Engine 5.1.1: `classify --diagnose`, which changes no decision. For every pair `align/minimap2-sr/6`
re-maps it counts the condition that decided it (classify.json "diagnostics"): for `local_cluster`,
the first inner anchor that is not alone (in which index; unstable, a stable k-mer over a change, or
a change within its alignment window; its neighbour inner or outer, at which distance, of the same
hash or not) and every condition of the footprint case that fails, alone and together; for
`local_duplicate`, the report kind and, with ht5, the first pass whose tie is not before the
divergence predecessor, with where the tie lies from it; for `local_standing`, the seed filter a
count crosses. `bench/v4/dryrun_rule.py --diagnose` passes it on and prints the largest counts per
group, so that the next rule can be aimed at the pairs a campaign re-maps without need (on the 5.0
campaign's FixItFelix run, 1.56% of the 1.64% re-mapped). On the chr21 stand-in the decisions with
and without `--diagnose` are the same byte for byte (masks, substitutions). Under the masks, for
instance, nearly every `local_cluster` pair has a removed anchor beside another removed one, and 81%
of them fail the footprint case only because a chain that went on to alignment lay in a zone; 91% of
the `local_duplicate` pairs (with ht5 reports) have a changed list that differs from its first
position, so no tie can be ordered.

## 5.3.0

Engine 5.1: reuse decided on anchors (`align/minimap2-sr/6`, `engine/DESIGN.md` §2.8), minimap2
2.28-gsq-ht5, and the campaign tooling to run it on the 5.0 campaign's data. The Python package and
the genome suite are unchanged apart from the version.

* **`align/minimap2-sr/6`** (`classify --zone-rule local`; `local5` keeps `/5`). A candidate minimizer
  is taken with its instance (segment, strand, position in the read; `kmer.rs pair_instances`), and an
  instance with a zone position of its hash makes an anchor of known strand. An anchor is inner when
  its position is not kept in place or a change lies within the reference its own alignment can read:
  minimap2's `mm_align1` for `-x sr` reads `l(n) = 2n − 1` bases beyond the end anchors of a region's
  longest stretch, n being the read bases beyond them, so the window is at most 279 bases for a
  150-base read where `/5` counted `2(2L + bw + 2(w + k))` = 928. Inner anchors must be alone among the
  anchors of their strand within the pair's chaining distance `max(800 − qlen_sum, 100)` (500 for two
  150-base reads; `/5`: 800). Standing as `/5`. Where the update moves coordinates and the tie-free
  rule would translate the pair, it is re-mapped (`local_seam`) when, in either reference, a change
  lies between two of its outer anchors within the distances minimap2 compares between anchors,
  chains and regions (`mg_lchain_dp`, `mm_select_sub_multi`, `mm_pair`: 1,035 bases for two 150-base
  reads).
* **Ties ordered by the heap (gsq-ht5).** minimap2 merges occurrence lists with a heap that orders two
  seeds' equal positions (two mates' copies of one minimizer) by its own arrangement. Both runs' heaps
  make the same moves until the first pop whose successor differs, the divergence predecessor of a
  changed list, which prep now computes; a tie group with no other anchor within chaining distance can
  never chain (it scores at most k + 1 < min_chain_score). With a gsq-ht5 report, a pair whose lists
  change is reused when each chaining pass's last tie that is not alone lies before the divergence
  predecessor of every changed seed the pass keeps (`/5` re-mapped every such pair with a tie).
* **The footprint case, tightened.** `/5`'s footprint case let kept anchors lie near removed ones,
  reading that a chain only loses score when anchors are removed. minimap2's chaining stops after 25
  marked predecessors that do not improve (`max_skip`), and a removed anchor no longer marks, so a
  score can rise; extraction by claimed anchors can raise one too. `/6` asks that no kept anchor lie
  within chaining distance of a removed one, the case `/4`'s argument covers, and that no tie that is
  not alone be in the pair (chains then start at distinct positions, which `compact_a` orders alike
  whatever its sort). No 5.0 run differed from full recomputation (every one was compared record by
  record); the argument had a gap.
* **Found by the review of this release** (an independent read of §2.8 against minimap2's source and
  the code, before release), all fixed here: the moving case above (a synthetic test with a 10-bp
  insertion inside the gaps of 480 pairs: 35 of the 225 pairs the first build translated differed
  from re-mapping in `s1`, FLAG or pairing; a deletion: 48 of 206; now all 225 and 206 are
  `local_seam`; `/5`'s larger inner distance covers it except for two alignments each reaching about
  200 bases beyond their nearest anchors, DESIGN §2.8, 6); the footprint case read every position
  inner for every anchor as removed, so a kept k-mer over a change (overlapping pieces, as in a tandem
  duplication) did not count as kept: prep 5.1.0 flags unstable positions apart (flag 2; the zone
  map's header says so, and `/6` refuses a zone map without it); the footprint case without ties
  (above); pairs `/6` reused and the tie-free rule moved were audited at the lower rate and missing
  from `local_reused`: now audited at `audit_vanish_fraction` and counted as
  `local_reused_translated`. And by E7's adversarial seeds (substitutions in repeats): the tee refused
  ht5 reports with bit 32 and no tie position, which is a pair whose every tie group is alone; it
  now asks only that a tie position come with bit 32.
* **prep 5.1** (`gl1seq-prep/5`): the zone map `GL1ZMAP2` keeps position words with strands, the distances to the
  nearest change on each side of each k-mer (`Cores::dist_lr`), a flag for positions inner for every
  anchor and one for unstable positions (removed or added), and per changed hash its divergence predecessor (from each zone position's predecessor in
  its occurrence list; prep checks that minimap2's lists are sorted). `GL1ZMAP1` is still read by `/5`.
* **minimap2 2.28-gsq-ht5** (`bench/minimap2_ht`, `apply_ht_patch.py` by default, `--ht4` for 4.1's):
  the ht4 report and, per chaining pass, where its last tie group that is not alone lies. With its
  tags removed its output is stock minimap2 2.28's (1,180,433 records of the chr21 stand-in, byte for
  byte), and its report carries ht4's for every pair. Harnesses: `tie_groups.c` (inside an overlapping
  pair the order of a tie changes the chain in 9 of 236 configurations; a group alone in none of
  7,128) and `ht5_report.py` (the reported tie lies at the overlapping locus, not at a later lone copy).
  Footprints are `GL1FOOT2` (`GL1FOOT1` still read); `original-tee --reports-only` writes the reports
  of a mapping whose BAM exists, and `gl1seq foot-compare` checks two footprint files pair by pair.
* **Faster candidates**: reads of A, C, G and T take a path without the count of invalid positions
  and with each position's hash beside it in the deque (`scan_clean`; equal to the general path on
  20,000 random reads under eight (k, w) settings, the sr preset's (21, 11) among them): 16% fewer instructions in the scan, about
  7% per pair in classify (callgrind); decisions byte for byte the same.
* **Campaign** (`bench/v4`, GO.md D): stage `reports` adds gsq-ht5's report to an original analysis made
  with ht4 (mapping its reads again, reports only; foot-compare, names and tie bits checked; the ht4
  footprints kept as SAMPLE.ht4.foot); `rerun_gl1seq_before_engine` (`repoint.py --rerun-gl1seq`) runs
  every gl1-seq arm of an older engine again and keeps the full and competitor arms, the earlier
  result under `superseded`, which the report prints beside the new one with rule, time, re-mapped
  pairs and speed-up; an update's prep from an older engine is made again before its gl1-seq arms
  run; `dryrun_rule.py` compares `local5` and `local`, says which footprints it read, estimates
  with `--ht5-first N` what the ht5 report would add (the first N pairs mapped again with
  minimap2-ht5, reports only, and classified with ht4 and ht5 footprints: minutes instead of the
  original's mapping time; on the stand-in its decisions equal those of the whole sample's ht5
  footprints for those pairs, plain or gzipped reads), and prints
  what the campaign's re-mapped pairs became (changed pairs, needed by any exact rule, and the rest,
  per reason, with minimap2's time projected to the changed ones), and `remap_floor.py` prints the
  same for every finished gl1-seq arm of a running campaign from its small reports (on the 5.0
  campaign's FixItFelix run, whole genome: 0.086% of pairs changed of the 1.64% re-mapped, where the
  chr21 stand-in's masks changed 3.15% of 4.30%); `setup.sh` and
  `bench/home/tools.py` build minimap2-ht5 and run its harnesses.
* **Checks**: engine tests for every `/6` condition (reach on both strands, strand, chaining distance,
  ties with ht5 reports before and at the predecessor, in a later sequence, in the re-chaining pass,
  moved candidates, the clean footprint case), the zone map and footprint formats (both versions), hf
  parsing, and instances against the port of `mm_sketch`. On the chr21 stand-in, `local5` reproduces
  5.0.1's decisions byte for byte on every update and rule; `/6` with ht5, ht4 and no report gave the
  full arm's BAM record for record in all 16 runs (masks, substitutions, indels and the rearrangement
  under both moving rules), re-mapping 4.30% / 7.72% / 29.56% (tie-free; 559 pairs `local_seam`) /
  26.80% (tie-free) of pairs where `/5` re-maps 4.30% / 6.99% / 30.4% / 26.8%: substitutions in repeats
  lose some footprint reuse to the tightened case. `engine/tests/mate_gap.py` (the review's case: an
  insertion, a deletion or a substitution inside 480 pairs' mate gaps) passes: no reused pair differs. What the re-mapped pairs became (5.0.1's merge reports): under the masks
  (FixItFelix's five chr21 false duplications) 3.15% of all pairs change their records, so no exact
  rule re-maps fewer there, and the 1.15% that keep them are mostly ties (`local_duplicate`, 0.66%),
  which the divergence-predecessor argument rarely reaches (ht5 orders 25 of them). Under the
  substitutions only 0.24% change: 6.75% are re-mapped for nothing, nearly all `local_cluster`. The
  campaign's E1 path (ht5 reports, prep refresh, gl1-seq arms again, report) ran on a copy of the
  stand-in campaign.

## 5.2.0

Genes, transcripts and proteins for whole genomes on chain (`gl1seq/genome/genes.py`, the genome
browser's Genes tab and translator). The engine is unchanged (5.0.1, the build the 5.0 campaign
runs); `bench/` changes only as below.

* **Gene layers** (`genome/prepare.py --genes ANNOTATION [--gene-names HGNC] [--proteins UniProt]
  [--genes-meta JSON]`): a GENCODE or Ensembl GTF, a UCSC-style GTF without stop codon lines (RefSeq)
  or an Ensembl GFF3 becomes one gene layer per sequence (every gene and transcript: exons, coding
  sequence with its stop codon, phase, tags such as MANE Select, genetic code, selenocysteine
  codons), a gene index for the assembly (symbols to records, with the sources' SHA-256) and a
  proteins layer (each UniProt entry of a coding gene as a protein sequence tree). Descriptions come
  from the GFF3, HGNC or UniProt. Layers kinds 3, 4 and 5 in the assembly's list of layers, records
  in genome/README.md; GenomeStore holds protein leaves (A5) as it holds DNA's, and
  `tests/test_genome_evm.py` runs a plan with genes on the compiled contracts. GRCh38 chr21 with
  RefSeq's 387 genes, 707 transcripts and 206 UniProt proteins adds 308 objects (193 kB, 62 million
  gas by the estimates, 1.6% of the chr21 pack's).
* **Consequences, change by change**: what a haplotype does to a transcript is computed from its
  coding bases rebuilt from the delta, as before, and is now named change by change: edits are
  grouped while the frame is shifted or while they share a codon, each group is applied alone to
  the reference and named (missense, stop gained or lost, start lost, frameshift, in-frame deletion,
  insertion or duplication, delins), up to the first change that ends the protein, and the worst
  names the class. Several changes are written as HGVS lists them in cis,
  `p.[(Ser74Arg);(Cys135Ter)]`. Named as one change, a haplotype's coding sequence would make two
  missense changes far apart one delins spanning everything between them, and a missense change
  before a stop gained an in-frame indel: on chr21 that would change 51 haplotype descriptions in 34
  of the 85 genes the 26 haplotypes change, 8 in class (KRTAP13-2's stop gained among them).
  Selenocysteine codons keep their reading when an in-frame change moves them. Stop-lost
  extensions are written `extTer`.
* **gl1-seq Genome** with genes: a genes track in Browse (exons, coding parts, strand, density when
  zoomed out, a row of residues under their codons at base resolution), gene symbols and ids in the
  locus box with suggestions, a click on a gene for what each shown haplotype does to it; a Genes
  tab with a map of every gene of the sequence by strand, marked where the shown genomes change a
  protein, a gene list to search across the assembly, filter by biotype or change and order by
  position, symbol, consequence or protein length, and a gene's page: description and links,
  transcripts and tags, exons with the shown genomes' edits on them, the protein, numbered and
  compared with UniProt residue by residue, each haplotype's consequence with its HGVS change, a
  plot of the changed residues along the protein (three groups, by colour and by shape, with a
  table), and FASTA of the protein, coding sequence, transcript, gene region and the shown
  haplotypes' proteins. Tools gains a translator: six frames of the window (reference or a
  haplotype), of a transcript, or of a pasted DNA or RNA sequence, in any NCBI genetic code, Met and
  stops marked, open reading frames listed with their FASTA. Compare names the gene and part of it
  (coding, UTR, splice site, intron) each site lies in. The page reads only a gene's exons to
  translate it, and only a haplotype's edits near them.
* **Checks**: the browser's genes engine (a port of genes.py) is compared with Python's on every
  designed gene and haplotype (`genome/ui/check.py`) and, on chr21 with RefSeq and UniProt, on all
  707 transcripts' proteins and all 18,382 transcript and haplotype consequences of the 26
  haplotypes, with the exons-only reading giving the same answers; the 206 proteins read from their
  trees equal UniProt's, and 190 of the 212 coding genes with a UniProt entry have a transcript whose
  translation on GRCh38 is that entry residue for residue (the gene's page shows where the other 22
  differ). The page is driven through every genes feature on the designed genes,
  whose second haplotype now carries several changes per gene (two missense changes, a missense
  change and a stop, a frameshift restored a codon later, a missense change and a frameshift, a
  synonymous and a missense change, a deletion before a selenocysteine and two changes in one codon).
* **bench/v4: rtg's SDF of each reference is made in the campaign's own work folder.** 4.0 left SDF
  folders beside the references (`~/gsq/ref/*/new.fa.sdf`), and `rtg format` refuses to write into an
  existing folder, so every later campaign's evaluation of calls against full recomputation and
  against the GIAB truth (`rtg vcfeval`) stopped before it began: 4.1's E1 has none, and 5.0's pilot
  printed four `PILOT WARNING ... calls accuracy (rtg): Try '--help' for more information` lines.
  Exactness checks were not affected. A running 5.0.1 campaign gets its E1 evaluations by moving
  those folders aside (GO.md B8); no restart is needed.
* **Tests**: 415 (`python3 -m unittest discover -s tests`).

## 5.1.0

Whole genomes on chain (`genome/`, `gl1seq/genome/`). The engine is unchanged: it is still 5.0.1,
the build the 5.0 campaign runs, and nothing under `engine/` or `bench/` changed.

* **Contracts (Solidity 0.8.28)**. `GenomeStore` keeps gl1-seq v3 objects as the code of data
  contracts (SPEC §12's loader) at CREATE2 addresses salted with their ids, computes every id from
  the bytes, checks leaf and page framing, and stores a node only over stored children one level
  below with the lengths it records, so every stored object heads a complete tree in chain state;
  `getMany` returns a batch of objects in one call. `GenomeRegistry` holds curated assemblies (an
  ASSEMBLY record tree and a list of per-sequence layers) and public genomes (a manifest: per
  sequence and haplotype, the DELTA record tree against the reference and the id of the result),
  open sequence registration, curators, withdrawn or superseded status and an assembly's list of
  layers, both set by the entry's curator or the owner (an entry's records are fixed once added).
  Runtimes 4.9 and 10.1 kB.
  Canonical form is checked by readers, not on write: about 66 gas a base for the reference with its
  layers, against 251-293 for GsqStore's verify-on-write.
* **The preparer** (`genome/prepare.py`): FASTA and phased VCFs to every object (reference trees,
  soft-mask and overview layers, normalized per-haplotype deltas, manifests), the registry's
  entries, and the transactions in order (`plan.jsonl`, with gas estimates and calldata hashes),
  run on `gl1seq.genome.onchain`, a Python mirror of both contracts that keeps their storage word for
  word; it writes a genome pack (every object and entry, read lazily by the browser) and the state
  (`state.json`). VCF rules follow bcftools consensus (GT order for unphased genotypes, overlapping
  alleles skipped) and every skip is counted.
* **Tests**: `tests/test_genome_evm.py` runs a plan on the compiled contracts in revm and compares
  every storage word, CREATE2 address, data contract code, registry view and event with the mirror,
  every refusal with its error, the registry's roles, and every gas figure with its estimate (at
  least the gas used; estimates assume a counter's first write where they cannot know);
  `tests/test_genome_prepare.py`: ids, haplotypes equal to the VCF's genotypes as written, VCF
  rules, one delta for two spellings of an indel, the pack, the plan; `tests/test_genome_deploy.py`:
  `genome/deploy.py` over JSON-RPC (deploy, a push stopped halfway and resumed, an entry already on
  chain with other layers or another name, verify against the pack field by field, status
  included). Without solc the EVM tests run the shipped bytecode
  (`genome/contracts/build/GenomeContracts.json`) once its source hashes match the sources.
* **An independent review before release** found, and this release fixes: a pack could run script
  in the page through header fields shown unescaped (every header field is now checked for its type
  and every text escaped; `genome/ui/check.py` opens hostile packs); soft-masked runs were placed by
  the overview layer's leaf lengths, which no id covers (now by the sequence tree's nodes, and an
  overview whose leaves differ is set aside); `deploy.py push` passed over an entry already on chain
  with other layers and `verify` compared four fields of a page of at most 1,000 entries (now every
  field of every entry, by id); `verify.py` took the tree of an insertion stored by reference from
  the pack's header without checking its id; a node over a child at level 255 reverted with a panic
  instead of BadNode; a gas estimate could fall short of a counter's first write; any curator could
  withdraw another curator's entries.
* **gl1-seq Genome** (`genome/ui/`): one HTML file over the JavaScript port. It reads a pack or
  the chain, checks every object against its id, and browses (an ideogram banded from G+C, the
  reference, soft-masked runs, leaves, one row per haplotype of each genome), compares (per-genome
  counts, Ts/Tv, Jaccard similarity, indel lengths, a genotype table, VCF), rebuilds any haplotype in
  a background thread against its recorded id, and offers motif search, composition and k-mers,
  liftover, exports and verified range proofs. A click on a base lists the haplotypes that differ
  there first, with the base's position in each haplotype, in a panel that stays in view (Esc
  closes it); the layout holds at phone width; where a host's security policy forbids workers,
  trees are built on the page's thread instead. `genome/ui/check.py` drives it headlessly on a
  pack and on a revm chain written by `deploy.py`.
* **Measured on GRCh38 chr21** with 13 public genomes (12 samples of the 1000 Genomes panel that the
  GLIMPSE tutorial ships, which covers chr21:16.6-16.8 Mb, and GIAB HG002, 78,263 haplotype alleles):
  16,174 objects, 12.1 MB, 82 transactions, 3.73 billion gas; all 26 haplotypes rebuild to their
  recorded ids in Python and in the browser, from the pack and from the chain.

## 5.0.1

The 5.0 pilot on NA12878 stopped the campaign, as it is built to: the gl1-seq arm's BAI did not
equal `samtools index` of the same BAM. The records and the calling were not the cause; the index
was. Fixed, and the index is now samtools' byte for byte.

* **Bin 0 is sorted before its chunks are joined** (`bai.rs`). On a reference longer than 64 Mb,
  bin 0 (the whole reference) takes the chunks of the 64-Mb bins too small to keep after its own
  chunks; htslib 1.21 sorts that list before joining chunks that touch, and 5.0.0 did not, so a
  chunk that lay before bin 0's last own chunk was absorbed into it and lost from the index (reads
  across an 8-Mb boundary, alone in their 64-Mb bin, out of reach of a region query). The stand-in
  campaign's references are a few megabases long and never have records in bin 0; the human
  references do. Not affected: the BAM's records (checked against full recomputation in every run).
  Affected besides the index: the gl1-seq arm's own calls, which read its BAM through the index.
* **The bins are written in the order of htslib's hash table** (klib khash, as in htslib 1.21:
  where each bin lands, growth and rehash included), so the engine's index is the same bytes as
  `samtools index` writes. Every arm's exactness records `index_bytes_identical` next to the
  criterion `index_equals_samtools` (indexes compared as readers use them), and the report shows it.
* **`bench/v4/check_bai.py`**: the merge's writer on references of human length against htslib.
  It writes a sorted BAM over seven references (three longer than 128 Mb, an empty one, one with
  unmapped records only) with reads across the boundaries of every bin level, long deletions,
  unmapped reads placed at their mates (some at multiples of 16,384), secondary and supplementary
  records and unplaced reads at the end; the engine writes it again with every block compressed
  and with every block copied (engine test `rewrite_bam_from_env`, run on request), and each index
  is compared with `samtools index` of the same file. 5.0.0 fails it on bin 0 of chr1 and chr2;
  5.0.1 passes it byte for byte (pysam's htslib 1.24 here; htslib 1.21 on the campaign machine).
* **Resuming after an engine fix runs again the gl1-seq arms that were not exact** with the earlier
  build (`campaign.superseded_by_build`): their steps are forgotten and the arm runs from nothing,
  the original BAM is mapped again if it was removed, and the earlier result stays in the run's
  record under `superseded` (the report lists it). Exact results, and inexact ones of the build
  that is running, are kept as before.

## 5.0.0

Two accelerations for the next campaign, each exact by construction and checked against full
recomputation in every run, and the adversarial test that found a hole in the first one before
release. Identifiers, objects, proofs and certificates are unchanged; prep's output is
`gl1seq-prep/3` (it adds the zone map), and merge has a new output format.

* **`align/minimap2-sr/5`: local reuse** (`classify --zone-rule local`, the campaigns' default).
  Under `/4` a pair with a candidate the new index stores in a zone was re-mapped whatever that
  occurrence does; on NA12878 under FixItFelix that was 13.2 of the 16.7 million re-mapped pairs
  (4.1 campaign), and 98% of the records re-mapped came back unchanged: their candidates are repeats
  with an occurrence in the 2-kb margin of a mask. `/5` asks where the occurrences lie. prep writes a
  *zone map* (`Z.zmap`): for every zone hash, its counts in both indexes and its zone positions in
  both with their distance from the nearest change. A pair is reused when its changed candidates
  keep their standing in every seed filter that runs, no two anchors can meet at one position, and
  no zone occurrence within reach of a change (2 × read length + band + 2(w + k), 464 bases for
  150-base reads) lies within minimap2's chaining distance (800) of another; or, when that last
  condition fails, by the footprint argument of `/4` when the update adds no anchor. Proof sketch
  in engine/DESIGN.md §2.7; reasons `local_cluster`, `local_standing`, `local_duplicate`,
  `local_long_read`, and `reused_local`, `reused_local_footprint` in classify.json.
* **A position the update does not carry over one to one is a change itself** (§2.7). The first
  form of the zone map measured distances from piece boundaries only; adversarial seed 502 (a
  36,118-bp block duplicated) showed the hole: the second copy's anchors lie far from any boundary,
  the tie-free rule kept a pair whose read now has two placements, and merge stopped on its
  guarantee check ("cannot be moved into the new reference"). Now an old zone position whose k-mer
  the pieces copy exactly once onto a new zone position no other old position maps to is *stable*;
  every other zone position, in either index, has distance 0. Seeds 501-504 (a moved block, a
  duplicated block, a deleted repeat copy, a masked duplicate with substitutions in repeats) are
  exact under both moving rules.
* **Read 2's candidates are taken on minimap2's strand only**, `Q(r1) ∪ Q(rc(r2))`: the strand
  `mm_sketch` sees (4.2.1 took both strands of read 2, a superset); checked against the port of
  `mm_sketch` on the NA12878 read of 4.2.1 and on 6,000 random pairs with homopolymer tails.
* **merge writes the BAM and its index itself** (`--out-format bam --index`, campaigns'
  `merge_bam_output`, default on; DESIGN §4.5). An old BGZF block whose records come out unchanged,
  together and in order, is copied as it is; the other records go into new blocks compressed by
  the engine's deflate encoder (`deflate.rs`, each member inflated again and compared before it is
  written); the BAI is built as `samtools index` builds it (`bai.rs`). Before, `samtools view -b`
  compressed every block again: 4,730 of the 6,200 CPU-seconds after the re-mapping on NA12878
  under FixItFelix. On the chr21 stand-in: 4.5 s instead of 12.3 s (masks, 73% of the blocks
  copied) and 10.0 s instead of 14.1 s (rearrangement, 94% of the blocks new), the decompressed
  streams identical to samtools' output byte for byte and the indexes those of `samtools index`.
  Every arm's exactness now includes its index against `samtools index` of the same BAM
  (`index_equals_samtools`, `evaluate.index_check`).
* `bench/v4/dryrun_rule.py`: prep and classify (no aligner, no merge) on a campaign's own data,
  under each zone rule and moving rule, with the share of pairs each re-maps by reason next to the
  campaign's run: the gain of `/5` on real data, measured before a campaign.
* **The stall guard no longer takes a step that runs many short programs one after another for
  stalled.** It compared the CPU of the processes alive at two moments an hour apart; when a long
  program ended in between, the sum fell, and a step such as E7 (200 adversarial updates: one step
  of 10-15 hours on the mini PC) would have been stopped after its first hour. Found when the
  stand-in's smoke stage, slowed by other work on the machine, ran past an hour. The sum now
  includes the CPU of the children each process has reaped (`/proc` cutime and cstime), so it only
  grows while the step works; tested both ways (`tests/test_v4_runner.py`).
* `bench/v4/recheck_arm.py` holds a lock on its output folder: a second recheck with the same
  `--out` refuses to start instead of removing the first one's FIFOs.
* The 5.0 campaign has its own configuration, work folder, sort scratch and tmux session
  (`~/gsq/v50.json`, `/data/gsq/v50`, `~/gsq/sorttmp/v50`, `gsq50`).
* Checked before release: the engine's 44 unit tests; the Python tests; adversarial seeds 501-504
  and the smoke's two cases exact under both moving rules; a chr21 stand-in campaign with 5.0's
  defaults (smoke, pilot, original analysis, E1 on four updates, E6's two successive corrections):
  every gl1-seq arm exact, record for record and call for call, and every index equal to
  `samtools index`'s. Re-mapped there: 4.3% under the masks, 7.0% under scattered substitutions
  (33.1% in 4.2), 30.4% and 26.8% under indels and the rearrangement (tie-free); old blocks
  copied: 73% (masks), 93% (substitutions), 6% (rearrangement), none under indels (every position
  after an indel moves). E6's second correction copies the blocks of the first one's engine-written
  BAM.

## 4.2.1

A correction to the alignment classifier found by the 4.1 campaign, and a tool to check it on a
campaign's own data. Identifiers, objects, proofs, certificates and file formats are unchanged.

* **Read 2's candidate minimizers are taken on both strands.** minimap2 -x sr reverse-complements
  read 2 before sketching it (pe_ori FR), and `mm_sketch` treats the two ends of a sequence
  differently: its first-window case writes the copies of the minimum of the first w − 1 k-mers
  before the w-th is compared. The engine's candidate set covered that case only at the start of
  the strand it read (read 2 as given), so it could miss a minimizer minimap2 emits at the start
  of its own strand, which is the 3′ end of read 2. On NA12878 (4.1 campaign, E1 rearrange) read 2
  of pair `A00296:43:HCLHLDSXX:3:1621:27444:32268` is a 32-base insert, the adapter and a 26-base
  poly-G tail; minimap2's strand starts with poly-C and emits the poly-C minimizer, which seeded
  both of the read's tied placements (chain scores 25 and 25: chrX:17,737,423, unchanged, and
  chr1:204.4M, in a moved piece). The classifier saw no moved minimizer and reused the pair; full
  re-mapping flipped the tie to chr1. Both rules' merged BAMs differed from record 52,029,086 of
  761,718,891 (the pair, missing at chr1 and present on chrX, shifts the comparison to the end of
  the autosomes); every call was identical. The engine now uses `Q(r1) ∪ Q(r2) ∪ Q(rc(r2))`
  (`kmer.rs` `pair_candidates`); the tests check the pair's set against the line-by-line port of
  `mm_sketch` on minimap2's strands, on that read and on 6,000 random pairs with homopolymer tails
  at either end. On the chr21 stand-in (real reads) it re-maps 116 more of 590,205 pairs (25,527
  instead of 25,411) and stays exact. engine/DESIGN.md §2.1, §2.3.
* `bench/v4/recheck_arm.py`: re-runs one gl1-seq arm of a campaign's update with this engine (the
  arm's logged pipeline, outputs under `--out`) and compares the merged BAM with the full arm's BAM
  kept aside (`--full-bam`), record for record; it reports the verdict, the first difference and
  the re-mapped pairs against the campaign's run. Checked end to end on the stand-in (masks: exact).
* 4.2.0 must not be used: it has the 4.1 classifier.

## 4.2.0

Every 3.x and 4.x identifier, object, proof, certificate, receipt and file format is unchanged;
`align/minimap2-sr/4` is 4.1's. 4.2 calls variants many tiles per bcftools run, at finer tiles, with
the records each tile gets alone.

* New semantics `call/bcftools-mpileup/5` (engine/DESIGN.md §3.1): the tiles of `/4`, called many
  per `bcftools mpileup -R` run instead of one per process. On NA12878 (4.1 campaign, 25-kb tiles)
  process start and index loading were 0.56 h of the full arm's 0.96 h of calling, and about 60% of
  gl1-seq's. Stock bcftools carries two annotations of indel records (BQBZ, MQSBZ) from one region to
  the next, so a batched tile could differ from the tile called alone (2 + 2 of about 1,250 tiles on
  the chr21 stand-in, in those two fields only; about 3,200 tiles identical once they were set
  aside), and the random generator that samples columns deeper than 255 bases (htslib
  `errmod_cal`) is seeded once per process. `bench/bcftools_gsq`: bcftools 1.21-gsq-b1, built by
  `bench/home/tools.py` beside the stock build, starts every region of `-R` from a new process's
  state (the scalars `bcf_call_combine` leaves behind set to zero, the generator seeded again with
  mpileup's seed); called with one region it is bcftools 1.21 byte for byte.
* Tiles of 5 kb by default (`tiles_mean`; 4.1: 25 kb): with process starts gone a tile costs
  nothing, and gl1-seq calls only the tiles near a change (NA12878 under the FixItFelix masks:
  30,776 of 116,414 tiles at 25 kb, 30% of the genome).
* Batches: tiles of one parity in the tile list (no two tiles of a run touch), about 6 runs per job
  slot, at most `call_batch_max` (4,000) tiles each; `vcf-assemble --batches LIST` reads the runs'
  VCFs (every record in one of its run's tiles, a tile's records contiguous, every called tile in
  exactly one run, one header).
* Checks: every original analysis (the pilot's first, within its first hour) calls a keyed sample of
  `call_batch_control` (2,000) tiles, and up to `call_batch_control_deep` (1,000) of the tiles with a
  record of raw depth over 255 (where the generator samples), again one per process with stock
  bcftools, and stops the campaign if any differs, line for line, from the batched calls
  (`tile_control` in the results);
  `check` stops a campaign with `call_batch` on and no gsq-b1 build; the tiling control also
  compares the two tilings' VCFs, every field.
* The campaign is 4.2's own: `~/gsq/v42.json`, `/data/gsq/v42`, sort scratch `~/gsq/sorttmp/v42`,
  tmux `gsq42`; tiles `REF.t5000.tiles`. Downloads, references and minimap2 indexes are reused; a 4.0
  or 4.1 campaign's files are left as they are.
* Diagnostics for the next rule: the gl1-seq arm passes `--reasons` to classify and merge, and the
  merge report tallies, per reason a pair was re-mapped for, the re-mapped pairs, those with a record
  that changed in some byte and those with a record that changed as the caller sees it (`by_reason`;
  a report table). On NA12878 under FixItFelix, 4.1 re-mapped 34.1 million records of which 628,068
  changed: this says which rule re-maps the unchanged ones.
* `bench/v4/clinical.py WORK --bed GENES.bed [--clinvar clinvar.vcf.gz]`: each arm's differences from
  full recomputation's calls (missing, extra, other genotype), how many fall in the given genes (e.g.
  GIAB's medically relevant genes) and at ClinVar sites, and which of those ClinVar calls pathogenic.
* `stop_campaign.py --after-update NAME`: stop once one E1 update of the main sample is done (every
  arm and the call evaluations), e.g. to hand the machine from a 4.1 campaign to 4.2 after 4.1's
  fixitfelix comparison.
* With 4.1.3 patch 1 (dense updates' prep without the vanish sets) and `go.sh` starting tmux again
  when a new session fails while the last one closes ("server exited unexpectedly").
* Checked on the chr21 stand-in (every stage, from a clean work folder, batched calls throughout):
  every gl1-seq arm exact (alignments in order, every call field) in the pilot, E1 (four updates,
  both moving rules), E2, E3, E4, E5, E6, E7 and the smoke test; the tile controls 0 of 300 tiles
  differing (7,027 records); audits 0 of 72,048 pairs differing; the merge's per-reason tallies in
  every result (e.g. sparse substitutions: 195,635 pairs re-mapped for a touched block, 1,393 changed).
  The stand-in's bcftools-gsq is emulated (pysam, one run per region), so it tests the plumbing and
  exactness, not the speed of batching, and its tiles reach no column deeper than 255 bases: the
  first real gsq-b1 build and its deep tiles are checked by the campaign's own tile control.
* Version 4.2.0 (engine and Python package).

## 4.1.3, patch 1

* Fixed: `prep` built align/minimap2-sr/4's near set and vanish map for every update, and for the
  genome-wide (dense) updates they hold most of the genome's hashes: 30 GB for major-snv on the
  32-GB mini PC, and more than it has for major. A dense update (zones over `dense_cutoff`) is full
  recomputation by plan, so nothing reads them: its prep now runs with `--no-vanish` (4.0's sets and
  memory), and `prep --no-vanish` no longer builds the near set either.

## 4.1.3

* Fixed: `compare-pairs` (read-level accuracy of the inexact arms) compared references by their index
  in each file's header, not by name. CrossMap writes its @SQ lines in name order (chr1, chr10, chr11,
  ...), so on a whole genome every read off chr1 counted as placed elsewhere: the 4.0 campaign's
  CrossMap-on-BAM read figures (about 91% "placed elsewhere", in E1 and the pilot) measure the header
  order, not CrossMap, and are not results. References are now compared by name (a hash of it),
  whatever their order (`gl1seq-compare-pairs/4`; caches of /3 are rebuilt). Every other comparison
  was unaffected: calls are compared by name, gl1-seq's exactness requires identical headers, and
  LevioSAM2 and region re-mapping write full recomputation's order (the chr21 stand-in, with one
  sequence, could not show it).
* Version 4.1.3 (engine and Python package).

## 4.1.2

* `check` stops a campaign that would run out of disk: less than `min_free_gb_work` (350 GB) free
  for the work folder or `min_free_gb_sort_tmp` (70 GB) for the sort scratch (their sum when both
  are on one disk), and warns below 500 GB; a step that runs out of space fails and the campaign goes
  on without it, losing days. `bench/v4/GO.md` B3 gives the peak and what can be freed.
* `clean_old.sh` keeps the 4.1 campaign's sort scratch and work folder too (it removed every sort
  scratch but 4.0's), and refuses to run while either campaign holds its lock.
* Version 4.1.2 (engine and Python package).

## 4.1.1

Running 4.1 on the machine of a 4.0 campaign, after its E1, with 4.0 kept to be resumed
(`bench/v4/GO.md` B). The engine and every result format are 4.1.0's.

* `bench/v4/progress.py CONFIG`: where a campaign (4.0 or 4.1) stands: whether it runs, the stages
  done with their times, the step running now, each E1 update with its arms; `--stage e1 --quiet`
  answers by its exit status.
* `bench/v4/stop_campaign.py CONFIG [--after STAGE]`: stops a campaign cleanly, now or once a stage is
  done. campaign.py and every process it started are stopped by PID (the lock's PID, checked to be
  that campaign's campaign.py; its descendants from /proc), and its run.sh goes on to write the
  report and the results archive, as after any stop; the campaign resumes with `go.sh --resume`.
  `stop_campaign.py ~/gsq/v4.json --after e1 && bash bench/v4/go.sh` hands the machine from 4.0's E1
  to the whole 4.1 campaign unattended.
* `check` refuses to start while another campaign runs on the machine (any held `DATA/*/campaign.lock`:
  4.0's, the 3.3 data stages', another configuration's), since every arm is timed.
* A 4.1 campaign writes none of a 4.0 campaign's files: tiles are always named by their mean
  (`REF.t25000.tiles`; the tiling control's `REF.t250000.tiles`, no longer 4.0's `REF.tiles`), and a
  minimap2 index (`REF.v4.mmi`, shared by both) is reused as it is when it is complete (the size its
  header and buckets imply, as minimap2 2.28 writes them), `-x sr`'s, of the reference's sequences
  in order and not older than the reference; otherwise it is built beside it and renamed, so that a
  build cut off never leaves a partial index.
* `pack_results.sh` names the archive after the work folder (`gl1seq-v41-results-…`,
  `gl1seq-v4-results-…` for a 4.0 configuration).
* Version 4.1.1 (engine and Python package).

## 4.1.0

Every 3.x and 4.0 identifier, object, proof, certificate, receipt and file format is unchanged; the
engine's outputs are the same files. 4.1 re-maps far fewer read pairs and calls far less sequence
after an update, from a fresh original analysis.

* New semantics `align/minimap2-sr/4` (engine/DESIGN.md §2.5-2.6, THEORY Proposition 25). `/3`
  re-maps every pair with a minimizer stored in a zone; most such pairs are repeats one copy of which
  the update changed, and come back unchanged. `/4` reuses a pair whose minimizers the new index
  only lost in a zone (`prep` now writes the near set `N.hset` and the vanish map `V.vmap`: lost
  hashes with both counts and their old-zone positions) when the original mapping's own report
  shows the lost anchors could not have mattered: counts that stay on their side of minimap2's
  thresholds, and either no chain kept for alignment (nor the chain of the re-chaining test) in an
  old zone with no order-dependent sort or parent read, or lost anchors too far apart to chain.
  On the chr21 masks stand-in: 4.3% of pairs re-mapped instead of 23.9% (3.2% of pairs change; no
  reused pair differed from full re-mapping). `classify --zone-rule vanish --foot SAMPLE.foot`
  (`--unreported BITS` for the pairs a previous step of a chain re-mapped); `--zone-rule block` is
  `/3`. `classify --reasons FILE` writes each pair's reason (diagnostics); `classify.json` reports
  them all. Pairs the rule reuses are audited at their own rate (`--audit-vanish-fraction`, the
  campaign's `audit_vanish_fraction` 10⁻³, ten times the general audit): `audit_vanish.bits`, and
  merge reports their differing pairs apart (`merge.json` audit.vanish; E8 pools them into a bound
  for the rule).
* New reporting build minimap2 2.28-gsq-ht4 (`bench/minimap2_ht`: `apply_ht_patch.py` applies it by
  default, `--ht3` and `--ht2` the earlier layers; `minimap2-2.28-gsq-ht4.patch`). Besides ht3's
  tie bits it writes, on each pair's first record, `hf:B:I`: five more bits (the re-chaining pass
  ran; a seed selection by count; ties among more than 64 regions; a stale parent slot after a drop;
  tied chain ends of more than 64 that share an anchor on their backtracking paths) and the spans of
  the chains that went on to alignment and of the re-chaining test's chain. With its tags removed
  its output equals stock minimap2's (the chr21 stand-in's 590,205 pairs, byte for byte), at the
  same speed as ht3 (the path bit is found from the backtracking forest's roots, in linear time).
  The ht3 harnesses pass on it, the tied-ends harness is flagged by the new path bit in both orders,
  and two new harnesses remove anchors or a dropped candidate: `removal_ends.c` (693 of 2,070
  configurations change a chain, every one flagged; with the tied ends on separate paths none
  changes and the bit stays clear) and `removal_parent.c` (a child's fate changes with the removal of
  a dropped sibling, flagged by 16384). `classify` has unit tests for every decision of the rule.
* `original-tee` reads the report, removes `hf` with `ht`, and writes `SAMPLE.foot` (footprints:
  per pair a few varints, about 19 bytes on the stand-in; `engine/src/foot.rs`).
* Calling tiles: mean 25 kb instead of 250 kb (`tiles_mean`), in every arm. On NA12878 under
  FixItFelix the changed records touch 83% of the genome at 250 kb and 25% at 25 kb. Tile files are
  named by their mean (`REF.t25000.tiles`), so campaigns of different tilings never share one.
  The original stage's tiling control calls the original BAM again at 250-kb tiles, timed: the report
  states what the finer tiles cost a full arm (process starts per tile) and gives gl1-seq's speedups
  against a full arm without that cost as well (`tiling_control`, `speedup_coarse_full`).
* Campaign: the original analysis runs minimap2-ht4 (`tools.minimap2_ht`; `setup.sh` builds it when
  missing; `check` refuses a campaign whose reporting build is not ht4 unless `zone_rule` is
  `block`, and runs the report's harnesses on that very build, once per binary). The gl1-seq arm
  uses `/4`. E6 passes each step's re-mapped pairs on as unreported, and the footprints only past a
  step that keeps coordinates (they are positions on the original reference). E7 and the smoke
  stage run both rules; the report shows the vanish reasons. A 4.1 campaign has its own
  configuration, work folder and tmux session (`~/gsq/v41.json`, `/data/gsq/v41`, `gsq41`), so a
  4.0 campaign's files are left alone. GO.md covers a new machine from scratch (x86-64; arm64 with
  minimap2's NEON build, and setup goes on without a competitor bioconda lacks for the CPU). The
  runner wakes when a process exits (a pidfd per process) instead of polling every 50 ms, so tiled
  calling loses no time between tiles in any arm; a step with one part file per tile records their
  count and bytes, not each file.
* Validated before release: the chr21 stand-in campaign, every stage (check with the ht4 harnesses,
  smoke, references, plans, pilot, the original analysis with both controls, E1-E7, E9, report), and
  seven kinds of adversarial update (mask, substitutions, indels, move, duplication, deletion,
  mixed): every gl1-seq arm equals full recomputation record for record, under both moving rules
  where coordinates move; no audited pair differs (72,048 pooled, 15,357 of them reused by the
  vanish rule); full recomputation's BAM and VCF are identical at every thread count. The
  stand-in's times come from a two-thread machine with pysam-wrapped tools and are not results.
* Version 4.1.0 (engine and Python package).

## 4.0 (draft standard; reference implementation alpha)

Every 3.x identifier, object, proof, certificate and receipt is unchanged, and so are the normative
core, the conformance vectors and the ports. 4.0 adds an engine that runs certified reuse at
whole-genome speed and a benchmark that compares it with full recomputation and with the tools
people use for the same job, under one resource rule.

**4.0.0a1: the engine, two restated semantics, and the campaign.** No new dependency (the engine is
Rust with its standard library only; Python keeps every proof).

* New: `engine/`, the `gl1seq` binary (engine/DESIGN.md). Certificates are verified once per update
  in Python (`gsq engine-export`, `gl1seq/engine.py`) into a plan bound to them by SHA-256; the
  engine reads the plan and does the per-sample work: `prep` (block and moved minimizer sets from
  both minimap2 indexes), `classify` (per pair, reuse or re-map, streaming the pairs to re-map to
  minimap2 through FIFOs), `tag`, `merge` (kept records moved into new coordinates and re-mapped
  records in samtools' order, regions, audits), `tiles`, `call-plan`, `vcf-assemble` (with call
  audits), `original-tee` and `sidecar-build` (what the original analysis keeps), and the
  benchmark's `compare-bam`, `compare-vcf`, `compare-pairs` (a hash join, no name sorting) and
  `digest`. Every stage is parallel and its output does not depend on the thread count.
* New semantics `align/minimap2-sr/3` (THEORY Proposition 23, DESIGN §2): the read side tests
  candidate minimizers (a superset of what minimap2's `mm_sketch` emits, checked against minimap2's
  own `sketch.c` on 1.56 million sequences) against the hashes the two indexes store in the zones,
  minus those stored more than 5,000 times by both; its reusable set contains version 2's. The
  stationary and tie-free rules carry over.
* New semantics `call/bcftools-mpileup/4` (THEORY Proposition 24, DESIGN §3): calling is defined
  per content-defined tile in both arms (one bcftools process per tile, which removes the
  dependence of a column on earlier columns of the same process and makes calling parallel); a tile
  is reused when nothing the caller reads changed nearby. "What the caller reads" is every fixed
  field, the name, CIGAR, sequence, qualities and the aux fields bcftools 1.21 and htslib read (RG,
  NM, BQ, ZQ, CG): minimap2's s1, s2, rl, cm and similar tags no longer make regions (on the chr21
  masks stand-in, 23 of 84 tiles called instead of 82). A keyed sample of reused tiles is called
  again and compared in every run.
* New: `bench/v4/`, the campaign for the paper (GO.md, README.md): full recomputation, gl1-seq,
  LevioSAM2's paired-end workflow, CrossMap on BAM (made parallel by chunks) and on VCF, and
  FixItFelix-style region re-mapping, on one machine under one resource rule (every program gets
  every thread; one sort memory budget), from one original analysis; exactness record by record
  (by digest once the full arm's files are removed), read-level accuracy by kind, rtg vcfeval
  against full recomputation and GIAB; replicates with bootstrap intervals, the planner, a cohort,
  thread and coverage scaling, successive corrections, 200 adversarial updates, pooled audits; a
  smoke stage that stops the campaign if this machine's tools do not reproduce full recomputation.
* New in the campaign: a `pilot` stage (every arm and every evaluation of every E1 update on a
  keyed 1% subsample, before the days of runs; a gl1-seq arm that is not exact stops the campaign);
  the original analysis' control (stock minimap2 and sort on the same 30× reads: the baseline for
  what gl1-seq adds to the original analysis, and a record-for-record check that the tie-reporting
  build changes nothing but its tags); per-program CPU per step, and the aligner CPU a gl1-seq run
  re-spends against full recomputation's; `compare-pairs` format 3 (reads that differ by FLAG, such
  as the proper-pair bit the caller reads, apart from those that differ in mate fields or TLEN
  only; reads in one file only counted); `compare-vcf` format 2 (record-level concordance: identical,
  same genotype with other fields differing, another genotype, missed, extra; for SNVs and other
  variants); `figures.py` (the paper's figures as SVG, standard library only) and `PAPER_PLAN.md`.
* Fixed, from an independent review of the engine and the campaign (no input was found where the
  semantics as implemented claim reuse and full recomputation differs; these are the problems found):
  * classify could stop the pipeline for good: each of its three FIFO writers held up to 1 MiB, so
    with mates of different lengths and few pairs re-mapped, minimap2 waited for r2 data held in one
    writer while the other blocked (reproduced with minimap2 2.28; also the ordinal stream with
    `-t 1`, or reads longer than minimap2 reads ahead). The FIFOs are now written batch by batch
    with no buffer of their own; the review's three cases, and 2×450-bp pairs, finish.
  * A kept pair whose mates a move reverses (a mate in a moved block, the other beyond it) made
    merge stop: TLEN was moved by the difference of offsets and a sign change refused. TLEN is now
    recomputed as minimap2 computes it (also in the Python reference, `translate_sam_record`).
  * Out-of-order pieces: their input ranges are merged before records are looked up (nested
    ranges from copies were missed, and merge stopped on its order check), and the in-order run is
    the heaviest in bases rather than in pieces (less held in memory).
  * classify fails if a worker thread fails or any pair read was not classified (a failure in the
    last batch went unnoticed).
  * Name-fingerprint and tie files are read straight into their final vectors (the peak was twice
    their size while minimap2 loads its index); tag's queue of ordinals holds only what it read.
  * The campaign: a resumed campaign keeps every arm whose run and evaluation finished (it re-ran
    them, and an arm whose intermediates were gone was then recorded as an error); inputs a failed
    arm still needs (original analyses, cohort reads, E6's chain) are kept until it succeeds; arm
    outputs are removed through their steps' markers; a failed gl1-seq check (engine exit status 3:
    an audit, a binding or an invariant) is recorded as not exact and stops the pilot; a control
    that differs from the original BAM stops the campaign; the stall detector needs 1% of one core
    over an hour (a process polling for a file no longer hides a stall); E8 counts each audited
    trial once (replicates, thread counts, subsamples and the pilot repeat trials); every result
    records the engine build, and the report says when results come from more than one; before each
    arm, inputs that fit in half of the memory are read through once and the CPU is let cool, so no
    arm starts warmer or with more cached than another; LevioSAM2's intermediate files are removed
    once read.
* Fixed: the report's planner heading (a literal percent sign in a format string stopped the
  report whenever E9 had rows).
* Tested: on a chr21 stand-in (590,205 pairs; masks, a rearrangement, scattered indels, sparse
  substitutions; stationary and tie-free rules) every gl1-seq BAM and VCF equalled full
  recomputation; call audits and alignment audits found no difference; `tests/test_engine_export.py`
  covers the plan exporter.

**4.0.0a1 patch 1 (benchmark only; the engine and gl1-seq are unchanged).**

* Fixed (on the mini PC's pilot): the rtg evaluations never ran. A VCF was compressed and indexed
  as one two-process pipeline, whose processes start together, so the index was built before the
  compressed file existed; the two now run one after the other. The stand-in had no rtg, so this
  path had not run before.
* Fixed: rtg needs an indexed truth VCF and the GIAB download has no index; the campaign writes an
  indexed copy in the work folder (`truth/`), leaving the download as fetched. A failure there is
  recorded (`truth_error`) instead of stopping the update.
* Changed: the pilot evaluates its calls against the main sample's truth set too, so the whole rtg
  path runs before the campaign (its F1 at 1% coverage checks the pipeline, not accuracy, and the
  report does not show it).
* Tested: the pilot, E1 and the report on the chr21 stand-in with a stand-in for rtg that checks
  its inputs as rtg does (BGZF files, an index newer than its file, an output folder that does not
  exist); `setup.sh` sets rustup's default toolchain when none is set.

**4.0.0a1 patch 2 (benchmark only).**

* Fixed (on the mini PC's pilot): rtg refused CrossMap's lifted VCF. CrossMap 0.7.4, lifting a
  deletion with two ALT alleles, shortens REF to one base, drops the ALT that now equals REF and
  keeps the genotype (REF CAA, ALT C,CA, GT 1/2 becomes REF C, ALT CA, GT 1/2: allele 2 no longer
  exists). Every arm's VCF now passes one check before rtg, the same for all: such records are left
  out and counted (`calls_accuracy.<arm>.rtg_input`), so they count as calls the arm did not make.
* New: full recomputation's calls against themselves (`calls_accuracy.full.vs_full`). On the pilot,
  gl1-seq's calls, identical to full recomputation's record for record, scored F1 0.9999 against
  them; the self-comparison shows that value is rtg's ceiling on these calls, not a difference. The
  report says so under the E1 table and lists the records left out.
* Changed: an rtg evaluation is redone when one of its inputs changed (sizes and times recorded
  beside it), and so is the checked copy of a VCF.
* Tested: `tests/test_v4_evaluate.py`; on the stand-in, a CrossMap-style record planted in one arm's
  VCF is left out and counted, and a stand-in for rtg that refuses such records, as rtg does,
  evaluates the rest.

## 3.3 (draft standard; reference implementation alpha)

Every 3.2 identifier, object, proof, certificate and receipt is unchanged, and so are the
normative core and the conformance vectors, so the Go, C++ and JavaScript ports need no change
for 3.3's objects (the JavaScript port's version string follows the release; 3.3a5 changes where
their FASTA readers, and gsq's, end a record's name). 3.3 adds certified reuse of the results
computed from sequences, with the evidence for it, and fixes the sequence-collection digests.

**3.3.0a6: the whole-genome smoke run finds two more bcftools dependencies, at deep columns.** Identifiers, objects, proofs and certificates are unchanged; the normative core, the conformance vectors and the ports are untouched. No new dependency.

* Found: on the mini PC's smoke run (the whole GRCh38 reference, NA12878's first 2 M pairs, every update
  and rule), alignments were equal to full re-mapping in every run, and calls in every field for
  fixitfelix+major-snv, major-snv and major (stationary), but not for fixitfelix (7 records, chrUn_KI270438v1
  104,352-104,448: the same records, counts and depths, other RPBZ, BQBZ, SCBZ, VDB and QUAL) or rearrange
  (both rules; 19 records near the chr3 centromere, 93,470,371-93,470,549, one of them missing). Every one is at
  a column covered by 61 to 329 reads at 0.2x (collapsed repeats; tens of thousands at 30x). Two mechanisms in
  bcftools mpileup and htslib 1.21, read in the source and reproduced with pysam's bcftools
  (`bench/b31_deep_columns.py`):
  the per-file depth cap (`-d`, 250 by default; htslib `bam_plp_push`) skips the reads that start at the
  current column once more than 250 are held, so which reads count depends on their order in the BAM among
  reads that start at the same position, and at a region's start on reads outside it; and above 255 bases
  `errmod_cal` keeps a random 255 for the genotype likelihoods, from one generator seeded once per process,
  so such a column's PL and QUAL depend on its bases' order and on every earlier such column the process
  computed (B31: QUAL 117.3 against 120.3 for the same 400 reads in two tie orders; 132.3 against 103.3 for
  the same BAM called from the chromosome's start and from a region). The merged BAM held exactly the full
  BAM's records, but `reuse-merge` wrote the kept old records first and the re-mapped ones after, so a
  stable coordinate sort put ties in another order than full re-mapping's.
* Changed: `reuse-merge` writes the merged SAM in the old SAM's read order, each re-mapped read's new records
  where its old ones were (`--order input`, the default; refused with a message when the new SAM holds the
  re-mapped reads in another order, or the old SAM a read's records apart; `--order appended` is 3.3a5's
  layout). reuse-reads' bottom-k audit sample, which comes after the other pairs, is put in its place too.
  With a stable sort (samtools sort: a stable radix sort per block, blocks merged by input position) the
  merged BAM is then full re-mapping's record for record and in order, ties included. Same output for any
  number of workers; as fast as before (17.8 s against 17.7 s for a million pairs, 60% re-mapped; tests).
* Changed: declared semantics `call/bcftools-mpileup/3` = /2, plus: both arms call with no depth cap (`-d
  2147483647`); a sequence whose regions hold a column covered by more than 255 reads, in the merged
  alignments or the old ones (over the same regions, or the whole sequence when its coordinates moved), is
  called whole, as full recomputation calls it (`reuse-calls --whole-sequences`); and the call audit leaves
  out windows holding such a column, whose calls no region call reproduces (`reuse-calls --audit-skip`; the
  old calls are kept there). The whole-genome kit counts these columns with samtools depth (the "deep
  columns" step, part of the reuse arm's time) and redoes a call made with other options, its parts too.
  Cost: less of the calling is reused where changed regions meet deep repeats; alignment reuse is unchanged.
* Fixed (before release, after an independent review of the change): an audit read whose records lay both
  before the bottom-k tail and in it lost the earlier ones while every check passed (the tail now covers only
  the records from where it starts; any other placement is refused); the tail is read only for a bottom-k
  sample (a sample drawn by fraction comes in input order and needs no memory); an old SAM holding a kept
  read's records apart is refused in read order (more runs of one name than reads); a new SAM that lacks or
  adds a re-mapped read is refused as such, not as another order; a call's marker is removed before the call
  is redone; deep columns are counted with deletions (`samtools depth -J`), so that the count bounds the
  bases of indel candidates too. Tests for each.
* Fixed (on the mini PC's second smoke run): a Bloom-filter block set read back from the block cache had no
  number of hash positions (`reuse.block_from_arrays` never restored `KmerBloom.k`; the cache did not
  record it), so the first update whose cached block set is a Bloom filter (fixitfelix+major-snv) failed
  with "'KmerBloom' object has no attribute 'k'". No run had read a cached Bloom filter before: the
  stand-ins' block sets are exact arrays. The cache now records it, and a 3.3a5 cache reads with the
  default (8) that built it (a test).
* Measured (3.3a6, on the mini PC): the smoke stage, run again, passed: merged alignments and calls equal to
  full recomputation in every field for all seven update-rule runs, 5 to 8 sequences per run called whole, in
  2.9 h; NA12878's original 30x analysis then took 6.9 h (mapping 5.6 h, sorting 38 min, indexing 4 min, calling
  38 min with no depth cap). The 30x comparisons, the biological readout and the cohort are running (bench/RESULTS.md,
  "Whole-genome campaign on one machine"; transcribed from the console log until the run's JSON records are added).
* Fixed (on the mini PC, before its full runs): `keep_old_sam`, `keep_merged_bam` and `keep_name_sorted` set in
  campaign.json now reach wg_reuse.py; 3.3.0a5's campaign.py wrote them as false whatever the settings said, so
  a campaign could not keep the original alignments' SAM for updates added later (a test covers it). New:
  `fetch.py` prints a progress line every 30 s during a download (megabytes so far, of how many, and the rate):
  on the mini PC the first run looked stalled during the reference download and was stopped by hand. There
  EBI sent 0.3-0.4 MB/s over one connection, which puts the campaign's roughly 140 GB of downloads at days:
  `fetch.py` now takes 1000 Genomes files (the CRAMs and the CRAMs' reference) from their copy on AWS Open Data
  first, checks each CRAM against the MD5 in EBI's index, fetches any large file over 8 connections at once
  (byte ranges written in place), refuses at once a source that does not hold the file (HTTP 4xx, the AWS
  copy's zero-byte placeholders for the phased panel, a different MD5) and goes on to the next (2 tests).
  Listings are read the same way (an index file from its AWS copy, then EBI over HTTPS, then the address given),
  and a listing no source answers no longer stops the others: on the mini PC EBI answered 404 for a 30x sequence
  index that the AWS copy holds (a test). `go.sh` starts the campaign in a tmux window where Ctrl-c does
  nothing (stty intr undef): on the mini PC a Ctrl-c pressed to leave the window stopped the run twice;
  `tmux kill-session -t gsq` stops it on purpose, and `tail -f ~/gsq/campaign.log` watches it safely.
  Changed: the major-allele updates take their sites from the 1000 Genomes 30x call set's sites-only annotated
  VCFs (3,202 samples, NYGC joint genotyping; chr1-22 and X) on AWS Open Data, keeping FILTER PASS, one ALT,
  REF and ALT in ACGT and AF > 0.5, instead of the phased panel, which comes only from EBI (under 1 MB/s from the
  mini PC, about half a day; AWS holds only placeholders of it). The phased panel stays in sources.json as
  `panel_sites_phased`. The files are read one process per chromosome (a test).

**3.3.0a5: after the seventh external review — files that define a computation bound by content, read groups never waived, a dependency found in bcftools, and the whole-genome campaign on one machine.** Identifiers, objects, proofs and certificates are unchanged; the normative core and the conformance vectors are untouched, and the ports change in one place only, with gsq: where a FASTA record's name ends (below). No new dependency.

* Fixed: two caller runs with different files defining the computation passed as checked (the review:
  a diploid and a haploid `--ploidy-file`, the merge succeeded with the old diploid genotype), because
  command lines are compared with file names removed. Options that name such files (bcftools mpileup
  `-G`/`--read-groups`, `-S`/`--samples-file`; call `--ploidy-file`, `-S`/`--samples-file`,
  `-G`/`--group-samples`; `binding.SEMANTIC_FILE_OPTIONS`) are now compared by content: the original
  analysis' manifest records each file (`gsq manifest make --file caller-file=PATH`), the new run's file is
  read, and the SHA-256 must agree; otherwise `reuse-calls` refuses. The result lists the bound files.
* Fixed: `--unchecked-tools` skipped the SAM read-group check (the review: SM:SAMPLE_A's records merged
  under SM:SAMPLE_B's header), against the documented promise. Read groups are compared before anything
  else and never waived, as VCF samples already were. The docs say plainly that program lines are metadata
  the programs wrote: binding catches mistakes and mismatched files, it does not prove which executable ran.
* Found: bcftools mpileup writes INFO/MQSBZ and INFO/BQBZ on indel records from the last SNV candidate
  before them. It computes these two tests for SNVs only and never resets the stored values for indels
  (`bam2bcf.c`, `bcf_call_combine`; 1.21 to 1.24 and the development code), so an indel record depends on
  an earlier site at any distance, which no guard band bounds. The campaign's chr21 stand-in (20,000 pairs,
  low depth, so SNV candidates are sparse) found one indel record in each of its four dense-update runs
  differing in these two fields only; alignments and every other field were equal. B20's comparisons, at
  higher depth, were unaffected. Both arms of the whole-genome kit now remove the two fields from indel
  records after calling (`strip_stale_indel_fields`, default true; a `##gsq_caller=` header line says so):
  declared semantics `call/bcftools-mpileup/2` (THEORY §14.7, claim 52; SPEC §15). With it every call of
  every update and rule of the stand-in equals full recalling.
* New: `bench/home/campaign.py` and `GO.md`, the whole-genome study as one resumable command for a
  32-GB, 20-thread machine (`go.sh` sets the machine up, runs the tests and checks, and starts it in tmux,
  `--resume` after a stop; `run_campaign.sh` starts the days of runs only after day 0 and the smoke run pass;
  one campaign per work folder, under a lock that a power cut releases): check, tools, fetch, fastq (samtools
  collate | fastq from the 1000 Genomes CRAMs), updates, smoke (the whole reference with 2 M pairs, every update and rule, audits, stock minimap2
  against the ht3 build, projected hours), run (NA12878, five updates), bio, long (B28 with 30 seeds, B30 to
  16 M pairs), cohort (four more samples with the block cache, cleaned up after) and report; each stage's
  status and time in `WORK/campaign.state.json`. The stand-in on B20's chr21 data (a downloads folder with a
  lock file, two CRAMs of B20's pairs, HG002's chr21 truth, a GTF and a synthetic panel; pysam's samtools and
  bcftools) ran every stage end to end, run again from scratch for the release: all 7 smoke runs and 8 run
  rows equal full recomputation in every field, audits found nothing, and stock and ht3 minimap2 were
  identical; a container restart cut it off mid-mapping, and the same command finished it.
* New in `wg_reuse.py`: the full arm mapped and sorted in one pipe (`pipe_full`, no SAM file: the baseline
  as a production pipeline runs it); audits in every reuse arm (`audit_bound`, `audit_windows`), a
  difference recorded as a result rather than stopping the run; successive corrections (`"after"`: the
  reuse arm starts from the previous update's merged outputs, stationary rule); each step's peak memory of
  its whole process tree (sampled from /proc), bytes written and disk growth, and its standard error kept;
  minimap2 index parameters read from both indexes' headers (`MMI\2`, w, k, b, flag) and a pair built
  differently refused; calls compared by streaming; intermediates removed as soon as their last reader is
  done (the re-mapped pairs' FASTQ after mapping, the merged SAM after sorting, the re-mapped SAM after
  reuse-regions); a step redone when one of its inputs changed after it finished.
* New: `bio_readout.py` (the biological readout: partner regions of the masked false duplications found by
  mapping the masked sequence to the corrected reference; recall and precision against a truth set, or calls
  gained and lost across a cohort; genes named from a GTF), `tools.py` (the outside programs from their
  published sources, archives hashed and unpacked with tarfile's data filter, the ht3 harnesses run on the
  build), and in `make_updates.py`: successive updates (`A+B`), a rearrangement scaled for short references,
  each certificate read back and verified with its size and times recorded, `updates.json` merged across runs
  (`--force` rebuilds), FASTA written through one translate (a genome in minutes).
* Fixed (runbook, from the review): the block cache was named after the sample, so a cohort never shared it
  (now one per update and rule); resumed steps restore their time and memory from the markers; `fetch.py`
  checks each transfer against the announced length, removes a broken one with its new directory and retries
  in a fresh one, and does not read a listing again once its files are pinned in the lock.
* Fixed (before release, from an independent review of the kit): calls made by `bcftools mpileup | bcftools
  call` in one pipe under pipefail, with each chromosome's standard error kept (no uncompressed BCF on disk);
  memory measured as the process tree's proportional set size (`/proc/PID/smaps_rollup`), which counts pages
  that processes share once, where summed resident sizes counted them in every process; downloads resume
  where they stopped (HTTP Range, up to five times) and EBI's FTP trees are read over HTTPS; the 1000 Genomes
  panel parsed once for all major-allele updates (a cache keyed by the files' hashes); BED files read with
  any whitespace (FixItFelix's `duplicated.bed` is space-delimited: 24 intervals, 2,032,012 bases), the panel's
  chrX file matched; a resumed run does not ask again for the space its finished original analysis needed;
  the re-mapped pairs' FASTQ counted in the reuse arm's bytes; a lift-over arm whose input BAM was removed
  after its update is skipped and says so; a cohort sample that fails no longer stops the others, and `all`
  goes on after a failed stage (up to the smoke stage the first failure still stops; the report is written
  whatever happened); the smoke stage's block cache removed once it passes; bcftools jobs from the machine's
  cores (4 to 16); build headers looked for in the multiarch include directories too.
* Fixed in gsq (same review): `reuse-reads`' Bloom filter capped at 2^36 bits (8 GiB; a fuller filter only
  sends more pairs to re-mapping), and a block cache loaded without a copy of its arrays.
* Changed, in gsq and the three ports alike: a FASTA record's name ends at the first ASCII whitespace byte
  (space, tab, vertical tab, form feed, carriage return), which is what samtools faidx, minimap2 and BWA call
  the sequence; before, only a space ended it, so a header such as `>chr1<TAB>AC:CM000663.2` gave a name that
  no aligner's SAM file carries, and every reuse step refused the files. Sequence ids never involve names;
  an assembly id changes only for a FASTA file with such a header (the NCBI analysis sets separate fields
  with spaces and are unaffected). `gl1seq.fasta.header_name`, Go `ReadFASTA`, C++ `gsq_id`, JavaScript
  `parseFasta` and the Studio's import dialog (its own parser now follows the rule); tested in each, and the
  JavaScript cross-check fixture gained a record whose name ends at a tab (90 checks; the suite 9,301, all
  passing). An independent check found the four readers agreeing byte for byte on 34 files of edge cases
  (tabs, vertical tabs, form feeds, inner and trailing carriage returns, bytes from 0x80, \x1c-\x1f, empty and
  whitespace-only headers).
* Manuscript: the novelty stated as the combination (verifiable transformations, explicit composable
  conditions, execution reports, models of the input a program actually reads, conservative fallback and
  audits), with prior work on BWA's read-order sensitivity (Firtina and Alkan 2016), Bowtie 2's read-keyed
  randomness and BWA's documented replacement of ambiguous bases cited; the audit bound described as this
  run's read-pair rate under the keyed sample (the call windows test the caller, they do not bound wrong
  variants); planner v2's evaluation as retrospective (in-sample defaults choose right in 22 of 22 yet take
  1,444 s, 2.9% above always re-mapping: perfect choices save about 145 s and deciding costs about 185 s);
  the bcftools finding; the campaign; BWA's contract as a benchmark workflow gsq does not yet enforce.
* Tests: 320 pass under Python 3.13, and the 252 that apply without the optional EVM tools pass under Python
  3.10 (Ubuntu 22.04's); the Go and C++ ports pass their suites and the JavaScript port its 9,301 checks.
  `tests/test_home_kit.py` (31 tests) covers the campaign's helpers and its lock, make_updates.py end to end on a small
  reference with a successive update and the panel cache, fetch.py's broken transfers (removed, or resumed over
  HTTP ranges) and pinned listings, step measurement (process-tree memory with shared pages counted once,
  accepted exit codes, inputs that changed), index parameters, streamed VCF comparison, BED files with spaces
  and the removal of the stale indel fields. The dry run on B20's chr21 data (3.3a5, calls piped): outputs
  equal, reuse 27 s against 50 s, 421 of the full calls' 814 indel records carried one or both stale fields.

**3.3.0a4: after the sixth external review — complete and identity-preserving merges, execution bound to each file, a certified default for moving coordinates, an independent review of the tie report, reuse contracts on a second aligner, a planner that counts fixed costs, whole genomes within 48 GB.** Identifiers, objects, proofs and certificates are unchanged; the normative core, the conformance vectors and the ports are untouched. No new dependency.

* Fixed: `reuse-merge` accepted a new SAM file whose second mates were missing (the review removed all
  27 of 300 and the merge succeeded with 573 records instead of 600). Both inputs and the merged file are
  now checked in the passes the merge makes anyway (`SamCheck`, SPEC §15 "Structure of the alignment
  files"): pairs or single reads and not a mixture, one primary record per read and mate, first and
  second mates forming the same multiset of names, every primary record's mate fields (RNEXT, PNEXT,
  0x20, 0x8, TLEN) equal to its mate's own, compared as an order-free sum of keyed hashes, and every
  secondary or supplementary record belonging to a read with a primary record. The output is written to
  a temporary file renamed only when every check passes. `tests/test_intermediates.py` damages each.
* Fixed: `reuse-calls` wrote an old genotype under another sample's name (the review: SAMPLE_A's 0/1
  under SAMPLE_B's header). Sample columns must be equal, names and order, or declared the same with
  `--rename-sample OLD=NEW` (recorded); `##INFO`, `##FORMAT`, `##FILTER`, `##ALT` and `##fileformat`
  must agree, and so must the caller's version and options. The check found the same mistake in our own
  B20 files: the original calls name the sample after the BAM file (bcftools' default without a read
  group) and every later call names it SIM, so the merged calls of B20's end-to-end test (3.3a3) carried
  old genotypes under the new name (the same simulated individual there, and calls equal in every field,
  but exactly the case now refused); `b20_timing.py audit` calls the original with the sample named.
* Fixed: the alignment audit compared each sampled pair's records in file order, which is the
  aligner's order only when the old alignments are its own output. With a coordinate-sorted old file
  (B20's, as most pipelines keep them) it reported every pair whose records sort the other way —
  14,957 of 29,956 audited pairs, none of them different — and failed the run. Found by measuring what
  the audits cost on B20 (`b20_timing.py audit`). Records are now compared per read as multisets, like
  every other comparison of alignments here, and the same run's audit finds 0 of 29,956 different
  (rate below 1.0 × 10⁻⁴ at 95%); `tests/test_intermediates.py` audits the same pairs with each
  pair's records in both orders. The audit figures of B24-B28 come from the benchmarks' own
  comparisons and are unaffected.
* New: execution binding (`gl1seq.binding`). `reuse-merge` and `reuse-regions` refuse SAM files from
  different aligners, versions or options (normalized: file names, threads, output and diagnostic
  options do not count), with different read groups, or processed differently after alignment (programs
  that leave records unchanged are ignored; any other must be the same in both files); the aligner must
  lie in the declared semantics' domain (minimap2 `-x sr`, `-k` equal to the declared k).
  `--unchecked-tools` accepts files whose program lines cannot be compared, never different samples, read
  groups or definitions, and the result says so.
* Changed: certificates that move coordinates now use rule **stationary** by default (THEORY Proposition
  22, *certified*): a pair is moved only when none of its k-mers occurs in a piece copied to another
  position, so every candidate keeps its coordinates and minimap2 computes the same anchor array, hence
  the same output, whatever steps consume orders. Rule tie-free (the stationary pairs plus those whose
  tie report is clear; *reported*) and rule unique (*assumed*, refuted) are explicit choices
  (`--moving-rule`); a condition that a run cannot settle is not assumed: tie-free on files without the
  ht3 report is refused.
  The reuse record states the rule's condition (`"moving_rule_condition"`).
* New: an independent review of the tie report. A reviewer given minimap2 2.28's source and the patch,
  but not the argument, found three order-consuming steps the ht2 report missed (a parent read from a
  slot that in-place compaction had overwritten, in `mm_select_sub` and `mm_select_sub_multi`; chain
  ends of equal score left by an unstable radix sort in an order set by other loci, in
  `mg_chain_backtrack`; pairing candidates with one sort key, in `mm_pair`) and two edge cases (pairing
  keys overflow from 2^30; an inversion's MAPQ taken from its neighbours). Version
  2.28-r1209-gsq-ht3 flags each with a condition that no order of the tied candidates changes (bits 64,
  128, 256, 512, 1024), since the report is read from the old run and must cover the new one; the C
  harnesses in `bench/minimap2_ht/harness` for the three missed steps fail with ht2 and pass with ht3
  (below), and with the tag removed the output equals stock minimap2's. B27's published results (ht2)
  are kept as they were run.
* New: the harnesses' results are recorded (`run_harnesses.py --json`; `results/minimap2_ht_harness.json`):
  with ht2 the four programs for the missed steps (the stale parent in `mm_select_sub` and in
  `mm_select_sub_multi`, the backtracking order over 34 configurations, the pairing keys) see the outcome
  change with the order of the tied candidates and no bit set; with ht3 every case is flagged in both
  orders. The fifth program prints the pairing key, which loses its sequence from 2^30 (ht3 sets bit
  512 and gsq refuses the report on sequences that long); the inversion case is unreachable with `-x sr`.
* New: `b28_adversarial.py identity`: with the ht tags and @PG lines removed, the ht3 build writes the same
  SAM as stock minimap2 2.28, byte for byte, in 20 of 20 comparisons (5,240,143 records: B28's three
  references, old and under each of the five certificates, with both libraries, and 500,000 of B20's
  pairs on both chr21 references); every mapped record carries the tag.
* Changed: the aligner's domain includes an index of one part, an assumption of Proposition 22: `-I`
  (8 G bases by default) at least the reference's length, or the files are refused (an index built
  beforehand with `-d` keeps its own `-I`, which the program line does not show).
* New B28: an adversarial search for counterexamples to the moving rules: three synthetic references
  built to make ties (a repeat family, segmental duplications, tandem arrays, a satellite), each with five
  certificates that move coordinates and two read libraries (one with overlapping mates). Moving every
  pair the k-mer test allows left 76,761 of 1,172,612 pairs different from re-mapping; rule unique left
  349 of 782,729 (refuted again); tie-free with ht2's bits 0 of 729,437; tie-free with ht3 0 of 720,494;
  stationary 0 of 305,355; stationary or tie-free 0 of 859,430. Every differing pair had a k-mer in a
  moved piece and a bit that matters.
* New: B27 rerun with the reviewed report (`B27_OUT=b27_ties_ht3`, `results/b27_ties_ht3.json`): B27's
  development and untouched tests with the ht3 build, adding the stationary rule and its union with the
  tie-free rule (what `--moving-rule tie-free` applies), merged calls under the union. Under the updates
  that move coordinates no rule the certificate or the report supports left a moved pair different:
  development data, stationary 945,393, tie-free (ht3) 2,079,851 and the union 2,250,672 pairs moved;
  untouched data 888,874, 1,344,870 and 1,490,970. The merged calls equalled full recalling in all 21
  untouched tests, the 1% audits found none of 22,359 and 14,738 sampled union pairs different, and with
  the tag removed ht3's output equals stock minimap2's in 20 of 20 comparisons (10,683,618 records). The
  stationary rule moves no real 1000 Genomes pair under those updates (every position of their region
  moves) but nearly every pair on sequences an update leaves in place (58% of the allowed untouched pairs;
  the union 96%). The rerun found two problems in the benchmark's own inputs, both fixed: nf-core's test
  pairs hold names that repeat (4 and 8 pairs, now dropped before mapping, since the structural checks
  refuse them), and a read-set name with a space reached bcftools' `-G` file (paths now use the name with
  spaces replaced, and `b20_reads.py` refuses whitespace there).
* New: reuse contracts (THEORY §14.9): reuse of a program's output is a contract C ⟹ P(R′, x) =
  T_Δ(P(R, x)) whose conditions are each *certified* (decided by gsq from the certificate and the
  files), *reported* (stated by the program about its own run), *assumed* or *audited*; execution
  information moves a condition up that list.
* New B29 and `bench/bwa_nk`: the contract derived from BWA-MEM 0.7.19's source and tested. With no
  change of reference, re-mapping a keyed 10% subset alone gives other records than mapping every pair
  together for 483 of 9,985 pairs with stock bwa (its ties follow a read's ordinal in the input) and for
  none with the name-keyed build (0.7.19-r1273-gsq-nk1). Under B20's certified update, merged alignments
  equal full re-mapping only with the name-keyed build, the insert size fixed (`-I`), and the block set
  extended by bwa's reference model: `bwa index` replaces every ambiguous base with a pseudorandom one
  drawn in reference order, so the masks re-drew the 1,611,364 later replacements, 1,208,385 of them to
  another base, and bwa's reference changed
  where the certified one did not. gsq reproduces bwa's index (`pipeline.bwa_effective`, equal to bwa's
  `.pac` base for base) and blocks reads near every replacement that changed (0 reused and 0 re-mapped
  pairs differ, of 59,962 and 40,038).
* New: `b29_bwa.py pac` checks gsq's model of bwa's reference against the `.pac` files `bwa index` wrote
  for both references of B20: equal base for base (6,621,364 and 7,391,972 ambiguous bases replaced).
* New: planner v2 (`plan_reads_v2`): the aligner's fixed cost (index loading), the re-mapped pairs'
  difficulty (in B26 they took 1.8-2.45 times the average time per pair), the merge step's cost and its certificate
  verification; reuse is chosen only when it wins at the hardest difficulty seen. On B26's 22 measured
  cases, every parameter fitted leaving the case out (`b26_replan.py`): right choices 21 of 22 (v1: 14),
  1,474 s in all (v1 1,769 s; always re-mapping 1,404 s; the faster path every time 1,259 s).
* New: what the audits cost (`b20_timing.py audit`, B20's correction, two runs each, alternating, one
  process per step): `--audit-bound 1e-4` (29,956 reused pairs re-mapped as well) with `--audit-windows 20`
  found no difference (rate below 1.0 × 10⁻⁴ at 95%; 152 old call records recomputed alike) and took
  333 s against 319 s without audits (+4%), against 490 s for full reprocessing.
* B20 end to end again with 3.3a4 (`b20_timing.py e2e`: every check on, `reuse-merge` and
  `reuse-regions --jobs 2`, the original calls naming the sample): the certified update took 279 s
  against 469 s for full reprocessing (medians of three runs; 59% of the time, as in 3.3a3), outputs
  equal (3,931,811 alignment records; 54,574 call records in every field), no command above 895 MB. The
  new checks add 7 s to `reuse-reads` (61 s against 54 s); two workers keep the merge at 34 s. The
  3.3a3 run (264 s against 451 s) is kept beside it (`end_to_end_3_3a3`).
* Scale, for whole genomes on a 48-GB machine: read names as sorted 64-bit hashes (8 bytes per read)
  instead of Python sets; block sets above 10^9 k-mers as Bloom filters (24 bits and 8 hashes per k-mer;
  never miss a blocked k-mer); `reuse-reads --block-cache` shares a block set across a cohort;
  `--max-memory-gb` refuses the /1 exemption's genome-wide counts; gzip FASTQ input; `reuse-merge` and
  `reuse-regions --jobs N` share their passes among worker processes (every check is a count or a sum, so
  the output is byte-identical for any N); under certificates that keep coordinates reused records are
  checked in place instead of rewritten; a large file's SHA-256 is computed once per command. B30
  (synthetic SAM, 125,000 to 1,000,000 pairs, every check on): peak memory stayed at 0.15-0.5 GB, and a
  30x genome (310 million pairs) is predicted at 2.8-3.7 GB, 2.1 h (merge) and 1.3 h (regions) on one
  core, 1.34 and 1.76 times faster with two workers on two CPUs.
* New `bench/home`: a runbook and scripts for whole genomes at home (fetch with SHA-256 locks, each
  download in its own directory; environment check; the three updates; `wg_reuse.py`, both arms command
  by command with equality of alignments and calls; lift-over arms, LevioSAM2 or AirLift or any tool
  given as command steps, lifting the original BAM through one chain file for the whole reference built
  from the verified certificates, with identity chains only for sequences checked to be unchanged, and
  compared with full re-mapping read by read: equal, mapping quality only, placement, mapped in one file
  only, missing). `wg_reuse.py --dry-run` runs every step on B20's chr21 data and is checked on each
  release: merged alignments and calls equal full reprocessing (32 s against 77 s, peak 824 MB), and its
  stand-in lift-over arm, which keeps the old alignments, leaves 2,006 of 100,000 pairs different (826
  in placement, 1,180 in mapping quality only).
* `bench/home`, updated the same evening for runs of days on one machine: `wg_reuse.py` skips a step only
  when its outputs carry the `.done` marker written after the step succeeded (a step cut off by a power
  failure left a partial output that the previous version took for finished), keeps each step's time
  and memory in that marker so that a resumed run reports them, keeps each gsq result beside its own
  output (the previous version wrote one log per step name, shared by every sample and update), writes
  the results after every sample and update, and frees disk as it goes: each update's full-arm SAM
  once its BAM exists (~300 GB at 30x; the previous version kept it), the original SAM after the
  sample's last update, a merged BAM equal to the full one after the comparison, and the name-sorted
  copies after the lift-over comparisons. `sort_tmp` puts samtools' sort scratch on another disk;
  `config_example_32gb.json` is the setting for a 32-GB machine; the runbook lists every file of a
  30x sample and when it is removed (peak about 0.9-1.2 TB).

**3.3.0a3: after the fourth and fifth external reviews — held-out and real reads, assemblies, moving coordinates, an aligner that reports its own condition, untouched validation, audits, executable competitors, a measured planner.** Identifiers, objects, proofs and certificates are unchanged; the normative core, the conformance vectors and the ports are untouched.

*Fifth review (release candidate 1).*

* Fixed: later steps did not enforce the bindings the reuse record holds. `reuse-merge`, `reuse-regions`
  and `reuse-calls` now re-read the record's manifest (refused if its SHA-256 or digest changed), bind
  the old SAM by SHA-256 (the manifest's alignment files, or the file `reuse-reads --old-sam` read),
  require both SAM files' `@SQ` lines to be the old and new assemblies', bind the old VCF to the
  manifest's call files and both VCFs' `##contig` lines to the assemblies, and refuse calls without the
  regions record `reuse-regions` writes (regions BED by SHA-256). Negative tests alter each file.
* Fixed: `bench/reproduce.py compare` passed with nothing compared (an empty result against B25 gave
  exit status 0) and `quick` ignored a failing unit test. Every exact field of the recorded results must
  now be present and equal; an empty comparison, a missing case or field, or a failing test fails.
* Fixed: after `--plan auto` fell back to re-mapping every pair, the result still reported the
  classification's counters (273 reused, 27 to re-map after writing all 300). The planner now decides
  before classifying: first from the certificates' zones and the number of pairs, then, only if reuse
  may pay, from a keyed sample of at least about 2,000 pairs classified against the block set, which the
  full classification then reuses; after a fallback every pair is copied out and the counters say so.
* Fixed: the planner's rate for building the block set was an unmeasured 1e-7 s per zone symbol, 16
  times too low (B20's own update: 1.27 s for 791,154 symbols), so dense updates looked cheap;
  `classify_per_pair` is now B20's no-exemption measurement.
* Fixed: B26 evaluated a modelled decision, with a sample drawn from the already known fraction, rather
  than the command. It now runs `gsq reuse-reads --plan auto` itself on 22 cases, with the original
  analysis' manifest and every command timed: its choices, decisions included (0.01–65 s each), took
  1,769 s in all, against 1,259 s for the faster path every time, 2,061 s for always reusing and 1,404 s
  for always re-mapping; it chose re-mapping in 12 of the 20 cases where reuse loses, but reuse in 8
  where re-mapping was faster, because it counts pairs rather than the time each takes and leaves out
  fixed costs. Reuse was faster than re-mapping every pair in 2 of the 22 cases: the five-mask
  correction and the U2AF1 correction with the simulated pairs, updates confined to a few loci, where it
  re-mapped 28% and 22% of the pairs (146 and 128 s against 210 and 208 s).
* Fixed: `reuse-reads`, `reuse-merge`, `reuse-regions` and `reuse-calls` verified certificates within a
  fixed budget of 50 million symbols compared, which refused B24's dense update when B26 ran the command
  (it needs 54 million); they now take `gsq verify`'s `--max-symbols` and `--max-steps`. `reuse-reads`
  no longer verifies each certificate again when it writes the reuse record, which names the SHA-256 of
  the bytes it verified.
* Fixed: call regions under a certificate with many pieces scanned every piece for every changed record
  (`_image_intervals`), which stalled B25's dense update; `Change.part_images` bisects.
* Audits with a target: `--audit-bound P [--audit-confidence C]` re-maps the smallest keyed uniform
  sample that, with no difference found, bounds the run's rate of wrong reuse below P (29,956 pairs for
  1e-4 at 95%; all reusable pairs when there are fewer, an exhaustive audit), and reports whether the
  target was met. Call audits: `reuse-regions --audit-windows N` adds N random windows outside the
  regions (keyed, recorded) to the caller's work, and `reuse-calls` compares the old calls there with
  the recomputed ones, testing the caller's declaration as alignment audits test the aligner's.
* New: minimap2 states its own condition. B25 found one pair that every record-based rule moved and
  whose records then differed from re-mapping: inside a moved block, its overlapping reads had swapped
  the number of minimizers in their chains, because minimap2 merges occurrence lists with a heap that
  compares positions alone, so two anchors at one position come out in an order set by other loci.
  `bench/minimap2_ht` patches minimap2 2.28 (71 added lines, version 2.28-r1209-gsq-ht2) to write
  `ht:i:N` on every mapped record: the ties whose order decided something (parents and primaries before
  and after alignment, pairing, rechaining, caps on secondary hits, the order of written records) and
  anchors at one position. With the tag removed its output is minimap2's byte for byte. `gsq reuse-reads
  --old-sam old.sam --tie-tags` moves a pair only when its report is clear of the bits that matter
  (1-16, and 32 when a certificate moves or repeats pieces); THEORY Proposition 21 argues that this
  suffices from minimap2's source, with no excepted path. B27: with the tag removed the output is
  minimap2's byte for byte (20 comparisons); on B25's updates that move coordinates every pair whose
  moved records differed (38,552) had reported a tie, and rule tie-free moved 2,167,881 pairs, 83,064
  more than rule unique, none different; frozen and run on untouched data (GRCh38 chr20:1-2 Mb + chr21 +
  chr22, three new updates, four further 1000 Genomes individuals, 600,000 new simulated pairs, the
  nf-core normal and tumour pairs), under the two updates that move coordinates, moving every pair the
  k-mer test allowed left 20,084 of 1,545,987 different, every one of which had reported a tie; the
  tie-free rule moved 1,369,772 with none different, and unique placement, exact here too, moved
  1,089,920. In all 21 tests the merged calls under the tie-free rule equalled full recalling in every
  field; mapping with the report took as long as minimap2 (wall-time ratio 1.00, `b27_overhead.py`).
* `gsq reuse-reads --manifest` takes the old reference's sequence ids from the manifest when the FASTA
  file has the SHA-256 the manifest records, instead of recomputing them (5-10 s per run).
* B24 now uses the 3.3a3 default (`align/minimap2-sr/2`) and keeps the exemption rule as an ablation
  whose reused pairs are compared too: 2,905,483 reused pairs over the nine tests, none differing from
  full re-mapping, merged calls equal in every field; the exemption reuses 8,125 more pairs (at most
  0.41% of a read set); every pair the exemption reused was exact too.
* B20 end to end (`b20_timing.py e2e`): both workflows command by command, sorting and indexing
  included, three runs each, with peak memory and the files kept: full reprocessing 451 s (map 213, sort
  and index 34, call 204) against the certified update 264 s (median of three), outputs equal, no
  command above 922 MB.
* B22x completed: executable replay certificates for prolly-style trees (w = 2, 4) and the AMST over the
  same leaves, built by the generalized splice engine and verified by replay; the compact certificate is
  1.5–2.3 times smaller than the prolly-style ones for point edits, 1.1–1.5 times for slices and moves,
  and 3–5% larger for dense updates; prolly-style replay is 0.80–1.10 times the AMST's own.
* Fixed: `bench/reproduce.py tools` asked pysam for `__bcftools_version__`, which pysam 0.24.1 does not
  export, and printed the error instead of the versions (found when an agent tried to reproduce the
  release); its docstring now names pysam 0.24.1, the version the results record.

*Fourth review (3.3.0a3 development builds).*

* Fixed: the report generator dropped B21's sections B-E (a loop variable shadowed the results;
  `bench/summarize.py`), found by the review.
* Fixed: B24's first comparison counted 31-60 re-mapped pairs per real read set as different from full
  re-mapping; they differed only in how minimap2 (four decimals) and samtools (no trailing zeros) print
  the `de` tag. Every record is now compared as samtools prints it from BAM; none differs.
* Fixed: call regions counted a re-mapped read as changed when its records differed only in how a float
  tag was printed and, under a certificate that moves coordinates, whenever its records had moved.
  Records now compare with float tags rounded to 32 bits, as BAM stores them, and old records moved into
  the new coordinates first (`canonical_record`, `changed_records(..., old_map)`); the regions shrink,
  and the merged calls were and are equal to full recalling.
* Changed: the aligner declaration drops its exemption for frequent k-mers. `align/minimap2-sr/2` (the
  default of `gsq reuse-reads` and `reads_to_remap`) blocks every k-mer near a change however often it
  occurs, so it assumes nothing about minimap2's frequency filter and needs no k-mer counts. `--max-occ
  5000` gives `/1`. `gsq reuse-reads` hashes its input and output in the same pass.
* New finding, and a rule for it: minimap2 orders equally scoring chains, alignments and pairings by a
  hash that includes reference positions (hit.c `mm_gen_regs`, `mm_hit_sort`; pe.c `mm_pair`), so moving
  a read's locus can change which of two equal candidates it reports although nothing around the locus
  changed. Under a certificate that moves coordinates, `gsq reuse-reads --old-sam` moves a pair only
  when its placement was unique — every mapped read with MAPQ 60, `s2` = 0 and no supplementary record —
  and re-maps the rest (`pipeline.tied_pairs`, rule `unique`; THEORY Proposition 20). B25: 2,970,774
  reused pairs, 1,064,814 of them moved into new coordinates, merged calls equal in all 12 tests; one
  moved pair differed from full re-mapping (seeds at one position, see the tie report above); moving
  every pair the k-mers allow leaves 38,552 of 2,437,917 different.
* Audits: `gsq reuse-reads --audit f` re-maps a keyed random fraction of the reusable pairs as well, and
  `reuse-merge` compares their moved old records with re-mapping, reports the number differing and a
  one-sided 95% Clopper-Pearson bound on how often reuse differs in this run, and exits with status 3
  when any differs.
* The k-mer count cache (`/1` only) carries a SHA-256 digest of its label and counts and is refused when
  it does not match; it is trusted local state, and a manifest can name it.
* Manifests (`gsq manifest make/check`, `gl1seq.manifest`) and reuse records bind each step's files to
  the reference (names, lengths, ids), the reads, the program and the declared semantics (SPEC §15).
* Assemblies: one single-input certificate per changed sequence, bound by its input id; certificates
  that move coordinates, with reused records and calls moved by their pieces' offsets.
* B23 (`bench/b23_liftover.py`): LevioSAM2's selection rules, implemented from its source because
  building the tool was refused by the benchmark environment, leave 23,275 / 8,359 / 2,818 / 89 pairs
  different from full re-mapping at four settings; CrossMap 0.7.4, run, leaves 38,334 (its proper-pair
  flag and template lengths not counted); certified reuse re-maps 28.2% and leaves none.
* Reproduction: `bench/reproduce.py fetch` (every pinned input, checked by SHA-256), `tools`, `quick`
  (unit tests, B24 and B25 on the real reads and, with the patched aligner, B27 on its real reads,
  compared field by field with the recorded results) and `compare`; a separate agent given only the
  release archive fetched all 27 inputs, each matching its SHA-256 digest, and built the patched aligner
  from the archive's patch, but was not permitted to run the archive's code in our computing
  environment.
* 263 tests.
**3.3.0a2: after an external review of the first 3.3 build.** Identifiers, objects, proofs,
certificates and the reuse decisions of the benchmarks are unchanged.

* Fixed: reuse of k-mer-count semantics read whatever sequences the caller supplied.
  `Service.reuse` (behind `gsq reuse` and the MCP tool `gsq_reuse`) took old and new sequence
  readers without checking that they were the certificate's input and output, so uniqueness could
  be decided about other sequences of the same lengths. A verified `Change` now carries the input
  and output ids; `reuse_check(old_id=, new_id=)` refuses readers whose ids are missing or differ
  (local semantics need neither: they read only the certificate and the records); `gsq
  reuse-regions` refuses SAM files whose `@SQ` lengths do not match the certificate's (a binding
  by length only); `gsq reuse-reads` already refused an old reference that is not the certificate's
  input. Adversarial tests swap in other sequences and alignments. THEORY §14 and SPEC §15 say what
  each kind of semantics must trust.
* Fixed: B22's witness model charged the nodes next to every run of new nodes for any window
  w > 1. A window of at most G_MIN children never reaches across a group start, so an end decision
  reads nothing outside its group; for w > G_MIN the model now charges the parents that hold the
  neighbours' hashes. Prolly-style windows now need 0.87-1.18 times the AMST's estimate for point
  edits and 0.95-1.09 times for slices and moves with w = 2 or 4, and 1.04-1.24 times with w = 8
  (the first build reported 1.4-2.0 and 1.2-1.7 times); the AMST certificate is at most 1.19 times
  the smallest estimate of any content-defined grouping, and index grouping still costs 6.1 and
  11.7 times for a slice and a move. The model is called an estimate, not a bound, everywhere; no
  competing verifier is implemented. B22's strata hold no edits inside N runs, now said.
* Timings as a user meets them: `gsq reuse-reads --kmer-counts FILE` writes the old reference's
  21-mer counts on the first run and reads them on later ones (`KmerCounts.save`/`load`, refused
  unless they count the certificate's input with the same k). `b20_timing.py cache` runs the
  command end to end: 63 s on first use (12 s of it counting, 0.2 s writing the 393-MB cache), 54 s
  with the cache (read in 0.3 s), the same decisions both times; identifying the recipient's FASTA
  copy, which the binding requires, takes 5.3 s of each. The certified path from reads to calls
  takes 193 s, 206 s the first time, against 435 s for full re-mapping and calling, sorting and
  indexing excluded on both sides (the first build reported 187 s, leaving out the counting and
  the identification).
* Related work: AirLift and LevioSAM2, which lift alignments between references, are compared in
  README and the manuscript as the closest prior work; they were not run on the B20 data.
* Wording: false duplications found from CHM13 are candidates (copy number differs between
  individuals) and the ten paired blocks are five events; CHM13's allele is supporting evidence;
  CrossMap lifts intervals whose sequence changed as a coordinate converter should, without saying
  so; and no manifest yet binds each result to its inputs, software and parameters. 240 tests.

**New in the format** (SPEC.md)

* Certified reuse of results (§15, informative): canonical transcript and variant records; five
  reuse semantics (`cds/1`, `protein/1`, `promoter/1`, `uniq/1`, `conseq/1`), each with its
  footprint (the intervals it reads) and structure (everything else it depends on, without
  reference coordinates); the check, so that independent implementations reach the same decisions;
  and two *declared* semantics for programs gl1-seq does not define, `align/minimap2-sr/1` and
  `call/bcftools-mpileup/1`, whose validity rests on stated properties of those programs.
* Applying a certificate (§15): a recipient that holds the inputs builds the output from the
  certificate alone, after checking that each input has the id the certificate names.
* Chain files bound to their certificate (§15): `--chain FILE` also writes `FILE.gsq` (the
  certificate, compact binary) and `FILE.json` (input and output ids, lengths and names, and the
  SHA-256 digests of chain and certificate); `--check-chain FILE` accepts a received chain file only
  if it is byte-identical to the chain regenerated from the verified certificate.
* Sequence-collection digests follow GA4GH seqcol 1.0.0 (§11): the level-0 identifier covers the
  inherent attributes `names` and `sequences` only, and the level-1 digests include
  `name_length_pairs`, the transient `sorted_name_length_pairs` and `sorted_sequences`, checked
  against the specification's worked examples. 3.2 followed the 0.1.0 draft, whose identifier also
  covered `lengths`; that value is still reported, as `legacy_0_1_0`.

**Theory** (THEORY.md §14, claims 22-32)

* Theorem 18 (sound local reuse): a result whose semantics reads the reference only through its
  footprint is unchanged when its structure is equal and every footprint interval of the new record
  is a strict image of the old one under a verified certificate. The check reads no sequence and
  never consults a dependency list from the producer.
* Theorem 19 and Corollary 19.1: outside the k-mers a certificate touches (computable from the
  seams), k-mer occurrences are exactly the images of the old ones, so k-mer-count semantics such as
  uniqueness, whose dependencies span the genome, are reused soundly, and the count changes that
  refused results need come from the seams without recounting.
* Declared aligner and caller semantics, their composition along a pipeline (so one comparison
  against full reprocessing tests every declaration), and what reuse establishes: it transfers the
  validity of an old result and never creates it.

**Implementation**

* `gl1seq/reuse.py`: the five kernels, the reuse checker, touched k-mer sets and count changes,
  with k-mers extracted and counted by vectorized numpy code. `gl1seq/annot.py`: transcript records
  from GTF files (Ensembl, RefSeq, GENCODE). `gsq reuse`, the MCP tool `gsq_reuse` (27 tools now)
  and `Api.reuse`.
* `gl1seq/pipeline.py`: read and call reuse from plain files, with Python and numpy alone —
  `gsq reuse-reads` (the read pairs that must be re-mapped, from FASTQ and the old reference),
  `gsq reuse-merge` (reused and re-mapped alignments in one SAM) and `gsq reuse-regions` (the BED
  regions to re-call, and the guard-widened regions to run the caller on).
* `certify.materialize` and `gsq verify CERT --apply OLD.fa --output-fasta NEW.fa`: build the new
  reference from the old one and a certificate.
* Certification no longer rescans the piece list for each piece: a certificate of 134,865 pieces
  (GRCh38 to CHM13 chr21) took 754 s and now takes 11 s. Certificates are unchanged byte for byte
  (checked against the 3.2 code on random piece tables).

**New evidence** (bench/RESULTS.md, B19-B22; outside programs installed apart and used for
benchmarking only; every input pinned with its SHA-256 in `results/data_manifest.json`)

* B19: every reuse decision of `protein/1`, `promoter/1`, `uniq/1` and `conseq/1` checked against
  recomputation, on GRC false-duplication corrections of chr21 (one locus, five loci), GRCh37 with
  Ensembl 75 to GRCh38 with Ensembl 111 on chr22 in four conditions (nothing, the reference, the
  annotation, or both changed) and 40 simulated structural variants: 196,540 decisions (162,878
  without the identity control), 189,158 results reused, none differing from recomputation; 7,382
  refused, 4,077 of them unchanged. Reuse of uniqueness pays after corrections (0.4 s against 8.8 s
  for recounting chr21) but not across the chr22 assembly revision (18.7 s with the certificate's
  own cost, against 15.3 s).
* B20: a three-arm correction of GRCh38 chr21 (original, five false duplications masked from a BED
  file, the same correction as a certificate) with 1.97 million simulated HG002 read pairs, minimap2
  and bcftools: the certified arm reproduces the masked arm exactly; recall of GIAB variants where
  the false copies hid them rises from 11% to 96% (CMRG 7% to 98%) at unchanged precision; 1,411,639
  read pairs are reused without re-mapping and none differs from full re-mapping; with the caller
  rerun on 27.5% of the chromosome (calls replaced in 14.8%), the merged calls equal the full calls
  in every field. `b20_timing.py` repeats the timed
  steps on an idle machine and runs the command-line tools' code: 193 s for the certified path
  (206 s on first use; 187 s in the first build, which left out the k-mer counting and the
  identification of the recipient's copy) against 435 s for full re-mapping and calling. Injected faults are caught: a recipient's reference
  with one substituted base is refused, a mask one base off gives another id, and deciding reuse
  with the certificate of a different correction, which would keep 24,315 wrong alignments, is
  refused.
* B21: a pilot atlas across GRCh37, GRCh38 and CHM13 (chr21, chr22): certified maps (86% and 91%
  of GRCh38's non-N bases copied from GRCh37 on chr21 and chr22, 79% of CHM13 chr21 from GRCh38)
  and where changes are enriched (duplicated sequence, 3.4- to 6.2-fold); certified lifting against CrossMap with the Ensembl
  chain files, which lifts 29 coding intervals whose bases differ; protein differences separated
  into annotation- and reference-driven parts, and reference-driven ones adjudicated with CHM13;
  false duplications found from CHM13; uniqueness gained by 13 transcripts in 10 genes.
* B22: the AMST certificate against a model estimate of the witness an optimized replay verifier
  must read, for the AMST, prolly-style windows (w = 2, 4, 8) and positional grouping over the
  same leaves; and
  stratified tails (gap edge, low complexity, leaf end, repeat, unique; seven edit types; 200
  certificates per cell) with bootstrap intervals.
* `agc_compare.py` now runs: AGC 3.2.5 stores chr21 and 16 haplotypes in 11.4 MB against 137.7 MB
  and builds 7.5 times faster; gl1-seq extracts 200 random 10-kb ranges in 0.045 s (AGC 0.064 s in
  one call), each with a proof.

**Corrected before release**

* An independent check of the manuscript against the code found that `conseq/1` read the record's
  `start_nf` flag (to tell `start_lost` from `missense:p.M1L`) without having it in its structure, so
  two records differing only in that flag could be reused wrongly; the benchmarks never met such a
  pair. `start_nf` is now part of the structure, and a test changes every record field in turn to
  check that each field an output depends on is in the footprint or the structure. The same check
  found indels across an exon-intron boundary or the CDS start or end labelled `outside`; they are
  now `splice_site` and the new `cds_boundary`. B19 was rerun: its decisions are unchanged.
* B19's first run predated the vectorized k-mer counting, so recounting looked three times slower
  than it is; rerun, reuse of uniqueness still pays after corrections but is slower than recounting
  across the chr22 assembly revision, and README, THEORY and the manuscript now say so.
* B21 counted minimap2's time twice when the alignment was made in the same run (detection 198 s
  instead of 97 s), and reported copied fractions and enrichments with N runs and gap windows in
  the denominators (88% and 93% copied, 7.1- and 5.3-fold enrichment); copied fractions are now
  over non-N bases (86%, 91%) and enrichments over windows outside gaps (6.2- and 3.9-fold).
* The minimap2 declaration's exception for k-mers occurring more than 5,000 times is stated as an
  assumption (minimap2 filters minimizers by their occurrences in its index), and the composition
  claim as one-way: if every declaration holds, the final output equals full reprocessing, so each
  stage is compared on its own.
* Reproducibility: `b20_timing.py regions` recomputes the region-start comparison from the files B20
  leaves, the first run's call comparison is archived in `results/b20_run1_no_guard.json`, the unused
  GRCh37 HG002 truth file is gone from the manifest, AGC is pinned to one thread (its default on the
  benchmark machine), and the fast k-mer test covers every k from 1 to 32. 238 tests.
* An early draft of B20 attributed the few records on which region-restricted bcftools runs
  differed from whole-chromosome calling to history dependence of its Mann-Whitney z-score
  annotations. Probing showed a bounded effect at the start of a restricted region that also
  touches genotypes and other fields (7 of 54,282 merged records without a guard band; 5 of 18,168
  records of restricted runs, 10 to 137 bases after a region start; 1 of 300 low-depth sites
  between runs starting 100 and 3,000 bases before it). The caller now runs on the regions widened
  by a 2-kb guard band whose records are discarded, and the merged calls equal full recalling in
  every field, z-scores included (THEORY §14, SPEC §15).

**Known limits** (stated in README and the manuscript, not claimed away)

* Aligner and caller reuse are tested, not proven: they rest on declared properties of minimap2
  and bcftools (determinism, fixed parameters, bounded windows).
* Reuse is conservative: unchanged results can be refused and are then recomputed.
* Not every repository operation is local yet: a diff loads both versions' skeletons, an edit that
  carries a soft-mask layer reads the leaf list, and an unmaterialized derivation that is edited is
  stored whole.

## 3.2 (draft standard; reference implementation alpha)

Every 3.0 and 3.1 identifier, object, proof, certificate and receipt is unchanged; 3.2 adds an
encoding, interoperability and evidence, and moves the repository onto the splice engine.

**New in the format** (SPEC.md)

* Compact splice certificates (§6.1, binary kind 0x03): letters packed by the leaf codec, output
  objects written as derivations from the certificate's own input objects and letters. Decoding
  gives back exactly the JSON certificate, so verification and its soundness are unchanged
  (THEORY Proposition 6.4). Edits of chr21 take about half the bytes (an SNV: 5.7 kB instead of
  10.8 kB); GRCh38 chr22 as a certified piece table over GRCh37 chr22 takes 2.03 MB instead of
  6.41 MB (GRCh38's own objects: 9.83 MB). The API and CLI write compact binaries; decoders read
  both kinds. Conformance vectors: `binary.compact` (exact decodings) and `binary.compact_reject`
  (29 byte strings every decoder must refuse). A derivation of a few bytes can stand for a 16-kB
  leaf and decoding precedes the walk, so decoders take a bound on the bytes they build from their
  caller (`binary.decode(b, max_bytes)`; the service and the CLI pass their symbol budget,
  50,000,000), and count a derived node's children and a derived leaf's codes before copying them.
  An encoder derives an object only when the decoder's rules rebuild exactly its bytes, and accepts
  exactly the certificates kind 0x02 accepts.
* GA4GH sequence-collection digests of assemblies (§11, informative; seqcol 0.1.0, a draft):
  `gsq seqcol`, `gsq_seqcol`, checked against the specification's worked digest.

**Implementation**

* `Repo.edit`, `edit_view` and `edit_assembly` build every new version with the splice engine and
  derive in-memory skeletons and leaf-aligned soft-mask layers from the splice's level segments; the
  list-copying editor of 3.0 is left to in-memory tools (B6, B10). Ids are those of 3.1 exactly (a
  golden digest over 150 chained states computed with the 3.1 code). At 1 Gb a repository edit
  takes 5.1 ms with nothing cached, against 411 ms for the 3.1 path in the same conditions, and
  12 ms against 73 ms with the old item lists in memory (B13r).
* Certified chain files: `gsq verify CERT --chain FILE --names ...`, `gsq_verify_certificate
  {chain: true}` and `certify.chain_file` write a verified certificate's coordinate map as a UCSC
  chain file (SPEC §9.1, informative), so liftOver, CrossMap and pipelines built on them lift
  through a map whose every block is a proven copy; a duplicated or moved range gets a chain of its
  own (tests/test_chain.py lifts 2,005 intervals through the parsed chains and recovers the
  certificate's strict images exactly).

**New evidence** (bench/RESULTS.md)

* B17: splice certificates against authenticated execution (Miller et al. 2014) of conventional
  canonical trees — fixed 4-kb leaves with 2- or 32-way index grouping, IPFS's balanced layout, and
  the AMST's own content-defined leaves with index grouping — with real provers and verifiers on
  chr21 and the GRCh37 to GRCh38 revision of chr22, and THEORY Proposition 17, a lower bound for
  index-grouped trees under length-changing splices.
* B18: biological case studies with independent curation and criteria stated before computing:
  the certified correction of the GRCh38 false duplication that hides U2AF1 S34F and Q157 hotspot
  mutations (Miller et al. 2022); certified derivations of every protein-coding transcript of chr22
  (Ensembl 111) and of the chr21 genes in the GENCODE subset against Swiss-Prot; and the coding
  sequence a GRCh37 to GRCh38 migration must re-examine, with the GRCh37-derived protein matching
  Swiss-Prot where only the older assembly agrees.
* B13r: repository edits from 1 Mb to 1 Gb, 3.2 against 3.1.

**Fixed before release** (found by the JavaScript port's differential fixture, which compares the
port's compact encoder and decoder with the reference on edited and hand-made certificates)

* The first compact encoder checked a derived leaf with Python's clamping slices, so a certificate
  whose nodes overstate a leaf's length (the walk refuses it) was encoded into bytes its own
  decoder refused. It now derives only from leaves whose claimed span is their real length, under
  the decoder's range and Lmax rules, and writes a malformed certificate's objects as they are.
* Three malformed certificates that kind 0x02 encodes raised untyped errors in the compact encoder
  (a piece that ends before it starts, an output leaf with no pieces, a leaf placed before the
  output's start); they now encode, with no derivations.
* The decoder built a derived node's children before counting them (902 kB of copy operations held
  19 million children before the refusal) and copied a derived leaf's codes before checking Lmax;
  it now counts first, with the same refusals, and honours `max_bytes`.
* SPEC §6.1 said kind 0x03 is always shorter; with nothing to derive it is one byte longer per
  object.

**Fixed after the independent review of 3.2** (an agent that had not written the code, with
probes it wrote itself; each fix has a test or a rerun benchmark)

* Editing a claimed, unmaterialized derivation stored only the edit's new objects and registered
  the result as stored, so a fresh process could not read it; a same-base substitution marked the
  lazy input itself as stored. `Repo.edit` now stores every object of a result whose base is not
  materialized (tests/test_repo_splice.py).
* Decoding work: a 58-kB compact certificate whose derived leaves are worst cases for the leaf
  encoder (8,192 runs each) took 18-35 s before the byte bound refused it. The leaf codec's run
  analysis is vectorized, with byte-identical encodings on 20,000 random segments, and the same
  input is refused in about 2 s.
* Aliases (`refget` and MD5 of a stored sequence) rendered the sequence twice and checked its
  letters one by one: 3.2 s for chr21, now 1.6 s.
* B18, part C: "no CDS base from letters" missed 11 transcripts (APOL4, CSNK1E, GAS2L1) in which
  two overlapping copies stand for a GRCh38 insertion of bases equal to their neighbours. A
  transcript now counts as proven unchanged only if each CDS interval is a collinear copy of one
  GRCh37 interval of the same length: 2,239 of 2,329, not 2,250.
* B18, part B: the third-party loop verified every step but not that the steps chain from the
  chromosome to the protein compared (50 shuffled bundles passed); it now checks the chain (0
  breaks). Three selenoproteins agreed only after UGA codons were rewritten as U outside the
  certified translation; they are reported apart (389 of 420 genes agree, not 392).
* B17 charged the statement (inputs, pieces, output) to the baselines in the plain form and to the
  AMST in the compact form (for the chr22 revision, 3.5 MB against 0.9 MB); every proof is now
  charged the same compact statement. The replay witness of the reference engine includes the left
  spine of each input it starts from, which a witness-minimal engine would avoid; the results say
  so.
* B13r compared a cold 3.2 edit with a warm 3.1 one; cold is now compared with cold and warm with
  warm. B5 timed the reads that build its 1,000 edits together with the edit; it now times the
  edit.
* THEORY Proposition 17 was stated for every proof system. It holds for hash-based proofs (the
  verifier computes the new root, as in authenticated execution and certificates), needs the
  shifted content's entropy and no repeated shifted group, and excludes succinct arguments, whose
  prover still rehashes everything after the seam.
* Manuscript: a citation of the MCP specification supported a sentence about AI agents editing
  sequences; the draft pangenome was described as "hundreds of assemblies" (it has 47 diploid
  assemblies); four references were listed but not cited.

**Claims narrowed** (README, THEORY §0 and the intro, manuscript): authenticated execution of
updates, minimum chunk lengths at least the window, and split/concatenate over locally consistent
parsings are prior work and are cited as such; the B9 near misses show that a context-free check
does not suit chunk rules with a window longer than their minimum, not a flaw of Noms or ForkBase,
which never check chunks alone; AGC extracts intervals of contigs (the distinction is
authentication, not random access); Icefish is cited as ePrint 2026/463 (under revision at USENIX
Security 2026); certificates prove sequence integrity, never biological correctness; full on-chain
costs are stated with every certification cost (an SNV of chr21: 2.42M gas in all, the reference
being stored; its upload: 11.74B).

## 3.1 (draft standard; reference implementation alpha)

Every 3.0 identifier, object, proof and receipt is unchanged, with one tightening noted below.

**New in the format** (SPEC.md)

* Binary encodings of range proofs and splice certificates (§6.1).
* Splice certificates (§9.1): a sequence is proven to be a piece table of canonical sequences —
  an edit, a slice, a concatenation, a duplication or a translocation — from the seams alone,
  without the sequences, a challenger or a challenge window (THEORY Theorem 6).
* Certified receipts (§9.1): a SLICE, CONCAT or APPLY receipt bound to its certificate, or any
  derivation bound to whole-range proofs from which it is recomputed.
* Coordinate maps (§9.1, informative): the piece table of a valid certificate, with output offsets,
  is a liftover that carries its own proof (THEORY Corollary 6.2).
* Verifiable histories (§10.4): a branch's first-parent chain with a certificate for every change
  of one sequence, checkable by a client that trusts only the root sequence (Corollary 6.1).
* On chain: `GsqSplice` certifies SLICE, CONCAT and APPLY receipts of registered outputs in one
  call, final at once (B14).

**Tightened** (a document that 3.0 accepted and 3.1 refuses)

* A TRANSLATE derivation whose `to_stop` byte is not 0 or 1 is ill-formed, so one derivation has
  one receipt id (§9; `GsqOps.output_length_ok` agrees).

**Fixed after an independent adversarial review of 3.1.** The review built 1,110 random piece
tables and 7,909 forged outputs with the right content in non-canonical trees and found no
certificate that the verifier wrongly accepts. It found:

| | Finding | Resolution |
|---|---|---|
| C1 | A certified receipt whose delta inserts a sequence by reference inherited that sequence's tree; a non-canonical one made a non-canonical output acceptable though every receipt input was canonical | Certificate inputs must be exactly the receipt's inputs and the by-reference sequences; bundles carry `input_certificates` (each sequence built from its letters); verifiers return `assumes_canonical` (§9.1) |
| C2 | The witness for Theorem 2(b) changed the symbol one place before the boundary, showing one symbol of context where eight were claimed, and the test it cited did not exist | Corrected witness (change at `s - 8`), and witnesses for every `Lmin` from 1 to 15, checked in `tests/test_splice.py` |
| M1 | Verification work was bounded only by symbols compared: over a run of identical leaves a 40-kB certificate needs 2^44 matches | THEORY Proposition 8.1; verifiers take a step budget from their caller (§9.1); the reference service refuses beyond 4 million steps |
| M2 | Repeated JSON keys were accepted when reading certificates and histories | `certify.loads` refuses repeated keys, NaN, fractions, byte-order marks; the CLI uses it |
| M3 | Assembly member names could repeat, and components disagreed on which record a name meant | Names must be distinct (§7); writers and readers refuse repeats; THEORY §11 states what a member proof cannot show |
| M4 | A coordinate map's negative answers (no image; letters) were described as proven | Only images and input origins are proven (§9.1, Corollary 6.2, docstrings, AGENTS.md) |
| M5 | THEORY claimed a certificate proves which edit was applied; histories accepted a plain certificate for a commit that records its edit script | Wording corrected (a certificate proves its script works); a recorded script now requires a certified receipt for exactly that delta (§10.4) |
| M6 | Theorem 7(ii) mishandled cuts at corresponding places inside a substituted block | Statement and computation corrected; substitution-of-20 values change in the fourth decimal (1.01182, 1.01824, 1.00914) |
| M7 | Stale numbers and a placeholder | Updated from quiet reruns; statistics labelled (median or mean) |
| minor | Letters-only change certificates, optional ids treated as required, unchecked `head`/`root_sequence`, a binary encoder that coerced numbers, untyped exceptions, non-unique TRANSLATE receipt ids, two spellings of one literal (`U` accepted in DNA letters), a history entry carrying both a certificate and a certified receipt (the unverified one could be lifted through; found while porting), lenient `gsq`, `rkind` and range-proof integers, an id of length 0 accepted with any top, empty or oversized objects that encoded to binaries no decoder can read, a certificate without `pieces` that would not encode, a symbol bound applied per proof rather than to a whole recompute bundle (found by the Go and C++ ports), history errors that lost the entry number, wording of Theorems 5 and 10, Lemma 6.1, Proposition 8(a), §0 row 4 and SPEC §12 | All fixed; the first input of a change certificate must be the previous sequence; the encoder parses with the verifier's own parser, and letters must be the profile's spelling of their codes, so decoding a binary certificate gives back its JSON form; every malformed input raises `CertError` or `HistoryError` |

The conformance vectors gained the corresponding accepted and refused cases (SPEC §13), and the
Go, C++ and JavaScript ports implement the same rules.

## 3.0

First draft standard: AMST identifiers, range and path proofs, record trees, deltas, views,
receipts with optimistic claims and one-path disputes, commits, merge, liftover, blame, the EVM
contracts, and the Go, C++ and JavaScript ports.
