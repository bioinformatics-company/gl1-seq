# Deployments

The contracts that gl1-seq has deployed on GenesisL1, the data written to them, and how anyone can
check both without trusting this page, an explorer or a node.

## Network

| | |
|---|---|
| Network | GenesisL1, an EVM chain (chain id 29, EVM generation Cancun) |
| JSON-RPC | `https://rpc.genesisl1.org` |
| Explorer | `https://gl1x.com` |

## Contracts

| Contract | Address | Source | Runtime code |
|---|---|---|---|
| GenomeStore | `0x955ee39cCa0E281cb74B672ADe7dbc3ced1E5374` | `genome/contracts/GenomeStore.sol` | 4,888 bytes |
| GenomeRegistry | `0x7380e7787566eb1a2f069aeefb9664abbebae020` | `genome/contracts/GenomeRegistry.sol` | 10,148 bytes |

Both are built with solc 0.8.28+commit.7893614a, `--evm-version cancun --optimize --optimize-runs
200`. `genome/contracts/build/GenomeContracts.json` records the build: each contract's source
SHA-256, ABI, creation code and runtime code. The runtime code ends with the compiler's metadata,
whose IPFS hash commits to the source and the settings:

| Contract | Source SHA-256 | Metadata (IPFS) |
|---|---|---|
| GenomeStore | `92106992d82ed1c1947bec700f10d69bb6efc31b35fb468e773588ed1a405e26` | `QmdSDq6KnXxodnGR2f7P4nGivLohjsrgGqbELyEBcwdvgU` |
| GenomeRegistry | `a5e920378a10ce5249c30011bd176f9afb029fc85f6f233da3884b74e68c13f9` | `QmXt2gJdZvuWP2ysCCGoiwxMRetpGNQ9P2bh9a273Z94BK` |

The registry was constructed with the store's address, which it keeps as an immutable: the four
`PUSH32` slots that the build leaves as zeros hold `0x955ee39cCa0E281cb74B672ADe7dbc3ced1E5374` on
chain. Its owner (`owner()`) is `0x4dd43a38be45670a3FbDF57da1F00f05c9534F6B`, which appoints curators
and, as a curator, adds entries. The store has no owner: anyone may write to it, and it computes each
object's identifier from the object's bytes, so what it holds under an identifier is always that
identifier's content.

The sources are under the MIT licence, as their SPDX lines state, and stay byte for byte as deployed.

## What the registry holds

| Entry | Content | Added (UTC) |
|---|---|---|
| Assembly `GRCh38` | GRCh38 (GCA_000001405.15), the UCSC no-alt analysis set without chrEBV: 194 sequences, 3,099,750,718 bases, and 415 layers: each sequence's soft mask and overview, and the genes (GENCODE 50, HGNC names, UniProt reviewed proteins) | 26 November 2026, by gl1-seq 5.11.19 (`genome/whole_genome.sh`) |
| 12 genomes on `GRCh38` | NA12878, NA12891, NA12892, NA19240, NA19239, NA19238, HG00514, HG00512, HG00513, HG00733, HG00731, HG00732: open-access samples of the 1000 Genomes Project (IGSR), from its 30x high-coverage phased SNV, indel and SV panel of 2022-04-22, chr1-chr22 and chrX | 26-27 November 2026, by gl1-seq 5.11.19 |
| Assembly `GRCh38 chr21 (pilot)` and its 12 genomes | The same reference and samples, chr21 only | 16 November 2026 (`genome/pilot_chr21.sh`) |

Each entry's metadata is canonical JSON on chain: the source files with their SHA-256, the samples'
families, populations and sex from the IGSR pedigree file, consent class, the VCF reader's counts
and filters. The whole-genome entries name the pilot entries they supersede (`supersedes`). An
entry's records are fixed once added; its status (active, withdrawn or superseded) is read from the
registry, and readers hide withdrawn and superseded entries.

Only open-access genomes whose donors consented to public release are written. Personal genomic data
is never written to the chain; institutions record salted commitments to it instead (below).

On 27 November 2026, `genome/whole_genome.sh check` read the whole-genome pack back from the chain
and checked every object against its identifier: 5,197,563 objects, 194 sequences, 1 assembly and
12 genomes.

## Checking the deployment

The contracts' code, with Python's standard library and any GenesisL1 endpoint:

```
python3 -I genome/check_contracts.py
```

```
sources         GenomeStore.sol and GenomeRegistry.sol are the sources the build record names (solc 0.8.28+commit.7893614a.Linux.g++, --evm-version cancun --optimize --optimize-runs 200)
network         https://rpc.genesisl1.org: chain id 29, block …
registry        0x7380e7787566eb1a2f069aeefb9664abbebae020: store() 0x955ee39cca0e281cb74b672ade7dbc3ced1e5374, owner() 0x4dd43a38be45670a3fbdf57da1f00f05c9534f6b
GenomeStore     0x955ee39cca0e281cb74b672ade7dbc3ced1e5374: 4,888 bytes, the build's runtime code
GenomeRegistry  0x7380e7787566eb1a2f069aeefb9664abbebae020: 10,148 bytes, the build's runtime code, the store's address in all 4 immutable slots
both contracts run the code built from genome/contracts/
```

The build from the sources, with solc 0.8.28 (`GSQ_SOLC` or `--solc` names it):

```
python3 -I genome/contracts/compile.py --check
```

The data, object by object: a verified local copy of everything the registry's entries reach,
updated incrementally (`genome/README.md`, "A local copy"):

```
python3 -I genome/mirror.py --rpc https://rpc.genesisl1.org --registry 0x7380e7787566eb1a2f069aeefb9664abbebae020 --out genome.gsqpack
```

or in a browser, reading the chain directly:
`genome/ui/dist/gl1seq-genome.html?rpc=https://rpc.genesisl1.org&registry=0x7380e7787566eb1a2f069aeefb9664abbebae020`.
The gl1-seq Atlas (https://app.gl1-seq.com, https://web3.gl1-seq.com) reads the same registry.

## Salted commitments

`pilot/contracts/GsqCommitments.sol` (8,775 bytes of runtime code, metadata
`Qmdbjm7YBjxBX7dgpDtKjHAwNNLD5dHdJ1ZsTzRU9sypHZ`) is the registry of salted commitments to private
genomic data. Each institution deploys its own, once, with `pilot/commitments.py deploy`, on
GenesisL1 or any EVM chain of the Cancun generation (`pilot/README.md`, section 7). gl1-seq runs no
shared instance.

## The Vyper contracts

The contracts in `contracts/` (`GsqStore`, `GsqAlias`, `GsqCodec`, `GsqDerive`, `GsqHistory`, `GsqOps`,
`GsqSplice`, `Sha512`) are the specification's reference contracts. They are compiled with Vyper 0.4.3
and tested in revm against the Python package and the conformance vectors (`contracts/README.md`).
