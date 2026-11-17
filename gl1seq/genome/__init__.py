"""Whole genomes on chain: the reference in full, every other genome as deltas against it.

`onchain` mirrors genome/contracts/GenomeStore.sol and GenomeRegistry.sol exactly (object words,
storage slots, CREATE2 addresses, data contract codes, events, calldata), `vcf` turns phased VCF
genotypes into per-haplotype canonical edits, `pack` is the file the genome browser reads locally,
and `prepare` runs the whole preparation (genome/README.md).
"""
