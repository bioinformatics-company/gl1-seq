# Security policy

## Reporting a vulnerability

Report vulnerabilities privately, through GitHub's private vulnerability reporting:
**Security → Report a vulnerability** on https://github.com/bioinformatics-company/gl1-seq, or
https://github.com/bioinformatics-company/gl1-seq/security/advisories/new. Do not open a public
issue, pull request or discussion for a vulnerability.

Include what is needed to reproduce it: the release or commit, the component, the inputs (a minimal
FASTA, VCF, object, proof or transaction), what happens and what should happen. A failing test in the
style of `tests/` is the most useful form. If the issue could expose personal genomic data, or
concerns a contract deployed on GenesisL1, say so at the top of the report.

We acknowledge a report within 7 days, keep the reporter informed while we work on it, and agree a
disclosure date with the reporter, normally within 90 days of the report. Fixes are released with an
advisory that credits the reporter, unless the reporter prefers otherwise. We do not run a paid bug
bounty.

## Scope

* The Python package `gl1seq` and the `gsq` command, the Go, C++ and JavaScript ports, the engine
  (`engine/`), gl1-seq Studio and the genome browser (`ui/`, `genome/ui/`).
* The contracts: the Vyper contracts (`contracts/`), the genome contracts (`genome/contracts/`) and
  the commitments registry (`pilot/contracts/`), and the tools that build, deploy and read them
  (`genome/`, `pilot/`).
* The deployments listed in `DEPLOYMENTS.md`.
* The specification (`SPEC.md`): a way to make two different sequences, objects or proofs share an
  identifier, to make a proof verify for content it does not cover, or to learn private data from a
  salted commitment, is a vulnerability of the specification, and is handled the same way.

The GenesisL1 network itself, the explorers and other services that gl1-seq links to are out of
scope; report issues there to their operators.

## What applies to the contracts

Deployed contracts cannot be changed. A flaw in one is fixed by a new deployment, by marking
affected registry entries withdrawn, or both, and the advisory says which entries are affected.
The contracts have not had an external audit; their tests run them in an EVM against the Python
package and the conformance vectors.

Test on a local EVM: the test suite runs every contract in revm (`tests/`). Do not test against the
contracts on GenesisL1 in ways that write state, cost others gas or degrade the network, and never
write personal data to a chain.

## Supported versions

Security fixes are made on the latest release. The identifiers, objects and proofs of a published
specification version do not change; a fix that would change them is a new specification version.

## Good-faith research

We will not pursue or support legal action against research done in good faith under this policy:
research that avoids privacy violations and damage to data, services and other people, that uses only
data and accounts the researcher is entitled to use, and that gives us reasonable time to fix an issue
before it is disclosed.
