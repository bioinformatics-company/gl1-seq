# Governance

gl1-seq is maintained by Bioinformatics LLC and Decentralized Science Labs LLC. This page says how
the specification and the code change, and what users can rely on.

## What is normative

`SPEC.md` is the specification, and `tests/vectors/` are its conformance vectors. An implementation
conforms to a specification version when it reproduces every value in that version's vectors and
refuses every case they mark as rejected (`TRADEMARKS.md`). Where the reference implementation and
the specification disagree, the specification decides, and the implementation is fixed.

## Versions

* **The specification** has versions of its own (draft standard 3.3 at the time of writing; the
  version is stated at the top of `SPEC.md`). Within a version, identifiers, objects and proofs never
  change. A new version adds to the previous one; when it must change something, it says exactly what,
  and the earlier version's vectors keep their meaning.
* **Releases** of this repository are numbered `MAJOR.MINOR.PATCH`, tagged `vMAJOR.MINOR.PATCH`, and
  described in `CHANGES.md`. Each release names the specification version it implements, and comes
  as a source archive with its SHA-256.
* **Deployed contracts** do not change. `DEPLOYMENTS.md` lists them with the sources and compiler
  settings that reproduce their code.

## How changes are made

* Anything that would change identifiers, objects, proofs or the specification starts as an issue
  ("Specification change"). The proposal states the motivation, the exact change to `SPEC.md`, the
  compatibility with earlier versions, and the new vectors. It stays open for comment for at least
  14 days before a decision, which is recorded in the issue.
* An accepted specification change lands with its vectors and with the same values from the Python
  package, the Go, C++ and JavaScript ports and the contracts, in one release.
* Other changes (fixes, performance, documentation, tools) come as pull requests with tests, reviewed
  by a maintainer. Every commit is signed off under the Developer Certificate of Origin
  (`CONTRIBUTING.md`).
* Security issues follow `SECURITY.md`.

## Data on chain

Only open-access data whose donors consented to public release is written to a public chain, with its
licence and source in the entry's metadata. Personal genomic data is never written to a chain, not
even as a difference from a reference; institutions record salted commitments to it instead
(`pilot/`). Chain state is permanent, so an entry is never removed: it is marked withdrawn or
superseded, and readers hide it.

## Licences, patents and the name

The code is under the Apache License 2.0, the specification under CC BY 4.0, the vectors under CC0
1.0, and the deployed Solidity contracts under MIT (`REUSE.toml`). Implementations of the
specification are covered by a royalty-free patent pledge (`PATENTS.md`). The name is governed by
`TRADEMARKS.md`. Contributions come under the licence of the files they change.

## Conduct

Participation in gl1-seq's repositories and discussions follows bioinformatics-company's code of
conduct, the Contributor Covenant 2.1
(https://github.com/bioinformatics-company/.github/blob/main/CODE_OF_CONDUCT.md).
