# Contributing to gl1-seq

Bug reports, conformance cases, ports to other languages, documentation and code are welcome.

## How

* Open an issue first for anything that would change identifiers, objects, proofs or the
  specification. `SPEC.md` is normative, and every implementation must agree byte for byte.
* Add or update tests. A change to the specification needs vectors in `tests/vectors/`, and the same
  values from the Python package, the Go, C++ and JavaScript ports and the contracts.
* Keep to the style of the code around your change.
* Participation follows the code of conduct, the Contributor Covenant 2.1
  (https://github.com/bioinformatics-company/.github/blob/main/CODE_OF_CONDUCT.md). Report
  vulnerabilities privately, as `SECURITY.md` describes.

## Licence of contributions

What you contribute comes under the licence of the files it changes, as `REUSE.toml` lists: the
Apache License 2.0 for code, CC BY 4.0 for the specification (`SPEC.md`, `THEORY.md`) and CC0 1.0 for
the conformance vectors.

## Developer Certificate of Origin

Sign off every commit (`git commit -s`), which adds the line

    Signed-off-by: Your Name <you@example.org>

With it you certify the Developer Certificate of Origin 1.1 (https://developercertificate.org):

> Developer's Certificate of Origin 1.1
>
> By making a contribution to this project, I certify that:
>
> (a) The contribution was created in whole or in part by me and I
>     have the right to submit it under the open source license
>     indicated in the file; or
>
> (b) The contribution is based upon previous work that, to the best
>     of my knowledge, is covered under an appropriate open source
>     license and I have the right under that license to submit that
>     work with modifications, whether created in whole or in part
>     by me, under the same open source license (unless I am
>     permitted to submit under a different license), as indicated
>     in the file; or
>
> (c) The contribution was provided directly to me by some other
>     person who certified (a), (b) or (c) and I have not modified
>     it.
>
> (d) I understand and agree that this project and the contribution
>     are public and that a record of the contribution (including all
>     personal information I submit with it, including my sign-off) is
>     maintained indefinitely and may be redistributed consistent with
>     this project or the open source license(s) involved.

Sign with the name you are known by; contributions cannot be anonymous.
