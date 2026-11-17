# gl1-seq Studio

A browser app for working with gl1-seq v3 sequences: import, identify, edit, commit, fork,
compare, and prove. Everything is computed in the page by the JavaScript port
(`ports/js`), which reproduces the specification's conformance vectors, so an id shown
here is the id that the Python reference, the Go and C++ ports, and the EVM contracts
compute for the same content.

No server, no Node.js, no bundler, and no third-party code. Sequences never leave the browser.

## Open it

- **Single file.** `dist/gl1seq-studio.html` works when opened from disk (double-click it).
  Rebuild it with `python3 ui/build.py`.
- **From the sources.** Serve the repository root (`python3 -m http.server` in the folder
  that holds `ui/` and `ports/`) and open `http://localhost:8000/ui/`. The browser loads the
  ES modules directly, so an edit to `ui/src` or `ports/js` shows up on reload.

A tab can be opened directly with a bare anchor: `#view`, `#edit`, `#history`, `#compare`,
`#proofs`.

## What it does

| Area | What you can do |
|---|---|
| Import | FASTA files (drag and drop or choose), or pasted letters. The alphabet (DNA, RNA, protein, text) is detected and can be overridden. Lowercase runs become the soft mask. |
| Identity | gl1-seq id of the sequence; view id when a soft mask is present (sequence + mask layer); commit id; GA4GH refget (`SQ.…`) and MD5 aliases; leaves, tree depth, objects, and stored bits per symbol; a strip of the content-defined leaves with the masked spans. |
| View | Page through the sequence (bases colour-coded, soft-masked bases in lowercase) and search a motif with IUPAC codes on both strands. |
| Edit | Describe one or more edits (position, symbols deleted, letters inserted), preview the new version and the leaves it rewrites, then commit with a message, an optional 20-byte author address and `key=value` provenance that is hashed into the commit id. The commit stores the edit script as delta records. **Certify this change** on the preview makes the splice certificate of the edits before they are committed. |
| Branches | Fork a branch from the head or from any commit in the history; switch branches; reopen any version. |
| History | Every commit of the sequence; **Certify this change** on each commit that edited it; **Export verifiable history** of the open branch (or commit). |
| Compare | Pick two commits, see their common ancestor and the edit scripts on each side (each with a Certify button), and lift an interval of an ancestor into a descendant through the recorded scripts. |
| Proofs | Make a range proof of the open version. Verify a range proof, a splice certificate, a certified receipt or a history bundle (made here, by `gsq`, or by any implementation) against the identifiers alone: paste its JSON or the 0x-hex of its binary form, or choose a file (`.json`, `.gsq3`, `.bin`). JSON is read as strictly as the reference reads it (no repeated key, NaN or number with a fraction), and the work is bounded as the reference's services bound it (4,000,000 walk steps, 50,000,000 symbols compared, and a compact binary certificate may decode to no more than 50,000,000 bytes), since a certificate's size does not bound the work it asks for. The verdict comes with the summary (output and input ids, pieces, objects and bytes, symbols compared and walk steps; for a certified receipt the ids it assumes canonical; for a history its commits, certified changes, root and head). Through a verified certificate, receipt or history, lift intervals of an input (of the root) into the output (the head), strictly or loosely, and trace where symbols of the output come from. For a certificate or receipt, **Download chain file (.chain)** writes its coordinate map as a UCSC chain file, as `gsq verify --chain` does: liftOver and CrossMap read it, and every block in it is a piece the certificate proves. They match its names against the chromosome column of your BED or GFF, so the name fields beside the button (one per input, then the output) start from the record name this repository knows for each sequence (the first word of its FASTA header, without a region's range text: `chr21`, on both sides of an edit, as UCSC's own chain files do), or `input0`, ..., `output`; edit them to match your files. A name with whitespace is refused as you type, with the port's message. |
| Backup | The whole repository as JSON (copy it out, paste it back). A restore recomputes every sequence, tree, delta and commit id from the content, so an altered backup is refused. |

## Certificates and verifiable histories

A splice certificate (SPEC §9.1) proves, to anyone who holds only the two sequence ids, that the
new version is the old one with these edits applied and that its tree is canonical. It carries
only the tree objects near the edits, so it stays small whatever the sequence's length.
**Certify this change** builds one with the port (`certify(getObject, editPieces(oldTree,
edits), newTree)`; both trees are in the page), verifies it at once, and shows the result, the
pieces and objects and its size as JSON and in the binary forms of SPEC §6.1: the compact form
(3.2, kind 0x03, about half the plain one for an edit), which `.gsq3` downloads carry, and the
plain one. It can be downloaded as `.json` or `.gsq3`, copied, or opened in Proofs, where an
interval can be lifted through it. The dialog, and every verdict on a certificate, receipt or
history in Proofs, says what a certificate proves (that the sequence is exactly the stated piece
table of the inputs, with a canonical tree) and what it does not (that an edit is biologically
right, or that a lifted interval is homologous). Published as a claude.ai artifact, the page saves files through the host's
`downloads` capability, so the viewer confirms each save, and that host accepts `.json` but not
`.gsq3`; opened from disk, it saves both through ordinary download links.

**Export verifiable history** writes the history bundle of SPEC §10.4 for the first-parent chain
that ends at the open version: every commit with the fields its id hashes (tree, parents,
author, time, metadata), the view of a soft-masked version (sequence and mask layer), and for
every change a certified receipt for APPLY of the delta the commit recorded, carrying a
certificate of the letters of any sequence it inserts by reference, so that each receipt rests on
the previous sequence alone. Whoever trusts the first sequence checks,
without any sequence, that the last one is it with exactly these changes, and lifts intervals
of the root into the head. The bundle is what `gsq history` writes for a repository; `gsq verify`
and this page's Proofs read either.

## Storage and privacy

The repository is kept in the browser's IndexedDB under the page's origin. Nothing is sent
anywhere; there are no network requests apart from the web fonts (the page falls back to
system fonts when they are blocked). Downloads are made in the page, and a file chosen in Proofs
is read in the page. Where storage is blocked (some private windows and
embedded views) the work lasts until the page closes, and the side bar says so. Clearing
site data deletes the repository, so keep a Backup of anything you need.

## Layout

```
ui/
  index.html        development entry (loads src/app.mjs as a module)
  build.py          links the module graph into dist/ (no Node, no bundler)
  check.py          headless check of the certificate flows on the built page (see Check)
  src/app.mjs       the app: state, rendering, events; exports mount(element)
  src/protocol.mjs  the protocol as the app uses it, over ports/js/gsq.mjs
  src/sample.mjs    the two public example sequences
  src/app.css       styles (light and dark themes from one set of tokens)
  dist/             gl1seq-studio.html (complete page), gl1seq-studio.artifact.html (fragment for hosts that add the document skeleton)
```

`build.py` turns every module into a function scope that returns its exports and runs the
scopes in dependency order. It understands the import and export forms the code uses and
fails the build on anything else, rather than producing a page that fails in a browser.

## Check

```sh
python3 ui/check.py      # CHROME=/path/to/chrome to choose the browser; exit status 0 on ALL PASS
```

It builds `dist/gl1seq-studio.html`, serves it with a driver script added, opens it in headless
Chromium (no Node.js) and drives the example repository as a user would: certify the example
substitution from History (the dialog shows the compact and plain binary sizes and what a
certificate proves; **Download binary (.gsq3)** saves the compact form), and previewed edits from
Edit; verify the certificate in Proofs as JSON and save its chain file (with the record names,
`chr21` on both sides, and with an edited name; a name with whitespace refused inline), the
compact form as pasted 0x-hex and as a `.gsq3`
file and the plain form as 0x-hex, a compact certificate that decodes to more than 50 MB (refused
while decoding), and a tampered copy (refused); lift an interval through it
and trace the origin of the edited base; export the verifiable history of `main`, verify it, lift
intervals of the root into the head (strict and loose); verify the history's certified receipt
on its own and see the id it assumes canonical; verify a range proof and its binary form, refuse a
malformed history and a JSON text with a repeated key; and verify
what the Python reference wrote in `tests/vectors/splice_vectors.json`: a duplication certificate
(an interval lifts to both copies; its chain file has the names `input0` and `output` and two chains) and the history of an assembly member (an interval of its
root lifts into its head), and refuse a tampered history with the reference's message. The
browser and the server are stopped by PID. When the Python reference (`gl1seq`) is importable,
the certificate, its binary forms and the history the page made are checked against it too (the
compact form the page saved and the plain form, and the chain files the page saved, byte for
byte, against `gl1seq.api.verify_certificate`). 46 checks, about 6 s. `tests/test_ports.py` (TestBrowserApp) checks that the
single-file build shows the ids the Python reference computes.

## Embedding

```html
<div id="gl1seq-studio"></div>
<script type="module">
  import { mount } from "./ui/src/app.mjs";
  mount(document.getElementById("gl1seq-studio"));
</script>
```

`mount(element)` renders into the element and returns once the stored repository (or the
examples) is loaded. The app does not mount itself, so a host page decides where and when.

## Toward gl1x.com

This is the core workbench; the full sequence browser planned for gl1x.com builds on the same
pieces. The intended path:

1. **Scope the styles.** `app.css` styles `:root`, `body` and generic class names, which suits
   a page of its own. Inside gl1x.com, either load the single file in an iframe (works today)
   or prefix the rules with `#gl1seq-studio` and move the tokens onto that element.
2. **Read from the chain.** Resolve ids against GsqStore and GsqDerive on GenesisL1 through
   the explorer's API, verify every fetched object by its hash (the port's `verifyProof` and
   tree decoding already do this), and show receipts and dispute status next to commits.
3. **Large sequences.** Load leaves on demand by range proof instead of whole sequences, and
   move hashing to a Web Worker so chromosome-scale imports do not block the page.
4. **Annotations and alignments.** Layers (masks today; features, variants and alignments
   next) drawn as tracks over the leaf strip, each layer named by its own record-tree id.
