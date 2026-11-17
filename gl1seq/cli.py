"""gsq: git for sequences, from the command line.

Every command prints JSON (pretty when the output is a terminal, one line with --json), except
`cat` and `export`, which print letters or FASTA unless --json is given. The repository lives in
./.gsq (override with --repo or GSQ_REPO). Revisions are written like git: a branch name, a hex
prefix, REV~N, REV^N, and REV:NAME for one sequence of an assembly.

  gsq add genome.fa -m "GRCh38 release"     import a FASTA file as a commit on the current branch
  gsq cat main:chr1 --start 1000 --end 1100 letters of a range
  gsq edit main --member chr1 --at 5000 --del 1 --ins T -m "fix a base"
  gsq diff main~1 main                       per-sequence edit scripts
  gsq merge main agent-b -m "merge"          three-way merge at base resolution
  gsq prove main:chr1 1000 1100 -o p.json    a range proof anyone can verify offline or on chain
  gsq derive translate main:cds --frame 0    a derived sequence with a verifiable receipt
  gsq blame main:chr1 --start 0 --end 500    which commit (agent, evidence) last wrote each base
  gsq search main:chr1 GAATTC                motif hits on both strands (IUPAC codes allowed)
  gsq mcp                                    serve all of this to AI agents over MCP (stdio)
"""
from __future__ import annotations

import argparse
import json
import os
import sys

from . import __version__
from .api import ApiError, Service, dumps
from .repo import RepoError


def _meta(pairs):
    out = {}
    for p in pairs or []:
        k, _, v = p.partition("=")
        if k in out:
            raise SystemExit(f"gsq: --meta {k} given twice")
        out[k] = int(v) if v.lstrip("-").isdigit() else v
    return out or None


# how each rule for certificates that move coordinates settles its condition (THEORY 14.9)
MOVING_RULE_CONDITION = {
    "stationary": "certified: gsq checks that no k-mer of the pair occurs in a moved piece, so every candidate keeps "
                  "its coordinates and every order minimap2 takes from them",
    "tie-free": "reported: minimap2 with gsq's tie report (ht3) states that no order of equal scores decided "
                "anything; complete by source review and adversarial tests, not proven",
    "unique": "assumed: unique placement by the records; not exact (B25 found a pair it moves wrongly)",
}


def _jobs_arg(p) -> None:
    p.add_argument("--jobs", type=int, default=1, metavar="N", help="worker processes for the passes over the SAM "
                   "files (default 1); every check is an order-free sum, so the result is the same for any N; "
                   "memory grows by about 100 MB per worker")


def _tools_arg(p) -> None:
    p.add_argument("--unchecked-tools", action="store_true", help="do not require the old and new files to name "
                   "the same program, version and options in their headers (SAM @PG, VCF ##...Version/Command); the "
                   "result records the condition as unchecked. Samples, read groups and header definitions are "
                   "checked regardless")


def _budget_args(p) -> None:
    """The verification budget of gsq verify, for the commands that verify certificates themselves."""
    p.add_argument("--max-steps", type=int, default=4_000_000,
                   help="refuse a certificate whose walk needs more steps (default 4,000,000, as gsq verify)")
    p.add_argument("--max-symbols", type=int, default=50_000_000,
                   help="refuse a certificate that needs more symbols compared, or whose compact binary form decodes "
                   "to more bytes (default 50,000,000, as gsq verify; a dense update of a long sequence may need more)")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="gsq", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", help="repository directory (default ./.gsq or $GSQ_REPO)")
    ap.add_argument("--json", action="store_true", help="compact JSON output")
    ap.add_argument("--version", action="version", version=f"gl1seq {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def commit_opts(p):
        p.add_argument("-m", "--message", help="commit the result with this message")
        p.add_argument("--branch", help="branch to commit to (default: HEAD branch)")
        p.add_argument("--author", help="20-byte author address (0x...)")
        p.add_argument("--meta", action="append", metavar="KEY=VALUE", help="provenance metadata (repeatable)")
        p.add_argument("--expected", help="commit id the branch must still point at ('' for a new branch)")

    p = sub.add_parser("init", help="create a repository")
    p = sub.add_parser("add", help="add a FASTA file or a literal sequence")
    p.add_argument("source", help="FASTA path (.fa/.fasta, gzip ok) or, with --text, the sequence itself")
    p.add_argument("--text", action="store_true", help="treat source as sequence letters")
    p.add_argument("--profile", default="dna", choices=["dna", "rna", "protein", "text"])
    p.add_argument("--name")
    commit_opts(p)

    p = sub.add_parser("cat", help="print a sequence or a range")
    p.add_argument("ref")
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int)
    p.add_argument("--proof", action="store_true", help="include a range proof (with --json)")
    p.add_argument("--no-mask", action="store_true", help="uppercase even soft-masked runs")

    p = sub.add_parser("info", help="describe any object")
    p.add_argument("ref")

    p = sub.add_parser("edit", help="apply edits: replace [pos, pos+del) by ins")
    p.add_argument("ref")
    p.add_argument("--member", help="assembly member to edit (name)")
    p.add_argument("--at", type=int, action="append", required=True, help="position (repeatable)")
    p.add_argument("--del", dest="dellen", type=int, action="append", help="symbols deleted at each --at")
    p.add_argument("--ins", action="append", help="letters inserted at each --at")
    commit_opts(p)

    p = sub.add_parser("diff", help="per-sequence edit scripts between two revisions")
    p.add_argument("a")
    p.add_argument("b")
    p.add_argument("--max-edits", type=int, default=200)

    p = sub.add_parser("merge", help="three-way merge of two commits")
    p.add_argument("ours")
    p.add_argument("theirs")
    p.add_argument("-m", "--message", default="merge")
    p.add_argument("--prefer", choices=["ours", "theirs"])
    p.add_argument("--branch", help="move this branch (it must be at OURS) to the merge commit")
    p.add_argument("--author")
    p.add_argument("--expected", help="commit id the branch must still point at")

    p = sub.add_parser("commit", help="commit a tree")
    p.add_argument("tree")
    p.add_argument("-m", "--message", required=True)
    p.add_argument("--parent", action="append")
    p.add_argument("--branch")
    p.add_argument("--author")
    p.add_argument("--meta", action="append", metavar="KEY=VALUE")
    p.add_argument("--expected", help="commit id the branch must still point at ('' for a new branch)")

    p = sub.add_parser("log", help="first-parent history")
    p.add_argument("ref", nargs="?")
    p.add_argument("-n", "--limit", type=int, default=20)

    p = sub.add_parser("branch", help="list branches, show one, or move one (compare-and-swap)")
    p.add_argument("name", nargs="?")
    p.add_argument("commit", nargs="?")
    p.add_argument("--expected", help="commit id the branch must still point at (default: its current value)")
    p.add_argument("--force", action="store_true")

    p = sub.add_parser("prove", help="range proof")
    p.add_argument("ref")
    p.add_argument("start", type=int)
    p.add_argument("end", type=int)
    p.add_argument("-o", "--out", help="write the proof to a file (JSON, or binary with --binary)")
    p.add_argument("--binary", action="store_true", help="binary encoding (SPEC 6.1); needs -o")

    p = sub.add_parser("verify", help="verify a range proof, splice certificate, certified receipt or history file "
                                      "(JSON or binary; no repository needed)")
    p.add_argument("proof_file")
    p.add_argument("--lift", help="also lift intervals START-END[,START-END...] of an input (of the root, for a "
                                  "history) into the output; the images are proven by the certificate")
    p.add_argument("--input", type=int, default=0, help="which input --lift refers to (default 0)")
    p.add_argument("--loose", action="store_true", help="with --lift, also return the parts of split intervals")
    p.add_argument("--origin", help="where output intervals START-END[,...] come from (input ranges or letters)")
    p.add_argument("--chain", help="also write the verified coordinate map as a UCSC chain file (for liftOver, "
                                   "CrossMap); every block is proven by the certificate. Beside it go FILE.gsq (the "
                                   "certificate, compact binary) and FILE.json (the sequence ids and the digests that "
                                   "bind the chain to the certificate), since a chain file alone carries no proof")
    p.add_argument("--check-chain", metavar="FILE",
                   help="check that a chain file is exactly the verified map of this certificate (names from "
                        "--names or from FILE.json)")
    p.add_argument("--names", help="sequence names for --chain: one per input, then the output's, comma-separated")
    p.add_argument("--apply", action="append", metavar="FASTA",
                   help="build the output of a splice certificate from your own copy of each input (one FASTA "
                        "per input, in order; the first record of each): every input must have the id the "
                        "certificate names; writes --output-fasta")
    p.add_argument("--output-fasta", help="with --apply: write the certified output here")
    p.add_argument("--output-name", default="output", help="with --apply: FASTA name of the output")
    p.add_argument("--max-steps", type=int, default=4_000_000,
                   help="refuse a certificate whose walk needs more steps (default 4,000,000; SPEC 9.1)")
    p.add_argument("--max-symbols", type=int, default=50_000_000,
                   help="refuse a certificate that needs more symbols compared, or whose compact binary form decodes to more bytes (default 50,000,000)")

    p = sub.add_parser("history", help="verifiable history of one sequence along a branch (SPEC 10.4)")
    p.add_argument("ref", help="REV:NAME (assembly member) or REV")
    p.add_argument("--limit", type=int, default=1000)
    p.add_argument("-o", "--out", help="write the bundle to a file")

    p = sub.add_parser("certify", help="splice certificate: a stored receipt, or BASE with edits (SPEC 9.1)")
    p.add_argument("base", nargs="?", help="sequence the edits apply to")
    p.add_argument("--receipt", help="certify this stored receipt instead")
    p.add_argument("--at", type=int, action="append", default=[], help="edit position (repeatable)")
    p.add_argument("--del", dest="dellen", type=int, action="append", help="codes deleted at --at (repeatable)")
    p.add_argument("--ins", action="append", help="letters inserted at --at (repeatable)")
    p.add_argument("--target", help="the edited sequence to certify (default: computed)")
    p.add_argument("-o", "--out", help="write the certificate to a file")
    p.add_argument("--binary", action="store_true", help="binary encoding (SPEC 6.1); needs -o")

    p = sub.add_parser("derive", help="derived sequence + receipt: slice, concat, revcomp, translate, convert")
    p.add_argument("op", choices=["slice", "concat", "revcomp", "translate", "convert"])
    p.add_argument("inputs", nargs="+")
    p.add_argument("--start", type=int)
    p.add_argument("--end", type=int)
    p.add_argument("--frame", type=int, default=0)
    p.add_argument("--table", type=int, default=1)
    p.add_argument("--to-stop", action="store_true")
    p.add_argument("--to-profile", choices=["dna", "rna"])
    p.add_argument("--lazy", action="store_true", help="keep only the receipt (do not materialize)")
    p.add_argument("--certify", action="store_true", help="also return a certified receipt (SPEC 9.1)")

    p = sub.add_parser("liftover", help="map intervals from one version to another")
    p.add_argument("source")
    p.add_argument("target")
    p.add_argument("intervals", nargs="+", help="START-END (0-based, end exclusive)")
    p.add_argument("--loose", action="store_true")

    p = sub.add_parser("blame", help="which commit last changed each base of a range")
    p.add_argument("ref", help="COMMIT or BRANCH, with :NAME for an assembly member")
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int)

    p = sub.add_parser("search", help="find a motif (IUPAC codes allowed) on both strands")
    p.add_argument("ref")
    p.add_argument("pattern")
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int)
    p.add_argument("--forward-only", action="store_true")
    p.add_argument("--max-hits", type=int, default=1000)

    p = sub.add_parser("alias", help="gsq, refget (SQ.) and MD5 identifiers")
    p.add_argument("ref")

    p = sub.add_parser("reuse", help="which results computed on a certificate's input still hold on its output "
                                      "(certified reuse; SPEC 15)")
    p.add_argument("certificate", help="splice certificate (JSON or binary file)")
    p.add_argument("--semantics", required=True, help="cds/1, protein/1, promoter/1, uniq/1 or conseq/1")
    p.add_argument("--old-gtf", required=True, help="annotation on the certificate's input")
    p.add_argument("--new-gtf", required=True, help="annotation on its output")
    p.add_argument("--chrom", required=True, help="chromosome name in the old GTF")
    p.add_argument("--new-chrom", help="chromosome name in the new GTF (default: --chrom)")
    p.add_argument("--param", action="append", default=[], help="semantics parameter KEY=INT (repeatable)")
    p.add_argument("--old", help="old sequence ref in the repository (uniq/1)")
    p.add_argument("--new", help="new sequence ref in the repository (uniq/1)")
    p.add_argument("--biotype", action="append", help="keep transcripts of these biotypes (repeatable)")
    p = sub.add_parser("reuse-reads", help="after a certified change of the reference, write the read pairs that must "
                                           "be re-mapped; the others keep their alignments (declared semantics "
                                           "align/minimap2-sr/2; no repository needed)")
    p.add_argument("certificate", nargs="+", help="splice certificate(s) (JSON or binary), one per changed sequence: "
                   "each applies to the old sequence with its input id")
    p.add_argument("--old", required=True, help="FASTA of the old reference, every sequence of it (your copy; "
                   "sequences without a certificate are unchanged)")
    p.add_argument("--reads", nargs="+", required=True, help="FASTQ: one file, or two for read pairs")
    p.add_argument("--remap", required=True, help="prefix of the FASTQ file(s) to re-map: PREFIX_1.fq (PREFIX_2.fq)")
    p.add_argument("--k", type=int, default=21, help="seed k-mer length (minimap2 -x sr: 21)")
    p.add_argument("--window", type=int, default=2000, help="reference window around seed hits (default 2,000)")
    p.add_argument("--max-occ", type=int, help="exempt k-mers occurring more than this often in both sequences, as "
                   "seeds minimap2 never uses (align/minimap2-sr/1, with 5,000; needs the k-mer counts). Default: no "
                   "exemption (align/minimap2-sr/2), which re-maps a few more pairs and assumes nothing about "
                   "minimap2's frequency filter")
    p.add_argument("--threads", type=int, help="classification threads (default: the processor count, at most 8)")
    p.add_argument("--kmer-counts", metavar="FILE", help="with --max-occ: cache of the old reference's k-mer counts, "
                   "read if it exists (refused unless it counts these sequences with this k and matches its digest; "
                   "trusted local state), else written for the next run")
    p.add_argument("--manifest", help="the original analysis' manifest (gsq manifest make): the old reference, the "
                   "reads, the parameters and any k-mer cache must be the ones it names")
    p.add_argument("--moving-rule", choices=("stationary", "tie-free", "unique"), help="when a certificate moves "
                   "coordinates, which unblocked pairs keep their alignments, moved into the new coordinates "
                   "(minimap2 orders candidates of equal score by their reference positions). stationary (the "
                   "default): only pairs none of whose k-mers occurs in a piece copied to another position, so that "
                   "every candidate keeps its coordinates (THEORY Proposition 22; exact under the declared semantics). "
                   "tie-free: also pairs whose old mapping met no tie that decided anything, as minimap2 with gsq's "
                   "tie report states it (--old-sam from bench/minimap2_ht ht3; a reported condition). unique: also "
                   "pairs whose old placement was unique by their records (not exact: B25 found a counterexample)")
    p.add_argument("--old-sam", help="the old alignments (SAM text), for --moving-rule tie-free or unique")
    p.add_argument("--tie-tags", action="store_true", help="the same as --moving-rule tie-free")
    p.add_argument("--record", help="where to write the reuse record that the later steps check (default: "
                   "PREFIX.reuse.json)")
    p.add_argument("--plan", choices=("report", "auto"), help="predict reuse against re-mapping every pair "
                   "before the expensive work (gl1seq.plan): first from the certificate's zones and the read count, "
                   "then from a keyed 1%% sample (at least about 2,000 pairs) classified against the block set; with auto, write every pair to "
                   "re-map, without classifying them, when that is predicted cheaper (the result is the same either "
                   "way)")
    p.add_argument("--rates", help="JSON of per-unit costs for --plan (default: B20's; see gl1seq.plan)")
    p.add_argument("--audit", type=float, default=0.0, metavar="FRACTION", help="also re-map this fraction of the "
                   "reusable pairs, chosen by a keyed hash of their names, so that reuse-merge compares their moved "
                   "records with re-mapping and bounds how often reuse differs (e.g. 0.01)")
    p.add_argument("--audit-bound", type=float, metavar="P", help="instead of --audit: re-map just enough reusable "
                   "pairs (a keyed uniform sample) that, if none differs, the run's rate of wrong reuse is below P "
                   "with the --audit-confidence (e.g. 1e-4 needs 29,956 pairs at 95%%); all of them when there are "
                   "fewer, which audits exhaustively")
    p.add_argument("--audit-confidence", type=float, default=0.95, metavar="C", help="confidence of the audit's "
                   "bound (default 0.95)")
    p.add_argument("--audit-key", metavar="HEX", help="the audit's hash key (default: 16 random bytes, recorded)")
    p.add_argument("--block-cache", metavar="FILE", help="keep the block sets (which depend on the certificates, "
                   "the old reference, k, the window and the rule, not on the reads) in FILE: read when its label "
                   "matches, else built and written; a cohort's samples then share one build. A file with another "
                   "label is refused (trusted local state, like --kmer-counts)")
    p.add_argument("--max-memory-gb", type=float, default=40.0, help="refuse work whose memory is predicted to "
                   "exceed this (default 40, for a 48-GB machine): the k-mer counts of align/minimap2-sr/1 take "
                   "about 24 bytes per reference base to build and 12 to load")
    _tools_arg(p)
    _budget_args(p)

    p = sub.add_parser("reuse-regions", help="after re-mapping, the regions where calls can change (BED; declared "
                                             "semantics call/bcftools-mpileup/3; no repository needed)")
    p.add_argument("certificate", nargs="?", help="one certificate that keeps coordinates (without --reuse)")
    p.add_argument("--reuse", help="the reuse record of reuse-reads: certificates, assembly and read names are checked, "
                   "and certificates that move coordinates are allowed")
    p.add_argument("--manifest", help="manifest naming the old SAM by SHA-256 (then a SAM without header is accepted)")
    p.add_argument("--old-sam", required=True, help="the old alignments (SAM text)")
    p.add_argument("--new-sam", required=True, help="the re-mapped pairs' new alignments (SAM text)")
    p.add_argument("--name", default="chr21", help="sequence name to write in the BED files (one certificate)")
    p.add_argument("--pad", type=int, default=1000, help="bases around changed records and bases (default 1,000)")
    p.add_argument("--guard", type=int, default=2000, help="extra bases the caller computes but whose records are discarded")
    p.add_argument("--regions", required=True, help="BED of regions whose calls are replaced")
    p.add_argument("--compute", required=True, help="BED of regions to run the caller on (regions + guard)")
    p.add_argument("--plan", choices=("report", "auto"), help="predict calling the regions against calling "
                   "everything; with auto, write whole sequences as regions when that is predicted cheaper")
    p.add_argument("--audit-windows", type=int, default=0, metavar="N", help="also have the caller recompute N "
                   "windows drawn at random where calls are reused, so that reuse-calls tests the caller's "
                   "declaration there (with --reuse)")
    p.add_argument("--audit-window-bases", type=int, default=10000, metavar="L", help="audit window length "
                   "(default 10,000)")
    p.add_argument("--audit-key", metavar="HEX", help="the window audit's key (default: 16 random bytes, recorded)")
    p.add_argument("--rates", help="JSON of per-unit costs for --plan (default: B20's)")
    _jobs_arg(p)
    _tools_arg(p)
    _budget_args(p)

    p = sub.add_parser("reuse-merge", help="reused old alignments plus re-mapped ones in one SAM (sort it afterwards); "
                                           "refused unless every read is present once with both mates")
    p.add_argument("--reuse", help="the reuse record of reuse-reads: read sets are checked and old records are moved "
                   "into the new coordinates")
    p.add_argument("--old-sam", required=True)
    p.add_argument("--new-sam", required=True)
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--order", choices=("input", "appended"), default="input",
                   help="input (default): the old SAM's read order, each re-mapped read's new records where its old "
                   "ones were, so that the sorted file equals full re-mapping's in record order too (callers such as "
                   "bcftools mpileup depend on the order of reads that start at the same position); needs the new "
                   "SAM in that order, as reuse-reads and the aligner write it. appended: the kept old records, then "
                   "the new ones (3.3a5)")
    _jobs_arg(p)
    _tools_arg(p)
    _budget_args(p)

    p = sub.add_parser("reuse-calls", help="old calls outside the regions (in the new coordinates) plus the new calls "
                                           "inside them, as one VCF")
    p.add_argument("--reuse", required=True, help="the reuse record of reuse-reads")
    p.add_argument("--old-vcf", required=True, help="the original calls (VCF text)")
    p.add_argument("--new-vcf", required=True, help="the caller's output on the compute regions (VCF text)")
    p.add_argument("--regions", required=True, help="the regions BED of reuse-regions")
    p.add_argument("--whole-sequences", action="append", default=[], metavar="NAMES", help="sequences (comma-separated, "
                   "repeatable) the caller ran on whole, as full recomputation does: all their calls come from the new "
                   "VCF. For sequences where the caller's output depends on more than the reads near a site, such as "
                   "bcftools mpileup at a column of more than 255 reads, whose genotype likelihoods use a random 255 of "
                   "them (call/bcftools-mpileup/3); the call audit's windows on them are left out")
    p.add_argument("--audit-skip", metavar="BED", help="audit windows (exactly as the regions record holds them) to "
                   "leave out of the call audit, their old calls kept: windows the caller cannot recompute from their "
                   "reads alone, such as a window holding a column of more than 255 reads for bcftools mpileup")
    p.add_argument("--rename-sample", action="append", default=[], metavar="OLD=NEW", help="the old VCF's sample OLD "
                   "is the new VCF's sample NEW (repeatable): without it, the sample columns must be equal, names and "
                   "order, since the old genotypes are written under the new header")
    p.add_argument("-o", "--out", required=True)
    _tools_arg(p)
    _budget_args(p)

    p = sub.add_parser("manifest", help="bind an analysis' files to its reference, program and parameters (SPEC 15)")
    msub = p.add_subparsers(dest="mcmd", required=True)
    m = msub.add_parser("make", help="write a manifest")
    m.add_argument("--reference", required=True, help="FASTA of the reference the analysis used")
    m.add_argument("--reads", nargs="+", default=[], help="FASTQ files read, in order")
    m.add_argument("--alignments", nargs="+", default=[], help="alignment files written (SAM/BAM)")
    m.add_argument("--calls", nargs="+", default=[], help="call files written (VCF)")
    m.add_argument("--kmer-counts", nargs="+", default=[], help="k-mer count caches (reuse-reads --kmer-counts)")
    m.add_argument("--file", action="append", default=[], metavar="ROLE=PATH", help="any other file (repeatable)")
    m.add_argument("--program", help="program name, e.g. minimap2")
    m.add_argument("--program-version", help="its version, e.g. 2.28-r1209")
    m.add_argument("--args", help="its arguments as run")
    m.add_argument("--semantics", help="declared semantics, e.g. align/minimap2-sr/2")
    m.add_argument("--param", action="append", default=[], metavar="KEY=INT", help="semantics parameter (repeatable)")
    m.add_argument("-o", "--out", required=True)
    m = msub.add_parser("check", help="check files against a manifest")
    m.add_argument("manifest")
    m.add_argument("--reference", help="FASTA that must be the manifest's reference")
    m.add_argument("--file", action="append", default=[], metavar="ROLE=PATH", help="file that must be a file of "
                   "that role in the manifest (repeatable); without any, every listed file that exists is checked")

    p = sub.add_parser("seqcol", help="GA4GH sequence-collection digests of an assembly or commit")
    p.add_argument("ref")

    p = sub.add_parser("find", help="resolve a refget id, a name or a hex prefix")
    p.add_argument("query")

    p = sub.add_parser("export", help="FASTA of a sequence, view or assembly")
    p.add_argument("ref")
    p.add_argument("--width", type=int, default=60)
    p.add_argument("--no-mask", action="store_true")
    p.add_argument("-o", "--out")

    p = sub.add_parser("stats", help="repository statistics")

    p = sub.add_parser("chain-plan", help="transactions needed to put a tree on chain")
    p.add_argument("ref")
    p.add_argument("--max-tx-bytes", type=int, default=1_000_000)
    p.add_argument("--max-tx-gas", type=int, default=900_000_000)
    p.add_argument("-o", "--out", help="write every call with its calldata as JSON lines")

    p = sub.add_parser("mcp", help="run the MCP server on stdio")
    p = sub.add_parser("engine-export", help="verify certificates against both references and write the plan the "
                                             "gl1-seq 4 engine reads (engine/DESIGN.md)")
    p.add_argument("certificate", nargs="*", help="splice certificates, one per changed sequence")
    p.add_argument("--old", required=True, help="the old reference (FASTA)")
    p.add_argument("--new", required=True, help="the new reference (FASTA): certified outputs, other sequences unchanged")
    p.add_argument("-o", "--out", required=True, help="the plan (JSON)")
    p.add_argument("--k", type=int, default=21, help="minimizer k of the minimap2 index (default 21, -x sr)")
    p.add_argument("--w", type=int, default=11, help="minimizer window of the minimap2 index (default 11, -x sr)")
    p.add_argument("--window", type=int, default=2000, help="W of align/minimap2-sr/3 (default 2000)")
    p.add_argument("--pad", type=int, default=1000, help="region padding of call/bcftools-mpileup/4 (default 1000)")
    p.add_argument("--max-symbols", type=int, default=2_000_000_000)
    p.add_argument("--max-steps", type=int, default=200_000_000)
    p.add_argument("--no-id-cache", action="store_true", help="do not read or write OLD.fa.gsq-ids.json")
    return ap


def run(argv=None) -> int:
    ap = build_parser()
    a = ap.parse_args(argv)
    pretty = not a.json and sys.stdout.isatty()

    def emit(obj):
        print(json.dumps(obj, indent=1 if pretty else None, default=str))

    if a.cmd == "engine-export":
        from . import engine as EN
        try:
            plan = EN.export_plan(a.certificate, a.old, a.new, a.out, a.k, a.w, a.window, a.pad, a.max_symbols,
                                  a.max_steps, not a.no_id_cache)
            emit(dict(plan["summary"], plan=a.out))
            return 0
        except Exception as e:
            emit({"error": str(e)})
            return 1
    if a.cmd == "mcp":
        from .mcp import serve
        serve(a.repo)
        return 0
    if a.cmd in ("reuse-reads", "reuse-regions", "reuse-merge", "reuse-calls", "manifest"):
        try:
            res = _pipeline(a)
            emit(res)
            # an audit that found reused pairs differing from re-mapping: the declaration failed here
            return 3 if isinstance(res, dict) and (res.get("audit") or {}).get("differing") else 0
        except Exception as e:
            msg = str(e)
            if msg.startswith("certificate needs more than"):
                msg += " (the verification budget: --max-symbols, --max-steps)"
            emit({"error": msg})
            return 1
    if a.cmd == "verify":
        from . import binary as BIN
        from . import certify as CE
        from .proof import verify
        try:
            with open(a.proof_file, "rb") as f:
                raw = f.read()
            if raw.startswith(BIN.MAGIC):
                pr = BIN.decode(raw, max_bytes=a.max_symbols)
            else:
                try:
                    pr = CE.loads(raw)          # a repeated key, NaN or a fraction is refused, not resolved
                except CE.CertError as e:
                    raise ValueError("not a gl1-seq proof, certificate or receipt (JSON or binary): %s" % e) from None
                if not isinstance(pr, dict):
                    raise ValueError("not a gl1-seq proof, certificate or receipt")
            if a.apply:
                if pr.get("kind") != "splice" or not a.output_fasta:
                    raise ValueError("--apply takes a splice certificate and --output-fasta")
                from .alphabet import normalize, render
                from .fasta import read_fasta
                srcs = []
                for path in a.apply:
                    first = next(iter(read_fasta(path)), None)
                    if first is None:
                        raise ValueError("%s holds no sequence" % path)
                    srcs.append(normalize(first[1], int(pr["profile"]))[0])
                summary, codes = CE.materialize(pr, srcs, max_symbols=a.max_symbols, max_steps=a.max_steps)
                text = render(codes, int(pr["profile"]))
                with open(a.output_fasta, "w") as f:
                    f.write(">%s\n" % a.output_name)
                    for i in range(0, len(text), 80):
                        f.write(text[i:i + 80] + "\n")
                emit({"valid": True, "kind": "splice", "output": summary["output"], "n": summary["n"],
                      "inputs": summary["inputs"], "output_fasta": a.output_fasta})
                return 0
            if pr.get("kind") == "range":
                codes, text = verify(pr, max_range=300_000_000)
                emit({"valid": True, "kind": "range", "id": pr["id"], "start": pr["start"], "end": pr["end"],
                      "sequence": text if len(text) <= 10000 else text[:10000] + "..."})
            else:
                from .api import verify_certificate

                def ivs(text):
                    if text is None:
                        return None
                    out = []
                    for part in text.split(","):
                        xs = part.split("-")
                        if len(xs) != 2 or not all(x.strip().isdigit() for x in xs):
                            raise ValueError("intervals are START-END[,START-END...]")
                        out.append([int(xs[0]), int(xs[1])])
                    return out
                names = a.names.split(",") if a.names else None
                if a.check_chain and names is None:
                    try:
                        with open(a.check_chain + ".json") as f:
                            side = json.load(f)
                        names = [x["name"] for x in side["inputs"]] + [side["output"]["name"]]
                    except (OSError, ValueError, KeyError, TypeError):
                        names = None
                res = verify_certificate(pr, ivs(a.lift), a.input, not a.loose, ivs(a.origin),
                                         max_symbols=a.max_symbols, max_steps=a.max_steps,
                                         chain=bool(a.chain or a.check_chain), names=names)
                if res.get("valid") and (a.chain or a.check_chain):
                    text = res.pop("chain")
                    if a.check_chain:
                        with open(a.check_chain) as f:
                            res["chain_matches"] = f.read() == text
                        res["chain_file"] = a.check_chain
                        if not res["chain_matches"]:
                            res["valid"] = False
                            res["error"] = "the chain file is not the verified map of this certificate under these names"
                    if a.chain:
                        _write_chain_bundle(a.chain, text, pr, res, names)
                        res["chain_file"] = a.chain
                emit(res)
                return 0 if res.get("valid") else 1
            return 0
        except Exception as e:
            emit({"valid": False, "error": str(e)})
            return 1
    s = None
    try:
        s = Service(a.repo)
        if a.cmd == "init":
            emit({"repository": s.path, **s.stats()})
        elif a.cmd == "add":
            if a.text:
                emit(s.add(sequence=a.source, profile=a.profile, name=a.name, message=a.message, branch=a.branch,
                           author=a.author, meta=_meta(a.meta), expected=a.expected))
            else:
                emit(s.add(fasta_path=a.source, profile=a.profile, message=a.message, branch=a.branch,
                           author=a.author, meta=_meta(a.meta), expected=a.expected))
        elif a.cmd == "cat":
            r = s.get(a.ref, a.start, a.end, proof=a.proof, soft_mask=not a.no_mask)
            if a.json:
                emit(r)
            else:
                print(r["sequence"])
        elif a.cmd == "info":
            emit(s.info(a.ref))
        elif a.cmd == "edit":
            n = len(a.at)
            dels = (a.dellen or []) + [0] * (n - len(a.dellen or []))
            ins = (a.ins or []) + [""] * (n - len(a.ins or []))
            edits = [{"pos": a.at[i], "del": dels[i], "ins": ins[i]} for i in range(n)]
            emit(s.edit(a.ref, edits, member=a.member, message=a.message, branch=a.branch, author=a.author,
                        meta=_meta(a.meta), expected=a.expected))
        elif a.cmd == "diff":
            emit(s.diff(a.a, a.b, a.max_edits))
        elif a.cmd == "merge":
            emit(s.merge(a.ours, a.theirs, a.message, a.prefer, a.branch, a.author, expected=a.expected))
        elif a.cmd == "commit":
            emit(s.commit(a.tree, a.message, a.parent, a.author, _meta(a.meta), a.branch, a.expected))
        elif a.cmd == "log":
            emit(s.log(a.ref, a.limit))
        elif a.cmd == "branch":
            emit(s.branch(a.name, a.commit, a.expected, a.force))
        elif a.cmd == "prove":
            pr = s.prove(a.ref, a.start, a.end)
            if a.binary and not a.out:
                raise ApiError("--binary writes a file: give -o")
            if a.out:
                from . import binary as BIN
                body = BIN.encode_proof(pr) if a.binary else json.dumps(pr).encode()
                with open(a.out, "wb") as f:
                    f.write(body)
                emit({"written": a.out, "object_bytes": pr["bytes"], "file_bytes": len(body), "id": pr["id"]})
            else:
                emit(pr)
        elif a.cmd == "history":
            h = s.history(a.ref, limit=a.limit)
            if a.out:
                data = json.dumps(h).encode()
                with open(a.out, "wb") as f:
                    f.write(data)
                emit({"written": a.out, "file_bytes": len(data), "commits": len(h["entries"]),
                      "certificate_bytes": h["certificate_bytes"], "head": h["head"]})
            else:
                emit(h)
        elif a.cmd == "certify":
            if a.binary and not a.out:
                raise ApiError("--binary writes a file: give -o")
            if a.receipt:
                cert = s.certify(receipt=a.receipt)
            else:
                if not a.base:
                    raise ApiError("give BASE with --at/--del/--ins, or --receipt")
                n = len(a.at)
                dels = (a.dellen or []) + [0] * (n - len(a.dellen or []))
                ins = (a.ins or []) + [""] * (n - len(a.ins or []))
                cert = s.certify(base=a.base, edits=[{"pos": a.at[i], "del": dels[i], "ins": ins[i]} for i in range(n)],
                                 target=a.target)
            if a.out:
                from . import binary as BIN
                body = cert.pop("bytes", None)
                if a.binary:
                    inner = cert.get("certificate", cert)
                    if inner.get("kind") != "splice" or "certificate" in cert:
                        raise ApiError("only a bare splice certificate has a binary form; drop --binary")
                    data = BIN.encode_certificate_compact(inner)
                else:
                    data = json.dumps(cert).encode()
                with open(a.out, "wb") as f:
                    f.write(data)
                emit({"written": a.out, "file_bytes": len(data), "object_bytes": body})
            else:
                emit(cert)
        elif a.cmd == "derive":
            emit(s.derive(a.op, a.inputs, a.start, a.end, a.frame, a.table, a.to_stop, a.to_profile,
                          materialize=not a.lazy, certify=a.certify))
        elif a.cmd == "liftover":
            iv = [[int(x) for x in t.split("-")] for t in a.intervals]
            emit(s.liftover(a.source, a.target, iv, not a.loose))
        elif a.cmd == "blame":
            emit(s.blame(a.ref, a.start, a.end))
        elif a.cmd == "search":
            emit(s.search(a.ref, a.pattern, a.start, a.end, not a.forward_only, a.max_hits))
        elif a.cmd == "alias":
            emit(s.aliases(a.ref))
        elif a.cmd == "reuse":
            from . import annot as AN
            with open(a.certificate, "rb") as f:
                raw = f.read()
            cert = json.loads(raw) if raw[:1] == b"{" else "0x" + raw.hex()
            olds = AN.read_gtf(a.old_gtf, a.chrom, a.biotype)
            news = AN.read_gtf(a.new_gtf, a.new_chrom or a.chrom, a.biotype)
            ids = sorted(set(olds) & set(news))
            params = {}
            for kv in a.param:
                k_, _, v_ = kv.partition("=")
                params[k_] = int(v_)
            svc = s if a.old or a.new else None
            if svc is not None:
                res = svc.reuse(cert, a.semantics, [[olds[i], news[i]] for i in ids], params, a.old, a.new)
            else:
                from .api import reuse_check
                res = reuse_check(cert, a.semantics, [[olds[i], news[i]] for i in ids], params)
            if res.get("valid"):
                res["records"] = {i: d for i, d in zip(ids, res.pop("decisions"))}
                res["only_old"] = len(set(olds) - set(news))
                res["only_new"] = len(set(news) - set(olds))
            emit(res)
        elif a.cmd == "seqcol":
            emit(s.seqcol(a.ref))
        elif a.cmd == "find":
            emit(s.find(a.query))
        elif a.cmd == "export":
            fa = s.export(a.ref, a.width, not a.no_mask)["fasta"]
            if a.out:
                with open(a.out, "w") as f:
                    f.write(fa)
                emit({"written": a.out})
            else:
                sys.stdout.write(fa)
        elif a.cmd == "stats":
            emit(s.stats())
        elif a.cmd == "chain-plan":
            from . import chain
            h = s.repo.resolve_tree(a.ref)
            kind = s.repo.kind_of(h)
            plan = (chain.plan_tree(s.repo.load_tree(h), a.max_tx_bytes, a.max_tx_gas) if kind == "seq"
                    else chain.plan_rtree(s.repo.load_rtree(h), a.max_tx_bytes, a.max_tx_gas))
            if a.out:
                with open(a.out, "w") as f:
                    for c in plan.calls:
                        f.write(json.dumps(c.to_json(with_data=True)) + "\n")
            summ = plan.summary()
            summ["calls"] = summ["calls"][:5] + ([{"...": len(summ["calls"]) - 5}] if len(summ["calls"]) > 5 else [])
            emit(summ)
        return 0
    except (ApiError, RepoError, ValueError, KeyError) as e:
        emit({"error": type(e).__name__, "message": str(e)})
        return 2
    finally:
        if s is not None:
            s.repo.close()


def _load_certificate(path: str, max_bytes: int = 50_000_000, digest: bool = False):
    """A splice certificate read from `path` (JSON or compact binary); with `digest`, also the
    SHA-256 of the bytes read, so that a record names exactly the bytes that were verified."""
    import hashlib
    from . import binary as BIN
    from . import certify as CE
    with open(path, "rb") as f:
        raw = f.read()
    cert = BIN.decode(raw, max_bytes=max_bytes) if raw.startswith(BIN.MAGIC) else CE.loads(raw)
    if not isinstance(cert, dict) or cert.get("kind") != "splice":
        raise ValueError("not a splice certificate")
    return (cert, hashlib.sha256(raw).hexdigest()) if digest else cert


def _fasta_assembly(path: str, profile: int, known=None):
    """(names, codes, ids) of every sequence of a FASTA file, each identified (canonical tree).
    `known`: [{"name", "n", "id"}] of a manifest that names this very file by SHA-256 (checked by
    the caller): the ids were computed from these bytes when the manifest was made, so they are
    taken from it (after checking names and lengths) instead of being recomputed."""
    from .alphabet import normalize
    from .fasta import read_fasta
    from .tree import build
    names, codes = [], []
    for nm, raw in read_fasta(path):
        names.append(nm)
        codes.append(normalize(raw, profile)[0])
    if not names:
        raise ValueError("%s holds no sequence" % path)
    if known is not None:
        if [(x["name"], int(x["n"])) for x in known] != [(nm, len(c)) for nm, c in zip(names, codes)]:
            raise ValueError("%s does not hold the sequences its manifest names" % path)
        return names, codes, [bytes.fromhex(x["id"][2:]) for x in known]
    return names, codes, [build(c, profile).id for c in codes]


def _manifest_reference(m, path: str):
    """The manifest's reference sequences when it names the FASTA file `path` by SHA-256, else None
    (then the ids are computed)."""
    from . import manifest as MF
    if m is None:
        return None
    entries = MF.files_with_role(m, "reference")
    if entries and MF.sha256_file(path) in {e.get("sha256") for e in entries}:
        return m["reference"]["sequences"]
    return None


def _rel(path: str, base: str) -> str:
    return os.path.relpath(os.path.abspath(path), os.path.abspath(base))


def _record_assembly(rec: dict, base: str, max_symbols: int = 50_000_000, max_steps: int = 4_000_000):
    """The assembly change a reuse record names, its certificates read, checked by SHA-256 and
    verified within the budget."""
    from . import pipeline as PL
    from . import reuse as RU
    changes = {}
    for c in rec["certificates"]:
        path = os.path.join(base, c["path"])
        cert, sha = _load_certificate(path, max_symbols, digest=True)
        if sha != c["sha256"]:
            raise ValueError("%s is not the certificate the reuse record names" % path)
        ch = RU.Change.of(cert, max_symbols=max_symbols, max_steps=max_steps)
        if "0x" + ch.input_id.hex() != c["input"] or "0x" + ch.output_id.hex() != c["output"]:
            raise ValueError("%s does not prove the change the reuse record names" % path)
        changes[c["sequence"]] = ch
    old = rec["old"]
    return PL.AssemblyChange([x["name"] for x in old], changes, {x["name"]: x["n"] for x in old},
                             old_ids={x["name"]: bytes.fromhex(x["id"][2:]) for x in old if x.get("id")},
                             new_ids={x["name"]: bytes.fromhex(x["id"][2:]) for x in rec["new"] if x.get("id")})


def _load_record(path: str) -> dict:
    with open(path) as f:
        rec = json.load(f)
    if not isinstance(rec, dict) or rec.get("kind") != "reuse-record" or rec.get("gsq") != 3:
        raise ValueError("%s is not a reuse record" % path)
    return rec


def _block_cache_label(asm, cert_shas, k, window, max_occ, moving_rule) -> bytes:
    import hashlib
    spec = {"old": asm.describe("old"), "certificates": list(cert_shas), "k": k, "window": window, "max_occ": max_occ,
            "moving_rule": moving_rule}
    return hashlib.sha256(b"gl1seq/v3/block-cache\x00" + json.dumps(spec, sort_keys=True).encode()).digest()


def _load_block_cache(path: str, label: bytes) -> dict:
    import numpy as np
    from . import reuse as RU
    with np.load(path, allow_pickle=False) as z:
        if bytes(z["label"].tobytes()) != label:
            raise ValueError("%s holds the block sets of another change, reference, k, window or rule" % path)
        out = {"block": (RU.block_from_arrays(z, "b_"), json.loads(bytes(z["b_stats"].tobytes())))}
        if "m_kind" in z.files:
            out["moved"] = (RU.block_from_arrays(z, "m_"), json.loads(bytes(z["m_stats"].tobytes())))
        elif "m_none" in z.files:
            out["moved"] = (None, json.loads(bytes(z["m_stats"].tobytes())))
    return out


def _save_block_cache(path: str, label: bytes, block, moved) -> None:
    import numpy as np
    from . import reuse as RU
    arrays = {"label": np.frombuffer(label, np.uint8)}
    arrays.update({"b_" + k: v for k, v in RU.block_to_arrays(block[0]).items()})
    arrays["b_stats"] = np.frombuffer(json.dumps(block[1], default=str).encode(), np.uint8)
    if moved is not None:
        if moved[0] is None:
            arrays["m_none"] = np.zeros(1, np.uint8)
        else:
            arrays.update({"m_" + k: v for k, v in RU.block_to_arrays(moved[0]).items()})
        arrays["m_stats"] = np.frombuffer(json.dumps(moved[1], default=str).encode(), np.uint8)
    tmp = path + ".tmp%d" % os.getpid()
    with open(tmp, "wb") as f:
        np.savez(f, **arrays)
    os.replace(tmp, path)


def _record_paired(rec: dict) -> bool:
    return len(rec.get("reads") or []) == 2


def _record_remap_names(rec: dict, base: str):
    """The re-mapped reads' sorted name hashes that reuse-reads wrote (PREFIX.remap-names.npy),
    checked by SHA-256, type, order and digest; None for a record that names no such file."""
    import numpy as np
    from . import manifest as MF
    from . import pipeline as PL
    e = rec.get("remap_names_file")
    if not e:
        return None
    path = os.path.join(base, e["path"])
    if MF.sha256_file(path) != e["sha256"]:
        raise ValueError("%s is not the name file the reuse record names" % path)
    keys = np.load(path, allow_pickle=False)
    if keys.dtype != np.uint64 or keys.ndim != 1 or (keys.size > 1 and not bool((keys[1:] > keys[:-1]).all())):
        raise ValueError("%s is not a sorted array of distinct 64-bit name hashes" % path)
    if PL.names_digest(keys) != rec["remap_names"]:
        raise ValueError("%s does not hold the re-mapped reads the reuse record names" % path)
    return keys


def _command_line() -> str:
    return " ".join(["gsq"] + sys.argv[1:])


def _record_manifest(rec: dict, base: str, explicit=None):
    """The manifest a reuse record was made under, re-read and checked: the file must still have
    the SHA-256 and digest the record holds. An explicitly given manifest must be that one."""
    from . import manifest as MF
    m_rec = rec.get("manifest")
    if not m_rec:
        if explicit:
            return MF.load(explicit)
        return None
    path = os.path.join(base, m_rec["path"])
    if explicit and os.path.abspath(explicit) != os.path.abspath(path) and MF.sha256_file(explicit) != m_rec["sha256"]:
        raise ValueError("%s is not the manifest the reuse record was made under" % explicit)
    if MF.sha256_file(path) != m_rec["sha256"]:
        raise ValueError("%s changed after the reuse record was made" % path)
    m = MF.load(path)
    if MF.digest(m) != m_rec["digest"]:
        raise ValueError("%s is not the manifest the reuse record was made under" % path)
    return m


def _bind_old_sam(rec: dict, m, path: str) -> bool:
    """Bind the old alignments by SHA-256 when the reuse record or its manifest names them: the
    manifest's alignment files, or the file reuse-reads read (--old-sam). Returns whether bound."""
    from . import manifest as MF
    bound = False
    if m is not None and MF.files_with_role(m, "alignments"):
        MF.check_file(m, "alignments", path)
        bound = True
    if rec.get("old_sam"):
        if MF.sha256_file(path) != rec["old_sam"]["sha256"]:
            raise ValueError("%s is not the old alignment file reuse-reads read" % path)
        bound = True
    return bound


def _regions_record_path(record: str) -> str:
    return (record[:-5] if record.endswith(".json") else record) + ".regions.json"


def _rates(a):
    if not getattr(a, "rates", None):
        return None
    with open(a.rates) as f:
        return {k: float(v) for k, v in json.load(f).items()}


def _manifest_cmd(a) -> dict:
    from . import manifest as MF
    from .alphabet import DNA
    if a.mcmd == "make":
        names, codes, ids = _fasta_assembly(a.reference, DNA)
        base = os.path.dirname(os.path.abspath(a.out))
        files = [MF.file_entry(a.reference, "reference", base)]
        for role, paths in (("reads", a.reads), ("alignments", a.alignments), ("calls", a.calls),
                            ("kmer-counts", a.kmer_counts)):
            files += [MF.file_entry(x, role, base) for x in paths]
        for spec in a.file:
            role, _, path = spec.partition("=")
            if not role or not path:
                raise ValueError("--file takes ROLE=PATH")
            files.append(MF.file_entry(path, role, base))
        program = {k: v for k, v in (("name", a.program), ("version", a.program_version), ("args", a.args)) if v}
        params = {}
        for kv in a.param:
            k, _, v = kv.partition("=")
            params[k] = int(v)
        m = MF.make([{"name": nm, "n": len(c), "id": "0x" + i.hex()} for nm, c, i in zip(names, codes, ids)],
                    files, program or None, a.semantics, params or None)
        with open(a.out, "wb") as f:
            f.write(MF.dumps(m))
        return {"manifest": a.out, "digest": MF.digest(m), "sequences": len(names), "files": len(files)}
    m = MF.load(a.manifest)
    base = os.path.dirname(os.path.abspath(a.manifest))
    out = {"manifest": a.manifest, "digest": MF.digest(m), "checked": []}
    if a.reference:
        names, codes, ids = _fasta_assembly(a.reference, DNA)
        MF.check_reference(m, [{"name": nm, "n": len(c), "id": "0x" + i.hex()} for nm, c, i in zip(names, codes, ids)])
        out["checked"].append({"role": "reference (ids)", "path": a.reference})
    if a.file:
        for spec in a.file:
            role, _, path = spec.partition("=")
            MF.check_file(m, role, path)
            out["checked"].append({"role": role, "path": path})
    else:
        for f in m["files"]:
            path = os.path.join(base, f["path"])
            if os.path.exists(path):
                if MF.sha256_file(path) != f["sha256"]:
                    raise MF.ManifestError("%s does not match the manifest" % path)
                out["checked"].append({"role": f["role"], "path": f["path"]})
            else:
                out.setdefault("missing", []).append(f["path"])
    return out


def _pipeline(a) -> dict:
    """reuse-reads, reuse-regions, reuse-merge, reuse-calls (gl1seq.pipeline) and manifest."""
    from . import manifest as MF
    from . import pipeline as PL
    from . import reuse as RU
    if a.cmd == "manifest":
        return _manifest_cmd(a)
    if a.cmd == "reuse-merge":
        if not a.reuse:
            res = PL.merge_alignments(a.old_sam, a.new_sam, a.out, command=_command_line(), version=__version__,
                                      unchecked_tools=a.unchecked_tools, jobs=a.jobs, order=a.order)
            res["bound_to_reuse_record"] = False
            return res
        rec = _load_record(a.reuse)
        base = os.path.dirname(os.path.abspath(a.reuse))
        asm = _record_assembly(rec, base, a.max_symbols, a.max_steps)
        m = _record_manifest(rec, base)
        bound = _bind_old_sam(rec, m, a.old_sam)
        PL.check_sam_header(a.old_sam, asm.names, asm.n_old, "old", headerless_ok=bound)
        PL.check_sam_header(a.new_sam, asm.names, asm.n_new, "new")       # its header heads the merged file
        names, au = None, rec.get("audit")
        if au:
            path = os.path.join(base, au["names_file"]["path"])
            if MF.sha256_file(path) != au["names_file"]["sha256"]:
                raise ValueError("%s is not the audit sample the reuse record names" % path)
            with open(path, "rb") as f:
                names = {x for x in f.read().split(b"\n") if x}
        res = PL.merge_alignments_assembly(
            asm, a.old_sam, a.new_sam, a.out, paired=_record_paired(rec), reads=rec["reads_names"],
            remap=rec["remap_names"], remap_names=_record_remap_names(rec, base), audit_names=names,
            command=_command_line(), version=__version__, confidence=(au or {}).get("confidence", 0.95),
            manifest_program=(m or {}).get("program"), unchecked_tools=a.unchecked_tools,
            semantics=rec.get("semantics"), k=(rec.get("parameters") or {}).get("k"), jobs=a.jobs, order=a.order,
            audit_tail=(au or {}).get("mode") == "bound")
        res["old_sam_bound"] = bound
        if au:
            r = res["audit"]
            r.update({k: au.get(k) for k in ("mode", "fraction", "bound", "needed", "exhaustive")})
            r["declaration_held"] = r["differing"] == 0
            if au.get("mode") == "bound":
                # exhaustive: every reused pair was re-mapped, so the run's rate is known, not bounded
                r["target_met"] = r["differing"] == 0 and (bool(au.get("exhaustive")) or r["rate_upper"] <= au["bound"])
        return res
    if a.cmd == "reuse-calls":
        rec = _load_record(a.reuse)
        base = os.path.dirname(os.path.abspath(a.reuse))
        asm = _record_assembly(rec, base, a.max_symbols, a.max_steps)
        m = _record_manifest(rec, base)
        vcf_bound = False
        if m is not None and MF.files_with_role(m, "calls"):
            MF.check_file(m, "calls", a.old_vcf)
            vcf_bound = True
        # the regions must be the ones reuse-regions wrote under this record
        rpath = _regions_record_path(os.path.abspath(a.reuse))
        if not os.path.exists(rpath):
            raise ValueError("no regions record %s: run reuse-regions --reuse first" % rpath)
        with open(rpath) as f:
            rr = json.load(f)
        if rr.get("kind") != "reuse-regions" or rr.get("record_sha256") != MF.sha256_file(a.reuse):
            raise ValueError("%s was not written for this reuse record" % rpath)
        if MF.sha256_file(a.regions) != rr["regions_bed"]["sha256"]:
            raise ValueError("%s is not the regions file reuse-regions wrote" % a.regions)
        old_checked = PL.check_vcf_header(a.old_vcf, asm.names, asm.n_old, "old")
        new_checked = PL.check_vcf_header(a.new_vcf, asm.names, asm.n_new, "new")
        regions: dict = {}
        with open(a.regions) as f:
            for line in f:
                if line.strip():
                    nm, x, y = line.split("\t")[:3]
                    regions.setdefault(nm, []).append((int(x), int(y)))
        regions = {k: sorted(v) for k, v in regions.items()}
        compute: dict = {}
        for nm, v in rr.get("compute", {}).items():
            compute[nm] = [tuple(x) for x in v]
        win = {nm: [tuple(x) for x in v] for nm, v in ((rr.get("audit") or {}).get("windows") or {}).items()}
        # sequences the caller ran on whole: every call there is the new one (a caller whose output at a
        # site depends on more than the reads near it, such as bcftools mpileup at a column of more
        # than 255 reads, THEORY §14.7); the audit's windows on them test nothing and are left out
        whole = sorted({x for spec in a.whole_sequences for x in spec.split(",") if x})
        unknown = [x for x in whole if x not in asm.n_new]
        if unknown:
            raise ValueError("--whole-sequences names %s, which the new assembly does not hold" % ", ".join(unknown))
        win_whole = sum(len(v) for nm, v in win.items() if nm in whole)
        win = {nm: v for nm, v in win.items() if nm not in whole}
        # windows the caller cannot recompute from their reads alone (the caller's runner names them:
        # for bcftools, windows holding a column of more than 255 reads): left out of the audit, and
        # their old calls kept
        skip = set()
        if a.audit_skip:
            with open(a.audit_skip) as f:
                for line in f:
                    if line.strip():
                        nm, x, y = line.split("\t")[:3]
                        skip.add((nm, int(x), int(y)))
            known = {(nm, x, y) for nm, v in ((rr.get("audit") or {}).get("windows") or {}).items() for x, y in v}
            if skip - known:
                raise ValueError("%s names windows the regions record does not hold: %s" % (
                    a.audit_skip, ", ".join("%s:%d-%d" % w for w in sorted(skip - known)[:5])))
        win_skipped = sum(1 for nm, v in win.items() for x, y in v if (nm, x, y) in skip)
        win = {nm: w for nm, w in ((nm, [(x, y) for x, y in v if (nm, x, y) not in skip]) for nm, v in win.items()) if w}
        merge_regions = regions
        if win:
            # the audit windows' new records are written; the windows test the caller's declaration
            merge_regions = {nm: PL.merge_intervals(regions.get(nm, []) + win.get(nm, []), 0, asm.n_new[nm])
                             for nm in asm.names if regions.get(nm) or win.get(nm)}
        if whole:
            merge_regions = dict(merge_regions)
            for nm in whole:
                merge_regions[nm] = [(0, asm.n_new[nm])]
                compute[nm] = [(0, asm.n_new[nm])]
        rename = {}
        for spec in a.rename_sample:
            o, sep, n = spec.partition("=")
            if not sep or not o or not n or o in rename:
                raise ValueError("--rename-sample takes OLD=NEW, once per old sample")
            rename[o] = n
        old_files = {}                               # files that define the calls, as the manifest records them
        if m is not None:
            mbase = os.path.dirname(os.path.join(base, rec["manifest"]["path"])) if rec.get("manifest") else base
            for f in MF.files_with_role(m, "caller-file"):
                old_files[f["path"]] = f["sha256"]
                old_files[os.path.normpath(os.path.join(mbase, f["path"]))] = f["sha256"]
                old_files.setdefault(os.path.basename(f["path"]), f["sha256"])
        res = PL.merge_calls(asm, a.old_vcf, a.new_vcf, merge_regions, a.out, rename or None, a.unchecked_tools,
                             old_files or None, os.getcwd())
        res.update({"old_vcf_bound_by_manifest": vcf_bound, "vcf_headers_checked": {"old": old_checked,
                                                                                      "new": new_checked},
                    "new_records_outside_compute": PL.vcf_records_outside(a.new_vcf, compute) if compute else None,
                    "whole_sequences": whole, "audit_windows_on_whole_sequences": win_whole,
                    "audit_windows_skipped": win_skipped})
        if win:
            res["audit"] = PL.audit_calls(asm, a.old_vcf, a.new_vcf, win)
            res["audit"]["differing"] = res["audit"]["differing_windows"]
            res["audit"]["window_bases"] = rr["audit"]["bases"]
            res["audit"]["declaration_held"] = res["audit"]["differing_windows"] == 0
        return res
    if a.cmd == "reuse-regions":
        if a.reuse:
            rec = _load_record(a.reuse)
            base = os.path.dirname(os.path.abspath(a.reuse))
            asm = _record_assembly(rec, base, a.max_symbols, a.max_steps)
            m = _record_manifest(rec, base, a.manifest)
            if a.manifest and not rec.get("manifest") and m is not None:
                MF.check_file(m, "alignments", a.old_sam)
            bound = _bind_old_sam(rec, m, a.old_sam)
            res = PL.recall_regions_assembly(asm, a.old_sam, a.new_sam, a.pad, a.guard, headerless_ok=bound,
                                             paired=_record_paired(rec), reads=rec["reads_names"],
                                             remap=rec["remap_names"], remap_names=_record_remap_names(rec, base),
                                             manifest_program=(m or {}).get("program"),
                                             unchecked_tools=a.unchecked_tools, semantics=rec.get("semantics"),
                                             k=(rec.get("parameters") or {}).get("k"), jobs=a.jobs)
            if a.plan:
                from . import plan as PN
                cb = sum(y - x for v in res["compute"].values() for x, y in v)
                res["plan"] = PN.plan_calls(sum(asm.n_new.values()), cb, sum(len(v) for v in res["compute"].values()),
                                            _rates(a))
                if a.plan == "auto" and res["plan"]["choice"] == "recompute":
                    res["regions"] = {nm: [(0, asm.n_new[nm])] for nm in asm.names}
                    res["compute"] = dict(res["regions"])
                    res["plan"]["applied"] = True
            win, akey = {}, None
            if a.audit_windows > 0:
                akey = bytes.fromhex(a.audit_key) if a.audit_key else os.urandom(16)
                win = PL.audit_windows(res["regions"], asm.n_new, asm.names, a.audit_windows, a.audit_window_bases,
                                       akey)
                for nm, v in win.items():          # the caller computes the windows too, with the guard band
                    res["compute"][nm] = PL.merge_intervals(
                        res["compute"].get(nm, []) + [(x - a.guard, y + a.guard) for x, y in v], 0, asm.n_new[nm])
            PL.write_bed_assembly(a.regions, res["regions"], asm.names)
            PL.write_bed_assembly(a.compute, res["compute"], asm.names)
            rr = {"gsq": 3, "kind": "reuse-regions", "record_sha256": MF.sha256_file(a.reuse),
                  "old_sam": MF.sha256_file(a.old_sam), "new_sam": MF.sha256_file(a.new_sam), "pad": a.pad,
                  "guard": a.guard,
                  "regions_bed": {"path": _rel(a.regions, base), "sha256": MF.sha256_file(a.regions)},
                  "compute_bed": {"path": _rel(a.compute, base), "sha256": MF.sha256_file(a.compute)},
                  "compute": {nm: [list(x) for x in v] for nm, v in res["compute"].items()},
                  "audit": ({"key": akey.hex(), "count": a.audit_windows, "bases": a.audit_window_bases,
                             "windows": {nm: [list(x) for x in v] for nm, v in win.items()}} if win else None)}
            rpath = _regions_record_path(os.path.abspath(a.reuse))
            with open(rpath, "w") as f:
                json.dump(rr, f)
                f.write("\n")
            res["regions"] = sum(len(v) for v in res["regions"].values())
            res["compute"] = sum(len(v) for v in res["compute"].values())
            res.update({"regions_bed": a.regions, "compute_bed": a.compute, "old_sam_bound_by_manifest": bound,
                        "regions_record": rpath, "audit_windows": sum(len(v) for v in win.values())})
            return res
        if not a.certificate:
            raise ValueError("reuse-regions takes a certificate or --reuse")
        cert = _load_certificate(a.certificate, a.max_symbols)
        change = RU.Change.of(cert, max_symbols=a.max_symbols, max_steps=a.max_steps)
        res = PL.recall_regions(change, a.old_sam, a.new_sam, a.pad, a.guard, a.unchecked_tools, jobs=a.jobs)
        PL.write_bed(a.regions, a.name, res["regions"])
        PL.write_bed(a.compute, a.name, res["compute"])
        res["regions"], res["compute"] = len(res["regions"]), len(res["compute"])
        res.update({"regions_bed": a.regions, "compute_bed": a.compute})
        return res
    # reuse-reads
    loaded = [_load_certificate(c, a.max_symbols, digest=True) for c in a.certificate]
    certs = [c for c, _ in loaded]
    profiles = {int(c["profile"]) for c in certs}
    if len(profiles) != 1:
        raise ValueError("the certificates use different alphabets")
    m = MF.load(a.manifest) if a.manifest else None
    known = _manifest_reference(m, a.old)
    names, codes, ids = _fasta_assembly(a.old, profiles.pop(), known)
    import time as _time
    t_verify = _time.perf_counter()
    asm = PL.AssemblyChange.of(certs, names, codes, ids, max_symbols=a.max_symbols, max_steps=a.max_steps)
    verify_s = _time.perf_counter() - t_verify          # paid again by reuse-merge and reuse-regions (planner v2)
    if len(a.reads) not in (1, 2):
        raise ValueError("--reads takes one or two FASTQ files")
    out1 = a.remap + ("_1.fq" if len(a.reads) == 2 else ".fq")
    out2 = a.remap + "_2.fq" if len(a.reads) == 2 else None
    reads_sha = None
    if m is not None:
        MF.check_reference(m, asm.describe("old"))
        reads_sha = [MF.sha256_file(x) for x in a.reads]          # checked before the work, not after
        want = [f.get("sha256") for f in MF.files_with_role(m, "reads")]
        if want != reads_sha:
            raise MF.ManifestError("the reads are not the ones the manifest names, in its order")
        MF.check_parameters(m, "align/minimap2-sr", {"k": a.k, "window": a.window})
    counts, cache = None, None
    if a.max_occ is not None:
        bases = sum(len(c) for c in codes)
        per = 12 if a.kmer_counts and os.path.exists(a.kmer_counts) else 24
        if per * bases > a.max_memory_gb * 1e9:
            raise ValueError("align/minimap2-sr/1 needs the old reference's k-mer counts, about %.0f GB for %d bases "
                             "(more than --max-memory-gb %.0f): use the default align/minimap2-sr/2, which needs none"
                             % (per * bases / 1e9, bases, a.max_memory_gb))
    if a.kmer_counts and a.max_occ is None:
        raise ValueError("--kmer-counts serves --max-occ (align/minimap2-sr/1); without an exemption no counts are needed")
    if a.kmer_counts:
        label = PL.kmer_label(ids)
        if os.path.exists(a.kmer_counts):
            bound = m is not None and bool(MF.files_with_role(m, "kmer-counts"))
            if bound:
                MF.check_file(m, "kmer-counts", a.kmer_counts)
            counts, cache = RU.KmerCounts.load(a.kmer_counts, label, a.k), "read"
        else:
            counts, cache = RU.KmerCounts(codes, a.k), "written"
            counts.save(a.kmer_counts, label)
    domain = {"status": "assumed (no old SAM or manifest names the aligner)"}
    if not a.unchecked_tools:
        from . import binding as BD
        sem = "align/minimap2-sr/2" if a.max_occ is None else "align/minimap2-sr/1"
        pg = BD.sam_header(a.old_sam)["pg"] if a.old_sam else []
        ref_bases = max(sum(asm.n_old.values()), sum(asm.n_new.values()))
        if pg:
            domain = BD.semantics_domain(sem, BD.describe_aligner(pg[0]), a.k, ref_bases)
            domain["from"] = "old SAM @PG"
        elif m is not None and m.get("program"):
            mp = m["program"]
            domain = BD.semantics_domain(sem, {"program": mp.get("name", ""), "options": BD.normalize_command(
                mp.get("name", ""), mp.get("args", ""))}, a.k, ref_bases)
            domain["from"] = "manifest"
    else:
        domain = {"status": "unchecked by request"}
    moving_rule, moved, moved_stats = None, None, None
    if a.tie_tags and a.moving_rule not in (None, "tie-free"):
        raise ValueError("--tie-tags means --moving-rule tie-free")
    rule = a.moving_rule or ("tie-free" if a.tie_tags else "stationary")
    if not asm.coordinate_preserving():
        if rule in ("tie-free", "unique") and not a.old_sam:
            raise ValueError("--moving-rule %s reads the old alignments: give --old-sam" % rule)
        moving_rule = rule
    forced = {}

    def force_set():
        # the tie-free or unique rule's pairs to re-map (read from the old SAM only when classification needs them)
        if moving_rule in ("tie-free", "unique") and "set" not in forced:
            longs = [nm for nm in asm.names if max(asm.n_old[nm], asm.n_new[nm]) >= PL.TIE_FREE_MAX_LEN]
            forced["set"] = (PL.tie_flagged_pairs(a.old_sam, mask=PL.tie_mask(asm), long_names=longs, as_hashes=True)
                             if moving_rule == "tie-free" else PL.tied_pairs(a.old_sam, as_hashes=True))
        return forced.get("set")

    cache_label = _block_cache_label(asm, [sha for _, sha in loaded], a.k, a.window, a.max_occ, moving_rule)
    cached = _load_block_cache(a.block_cache, cache_label) if a.block_cache and os.path.exists(a.block_cache) else {}

    def moved_set():
        # the stationary test's block: k-mers with an occurrence in a piece copied to another position
        nonlocal moved, moved_stats
        if moving_rule and moved is None and moved_stats is None:
            if "moved" in cached:
                moved, moved_stats = cached["moved"]
            elif asm.stationary_fraction() < 0.01:        # hardly anything stays: every k-mer counts as moved
                moved_stats = {"kind": "all", "moved_bases": asm.moved_bases()}
            else:
                moved, moved_stats = PL.moved_block(asm, None, a.k)
        return moved

    def get_block():
        nonlocal block
        if block is None:
            block = cached["block"] if "block" in cached else PL.block_set(asm, None, None, a.k, a.window, a.max_occ,
                                                                            counts)
        return block
    if not 0.0 <= a.audit <= 1.0:
        raise ValueError("--audit takes a fraction between 0 and 1")
    audit_n = 0
    if a.audit_bound is not None:
        if a.audit:
            raise ValueError("give --audit or --audit-bound, not both")
        audit_n = PL.audit_size(a.audit_bound, a.audit_confidence)
    audit_key = bytes.fromhex(a.audit_key) if a.audit_key else os.urandom(16)
    fq2 = a.reads[1] if len(a.reads) == 2 else None
    plan, block = None, None
    if a.plan:
        # decide before the expensive work: from the certificate and the read count, then (only if
        # reuse may pay) from a keyed 1% sample classified against the block set, which the full
        # classification then reuses; the time spent deciding is reported
        import time
        from . import plan as PN
        t0 = time.perf_counter()
        rates = _rates(a)
        n_est, exact = PL.estimate_pairs(a.reads[0])
        zs = sum(PN.zone_symbols(ch, a.k, a.window) for ch in asm.changes.values())
        stationary = moving_rule == "stationary"
        ref_bases = sum(asm.n_old.values())
        plan = PN.plan_reads_early(n_est, zs, rates, asm.stationary_fraction() if stationary else 1.0,
                                   asm.moved_bases() if moving_rule else 0, ref_bases, verify_s)
        plan.update({"pairs_estimated": n_est, "pairs_counted": exact, "zone_symbols": zs})
        if plan["choice"] == "reuse":
            tb = time.perf_counter()
            get_block()
            plan["block_set_s"] = time.perf_counter() - tb
            ts = time.perf_counter()
            frac = min(1.0, max(0.01, 2000 / max(1, n_est)))   # 1%, but at least about 2,000 pairs
            smp = PL.sample_to_remap(a.reads[0], fq2, a.k, block, os.urandom(16), frac, force_set(), a.threads,
                                     moved_set(), moving_rule)
            smp["fraction_sampled"] = frac
            plan["sample_s"] = time.perf_counter() - ts
            f = smp["fraction"] if smp["fraction"] is not None else 1.0
            p2 = PN.plan_reads_v2(n_est, f, rates, ref_bases, verify_s=verify_s, classified=False,
                                  audited=audit_n or int(a.audit * n_est))
            plan.update({k: p2[k] for k in ("stage", "choice", "reuse_s", "full_s", "predicted_saving_s",
                                            "fraction_remap", "model", "reuse_typical_s")})
            plan["stage"] = "sample"
            plan["sample"] = smp
        plan["decision_s"] = time.perf_counter() - t0
        plan["applied"] = a.plan == "auto" and plan["choice"] == "recompute"
    audit_names = None
    if plan is not None and plan["applied"]:
        res = PL.copy_reads(a.reads[0], fq2, out1, out2)          # every pair re-mapped: no classification
        res.update({"k": a.k, "window": a.window, "max_occ": a.max_occ, "classified": False,
                    "semantics": "align/minimap2-sr/2" if a.max_occ is None else "align/minimap2-sr/1"})
        audit_n, a.audit = 0, 0.0                                  # nothing is reused, so nothing to audit
    else:
        res = PL.reads_to_remap(asm, None, None, a.reads[0], fq2, out1, out2, a.k, a.window, a.max_occ, a.threads,
                                counts=counts, names=True, force=force_set(), digests=True, audit=a.audit,
                                audit_key=audit_key, audit_n=audit_n, block=get_block(), moved=moved_set(),
                                moving=moving_rule)
        if a.block_cache and not cached:
            _save_block_cache(a.block_cache, cache_label, block, (moved, moved_stats) if moving_rule else None)
        res["block_cache"] = None if not a.block_cache else ("read" if cached else "written")
        res.pop("forced_names", None)
        audit_names = res.pop("audit_names", None)
    sha = res.pop("sha256")
    remap_keys = res.pop("remap_hashes")
    if reads_sha is not None and reads_sha != sha["reads"]:
        raise ValueError("the reads changed while they were read")
    reads_sha = sha["reads"]
    remap_sha = sha["remap"]
    del counts
    if plan is not None:
        res["plan"] = plan
    record = a.record or a.remap + ".reuse.json"
    base = os.path.dirname(os.path.abspath(record))
    audit = None
    if a.audit > 0 or audit_n > 0:
        ns = PL.NameSet()
        for x in audit_names:
            ns.add(x)
        names_path = a.remap + ".audit.txt"
        with open(names_path, "wb") as f:
            f.write(b"".join(x + b"\n" for x in sorted(audit_names)))
        audit = {"mode": "bound" if audit_n else "fraction", "fraction": a.audit or None,
                 "bound": a.audit_bound, "confidence": a.audit_confidence if audit_n else 0.95,
                 "needed": audit_n or None, "exhaustive": bool(audit_n) and len(audit_names) == res["reused"],
                 "key": audit_key.hex(), "pairs": len(audit_names), "names": ns.as_dict(),
                 "names_file": {"path": _rel(names_path, base), "sha256": MF.sha256_file(names_path)}}
    names_file = a.remap + ".remap-names.npy"
    import numpy as np
    with open(names_file, "wb") as f:
        np.save(f, remap_keys, allow_pickle=False)
    cert_entries = []
    for path, (_, sha), nm in zip(a.certificate, loaded, asm.cert_order):
        ch = asm.changes[nm]                      # verified once, above; the record names the bytes verified
        cert_entries.append({"path": _rel(path, base), "sha256": sha, "sequence": nm,
                             "input": "0x" + ch.input_id.hex(), "output": "0x" + ch.output_id.hex(),
                             "coordinate_preserving": PL.coordinate_preserving(ch)})
    rec = {"gsq": 3, "kind": "reuse-record", "semantics": res["semantics"],
           "parameters": {"k": a.k, "window": a.window, "max_occ": a.max_occ},
           "old": asm.describe("old"), "new": asm.describe("new"), "certificates": cert_entries,
           "reads": [{"path": _rel(x, base), "sha256": h} for x, h in zip(a.reads, reads_sha)],
           "reads_names": res["names"]["all"],
           "remap": [{"path": _rel(x, base), "sha256": h} for x, h in zip([y for y in (out1, out2) if y], remap_sha)],
           "remap_names": res["names"]["remap"], "paired": len(a.reads) == 2,
           "remap_names_file": {"path": _rel(names_file, base), "sha256": MF.sha256_file(names_file),
                                "format": "sorted uint64 BLAKE2b-64 name hashes (numpy .npy)"},
           "audit": audit, "moving_rule": moving_rule, "aligner_domain": domain,
           "moving_rule_condition": MOVING_RULE_CONDITION.get(moving_rule), "moved_block": moved_stats,
           "tie_bits": PL.tie_mask(asm) if moving_rule == "tie-free" else None,
           "tie_report_version": PL.TIE_REPORT_VERSION if moving_rule == "tie-free" else None,
           "old_sam": ({"path": _rel(a.old_sam, base), "sha256": MF.sha256_file(a.old_sam)} if a.old_sam else None),
           "manifest": None if m is None else {"path": _rel(a.manifest, base), "sha256": MF.sha256_file(a.manifest),
                                               "digest": MF.digest(m)}}
    with open(record, "w") as f:
        json.dump(rec, f, indent=1)
        f.write("\n")
    res.pop("names")
    single = len(asm.names) == 1 and len(asm.changes) == 1
    res.update({"input": cert_entries[0]["input"] if single else None,
                "output": cert_entries[0]["output"] if single else None,
                "sequences": len(asm.names), "changed_sequences": sorted(asm.changes),
                "remap": [x for x in (out1, out2) if x], "record": record,
                "audit_needed": audit_n or None, "audit_exhaustive": (audit or {}).get("exhaustive"),
                "moving_rule": moving_rule, "moving_rule_condition": MOVING_RULE_CONDITION.get(moving_rule),
                "moved_block": moved_stats, "aligner_domain": domain,
                "coordinate_preserving": asm.coordinate_preserving(), "manifest_checked": m is not None,
                "reference_ids": "from the manifest (file SHA-256)" if known is not None else "computed"})
    if cache:
        res["kmer_counts"] = {"file": a.kmer_counts, "cache": cache,
                              "named_by_manifest": cache == "read" and m is not None
                              and bool(MF.files_with_role(m, "kmer-counts"))}
    return res


def _write_chain_bundle(path: str, text: str, cert: dict, res: dict, names) -> None:
    """A chain file with what makes it checkable: the certificate (PATH.gsq) and a sidecar
    (PATH.json) naming the sequence ids and the digests of the chain and of the certificate."""
    import hashlib
    from . import binary as BIN
    from .tree import seq_id
    from . import certify as CE
    with open(path, "w") as f:
        f.write(text)
    blob = BIN.encode_certificate_compact(cert)
    with open(path + ".gsq", "wb") as f:
        f.write(blob)
    prof = CE._uint(cert["profile"], "profile")
    nm = list(names) if names else ["input%d" % k for k in range(len(cert["inputs"]))] + ["output"]
    side = {"gsq": 3, "kind": "chain-sidecar",
            "chain": os.path.basename(path), "chain_sha256": hashlib.sha256(text.encode()).hexdigest(),
            "certificate": os.path.basename(path) + ".gsq", "certificate_sha256": hashlib.sha256(blob).hexdigest(),
            "inputs": [{"name": n, "id": "0x" + seq_id(prof, CE._uint(t["n"], "n"), CE._hx(t["top"])).hex(),
                        "n": CE._uint(t["n"], "n")} for n, t in zip(nm[:-1], cert["inputs"])],
            "output": {"name": nm[-1], "id": res.get("output"), "n": res.get("n")},
            "check": "gsq verify %s.gsq --check-chain %s" % (os.path.basename(path), os.path.basename(path))}
    with open(path + ".json", "w") as f:
        json.dump(side, f, indent=1)
        f.write("\n")


def main():
    sys.exit(run())


if __name__ == "__main__":
    main()
