"""MCP server (stdio, JSON-RPC 2.0, newline-delimited) exposing gl1-seq to AI agents.

Python standard library only. Run `gsq mcp` (or `python -m gl1seq mcp`) and point an MCP client
at that command. Every tool returns structured JSON (structuredContent) plus the same JSON as
text. Ids are content addresses, so an id one agent returns can be verified by any other agent,
offline or on chain; branch writes are compare-and-swap and recognize their own retries.
"""
from __future__ import annotations

import json
import os
import sys
import traceback
from typing import Any, Callable, Dict

from . import __version__
from .api import Service

PROTOCOL = "2025-06-18"
SUPPORTED = ("2025-06-18", "2025-03-26", "2024-11-05")

INSTRUCTIONS = """gl1-seq is git for biological sequences with verifiable ids.
- Every sequence has one id: keccak256 over its canonical Merkle tree (profile dna|rna|protein|text).
  The same sequence gets the same id on any machine and on the GenesisL1 chain.
- Refer to things by revision: a branch name (main), a hex id or prefix, REV~1 (parent), REV^2
  (second parent), REV:chr1 (one sequence of an assembly).
- Ask for ranges (gsq_get with start/end), not whole genomes; add proof=true to get a proof any
  agent can check with gsq_verify_proof without trusting this server.
- Edits are lists of {pos, del, ins} (0-based; replace [pos, pos+del) by the letters ins).
- Commits record provenance in meta (agent, model, tool, parameters). Branches move by
  compare-and-swap: pass expected = the commit id your read returned, and a write is refused
  (nothing committed) if another agent moved the branch since; a repeated call returns the commit
  it already made.
- gsq_derive records how a sequence was produced (slice, concat, revcomp, translate, convert,
  apply) as a receipt anyone can re-check; certify=true (or gsq_certify) adds a certificate that a
  third party checks from the changed region alone, and gsq_verify_certificate checks one.
- gsq_blame tells which commit (and so which agent, evidence and message) last changed each base;
  gsq_search finds motifs (IUPAC codes allowed) on both strands.
- gsq_gene_compare compares a gene across the genomes of a genome pack (a local mirror of the chain or a
  prepared pack): variants with HGVS and consequence terms, frequencies, and the distinct proteins.
- Work follows the size of the change, not of the genome: a read, an edit or a diff of a few
  edits takes milliseconds; a diff of two chromosomes that differ at tens of thousands of sites
  takes seconds."""


def _s(props: Dict[str, Any], required=()) -> dict:
    return {"type": "object", "properties": props, "required": list(required), "additionalProperties": False}


STR = {"type": "string"}
INT = {"type": "integer", "minimum": 0}
BOOL = {"type": "boolean"}
EDITS = {"type": "array", "items": _s({"pos": INT, "del": INT, "ins": STR}, ["pos"]),
         "description": "replace [pos, pos+del) by the letters ins"}
META = {"type": "object", "description": "provenance: agent, model, tool, parameters (no floats)"}
REV = {"type": "string", "description": "revision: branch, id, prefix, REV~N, REV^N, REV:NAME"}
EXPECTED = {"type": "string", "description": "the commit id you read (from gsq_get, gsq_info or gsq_branch); "
            "the write is refused if the branch moved since, and a retry returns the commit it already made. "
            "'' means the branch must not exist yet"}


def tool(name, title, desc, schema, fn: Callable, read_only=False, idempotent=True):
    return {"name": name, "title": title, "description": desc, "inputSchema": schema, "fn": fn,
            "annotations": {"readOnlyHint": read_only, "idempotentHint": idempotent, "destructiveHint": False,
                            "openWorldHint": False}}


def make_tools(svc: Service):
    return [
        tool("gsq_add", "Add a sequence or FASTA file",
             "Store a sequence (letters) or every record of a FASTA file (fasta_path must lie under the server's "
             "allowed directories, GSQ_ALLOW); returns content ids. With message, also commit.",
             _s({"sequence": STR, "fasta_path": STR, "profile": {"type": "string", "enum": ["dna", "rna", "protein", "text"]},
                 "name": STR, "message": STR, "branch": STR, "author": STR, "meta": META, "expected": EXPECTED}),
             lambda a: svc.add(**a)),
        tool("gsq_get", "Read a range", "Letters of [start, end) of a sequence (soft-masked runs in lowercase); proof=true adds a range proof.",
             _s({"ref": REV, "start": INT, "end": INT, "proof": BOOL, "soft_mask": BOOL}, ["ref"]),
             lambda a: svc.get(**a), read_only=True),
        tool("gsq_info", "Describe an object", "Kind, length, profile, members, parents, provenance of any id or revision.",
             _s({"ref": REV}, ["ref"]), lambda a: svc.info(**a), read_only=True),
        tool("gsq_edit", "Edit a sequence", "Apply edits to a sequence, a view, or one member of an assembly "
             "(ref REV:NAME, or member=NAME); returns the new ids. With message, also commit on branch, on top of "
             "the commit that was edited. Give expected (the commit you read) so a stale or repeated call cannot "
             "commit twice or over someone else's work.",
             _s({"ref": REV, "edits": EDITS, "member": STR, "message": STR, "branch": STR, "author": STR, "meta": META,
                 "expected": EXPECTED, "certify": BOOL}, ["ref", "edits"]), lambda a: svc.edit(**a), idempotent=False),
        tool("gsq_diff", "Diff two revisions", "Per-sequence added/removed/changed, with normalized edit scripts (VCF-style left-aligned).",
             _s({"a": REV, "b": REV, "max_edits": INT}, ["a", "b"]), lambda a: svc.diff(**a), read_only=True),
        tool("gsq_merge", "Merge two commits", "Three-way merge at base resolution from the merge base; reports conflicts instead of guessing unless prefer is set.",
             _s({"ours": REV, "theirs": REV, "message": STR, "prefer": {"type": "string", "enum": ["ours", "theirs"]},
                 "branch": STR, "author": STR, "meta": META, "expected": EXPECTED}, ["ours", "theirs"]),
             lambda a: svc.merge(**a)),
        tool("gsq_merge3", "Merge sequence versions", "Three-way merge of sequences given base, ours and theirs.",
             _s({"base": REV, "ours": REV, "theirs": REV, "prefer": {"type": "string", "enum": ["ours", "theirs"]}},
                ["base", "ours", "theirs"]), lambda a: svc.merge3(**a)),
        tool("gsq_commit", "Commit a tree", "Record a commit for a sequence, view or assembly with provenance metadata. "
             "On an existing branch the commit's first parent must be where the branch is (or give expected).",
             _s({"tree": REV, "message": STR, "parents": {"type": "array", "items": STR}, "author": STR, "meta": META,
                 "branch": STR, "expected": EXPECTED}, ["tree", "message"]), lambda a: svc.commit(**a)),
        tool("gsq_log", "History", "First-parent history of a revision.", _s({"ref": REV, "limit": INT}),
             lambda a: svc.log(**a), read_only=True),
        tool("gsq_branch", "Branches", "List branches; show one; or move one with compare-and-swap (expected = the value you last saw).",
             _s({"name": STR, "commit": REV, "expected": STR, "force": BOOL}), lambda a: svc.branch(**a), idempotent=False),
        tool("gsq_prove", "Range proof", "A self-contained proof of [start, end) against the sequence id (Keccak-256 only).",
             _s({"ref": REV, "start": INT, "end": INT}, ["ref", "start", "end"]), lambda a: svc.prove(**a), read_only=True),
        tool("gsq_verify_proof", "Verify a range proof", "Check a proof from any source; returns the proven letters if valid.",
             _s({"proof": {"type": "object"}}, ["proof"]), lambda a: svc.verify_proof(**a), read_only=True),
        tool("gsq_derive", "Derive a sequence", "slice/concat/revcomp/translate/convert/apply with a receipt that anyone can re-check.",
             _s({"op": {"type": "string", "enum": ["slice", "concat", "revcomp", "translate", "convert", "apply"]},
                 "inputs": {"type": "array", "items": STR}, "start": INT, "end": INT, "frame": INT, "table": INT,
                 "to_stop": BOOL, "to_profile": STR, "edits": EDITS, "materialize": BOOL, "certify": BOOL}, ["op", "inputs"]),
             lambda a: svc.derive(**a)),
        tool("gsq_certify", "Certify a derivation or an edit",
             "A splice certificate (SPEC 9.1): proof, checkable by anyone without the sequences and without a "
             "challenge game, that a sequence is an edit, slice, concatenation or rearrangement of others; size "
             "follows the number of changes, not the genome. Give receipt (certifies a stored derivation), or base "
             "with edits (certifies base -> edited; target names an existing result to check instead).",
             _s({"receipt": REV, "base": REV, "edits": EDITS, "target": REV, "binary": BOOL}),
             lambda a: svc.certify(**a), read_only=True),
        tool("gsq_history", "Verifiable history",
             "A bundle that lets anyone check, from one trusted root sequence id and without the data, that the "
             "head of a branch is that root plus exactly the certified changes, commit by commit (ids recomputed, "
             "provenance bound). ref = REV:NAME for an assembly member.",
             _s({"ref": REV, "member": STR, "limit": INT}, ["ref"]), lambda a: svc.history(**a), read_only=True),
        tool("gsq_verify_certificate", "Verify a certificate",
             "Check a splice certificate, certified receipt or history bundle from any source (JSON object, or 0x-hex of the binary "
             "form). Valid means the output is exactly the stated pieces and, for registered inputs, their canonical tree. "
             "Optional: lift intervals [start, end) of input `input` (of the root, for a history) into the output, and "
             "trace where output intervals come from (origin); both answers are proven by the certificate itself, "
             "a liftover that needs no alignment or chain file to be trusted. chain=true also returns the verified map "
             "as a UCSC chain file for liftOver or CrossMap (names: one per input, then the output's).",
             _s({"certificate": {"type": ["object", "string"]},
                 "lift": {"type": "array", "items": {"type": "array", "items": INT}},
                 "input": INT, "strict": BOOL,
                 "origin": {"type": "array", "items": {"type": "array", "items": INT}},
                 "chain": BOOL, "names": {"type": "array", "items": STR}}, ["certificate"]),
             lambda a: svc.verify_certificate(**a), read_only=True),
        tool("gsq_verify_receipt", "Verify a receipt", "Recompute a derivation and compare ids.",
             _s({"receipt": REV}, ["receipt"]), lambda a: svc.verify_receipt(**a), read_only=True),
        tool("gsq_liftover", "Lift intervals", "Map [start, end) intervals from one version of a sequence to another through the exact edit script.",
             _s({"source": REV, "target": REV, "intervals": {"type": "array", "items": {"type": "array", "items": INT}},
                 "strict": BOOL}, ["source", "target", "intervals"]), lambda a: svc.liftover(**a), read_only=True),
        tool("gsq_blame", "Blame", "Which commit last changed each base of [start, end): segments with the commit, "
             "author, time, message and provenance metadata (first-parent history).",
             _s({"ref": REV, "start": INT, "end": INT, "max_commits": INT}, ["ref"]),
             lambda a: svc.blame(**a), read_only=True),
        tool("gsq_search", "Search a motif", "Positions of a motif in a sequence, on both strands for nucleotides; "
             "IUPAC codes in the pattern match their bases (R = A or G, N = any).",
             _s({"ref": REV, "pattern": STR, "start": INT, "end": INT, "both_strands": BOOL, "max_hits": INT},
                ["ref", "pattern"]), lambda a: svc.search(**a), read_only=True),
        tool("gsq_aliases", "Identifiers", "gsq id, GA4GH refget (SQ.) and MD5 of a sequence.",
             _s({"ref": REV}, ["ref"]), lambda a: svc.aliases(**a), read_only=True),
        tool("gsq_reuse", "Certified reuse",
             "Given a splice certificate between two sequences and pairs [old record, new record] (transcript or "
             "variant records, SPEC 15), decide which results of a semantics (cds/1, protein/1, promoter/1, uniq/1, "
             "conseq/1) computed on the old sequence still hold on the new one without recomputing. The checker "
             "derives every dependency from the records itself; uniq/1 also needs `old` and `new` sequence refs.",
             _s({"certificate": {"type": ["object", "string"]}, "semantics": STR,
                 "pairs": {"type": "array", "items": {"type": "array"}}, "params": {"type": "object"},
                 "old": REV, "new": REV}, ["certificate", "semantics", "pairs"]),
             lambda a: svc.reuse(**a), read_only=True),
        tool("gsq_seqcol", "Collection digests", "GA4GH sequence-collection (seqcol) digests of an assembly or commit: "
             "names, lengths and refget ids of its members, the level-1 attribute digests and the level-0 digest that names the "
             "collection (seqcol 1.0.0 recommended schema: names and sequences are inherent).",
             _s({"ref": REV}, ["ref"]), lambda a: svc.seqcol(**a), read_only=True),
        tool("gsq_find", "Find", "Resolve a refget id, sequence name, branch or hex prefix.", _s({"query": STR}, ["query"]),
             lambda a: svc.find(**a), read_only=True),
        tool("gsq_export", "Export FASTA", "FASTA text of a sequence, view or assembly.",
             _s({"ref": REV, "width": INT, "soft_mask": BOOL}, ["ref"]), lambda a: svc.export(**a), read_only=True),
        tool("gsq_stats", "Repository status", "Object counts, bytes, branches.", _s({}), lambda a: svc.stats(), read_only=True),
        tool("gsq_genome_info", "Genome pack contents", "The assemblies, sequences, genomes and gene count of a genome pack "
             "(prepared with gl1seq.genome.prepare, or a mirror of the chain from gl1seq.genome.mirror); the pack must be under GSQ_ALLOW.",
             _s({"pack": STR}, ["pack"]), lambda a: svc.genome_info(**a), read_only=True),
        tool("gsq_gene_compare", "Compare a gene across genomes",
             "One transcript of a gene (by symbol or Ensembl id; default MANE Select) across the genomes of a genome pack: every "
             "variant with HGVS g./c./p., Sequence Ontology consequence terms and VEP impact, allele count and frequency, hom/het; "
             "every distinct protein the haplotypes make, with its carriers, its change and whether it equals UniProt's. "
             "Only the region is read. format json (bounded: max_variants, most severe first) or text: summary, tsv, vcf, fasta, "
             "aln (aligned FASTA), clustal. mode exons (default, 20 intronic bases each side), transcript or gene (5 kb flanks).",
             _s({"pack": STR, "gene": STR, "transcript": STR, "genomes": {"type": "array", "items": STR},
                 "mode": {"type": "string", "enum": ["exons", "transcript", "gene"]}, "flank": INT,
                 "format": {"type": "string", "enum": ["json", "summary", "tsv", "vcf", "fasta", "aln", "clustal"]},
                 "max_variants": INT, "max_proteins": INT, "max_chars": INT}, ["pack", "gene"]),
             lambda a: svc.gene_compare(**a), read_only=True),
        tool("gsq_chain_plan", "Plan an on-chain upload", "Transactions, bytes and gas to verify and register a tree on GenesisL1.",
             _s({"ref": REV, "max_tx_bytes": INT, "max_tx_gas": INT}, ["ref"]), lambda a: svc.chain_plan(**a), read_only=True),
    ]


def allowed_dirs(repo_path: str) -> list:
    """Directories gsq_add may read FASTA files from: $GSQ_ALLOW (os.pathsep-separated), or else
    the directory that holds the repository. An agent cannot make the server read other files."""
    env = os.environ.get("GSQ_ALLOW")
    if env:
        return [d for d in env.split(os.pathsep) if d]
    return [os.path.dirname(os.path.realpath(repo_path))]


class Server:
    def __init__(self, repo_path=None, out=None):
        path = repo_path or os.environ.get("GSQ_REPO") or os.path.join(os.getcwd(), ".gsq")
        self.svc = Service(path, allow_paths=allowed_dirs(path))
        self.tools = {t["name"]: t for t in make_tools(self.svc)}
        self.out = out or sys.stdout

    def send(self, msg: dict):
        self.out.write(json.dumps(msg, separators=(",", ":"), default=str) + "\n")
        self.out.flush()

    def handle(self, msg: dict):
        mid = msg.get("id")
        method = msg.get("method")
        params = msg.get("params") or {}
        if mid is None:                  # notifications (initialized, cancelled, ...) need no reply
            return None
        try:
            if method == "initialize":
                want = params.get("protocolVersion", PROTOCOL)
                return {"jsonrpc": "2.0", "id": mid, "result": {
                    "protocolVersion": want if want in SUPPORTED else PROTOCOL,
                    "capabilities": {"tools": {"listChanged": False}},
                    "serverInfo": {"name": "gl1seq", "title": "gl1-seq: git for sequences", "version": __version__},
                    "instructions": INSTRUCTIONS}}
            if method == "ping":
                return {"jsonrpc": "2.0", "id": mid, "result": {}}
            if method == "tools/list":
                tools = [{k: v for k, v in t.items() if k != "fn"} for t in self.tools.values()]
                return {"jsonrpc": "2.0", "id": mid, "result": {"tools": tools}}
            if method == "tools/call":
                name = params.get("name")
                t = self.tools.get(name)
                if t is None:
                    return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32602, "message": f"unknown tool {name}"}}
                try:
                    res = t["fn"](params.get("arguments") or {})
                    res = json.loads(json.dumps(res, default=str))
                    return {"jsonrpc": "2.0", "id": mid, "result": {
                        "content": [{"type": "text", "text": json.dumps(res, separators=(",", ":"))}],
                        "structuredContent": res, "isError": False}}
                except Exception as e:      # tool errors are results the agent can read and fix
                    err = {"error": type(e).__name__, "message": str(e)}
                    return {"jsonrpc": "2.0", "id": mid, "result": {
                        "content": [{"type": "text", "text": json.dumps(err)}], "structuredContent": err, "isError": True}}
            if method in ("resources/list", "prompts/list"):
                key = "resources" if method.startswith("resources") else "prompts"
                return {"jsonrpc": "2.0", "id": mid, "result": {key: []}}
            return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32601, "message": f"method not found: {method}"}}
        except Exception as e:
            return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32603, "message": str(e),
                                                           "data": traceback.format_exc(limit=3)}}

    def serve(self, inp=None):
        inp = inp or sys.stdin
        for line in inp:
            line = line.strip()
            if not line:
                continue
            try:
                msg = json.loads(line, object_pairs_hook=_distinct_keys)
            except ValueError as e:          # malformed JSON, or a repeated key (ambiguous, so refused)
                self.send({"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error: " + str(e)}})
                continue
            batch = msg if isinstance(msg, list) else [msg]
            for m in batch:
                r = self.handle(m)
                if r is not None:
                    self.send(r)


def _distinct_keys(pairs):
    """An object of a message; a key given twice makes the message ambiguous (SPEC §10.1 for metadata)."""
    d = {}
    for k, v in pairs:
        if k in d:
            raise ValueError(f"repeated key {k!r}")
        d[k] = v
    return d


def serve(repo_path=None):
    Server(repo_path).serve()
