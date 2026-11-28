"""Transcript models as canonical records (for derivations and certified reuse; SPEC §15).

A transcript record is the part of an annotation that a computation on a transcript reads, in a
canonical, coordinate-explicit form:

    {"id": str, "gene": str, "strand": "+" | "-",
     "cds": [[start, end], ...],          0-based, half-open, ascending, non-overlapping
     "phase": 0 | 1 | 2,                  bases before the first complete codon, transcript order
     "code": int,                         NCBI genetic code table (1: standard)
     "exceptions": [[offset, aa], ...],   codon-start offsets in the spliced CDS (transcript order)
                                          whose codon is read as `aa` (selenocysteine: "U")
     "start_nf": bool, "end_nf": bool,    CDS start or end incomplete in the annotation
     "tss": int | null}                   transcript start in transcript orientation: the first base
                                          of the first exon (+) or one past its last base (-)

`record_digest` names a record (Keccak-256 of its canonical JSON). Records are read from GTF files
of Ensembl, GENCODE or RefSeq (UCSC genePred conversions): CDS lines give the coding intervals and
the phase of the first one, `Selenocysteine` lines (Ensembl, GENCODE) the exceptions, `cds_start_NF`
and `cds_end_NF` tags the incompleteness flags, `transcript` or `exon` lines the TSS. The stop codon
is not part of a GTF CDS and is not added.
"""
from __future__ import annotations

import gzip
import json
import re
from typing import Dict, Iterable, List, Optional, Tuple

from .hashing import K

_ATTR = re.compile(r'(\S+) "([^"]*)"')


def canonical(rec: dict) -> bytes:
    return json.dumps(rec, separators=(",", ":"), sort_keys=True, ensure_ascii=True).encode("ascii")


def record_digest(rec: dict) -> bytes:
    return K(b"gl1seq/v3/record\x00" + canonical(rec))


def check_transcript(rec: dict) -> dict:
    """Validate the shape of a transcript record; returns it (raises ValueError otherwise)."""
    if rec.get("strand") not in ("+", "-"):
        raise ValueError("strand is '+' or '-'")
    cds = rec.get("cds")
    if not isinstance(cds, list) or not cds:
        raise ValueError("a transcript record needs CDS intervals")
    last = -1
    for iv in cds:
        if not (isinstance(iv, list) and len(iv) == 2 and all(isinstance(x, int) and not isinstance(x, bool) for x in iv)):
            raise ValueError("CDS intervals are [start, end] integer pairs")
        s, e = iv
        if not 0 <= s < e or s < last:
            raise ValueError("CDS intervals are non-empty, ascending and non-overlapping")
        last = e
    if rec.get("phase") not in (0, 1, 2):
        raise ValueError("phase is 0, 1 or 2")
    if not isinstance(rec.get("code"), int):
        raise ValueError("code is an NCBI genetic code table number")
    total = sum(e - s for s, e in cds)
    for ex in rec.get("exceptions", []):
        if not (isinstance(ex, list) and len(ex) == 2 and isinstance(ex[0], int) and isinstance(ex[1], str)
                and 0 <= ex[0] and ex[0] + 3 <= total and len(ex[1]) == 1):
            raise ValueError("exceptions are [codon offset, one-letter amino acid] inside the CDS")
    return rec


def _offset_in_cds(cds: List[Tuple[int, int]], strand: str, pos: int) -> Optional[int]:
    """Offset, in the spliced CDS read in transcript order, of genomic base `pos`."""
    order = cds if strand == "+" else list(reversed(cds))
    acc = 0
    for s, e in order:
        if s <= pos < e:
            return acc + ((pos - s) if strand == "+" else (e - 1 - pos))
        acc += e - s
    return None


def read_gtf(path: str, chrom: str, biotypes: Optional[Iterable[str]] = None) -> Dict[str, dict]:
    """Transcript records with a CDS on `chrom` (keys: transcript ids without a version suffix)."""
    op = gzip.open if path.endswith(".gz") else open
    tx: Dict[str, dict] = {}
    want = set(biotypes) if biotypes else None
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[0] != chrom:
                continue
            kind = c[2]
            if kind not in ("CDS", "Selenocysteine", "exon", "transcript"):
                continue
            a = dict(_ATTR.findall(c[8]))
            tid = a.get("transcript_id")
            if not tid:
                continue
            bt = a.get("transcript_biotype") or a.get("transcript_type")
            if want is not None and bt is not None and bt not in want:
                continue
            tid = tid.split(".")[0] if tid.startswith(("ENST", "ENSMUST")) else tid
            t = tx.setdefault(tid, {"id": tid, "gene": a.get("gene_name") or a.get("gene_id") or "",
                                    "strand": c[6], "cds": [], "sec": [], "frames": {}, "tags": set(),
                                    "span": [None, None], "biotype": bt})
            s, e = int(c[3]) - 1, int(c[4])
            for tag in re.findall(r'tag "([^"]+)"', c[8]):
                t["tags"].add(tag)
            if kind == "CDS":
                t["cds"].append((s, e))
                t["frames"][(s, e)] = int(c[7]) if c[7] in ("0", "1", "2") else 0
            elif kind == "Selenocysteine":
                t["sec"].append(s)
            if kind in ("exon", "transcript"):
                lo, hi = t["span"]
                t["span"] = [s if lo is None else min(lo, s), e if hi is None else max(hi, e)]
    out = {}
    for tid, t in tx.items():
        if not t["cds"]:
            continue
        cds = sorted(set(t["cds"]))
        merged: List[Tuple[int, int]] = []
        for s, e in cds:                        # adjacent CDS lines (rare) are one interval
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        first = cds[0] if t["strand"] == "+" else cds[-1]
        phase = t["frames"].get(first, 0)
        exc = []
        for sp in sorted(set(t["sec"])):
            codon_first = sp if t["strand"] == "+" else sp + 2      # the codon's first base in transcript order
            off = _offset_in_cds(merged, t["strand"], codon_first)
            if off is not None and off + 3 <= sum(e - s for s, e in merged):
                exc.append([off, "U"])
        lo, hi = t["span"]
        tss = None if lo is None else (lo if t["strand"] == "+" else hi)
        rec = {"id": tid, "gene": t["gene"], "strand": t["strand"], "cds": [[s, e] for s, e in merged],
               "phase": phase, "code": 1, "exceptions": exc,
               "start_nf": "cds_start_NF" in t["tags"], "end_nf": "cds_end_NF" in t["tags"], "tss": tss}
        out[tid] = check_transcript(rec)
    return out
