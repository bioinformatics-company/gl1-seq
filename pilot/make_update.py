#!/usr/bin/env python3
"""An update of a reference for gl1-seq: the new reference and one splice certificate per changed
sequence, each read back from its file and verified as a recipient verifies it, holding nothing but
the certificate.

    python3 -I pilot/make_update.py --reference REF.fa --out DIR --name NAME --mask BED
    python3 -I pilot/make_update.py --reference REF.fa --out DIR --name NAME --edits TSV
    python3 -I pilot/make_update.py --reference REF.fa --out DIR --name NAME --vcf VCF[.gz]

  --mask BED    every interval set to N, overlapping or touching intervals merged (FixItFelix's
                duplicated.bed for GRCh38: the false copies masked, coordinates kept)
  --edits TSV   one edit per line: sequence, 0-based position, bases deleted, bases inserted ("."
                for none); edits of one sequence may not overlap
  --vcf VCF     every record with FILTER PASS or ".", one ALT allele, REF and ALT in A, C, G, T, and a
                REF that matches the reference: substitutions and indels (an indel's shared first base
                kept); a record that overlaps the one before it is skipped

DIR/old.fa is the reference as the engine and the aligner read it (upper case, every sequence in its
order), written once from REF.fa: the original analysis, every update and the decoding of CRAM
files written against REF.fa use it (CRAM checks each sequence's MD5 of its upper-case letters,
which this keeps). Each update goes to DIR/NAME: new.fa, and one certificate per changed sequence
(compact binary, SPEC 6.1). DIR/updates.json lists the updates in the form pilot/pilot.py and the
benchmark campaign read; an update already listed there is kept unless --force.

Certificates are made one sequence at a time with gl1-seq's splice engine (bench/home/make_updates.py,
which made the paper's updates). A sequence of REF.fa that no edit touches needs no certificate: the
engine checks that it is the same in both references.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import resource
import sys
import time
from typing import Dict, List, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
if os.path.join(ROOT, "bench", "home") not in sys.path:
    # at the end: bench/home has a campaign.py that must not stand in for bench/v4's
    sys.path.append(os.path.join(ROOT, "bench", "home"))

import make_updates as MU  # noqa: E402
from gl1seq import DNA  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq.alphabet import normalize  # noqa: E402

Edit = Tuple[int, int, List[int]]          # (0-based position, codes deleted, codes inserted)
ACGT = {"A": 1, "C": 2, "G": 4, "T": 8}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def _open_text(path: str):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def edits_from_bed(path: str, ref: Dict[str, bytes]) -> Tuple[Dict[str, List[Edit]], dict]:
    by: Dict[str, List[Tuple[int, int]]] = {}
    st = {"intervals": 0, "skipped_unknown_sequence": 0, "skipped_out_of_range": 0}
    with _open_text(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            c = line.split()
            a, b = int(c[1]), int(c[2])
            st["intervals"] += 1
            if c[0] not in ref:
                st["skipped_unknown_sequence"] += 1
                continue
            if not 0 <= a < b <= len(ref[c[0]]):
                st["skipped_out_of_range"] += 1
                continue
            by.setdefault(c[0], []).append((a, b))
    out: Dict[str, List[Edit]] = {}
    for nm, v in by.items():
        merged: List[List[int]] = []
        for a, b in sorted(v):
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[nm] = [(a, b - a, [15] * (b - a)) for a, b in merged]
    st["masked_bases"] = sum(d for v in out.values() for _, d, _ in v)
    return out, st


def edits_from_tsv(path: str, ref: Dict[str, bytes]) -> Tuple[Dict[str, List[Edit]], dict]:
    by: Dict[str, List[Edit]] = {}
    with _open_text(path) as f:
        for n, line in enumerate(f, 1):
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 4:
                raise SystemExit("%s line %d: expected sequence, position, deleted, inserted" % (path, n))
            nm, pos, dl, ins = c[0], int(c[1]), int(c[2]), c[3].strip()
            if nm not in ref:
                raise SystemExit("%s line %d: %s is not a sequence of the reference" % (path, n, nm))
            if pos < 0 or dl < 0 or pos + dl > len(ref[nm]):
                raise SystemExit("%s line %d: [%d, %d) is outside %s (length %d)" % (path, n, pos, pos + dl, nm, len(ref[nm])))
            codes = list(normalize(ins.upper(), DNA)[0]) if ins not in ("", ".") else []
            if dl == 0 and not codes:
                continue
            by.setdefault(nm, []).append((pos, dl, codes))
    for nm, v in by.items():
        v.sort(key=lambda e: e[0])
        for (p0, d0, _), (p1, _, _) in zip(v, v[1:]):
            if p1 < p0 + d0 or (p1 == p0 and d0 == 0):
                raise SystemExit("%s: edits of %s overlap at %d" % (path, nm, p1))
    return by, {"edits": sum(len(v) for v in by.values())}


def edits_from_vcf(path: str, ref: Dict[str, bytes]) -> Tuple[Dict[str, List[Edit]], dict]:
    st = {"records": 0, "taken": 0, "skipped_filter": 0, "skipped_alleles": 0, "skipped_unknown_sequence": 0,
          "skipped_ref_mismatch": 0, "skipped_overlap": 0}
    sites: Dict[str, List[Tuple[int, str, str]]] = {}
    with _open_text(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c = line.split("\t", 8)
            st["records"] += 1
            if c[6] not in ("PASS", "."):
                st["skipped_filter"] += 1
                continue
            nm, p, r, alt = c[0], int(c[1]) - 1, c[3].upper(), c[4].upper()
            if "," in alt or not r or not alt or not set(r + alt) <= set(ACGT):
                st["skipped_alleles"] += 1
                continue
            if nm not in ref:
                st["skipped_unknown_sequence"] += 1
                continue
            if p < 0 or ref[nm][p:p + len(r)] != bytes(ACGT[x] for x in r):
                st["skipped_ref_mismatch"] += 1
                continue
            sites.setdefault(nm, []).append((p, r, alt))
    by: Dict[str, List[Edit]] = {}
    for nm, v in sites.items():
        last_end = -1                                # in position order, whatever the file's order
        for p, r, alt in sorted(v, key=lambda x: x[0]):
            if p <= last_end:
                st["skipped_overlap"] += 1
                continue
            k = 1 if len(r) != len(alt) and r[0] == alt[0] else 0
            by.setdefault(nm, []).append((p + k, len(r) - k, [ACGT[x] for x in alt[k:]]))
            last_end = p + len(r) - 1
            st["taken"] += 1
    return by, st


def write_old(reference: str, out_dir: str, known: dict) -> Tuple[List[str], Dict[str, bytes], str]:
    """The reference's sequences (names in order, codes), and DIR/old.fa written from it once."""
    src = {"path": os.path.abspath(reference), "sha256": sha256_file(reference)}
    old_fa = os.path.join(out_dir, "old.fa")
    prev = known.get("old_reference_source") or {}
    same = bool(prev) and src["sha256"] in (prev.get("sha256"), known.get("old_reference_sha256"))
    if prev and not same and known.get("updates"):
        raise SystemExit("the updates in %s were made from another reference (SHA-256 %s): use another folder"
                         % (out_dir, prev.get("sha256")))
    names, ref = MU.load_reference(reference)
    if len(set(names)) != len(names):
        raise SystemExit("%s names a sequence twice" % reference)
    if not (os.path.exists(old_fa) and same):
        MU.write_fasta(old_fa, [(nm, ref[nm]) for nm in names])
        known["old_reference_source"] = src
        known["old_reference_sha256"] = sha256_file(old_fa)
    known["old_reference"] = old_fa
    return names, ref, old_fa


def certify_update(name: str, edits: Dict[str, List[Edit]], names: List[str], ref: Dict[str, bytes], out_dir: str) -> dict:
    d = os.path.join(out_dir, name)
    os.makedirs(d, exist_ok=True)
    t0 = time.perf_counter()
    new = dict(ref)
    certs, per = [], {}
    for i, nm in enumerate(names):
        if nm not in edits:
            continue
        tb = time.perf_counter()
        cert, codes = MU.certify_pieces(ref[nm], MU.pieces_of_edits(edits[nm]))
        path = os.path.join(d, "%04d_%s.gsq" % (i, re.sub(r"[^A-Za-z0-9._-]", "_", nm)))
        with open(path + ".tmp", "wb") as f:
            f.write(BIN.encode_certificate_compact(cert))
        os.replace(path + ".tmp", path)
        build_s = time.perf_counter() - tb
        ok, verify_s, out_id = MU.verify_file(path)
        if not ok:
            raise SystemExit("the certificate %s does not verify" % path)
        new[nm] = codes
        certs.append(path)
        per[nm] = {"edits": len(edits[nm]), "bytes": os.path.getsize(path), "build_s": build_s, "verify_s": verify_s,
                   "old_length": len(ref[nm]), "new_length": len(codes), "output": out_id}
        print("%s %s: %d edits, %d bytes, built in %.1f s, verified in %.2f s"
              % (name, nm, len(edits[nm]), os.path.getsize(path), build_s, verify_s), flush=True)
    if not certs:
        raise SystemExit("no edit applies to the reference: nothing to certify")
    new_fa = os.path.join(d, "new.fa")
    MU.write_fasta(new_fa, [(nm, new[nm]) for nm in names])
    c = per.values()
    return {"certificates": certs, "new_reference": new_fa,
            "stats": {"chromosomes": per, "certificates": len(certs), "bytes": sum(x["bytes"] for x in c),
                      "build_s": sum(x["build_s"] for x in c), "verify_s": sum(x["verify_s"] for x in c),
                      "seconds": time.perf_counter() - t0,
                      "coordinates_kept": all(x["old_length"] == x["new_length"] for x in c),
                      "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--reference", required=True, help="the reference the original analyses use (FASTA)")
    ap.add_argument("--out", required=True, help="the folder of the updates (DIR/old.fa, DIR/NAME, DIR/updates.json)")
    ap.add_argument("--name", required=True, help="the update's name (letters, digits, . _ -)")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--mask", help="BED: intervals to set to N")
    g.add_argument("--edits", help="TSV: sequence, position, deleted, inserted")
    g.add_argument("--vcf", help="VCF: substitutions and indels")
    ap.add_argument("--force", action="store_true", help="make the update again if updates.json lists it")
    a = ap.parse_args(argv)
    if not re.fullmatch(r"[A-Za-z0-9._-]+", a.name) or a.name in (".", ".."):
        raise SystemExit("an update's name is letters, digits, '.', '_' and '-'")
    a.out = os.path.abspath(a.out)                   # updates.json names files by absolute paths
    os.makedirs(a.out, exist_ok=True)
    upath = os.path.join(a.out, "updates.json")
    known = {"updates": {}}
    if os.path.exists(upath):
        with open(upath) as f:
            known = json.load(f)
    have = known["updates"].get(a.name)
    if have and not a.force and all(os.path.exists(x) for x in have["certificates"] + [have["new_reference"]]):
        print("%s is in %s already (--force makes it again)" % (a.name, upath))
        return 0
    names, ref, _ = write_old(a.reference, a.out, known)
    if a.mask:
        edits, est = edits_from_bed(a.mask, ref)
        kind, src = "mask", a.mask
    elif a.edits:
        edits, est = edits_from_tsv(a.edits, ref)
        kind, src = "edits", a.edits
    else:
        edits, est = edits_from_vcf(a.vcf, ref)
        kind, src = "vcf", a.vcf
    entry = certify_update(a.name, edits, names, ref, a.out)
    entry["stats"]["input"] = dict(est, kind=kind, path=os.path.abspath(src), sha256=sha256_file(src))
    known["updates"][a.name] = entry
    with open(upath + ".tmp", "w") as f:
        json.dump(known, f, indent=1)
    os.replace(upath + ".tmp", upath)
    s = entry["stats"]
    print("wrote %s: %s, %d certificates (%d bytes), coordinates %s" % (
        upath, a.name, s["certificates"], s["bytes"], "kept" if s["coordinates_kept"] else "moved"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
