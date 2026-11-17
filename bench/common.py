"""Shared helpers for the benchmarks. Data come from nf-core/test-datasets (branch `modules`);
set GSQ_DATA to the checkout's `data` directory (see bench/README.md)."""
import gzip
import json
import os
import re
import struct
import sys
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
RESULTS = os.path.join(ROOT, "bench", "results")
os.makedirs(RESULTS, exist_ok=True)

DATA = os.environ.get("GSQ_DATA", "data")
# single files fetched by reproduce.py may be named directly (GSQ_CHR21, GSQ_CHR22, GSQ_GNOMAD21)
CHR21 = os.environ.get("GSQ_CHR21") or os.path.join(DATA, "delete_me/glimpse/hs38DH.chr21.fa.gz")
CHR22 = os.environ.get("GSQ_CHR22") or os.path.join(DATA, "genomics/homo_sapiens/genome/chr22/sequence/hg38.chr22.fasta")
PROTEOME = os.path.join(DATA, "proteomics/database/UP000005640_9606.fasta")
YEAST = os.path.join(DATA, "proteomics/database/yeast_UPS.fasta")
GNOMAD21 = os.environ.get("GSQ_GNOMAD21") or os.path.join(
    DATA, "genomics/homo_sapiens/genome/chr21/germlineresources/gnomAD.r2.1.1.vcf.gz")


def save(name, obj):
    path = os.path.join(RESULTS, name + ".json")
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
    print("wrote", path)
    return obj


class Timer:
    def __enter__(self):
        self.t = time.perf_counter()
        return self

    def __exit__(self, *a):
        self.s = time.perf_counter() - self.t


def read_one(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as f:
        raw = f.read()
    lines = raw.split(b"\n")
    seq = b"".join(l.strip() for l in lines[1:] if l and not l.startswith(b">"))
    return raw, lines[0][1:].split()[0].decode(), seq


def runs(seq, pat):
    return [(m.start(), m.end() - m.start()) for m in re.finditer(pat, seq)]


def twobit_bytes(name, seq):
    """Size of a UCSC .2bit v0 file (2 bits/base + N blocks + mask blocks + index), as faToTwoBit
    writes it: every non-ACGT run becomes an N block."""
    up = seq.upper()
    nblocks = runs(up, rb"[^ACGT]+")
    mask = runs(seq, rb"[a-z]+")
    L = len(up)
    hdr = 16 + 1 + len(name) + 4
    body = 4 + 4 + 8 * len(nblocks) + 4 + 8 * len(mask) + 4 + (L + 3) // 4
    return hdr + body


def chunk_items(codes, size=1000):
    """Fixed-size chunks stored the way gl1-seq stores leaves (same leaf codec, same leaf hash), so
    that a comparison of chunkings is not a comparison of encodings: (hash, length, stored bytes)."""
    from gl1seq import leafcodec as LC
    out = []
    for i in range(0, len(codes), size):
        leaf = LC.encode_leaf("nuc", codes[i:i + size])
        out.append((LC.leaf_hash(leaf), min(size, len(codes) - i), len(leaf)))
    return out


def chunk_index_nodes(items):
    """A content-defined tree over chunk hashes (gl1-seq's grouping rule, as a prolly-tree index
    over fixed chunks would be): {node hash: node bytes}."""
    from gl1seq import tree as T
    objs = {}
    if len(items) > 1:
        T.build_levels([(h, ln) for h, ln, _ in items], objs)
    return objs
