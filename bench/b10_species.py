#!/usr/bin/env python3
"""B10. Species and repeat classes: the AMST and edit locality beyond one human chromosome.

Inputs: 16 FASTA files and 2 repeat annotations from nf-core/test-datasets (branch `modules`,
commit 56591d0), found under GSQ_DATA (a directory, or several separated by ':'). Per sequence
(and per file for multi-record files) it reports length, N and soft-masked fractions, the tree
that gl1seq.build makes (leaves, leaf sizes, Lmax cuts, nodes, depth, bits per base, build time),
the anchor density against the random-anchor model, distinct 16-mers, anchor-free stretches
longer than Lmax, tandem repeats found by a period scan, and gzip / bz2 / xz and .2bit sizes as
context. On six sequences it measures edit locality with the real incremental editor
(tree.edit_many on the full-chromosome tree) at uniform positions inside five sequence classes,
and it takes a census of repeat classes against anchor-free stretches.

    cd bench && GSQ_DATA=/path/to/td/data python3 -I b10_species.py      # ~30-45 min, one core
    python3 -I b10_species.py --md                                       # re-render the .md only
    python3 -I b10_species.py --refresh-model                            # recompute model columns + .md
    B10_ONLY=mouse_chr19 python3 -I b10_species.py --merge               # rerun some sequences, merge them
Environment: B10_ONLY=key1,key2 (partial run; without --merge it writes b10_species.partial.json),
B10_EDITS=300. GSQ_DATA may list several roots separated by ':'.
"""
import bisect
import bz2
import gc
import gzip
import hashlib
import json
import lzma
import os
import re
import resource
import sys
import time
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # runs under python -I too
from common import RESULTS, Timer, twobit_bytes                    # noqa: E402
from gl1seq import alphabet as A                                    # noqa: E402
from gl1seq import records as RC                                    # noqa: E402
from gl1seq import tree as T                                        # noqa: E402
from gl1seq.segment import G_MAX, G_MIN, SEG, anchors, cuts_from_anchors   # noqa: E402

P = SEG["nuc"]
KMER, LMIN, LMAX = P.k, P.lmin, P.lmax
THETA = P.tau / 2 ** 64                      # anchor probability per position (1/3072)
N_CODE = 15                                  # IUPAC N in the nuc profile
EDITS = int(os.environ.get("B10_EDITS", "300"))   # SNVs and indels per stratum (each)
SEED = 10
COMPRESS_FULL_MAX = 100_000_000              # longer sequences: compressors on an evenly spaced sample
SAMPLE_FRACTION, SAMPLE_BLOCKS = 0.2, 12

ROOTS = [r for r in os.environ.get("GSQ_DATA", "data").split(os.pathsep) if r]
TE21 = "genomics/homo_sapiens/genome/chr21/sequence/GRCh38_GENCODE_rmsk_TE_chr21.gtf"
RMSK19 = "genomics/mus_musculus/rna_velocity/mm10_rmsk.chr19.gtf"

# key, path under data/, description, edit-locality record (or None), rebuild checks
GENOMES = [
    ("human_chr21", "delete_me/glimpse/hs38DH.chr21.fa.gz",
     "Human chr21, GRCh38 (hs38DH), soft-masked", "chr21", 4),
    ("human_chr1", "genomics/homo_sapiens/genome/chr1/genome.fasta.gz",
     "Human chr1, GRCh38, soft-masked", "chr1", 2),
    ("human_chr22", "genomics/homo_sapiens/genome/chr22/sequence/hg38.chr22.fasta",
     "Human chr22, hg38, no soft mask", None, 0),
    ("human_chr22_grch37", "genomics/homo_sapiens/genome/GRCh37_chr22.fasta.gz",
     "Human chr22, GRCh37, no soft mask", None, 0),
    ("human_chr20_2mb", "genomics/homo_sapiens/genome/chr20/sequence/GRCh38_chr20_1_2000000.fasta.gz",
     "Human chr20:1-2,000,000, GRCh38", None, 0),
    ("human_ancestor_chr20_2mb",
     "genomics/homo_sapiens/genome/chr20/resources/homo_sapiens_ancestor_chr20_1_2000000.fasta.gz",
     "Inferred human ancestral sequence, chr20:1-2,000,000 (Ensembl; lowercase = low-confidence call, "
     "'-' = no ancestral base; not a repeat mask)", None, 0),
    ("mouse_chr19", "genomics/mus_musculus/genome/chr19.fa.gz",
     "Mouse chr19, GRCm39 (61,420,004 bp, GRCm39's length; not mm10), soft-masked", "chr19", 4),
    ("kiwifruit_chr1_7mb", "genomics/eukaryotes/actinidia_chinensis/genome/chr1/genome.fasta.gz",
     "Kiwifruit (Actinidia chinensis) chr1, a 7.0-Mb excerpt starting at the telomere", "chr1", 5),
    ("yeast_chrI", "genomics/eukaryotes/saccharomyces_cerevisiae/genome/genome.fa",
     "S. cerevisiae chromosome I (the file holds chrI only)", None, 0),
    ("bfragilis", "genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz",
     "Bacteroides fragilis FDAARGOS_1225: chromosome + plasmid", "NZ_CP069563.1", 5),
    ("hinfluenzae", "genomics/prokaryotes/haemophilus_influenzae/genome/genome.fna.gz",
     "Haemophilus influenzae NCTC13377 chromosome", None, 0),
    ("portiera", "genomics/prokaryotes/candidatus_portiera_aleyrodidarum/genome/genome.fasta",
     "Candidatus Portiera aleyrodidarum BT-B-HRs (endosymbiont)", None, 0),
    ("ecoli_test_lambda", "genomics/prokaryotes/escherichia_coli/genome/genome.fa",
     "'escherichia_coli/genome' test file: 48,502 bp whose length and start match phage lambda, not an "
     "E. coli chromosome", None, 0),
    ("pUTI89", "genomics/prokaryotes/plasmids/pUTI89/pUTI89.fna.gz", "E. coli UTI89 plasmid pUTI89", None, 0),
    ("sarscov2", "genomics/sarscov2/genome/genome.fasta", "SARS-CoV-2 isolate MT192765.1", None, 0),
    ("influenza_h5n1", "genomics/virus/influenza/fasta/H5N1_2.3.4.4b_Italy.fa",
     "Influenza A H5N1 (8 segments)", None, 0),
]

DATA_NOTES = [
    "chr1 (genome.fasta.gz) holds all of GRCh38 chr1: 248,956,422 bp, the assembly's chr1 length.",
    "escherichia_coli/genome/genome.fa holds 48,502 bp whose length and first 70 bases match bacteriophage lambda "
    "(an E. coli phage), not an E. coli chromosome (4.6 Mb).",
    "The kiwifruit file is a 7,000,000-bp excerpt of chr1 that begins with telomeric (CCCTAAA)n repeats; the yeast "
    "file holds chromosome I only (230,218 bp).",
    "The chr21 TE GTF has 5,000 records covering 4.18 Mb, a subset of chr21's 20.7 Mb of soft-masked repeats.",
    "The mm10 rmsk GTF names each repeat but gives no class; classes were assigned from the names (rmsk_class).",
    "The mouse chr19 FASTA is GRCm39, not mm10: its length (61,420,004 bp) is GRCm39's chr19 length (mm10: "
    "61,431,566), the clone keeps a cellranger-arc mm39 chr19 config next to it, and the mm10 rmsk records overlap its "
    "soft mask at chance level. B10 places the mm10 records on GRCm39 by piecewise offsets estimated against the "
    "soft mask (lift_rmsk; validation numbers in edit locality > mouse_chr19 > definitions).",
    "In the inferred ancestral chr20 sequence, lowercase marks low-confidence ancestral calls and '-' a base with no "
    "ancestral state (gap code 0); its 'soft-mask layer' is therefore not a repeat mask.",
    "hg38 chr22 carries 5 IUPAC ambiguity codes (R, W, Y); the influenza NS segment one (Y).",
]

STRATA = [("a", "unique"), ("b", "interspersed repeats"), ("c", "simple repeats / low complexity / satellites"),
          ("d", "anchor-free > Lmax, not N"), ("e", "N runs")]
CODE = {"a": 1, "b": 2, "c": 3, "d": 4, "e": 5, "x": 6}
CHECK_ORDER = [("e", "I"), ("d", "I"), ("c", "I"), ("b", "I"), ("a", "I"), ("a", "S"), ("e", "D"),
               ("d", "D"), ("c", "D"), ("b", "D")]


# ----------------------------------------------------------------------------- files
def find(rel):
    for r in ROOTS:
        p = os.path.join(r, rel)
        if os.path.isfile(p):
            return p
    return None


def file_info(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return {"bytes": os.path.getsize(path), "sha256": h.hexdigest()}


def read_records(path):
    """[(name, sequence bytes without whitespace)] of a FASTA file (gzip aware)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as f:
        raw = f.read()
    starts = [m.start() for m in re.finditer(rb"(?m)^>", raw)]
    out = []
    for i, s in enumerate(starts):
        e = starts[i + 1] if i + 1 < len(starts) else len(raw)
        h = raw.find(b"\n", s, e)
        h = e if h < 0 else h
        hdr = raw[s + 1:h].split()
        out.append((hdr[0].decode("ascii", "replace") if hdr else "seq", raw[h + 1:e].translate(None, b" \t\r\n")))
    del raw
    return out


def read_gtf(path, chrom):
    """[(start0, end, name, class or None)] of a GTF (1-based inclusive -> 0-based half-open)."""
    out = []
    with open(path, "rb") as f:
        for line in f:
            p = line.rstrip(b"\r\n").split(b"\t")
            if len(p) < 9 or p[0].decode("ascii", "replace") != chrom:
                continue
            try:
                s, e = int(p[3]) - 1, int(p[4])
            except ValueError:
                continue
            if e <= s:
                continue
            at = dict(re.findall(rb'(\w+) "([^"]*)"', p[8]))
            cl = at.get(b"class_id")
            out.append((s, e, at.get(b"gene_id", b"").decode("ascii", "replace"),
                        cl.decode("ascii", "replace") if cl else None))
    return out


# ----------------------------------------------------------------------------- intervals
def merge(S, E):
    S, E = np.asarray(S, np.int64), np.asarray(E, np.int64)
    if len(S) == 0:
        return S, E
    o = np.argsort(S, kind="stable")
    S, E = S[o], E[o]
    cm = np.maximum.accumulate(E)
    new = np.ones(len(S), bool)
    new[1:] = S[1:] > cm[:-1]
    idx = np.flatnonzero(new)
    return S[idx], cm[np.r_[idx[1:] - 1, len(S) - 1]]


class ISet:
    """A sorted set of disjoint half-open intervals with vectorized overlap queries."""

    def __init__(self, S, E, merged=False):
        self.S, self.E = (np.asarray(S, np.int64), np.asarray(E, np.int64)) if merged else merge(S, E)
        self.cum = np.concatenate(([0], np.cumsum(self.E - self.S)))
        self.total = int(self.cum[-1])

    def __len__(self):
        return len(self.S)

    def before(self, x):
        x = np.asarray(x, np.int64)
        if not len(self.S):
            return np.zeros(x.shape, np.int64)
        j = np.searchsorted(self.S, x, "right") - 1
        jj = np.maximum(j, 0)
        part = np.clip(x - self.S[jj], 0, self.E[jj] - self.S[jj])
        return np.where(j >= 0, self.cum[jj] + part, 0)

    def overlap(self, qs, qe):
        return self.before(qe) - self.before(qs)

    def inter(self, other):
        return int(other.overlap(self.S, self.E).sum())


def complement(iset, n):
    S, E = np.r_[0, iset.E], np.r_[iset.S, n]
    keep = E > S
    return ISet(S[keep], E[keep], merged=True)


def code_runs(codes, code):
    pat = re.escape(bytes([code])) + b"+"
    r = [(m.start(), m.end()) for m in re.finditer(pat, codes)]
    return ISet([a for a, _ in r], [b for _, b in r], merged=True)


def paint(cls, iset, value):
    for s, e in zip(iset.S.tolist(), iset.E.tolist()):
        cls[s:e] = value


def rle(cls, chunk=1 << 24):
    n = len(cls)
    b = [np.zeros(1, np.int64)]
    for c0 in range(0, n - 1, chunk):
        c1 = min(n - 1, c0 + chunk)
        b.append(np.flatnonzero(cls[c0 + 1:c1 + 1] != cls[c0:c1]).astype(np.int64) + c0 + 1)
    starts = np.concatenate(b)
    ends = np.r_[starts[1:], n]
    return starts, ends, cls[starts]


# ----------------------------------------------------------------------------- sequence measures
def distinct16(codes, chunk=1 << 23):
    """(distinct, total) forward 16-mers made only of A/C/G/T (2-bit packed, sorted in buckets)."""
    a = np.frombuffer(codes, np.uint8)
    n = len(a)
    if n < 16:
        return 0, 0
    lut = np.full(256, 255, np.uint8)
    lut[1], lut[2], lut[4], lut[8] = 0, 1, 2, 3
    buckets = 1 if n <= 80_000_000 else 4

    def kmers(c0, c1):
        v = lut[a[c0 - 15:c1]]
        m = c1 - c0
        w = v & np.uint8(3)
        q = (w[0:m + 12] << 6) | (w[1:m + 13] << 4) | (w[2:m + 14] << 2) | w[3:m + 15]   # 4-mers
        km = (q[0:m].astype(np.uint32) << 24) | (q[4:m + 4].astype(np.uint32) << 16) | \
             (q[8:m + 8].astype(np.uint32) << 8) | q[12:m + 12]
        cb = np.concatenate(([0], np.cumsum(v == 255, dtype=np.int32)))
        return km[(cb[16:16 + m] - cb[:m]) == 0]

    dist = tot = 0
    for b in range(buckets):
        parts = []
        for c0 in range(15, n, chunk):
            km = kmers(c0, min(n, c0 + chunk))
            parts.append(km if buckets == 1 else km[(km >> np.uint32(30)) == b])
        x = np.concatenate(parts)
        del parts
        x.sort()
        tot += len(x)
        if len(x):
            dist += 1 + int(np.count_nonzero(x[1:] != x[:-1]))
        del x
    return dist, tot


BYTE_SUM = np.uint64(0x0101010101010101)     # w * BYTE_SUM >> 56 sums the 8 bytes of w (numpy >= 1.24, no popcount)


def tandem_scan(codes, pmax=200, win=200, ident=0.8, chunk=1 << 24):
    """Tandem repeats by period detection: a window of `win` bp (start on an 8-bp grid) is tandem
    at period p (1..pmax) when at least ident*win of its positions i have x[i] == x[i+p], both
    A/C/G/T. Each tandem window marks [start, start + win + p); the union of marks is returned as
    (ISet, smallest period per region)."""
    a = np.frombuffer(codes, np.uint8)
    n = len(a)
    acgt = np.zeros(256, bool)
    acgt[[1, 2, 4, 8]] = True
    thr = int(np.ceil(ident * win))
    wb = win // 8
    rs_all, re_all, rp_all = [], [], []
    for c0 in range(0, n, chunk):
        c1 = min(n, c0 + chunk)
        seg = a[c0:min(n, c1 + win + pmax + 8)]
        ok = acgt[seg]
        a1 = np.where(ok, seg, 200).astype(np.uint8)
        a2 = np.where(ok, seg, 201).astype(np.uint8)       # a non-ACGT never matches anything
        L = len(seg)
        hs, he, hp = [], [], []
        for p in range(1, pmax + 1):
            nb = (L - p) // 8
            if nb < wb:
                break
            m = a1[:nb * 8] == a2[p:p + nb * 8]
            cnt = (m.view(np.uint64) * BYTE_SUM) >> np.uint64(56)      # matches per 8-bp block (bytes are 0/1)
            cs = np.concatenate(([0], np.cumsum(cnt, dtype=np.int32)))
            hit = np.flatnonzero(cs[wb:] - cs[:-wb] >= thr)
            if len(hit):
                st = c0 + hit.astype(np.int64) * 8
                st = st[st < c1]
                if len(st):
                    hs.append(st)
                    he.append(np.minimum(st + win + p, n))
                    hp.append(np.full(len(st), p, np.int16))
        if hs:
            s, e, pp = np.concatenate(hs), np.concatenate(he), np.concatenate(hp)
            o = np.argsort(s, kind="stable")
            s, e, pp = s[o], e[o], pp[o]
            cm = np.maximum.accumulate(e)
            new = np.ones(len(s), bool)
            new[1:] = s[1:] > cm[:-1]
            idx = np.flatnonzero(new)
            rs_all.append(s[idx])
            re_all.append(cm[np.r_[idx[1:] - 1, len(s) - 1]])
            rp_all.append(np.minimum.reduceat(pp, idx))
    if not rs_all:
        return ISet([], []), np.zeros(0, np.int16)
    s, e, pp = np.concatenate(rs_all), np.concatenate(re_all), np.concatenate(rp_all)
    o = np.argsort(s, kind="stable")
    s, e, pp = s[o], e[o], pp[o]
    cm = np.maximum.accumulate(e)
    new = np.ones(len(s), bool)
    new[1:] = s[1:] > cm[:-1]
    idx = np.flatnonzero(new)
    return ISet(s[idx], cm[np.r_[idx[1:] - 1, len(s) - 1]], merged=True), np.minimum.reduceat(pp, idx)


COMPRESSORS = [("gzip -9", lambda b: gzip.compress(b, 9, mtime=0)),
               ("bz2 -9", lambda b: bz2.compress(b, 9)),
               ("xz -9", lambda b: lzma.compress(b, format=lzma.FORMAT_XZ, preset=9))]


def nonN(b):
    return len(b) - b.count(b"N")


def compress(up, sample=False):
    """Compressed sizes of the uppercase letters (1 byte per base). With sample, the compressors
    see SAMPLE_BLOCKS evenly spaced blocks (SAMPLE_FRACTION of the sequence) as one stream, and the
    size of the whole is estimated by scaling with the non-N bases (N runs cost ~nothing)."""
    n = len(up)
    if not sample:
        data, scale = up, 1.0
    else:
        bl = int(n * SAMPLE_FRACTION / SAMPLE_BLOCKS)
        data = b"".join(up[int(i * n / SAMPLE_BLOCKS):int(i * n / SAMPLE_BLOCKS) + bl] for i in range(SAMPLE_BLOCKS))
        scale = nonN(up) / max(1, nonN(data))
    out = {}
    for name, fn in COMPRESSORS:
        with Timer() as tm:
            c = len(fn(data))
        out[name] = {"bytes": int(round(c * scale)), "bits/base": round(8 * c * scale / max(1, n), 4),
                     "seconds": round(tm.s, 2)}
    if sample:
        out["sample"] = {"blocks": SAMPLE_BLOCKS, "bases": len(data), "non-N bases": nonN(data),
                         "scale (non-N whole / non-N sample)": round(scale, 4)}
    return out


def max_depth(n):
    """D(n) of SPEC §12: the highest level any tree of length n can reach."""
    m, j = -(-n // LMIN), 0
    while m > 1:
        m = (m - 1) // G_MIN + 1
        j += 1
    return j


def model():
    q = 1 - THETA
    span = LMAX - LMIN
    mean = LMIN + sum(q ** g for g in range(1, span + 1))
    tail = q ** (LMAX + 1)
    fan = sum(min(G_MAX, G_MIN + j) * (1 / 16) * (15 / 16) ** j for j in range(G_MAX - G_MIN)) + \
        G_MAX * (15 / 16) ** (G_MAX - G_MIN)
    return {"theta": THETA, "mean leaf": round(mean, 1), "P(leaf cut at Lmax)": round(q ** span, 5),
            "anchor-free stretches > Lmax per Mb": round(1e6 * THETA * tail, 3),
            "fraction of bases in anchor-free stretches > Lmax": round(tail * ((LMAX + 1) * THETA / q + 1), 4),
            "node fanout": round(fan, 2),
            "Theorem 7 expected re-cut leaves": {
                "SNV": round(thm7("S", 1), 5), "insertion of 1": round(thm7("I", 1), 5),
                "deletion of 1": round(thm7("D", 1), 5), "insertion of 20": round(thm7("I", 20), 5),
                "deletion of 20": round(thm7("D", 20), 5),
                "1-20 bp indels, half insertions (the mix used here)":
                    round(sum(thm7(k, L) for k in "ID" for L in range(1, 21)) / 40, 5)},
            "Theorem 7 new nodes per level (one child replaced)": round(THM7_NODE, 5),
            "Theorem 7 source": "THEORY.md section 6; exact values from bench/b11_locality.py (Rule.edit)"}


# THEORY.md §6, Theorem 7: the exact expected number of re-cut leaves under the random-anchor model
# (DNA: theta = 1/3072, k = 16, Lmin = 1,024, Lmax = 16,384) for an SNV ("S", 1) and for insertions
# ("I", L) and deletions ("D", L) of L = 1..20 bp at a uniformly random position. Computed with
# bench/b11_locality.py (Rule.edit); the values for L = 1, 5 and 20 equal results/b11_locality.json
# (model.nuc.edits). THM7_NODE: new nodes per level when one child is replaced (Theorem 7 (ii)).
THM7_NUC = {
    ("S", 1): 1.0054041695995253,
    ("I", 1): 1.0325422038840624, ("D", 1): 1.0322967644314063,
    ("I", 2): 1.0328938131459262, ("D", 2): 1.0324029342406156,
    ("I", 3): 1.0332453089612652, ("D", 3): 1.0325089906032974,
    ("I", 4): 1.0335966913325239, ("D", 4): 1.032614933521901,
    ("I", 5): 1.0339479602621509, ("D", 5): 1.0327207629988708,
    ("I", 6): 1.034299115752589, ("D", 6): 1.0328264790366568,
    ("I", 7): 1.0346501578062868, ("D", 7): 1.0329320816376948,
    ("I", 8): 1.0350010864256787, ("D", 8): 1.0330375708044321,
    ("I", 9): 1.035351901613212, ("D", 9): 1.0331429465393114,
    ("I", 10): 1.0357026033713266, ("D", 10): 1.033248208844767,
    ("I", 11): 1.0360531917024562, ("D", 11): 1.0333533577232432,
    ("I", 12): 1.0364036666090444, ("D", 12): 1.0334583931771735,
    ("I", 13): 1.036754028093523, ("D", 13): 1.0335633152089965,
    ("I", 14): 1.0371042761583316, ("D", 14): 1.033668123821147,
    ("I", 15): 1.0374544108058954, ("D", 15): 1.0337728190160584,
    ("I", 16): 1.0378044320386577, ("D", 16): 1.0338774007961646,
    ("I", 17): 1.0381543398590438, ("D", 17): 1.0339818691638938,
    ("I", 18): 1.0385041342694867, ("D", 18): 1.0340862241216815,
    ("I", 19): 1.0388538152724143, ("D", 19): 1.0341904656719525,
    ("I", 20): 1.039203382870252, ("D", 20): 1.0342945938171364,
}
THM7_NODE = 1.0651162702290533


def thm7(kind, length):
    return THM7_NUC[("S", 1)] if kind == "S" else THM7_NUC[(kind, length)]


# ----------------------------------------------------------------------------- repeat classes
MER_DNA = set("MER2 MER2B MER3 MER5A MER5A1 MER5B MER5C MER5C1 MER20 MER20B MER33 MER44A MER44B MER44C MER44D "
              "MER45A MER45B MER45C MER45R MER46C MER47A MER47B MER53 MER58A MER58B MER58C MER58D MER63A MER63B "
              "MER63C MER63D MER81 MER91A MER91B MER91C MER94 MER96 MER96B MER97a MER97b MER97c MER97d MER102a "
              "MER102b MER102c MER103C MER104 MER105 MER112 MER113 MER113A MER113B MER115 MER117 MER119".split())
MER_LTR = set("MER21B MER21C MER31A MER31B MER34 MER34A MER34A1 MER54A MER54B MER57C2 MER57D MER57E1 MER65D "
              "MER67A MER67B MER67C MER67D MER68 MER68B MER68C MER70A MER70B MER72 MER72B MER73 MER74A MER74B "
              "MER74C MER76 MER77 MER77B MER87 MER89 MER90 MER90a MER92B MER92C MER92D MER95 MER101B MER110 "
              "MER110A".split())
NAME_RULES = [
    ("Satellite", re.compile(r".*(SAT|Sat)")),
    ("RNA", re.compile(r"(tRNA|.*rRNA|U\d+_?$|7SK$|7SLRNA$|5S$|HY\d$|4\.5SRNA$|BC1_Mm$)")),
    ("LTR", re.compile(r".*-int$|.*LTR|RMER|ERV|MERV|MMERV|MuRRS|MurERV|RodERV|MYSERV|MMVL30|MuLV|SRV_|IAP|ETn|"
                       r"MMETn|MT[A-E2]|MT-int$|ORR1|MLT|HERV|MMERGLN")),
    ("LINE", re.compile(r"L1|Lx|L[2-5]([a-c]|_|$)|CR1|.*_LINE$|Plat_L3$|(Mus)?HAL1|Mam_R4$")),
    ("SINE", re.compile(r"B[1-4]|ID(\d|_|$)|PB1|RSINE|MIR|.*SINE|FAM$")),
    ("DNA", re.compile(r"Charlie|Tigger|hAT|Kanga|Arthur|Zaphod|Cheshire|FordPrefect|Ricksha|BLACKJACK|MADE|"
                       r"Looper|Helitron|Chap|DNA|MamTip|MARNA|MMAR1|RCHARR")),
]


def rmsk_class(name, human):
    """Repeat class of a RepeatMasker name (the mm10 GTF carries names only): simple repeats and low
    complexity by RepeatMasker's naming, then the class the chr21 TE GTF gives the same name, then
    the families in MER_DNA / MER_LTR and NAME_RULES (each matched at the start of the name);
    anything else is 'Unclassified'."""
    if re.fullmatch(r"\([ACGTN]+\)n", name):
        return "Simple_repeat"
    if re.fullmatch(r"[ACGT]+[-_]rich|poly(purine|pyrimidine)", name):
        return "Low_complexity"
    c = human.get(name)
    if c and c != "Unknown":
        return "LTR" if c == "LTR?" else c
    if name in MER_DNA:
        return "DNA"
    if name in MER_LTR:
        return "LTR"
    for cl, rx in NAME_RULES:
        if rx.match(name):
            return cl
    return "Unclassified"


# ----------------------------------------------------------------------------- per sequence
def leaf_lengths(t):
    cuts = np.asarray(t.cuts, np.int64)
    return cuts, np.diff(np.concatenate(([0], cuts)))


def seq_stats(name, holder, keep=False):
    """Everything of item 1 for one record (its letters are popped from `holder`, so they can be
    freed early). With keep, also returns what the edit stage needs."""
    out = {"record": name}
    seq = holder.pop()
    with Timer() as tn:
        codes, mask = A.normalize(seq, A.DNA)
    n = len(codes)
    out["length"] = n
    up = seq.upper()
    out["2bit bytes"] = twobit_bytes(name, seq)
    del seq
    Nset = code_runs(codes, N_CODE)
    masked = sum(ln for _, ln in mask)
    out["N fraction"] = round(Nset.total / n, 6) if n else 0
    out["N runs"] = len(Nset)
    out["soft-masked fraction"] = round(masked / n, 6) if mask else None
    out["soft-mask runs"] = len(mask)
    with Timer() as tc:
        out["compressors"] = compress(up, sample=n > COMPRESS_FULL_MAX)
    if n > COMPRESS_FULL_MAX:
        out["compressors"]["note"] = ("estimate: compressors run on %d evenly spaced blocks (%.0f%% of the "
                                      "sequence) as one stream, scaled by non-N bases" % (SAMPLE_BLOCKS, 100 * SAMPLE_FRACTION))
    del up
    if n > 1_000_000:
        print("    compressors %.1f s" % tc.s, flush=True)
    # --- the tree, as gl1seq.build makes it
    c0 = time.process_time()
    with Timer() as tb:
        t = T.build(codes, A.DNA)
    build_cpu = time.process_time() - c0
    cuts, lens = leaf_lengths(t)
    nonlast = lens[:-1]
    starts = cuts - lens
    nfree = Nset.overlap(starts[:-1], cuts[:-1]) == 0
    uleaves = {h for h, _ in t.leaves}
    unodes = {h for lvl in t.levels[1:] for h, _ in lvl}
    ulb = sum(len(t.objects[h]) for h in uleaves)
    unb = sum(len(t.objects[h]) for h in unodes)
    allnb = sum(len(t.objects[h]) for lvl in t.levels[1:] for h, _ in lvl)
    mask_bytes = 0
    if mask:
        mt = RC.build_rtree(RC.KIND_MASK, RC.mask_track(t.cuts, mask))
        mask_bytes = sum(len(v) for v in mt.objects.values())
        del mt
    fan = [t.objects[h][2] for lvl in t.levels[1:-1] for h, _ in lvl]
    out["tree"] = {
        "leaves": len(lens), "unique leaves": len(uleaves),
        "mean leaf": round(n / len(lens), 1),
        "median leaf (all but last)": int(np.median(nonlast)) if len(nonlast) else None,
        "cut at Lmax (% of all but last)": round(100 * float((nonlast == LMAX).mean()), 3) if len(nonlast) else None,
        "cut at Lmax (% of N-free leaves, all but last)":
            round(100 * float((nonlast[nfree] == LMAX).mean()), 3) if nfree.any() else None,
        "nodes": sum(len(l) for l in t.levels[1:]), "unique nodes": len(unodes),
        "mean fanout (all but top)": round(float(np.mean(fan)), 2) if fan else None,
        "depth": t.depth, "max depth for n (SPEC D(n))": max_depth(n),
        "unique leaf bytes": ulb, "unique node bytes": unb, "node bytes counting repeats": allnb,
        "soft-mask layer bytes": mask_bytes,
        "bits/base (leaves + nodes)": round(8 * (ulb + unb) / n, 4),
        "bits/base (+ soft-mask layer)": round(8 * (ulb + unb + mask_bytes) / n, 4) if mask else None,
        "build seconds": round(tb.s, 3), "build cpu seconds": round(build_cpu, 3), "normalize seconds": round(tn.s, 3),
        "id": "0x" + t.id.hex(),
    }
    # --- anchors (the normative function, recomputed here) and anchor-free stretches
    Apos = np.asarray(anchors(codes, P), np.int64)
    assert cuts_from_anchors(n, Apos if len(codes) > 4096 else Apos.tolist(), P) == t.cuts, "cut mismatch"
    win_total = max(0, n - (KMER - 1))
    touch = ISet(np.maximum(Nset.S, KMER - 1), np.minimum(Nset.E + KMER - 1, n)) if len(Nset) else ISet([], [])
    touch_bp = int(np.clip(touch.E - touch.S, 0, None).sum()) if len(touch) else 0
    win_ok = win_total - touch_bp
    a_ok = int((Nset.overlap(Apos - KMER + 1, Apos + 1) == 0).sum()) if len(Apos) else 0
    dens = a_ok / win_ok if win_ok > 0 else None
    out["anchors"] = {"anchors": len(Apos), "N-free k-mer windows": win_ok, "anchors in N-free windows": a_ok,
                      "density (N-free)": dens, "density / theta": round(dens / THETA, 4) if dens is not None else None}
    gs = np.concatenate(([0], Apos + 1))
    ge = np.concatenate((Apos, [n]))
    lg = (ge - gs) > LMAX
    LS, LE = gs[lg], ge[lg]
    LN = Nset.overlap(LS, LE) if len(LS) else np.zeros(0, np.int64)
    nmaj = 2 * LN >= (LE - LS)
    real_nonN = int(((LE - LS) - LN)[~nmaj].sum())
    q = 1 - THETA
    out["anchor-free stretches > Lmax"] = {
        "count": int(lg.sum()), "bp": int((LE - LS).sum()), "longest": int((LE - LS).max()) if len(LS) else 0,
        "N runs (>= 50% N): count": int(nmaj.sum()), "N runs: bp": int((LE - LS)[nmaj].sum()),
        "real sequence: count": int((~nmaj).sum()), "real sequence: bp": int((LE - LS)[~nmaj].sum()),
        "real sequence: non-N bp": real_nonN,
        "real sequence: longest": int((LE - LS)[~nmaj].max()) if (~nmaj).any() else 0,
        "real sequence: fraction of non-N bases": round(real_nonN / max(1, n - Nset.total), 5),
        "model (random anchors) expected count on the N-free windows": round(win_ok * THETA * q ** (LMAX + 1), 2),
        "model fraction of bases": round(q ** (LMAX + 1) * ((LMAX + 1) * THETA / q + 1), 4),
    }
    d, tot = distinct16(codes)
    out["distinct 16-mers"] = {"distinct": d, "ACGT-only 16-mers": tot, "fraction": round(d / tot, 5) if tot else None}
    with Timer() as ts:
        tset, tper = tandem_scan(codes)
    tl = tset.E - tset.S
    out["tandem scan"] = {"regions": len(tset), "bp": tset.total, "fraction": round(tset.total / n, 5) if n else 0,
                          "bp by smallest period: 1-6": int(tl[tper <= 6].sum()),
                          "7-50": int(tl[(tper > 6) & (tper <= 50)].sum()), "51-200": int(tl[tper > 50].sum()),
                          "longest region": int(tl.max()) if len(tl) else 0, "seconds": round(ts.s, 2)}
    if n > 1_000_000:
        print("    build %.1f s, tandem scan %.1f s" % (tb.s, ts.s), flush=True)
    if not keep:
        return out, None
    ctx = {"t": t, "codes": codes, "mask": mask, "Nset": Nset, "A": Apos, "tandem": tset,
           "long_all": ISet(LS, LE, merged=True), "long_real": ISet(LS[~nmaj], LE[~nmaj], merged=True),
           "long_nmaj": ISet(LS[nmaj], LE[nmaj], merged=True)}
    return out, ctx


# ----------------------------------------------------------------------------- strata and edits
def lift_rmsk(gtf, soft, n, W=100_000, M=60_000, B=16):
    """Place RepeatMasker records of one assembly (mm10) on another assembly of the same chromosome
    (GRCm39, the mouse FASTA) by piecewise-constant offsets estimated from the data: for each W-bp
    window of source coordinates, the offset (|offset| <= M) that maximizes the overlap of the rmsk
    track with the target's soft mask (FFT on B-bp bins, then 1-bp refinement); each record then takes,
    among the offsets of its window and its two neighbours, the one that puts most of it in the soft
    mask. Returns the lifted records and validation numbers."""
    S10 = np.array([r[0] for r in gtf], np.int64)
    E10 = np.array([r[1] for r in gtf], np.int64)
    N10 = int(E10.max()) + 1
    allr = ISet(S10, E10)
    rm = np.zeros(N10 + W + B, bool)
    paint(rm, allr, True)
    pad = M + W + B
    sm = np.zeros(n + 2 * pad, bool)                 # target soft mask shifted by pad (no negative slices)
    paint(sm, ISet(soft.S + pad, soft.E + pad, merged=True), True)
    r16 = rm[:len(rm) // B * B].reshape(-1, B).sum(1, dtype=np.float32)
    l16 = sm[:len(sm) // B * B].reshape(-1, B).sum(1, dtype=np.float32)
    nwin = N10 // W + 1
    off = np.full(nwin, np.iinfo(np.int64).min, np.int64)
    agree = []
    for wi in range(nwin):
        w0 = wi * W
        r = rm[w0:w0 + W]
        tot = int(np.count_nonzero(r))
        if tot < 2000:
            continue
        a0 = w0 + pad - M                            # in padded target coordinates, a multiple of B
        rb, lb = r16[w0 // B:(w0 + W) // B], l16[a0 // B:(a0 + W + 2 * M) // B]
        Lf = 1 << int(np.ceil(np.log2(len(rb) + len(lb))))
        c = np.fft.irfft(np.fft.rfft(lb, Lf) * np.conj(np.fft.rfft(rb, Lf)), Lf)[:len(lb) - len(rb) + 1]
        oc = a0 + int(np.argmax(c)) * B - (w0 + pad)
        cand = range(max(-M, oc - 2 * B), min(M, oc + 2 * B) + 1)
        hits = [np.count_nonzero(r & sm[w0 + pad + o:w0 + pad + o + len(r)]) for o in cand]
        j = int(np.argmax(hits))
        off[wi] = cand[j]
        agree.append(hits[j] / tot)
    have = np.flatnonzero(off != np.iinfo(np.int64).min)
    near = have[np.clip(np.searchsorted(have, np.arange(nwin)), 0, len(have) - 1)]
    left = have[np.clip(np.searchsorted(have, np.arange(nwin)) - 1, 0, len(have) - 1)]
    pick = np.where(np.abs(left - np.arange(nwin)) < np.abs(near - np.arange(nwin)), left, near)
    off = off[pick]                                  # windows without estimate: nearest estimated window
    wi = S10 // W
    best_o = off[wi]
    best_f = soft.overlap(S10 + best_o, E10 + best_o) / (E10 - S10)
    for dw in (-1, 1):
        o = off[np.clip(wi + dw, 0, nwin - 1)]
        f = soft.overlap(S10 + o, E10 + o) / (E10 - S10)
        better = f > best_f
        best_o, best_f = np.where(better, o, best_o), np.where(better, f, best_f)
    S2, E2 = np.clip(S10 + best_o, 0, n), np.clip(E10 + best_o, 0, n)
    keep = E2 > S2
    lifted = [(int(a), int(b), r[2], r[3]) for a, b, r, k in zip(S2, E2, gtf, keep) if k]
    lset = ISet(S2[keep], E2[keep])
    raw = ISet(np.clip(S10, 0, n), np.clip(E10, 0, n))
    jumps = [(int(i * W), int(off[i - 1]), int(off[i])) for i in range(1, nwin) if abs(int(off[i]) - int(off[i - 1])) > 100]
    ag = np.array(agree)
    return lifted, {
        "method": ("piecewise-constant offsets: per %d-kb window of mm10 coordinates the offset (|offset| <= %d kb) "
                   "that maximizes the overlap of the rmsk track with the GRCm39 soft mask (FFT on %d-bp bins, then "
                   "1-bp refinement); each record takes the offset of its window or a neighbour's, whichever puts "
                   "more of it in the soft mask" % (W // 1000, M // 1000, B)),
        "windows estimated": int(len(ag)), "window agreement median": round(float(np.median(ag)), 4),
        "window agreement p10": round(float(np.percentile(ag, 10)), 4), "window agreement min": round(float(ag.min()), 4),
        "offset jumps > 100 bp (source position, offset before, offset after)": jumps,
        "offset range": [int(off.min()), int(off.max())],
        "rmsk bp soft-masked as given (mm10 coordinates)": round(soft.inter(raw) / raw.total, 4),
        "rmsk bp soft-masked after lifting": round(soft.inter(lset) / lset.total, 4),
        "records lifted": len(lifted), "records dropped (outside the target)": int((~keep).sum())}


def annotations(key, n, ctx, notes):
    """Interval sets for strata b, c and 'other' (x), and the census classes."""
    mask = ctx["mask"]
    soft = ISet([s for s, _ in mask], [s + l for s, l in mask], merged=True) if mask else ISet([], [])
    tset = ctx["tandem"]
    census = {}
    empty = ISet([], [])
    if key == "human_chr21":
        gtf = read_gtf(find(TE21), "chr21")
        bycl = {}
        for s, e, _, c in gtf:
            bycl.setdefault(c or "None", []).append((s, e))
        for c, iv in sorted(bycl.items()):
            census["TE GTF: " + c] = ISet([s for s, _ in iv], [e for _, e in iv])
        inter_cl = [c for c in bycl if c not in ("Satellite", "Unknown", "None")]
        b = ISet(np.concatenate([census["TE GTF: " + c].S for c in inter_cl]),
                 np.concatenate([census["TE GTF: " + c].E for c in inter_cl]))
        sat = census.get("TE GTF: Satellite", empty)
        c = ISet(np.r_[tset.S, sat.S], np.r_[tset.E, sat.E])
        unk = [census[k] for k in census if k in ("TE GTF: Unknown", "TE GTF: None")]
        x = ISet(np.concatenate([soft.S] + [u.S for u in unk]), np.concatenate([soft.E] + [u.E for u in unk]))
        census["TE GTF: all records"] = ISet([s for s, _, _, _ in gtf], [e for _, e, _, _ in gtf])
        notes["b"] = "TE GTF records (5,000-record subset) of classes " + ", ".join(sorted(inter_cl))
        notes["c"] = "tandem scan (periods 1-200) + TE GTF Satellite records"
        notes["a"] = "not soft-masked, not in the TE GTF, not tandem, not N, not in an anchor-free stretch > Lmax"
        notes["x (not sampled)"] = "soft-masked bases outside the TE GTF subset and outside tandem regions"
    elif key == "mouse_chr19":
        gtf, notes["rmsk lifted from mm10 to the FASTA (GRCm39)"] = lift_rmsk(read_gtf(find(RMSK19), "chr19"), soft, n)
        human = {}
        for _, _, nm, c in read_gtf(find(TE21), "chr21"):
            if c:
                human.setdefault(nm, c)
        bycl, names = {}, {}
        for s, e, nm, _ in gtf:
            c = rmsk_class(nm, human)
            bycl.setdefault(c, []).append((s, e))
            names.setdefault(c, {}).setdefault(nm, 0)
            names[c][nm] += e - s
        for c, iv in sorted(bycl.items()):
            census["rmsk: " + c] = ISet([s for s, _ in iv], [e for _, e in iv])
        bcl = [c for c in ("LINE", "SINE", "LTR", "DNA") if c in bycl]
        ccl = [c for c in ("Simple_repeat", "Low_complexity", "Satellite") if c in bycl]
        ocl = [c for c in bycl if c not in bcl + ccl]
        b = ISet(np.concatenate([census["rmsk: " + c].S for c in bcl]), np.concatenate([census["rmsk: " + c].E for c in bcl]))
        c = ISet(np.concatenate([census["rmsk: " + k].S for k in ccl]), np.concatenate([census["rmsk: " + k].E for k in ccl]))
        x = ISet(np.concatenate([soft.S] + [census["rmsk: " + k].S for k in ocl]),
                 np.concatenate([soft.E] + [census["rmsk: " + k].E for k in ocl]))
        census["rmsk: all records"] = ISet([s for s, _, _, _ in gtf], [e for _, e, _, _ in gtf])
        uncl = sorted(names.get("Unclassified", {}).items(), key=lambda kv: -kv[1])
        notes["b"] = ("rmsk LINE/SINE/LTR/DNA (mm10 records lifted to GRCm39; classes assigned from repeat names, "
                      "see rmsk_class)")
        notes["c"] = "rmsk Simple_repeat/Low_complexity/Satellite (lifted)"
        notes["a"] = "not soft-masked, in no lifted rmsk record, not N, not in an anchor-free stretch > Lmax"
        notes["x (not sampled)"] = "soft-masked or lifted rmsk bases of other classes (RNA, Unclassified)"
        notes["rmsk names per class"] = {k: len(v) for k, v in sorted(names.items())}
        notes["Unclassified names (bp), largest 20"] = dict(uncl[:20])
        rmsk_c = c
        notes["tandem scan vs rmsk"] = {
            "rmsk simple/low-complexity/satellite bp": rmsk_c.total,
            "of which found by the scan": rmsk_c.inter(tset),
            "scan bp": tset.total, "scan bp inside any rmsk record": tset.inter(census["rmsk: all records"]),
            "scan bp inside rmsk simple/low-complexity/satellite": tset.inter(rmsk_c),
            "scan bp soft-masked": tset.inter(soft)}
    elif key == "human_chr1":
        b, c, x = soft, tset, empty
        notes["b"] = "soft-masked bases (RepeatMasker + TRF; mostly interspersed repeats) not in tandem regions"
        notes["c"] = "tandem scan (periods 1-200)"
        notes["a"] = "not soft-masked, not tandem, not N, not in an anchor-free stretch > Lmax"
    else:
        b, c, x = empty, tset, soft
        notes["b"] = "no repeat annotation or soft mask: stratum skipped"
        notes["c"] = "tandem scan (periods 1-200)"
        notes["a"] = "rest: no repeat annotation, so interspersed repeats are included"
    if mask:
        census["soft mask"] = soft
        census["not soft-masked (non-N)"] = complement(ISet(np.r_[soft.S, ctx["Nset"].S], np.r_[soft.E, ctx["Nset"].E]), n)
    if key == "mouse_chr19":
        allr = census["rmsk: all records"]
        census["outside rmsk and soft mask (non-N)"] = complement(
            ISet(np.r_[soft.S, allr.S, ctx["Nset"].S], np.r_[soft.E, allr.E, ctx["Nset"].E]), n)
    census["tandem scan"] = tset
    census["N"] = ctx["Nset"]
    if key == "human_chr21":
        notes["tandem scan vs soft mask"] = {"scan bp": tset.total, "scan bp soft-masked": tset.inter(soft),
                                             "TE GTF Satellite bp found by scan": census.get("TE GTF: Satellite", empty).inter(tset)}
    return b, c, x, census


def strata(n, ctx, b, c, x):
    cls = np.full(n, CODE["a"], np.uint8)
    paint(cls, x, CODE["x"])
    paint(cls, b, CODE["b"])
    paint(cls, c, CODE["c"])
    paint(cls, ctx["long_nmaj"], CODE["x"])     # non-N bases of N-run stretches: neither unique nor (d)
    paint(cls, ctx["long_real"], CODE["d"])
    paint(cls, ctx["Nset"], CODE["e"])
    S, E, V = rle(cls)
    Apos = ctx["A"]
    acount = np.bincount(cls[Apos], minlength=8) if len(Apos) else np.zeros(8, np.int64)
    del cls
    return S, E, V, acount


def gap_at(Apos, n, x):
    j = bisect.bisect_left(Apos, x)
    if j < len(Apos) and Apos[j] == x:
        return 0
    left = Apos[j - 1] if j > 0 else -1
    right = Apos[j] if j < len(Apos) else n
    return int(right - left - 1)


def one_edit(t, codes, old, e):
    p, d, ins = e
    read = [0]

    def reader(a, b):
        read[0] += b - a
        return codes[a:b]
    c0, t0 = time.process_time(), time.perf_counter()
    t2, changes = T.edit_many(t, reader, [e])
    dt, dc = time.perf_counter() - t0, time.process_time() - c0
    fresh = [h for h in dict.keys(t2.objects) if h not in old]
    newleaf = {h for _, _, items in changes for h, _ in items}
    return t2, {"recut": sum(len(items) for _, _, items in changes),
                "replaced": sum(j1 - j0 for j0, j1, _ in changes),
                "new_leaves": sum(1 for h in fresh if h in newleaf), "new_objects": len(fresh),
                "new_bytes": sum(len(dict.__getitem__(t2.objects, h)) for h in fresh),
                "read": read[0], "us": int(round(1e6 * dt)), "cpu_us": int(round(1e6 * dc))}


def summarize(rows, kinds):
    rs = [r for r in rows if r["kind"] in kinds]
    if not rs:
        return {"n": 0}
    out = {"n": len(rs)}
    for f in ("recut", "new_leaves", "new_objects", "new_bytes", "read"):
        v = np.array([r[f] for r in rs], float)
        out[f] = {"mean": round(float(v.mean()), 3), "p50": float(np.percentile(v, 50)),
                  "p99": round(float(np.percentile(v, 99)), 1), "max": int(v.max())}
    for f, src in (("ms", "us"), ("cpu ms", "cpu_us")):
        ms = np.array([r[src] for r in rs], float) / 1000
        out[f] = {"mean": round(float(ms.mean()), 3), "p50": round(float(np.percentile(ms, 50)), 3),
                  "p99": round(float(np.percentile(ms, 99)), 3), "max": round(float(ms.max()), 3)}
    out["edits re-cutting > 1 leaf (%)"] = round(100 * sum(1 for r in rs if r["recut"] > 1) / len(rs), 2)
    out["mean stretch bp (0 outside stretches > Lmax)"] = round(float(np.mean([r["stretch"] for r in rs])), 1)
    return out           # the model columns (Theorem 7, share in stretches) are added by apply_model


def edit_locality(key, rec, ctx, b, c, x, notes, n_check):
    t, codes, Apos = ctx["t"], ctx["codes"], ctx["A"]
    n = t.n
    S, E, V, acount = strata(n, ctx, b, c, x)
    old = t.objects
    nuc = (1, 2, 4, 8)
    res = {"record": rec, "n": n, "leaves": len(t.leaves), "depth": t.depth, "strata": {}, "per_edit": {},
           "definitions": notes}
    sel = V == CODE["x"]
    res["not sampled (x): bp"] = int((E[sel] - S[sel]).sum())
    size = {sk: int((E[V == CODE[sk]] - S[V == CODE[sk]]).sum()) for sk, _ in STRATA}
    usable = {sk for sk in size if size[sk] > 0 and not (sk == "b" and b.total == 0)}
    plan = [ck for ck in CHECK_ORDER if ck[0] in usable][:n_check]     # model-breaking strata first
    checks = []
    Alist = Apos.tolist()
    gc.collect()
    gc.freeze()                       # the tree's objects are long-lived: keep the cyclic GC off them
    for si, (sk, label) in enumerate(STRATA):
        sel = V == CODE[sk]
        SS, EE = S[sel], E[sel]
        L = EE - SS
        bp = int(L.sum())
        st = {"label": label, "bp": bp, "fraction of sequence": round(bp / n, 5), "regions": int(sel.sum()),
              "anchors per bp / theta": round(float(acount[CODE[sk]]) / bp / THETA, 4) if bp else None}
        if bp == 0 or (sk == "b" and b.total == 0):
            st["skipped"] = "no repeat annotation" if (sk == "b" and b.total == 0) else "empty stratum"
            res["strata"][sk] = st
            continue
        k = min(EDITS, bp)
        rng = np.random.default_rng([SEED, zlib.crc32(key.encode()), si])
        cum = np.cumsum(L)

        def pick(m):
            u = rng.integers(0, bp, m)
            i = np.searchsorted(cum, u, "right")
            return (SS[i] + (u - (cum[i] - L[i]))).tolist()
        edits = []
        for p in pick(k):
            cur = codes[p]
            alt = [z for z in nuc if z != cur]
            edits.append(("S", p, 1, bytes([alt[int(rng.integers(0, len(alt)))]])))
        for j, p in enumerate(pick(k)):
            ln = int(rng.integers(1, 21))
            if j % 2 == 0:
                edits.append(("D", p, min(ln, n - p), b""))
            else:
                edits.append(("I", p, 0, bytes(nuc[int(z)] for z in rng.integers(0, 4, ln))))
        rows = []
        for kind, p, d, ins in edits:
            _, m = one_edit(t, codes, old, (p, d, ins))
            g = gap_at(Alist, n, p)
            m.update({"kind": kind, "pos": p, "len": d if kind == "D" else len(ins), "gap": g,
                      "stretch": g if g > LMAX else 0})
            rows.append(m)
        st["SNV"] = summarize(rows, ("S",))
        st["indel"] = summarize(rows, ("D", "I"))
        st["deletion"] = summarize(rows, ("D",))
        st["insertion"] = summarize(rows, ("I",))
        st["all"] = summarize(rows, ("S", "D", "I"))
        res["strata"][sk] = st
        res["per_edit"][sk] = {"kind": "".join(r["kind"] for r in rows)}
        for f in ("pos", "len", "gap", "stretch", "recut", "new_objects", "new_bytes", "read", "us", "cpu_us"):
            res["per_edit"][sk][f] = [r[f] for r in rows]
        # rebuild checks: the incremental tree must equal a fresh build of the edited sequence
        for ck in plan:
            if ck[0] != sk:
                continue
            r = next((r for r in rows if r["kind"] == ck[1]), None)
            if r is None:
                continue
            p = r["pos"]
            e = next((p0, d0, i0) for kind, p0, d0, i0 in edits if kind == ck[1] and p0 == p)
            t2, _ = one_edit(t, codes, old, e)
            new = codes[:e[0]] + e[2] + codes[e[0] + e[1]:]
            c0 = time.process_time()
            with Timer() as tr:
                ref = T.build(new, A.DNA)
            rcpu = time.process_time() - c0
            checks.append({"stratum": sk, "kind": ck[1], "pos": p, "len": r["len"], "recut": r["recut"],
                           "identical id": ref.id == t2.id, "identical cuts": ref.cuts == t2.cuts,
                           "rebuild seconds": round(tr.s, 2), "rebuild cpu seconds": round(rcpu, 2),
                           "incremental ms": round(r["us"] / 1000, 2), "incremental cpu ms": round(r["cpu_us"] / 1000, 2)})
            del new, ref, t2
        print("   %s %-2s bp=%-10d SNV recut %.3f  indel recut %.3f max %d  indel ms p50 %.2f max %.1f" % (
            key, sk, bp, st["SNV"]["recut"]["mean"], st["indel"]["recut"]["mean"], st["indel"]["recut"]["max"],
            st["indel"]["ms"]["p50"], st["indel"]["ms"]["max"]), flush=True)
    gc.unfreeze()
    res["rebuild checks"] = checks
    res["rebuild checks passed"] = sum(1 for ck in checks if ck["identical id"] and ck["identical cuts"])
    return res


GROUPS = {"SNV": "S", "indel": "DI", "deletion": "D", "insertion": "I", "all": "SDI"}


def apply_model(out):
    """Model columns computed from the stored per-edit data: the Theorem 7 expectation for the very
    edits of each group, the share of those edits inside anchor-free stretches > Lmax, and the share of
    each sequence's bases in such stretches. Run at the end of main and by --refresh-model."""
    out["model"] = model()
    for key, el in out["edit locality"].items():
        rec = next(r for r in out["genomes"][key]["records"] if r["record"] == el["record"])
        s = rec["anchor-free stretches > Lmax"]
        el["share of bases in anchor-free stretches > Lmax (%)"] = {
            "real sequence": round(100 * s["real sequence: bp"] / el["n"], 3),
            "N runs": round(100 * s["N runs: bp"] / el["n"], 3), "all": round(100 * s["bp"] / el["n"], 3)}
        for sk, st in el["strata"].items():
            pe = el["per_edit"].get(sk)
            if not pe:
                continue
            for g, kinds in GROUPS.items():
                if st.get(g, {}).get("n", 0) == 0:
                    continue
                idx = [i for i, k in enumerate(pe["kind"]) if k in kinds]
                st[g].pop("Prop. 3 bound (mean over these edits)", None)      # superseded (THEORY v3.1)
                st[g]["Theorem 7 expectation (mean over these edits)"] = round(
                    float(np.mean([thm7(pe["kind"][i], pe["len"][i]) for i in idx])), 5)
                st[g]["edits in anchor-free stretches > Lmax (%)"] = round(
                    100 * sum(1 for i in idx if pe["stretch"][i] > 0) / len(idx), 2)
        # Theorem 7 is an average over uniformly random positions, the ~3% inside long anchor-free gaps
        # included; weighting the sampled non-N strata (a-d) by their size gives the comparable average
        ws = [(st["bp"], st) for sk, st in el["strata"].items() if sk in "abcd" and "SNV" in st]
        nonN = el["n"] - el["strata"].get("e", {}).get("bp", 0)
        tot = sum(bp for bp, _ in ws)
        if tot:
            wm = lambda f: round(sum(bp * f(st) for bp, st in ws) / tot, 4)
            el["uniform positions outside N (strata a-d weighted by size)"] = {
                "covers (% of non-N bases)": round(100 * tot / nonN, 2),
                "in anchor-free stretches > Lmax (% of covered bases)": round(
                    100 * sum(bp for bp, st in ws if st["label"].startswith("anchor-free")) / tot, 3),
                "SNV re-cut": wm(lambda st: st["SNV"]["recut"]["mean"]),
                "indel re-cut": wm(lambda st: st["indel"]["recut"]["mean"]),
                "Theorem 7 SNV": wm(lambda st: st["SNV"]["Theorem 7 expectation (mean over these edits)"]),
                "Theorem 7 indel": wm(lambda st: st["indel"]["Theorem 7 expectation (mean over these edits)"])}


def census_rows(census, ctx):
    rows = []
    la, lr = ctx["long_all"], ctx["long_real"]
    for name, s in census.items():
        tot = s.total
        il = s.inter(la)
        rows.append({"class": name, "intervals": len(s), "bp": tot, "bp in anchor-free stretches > Lmax": il,
                     "fraction": round(il / tot, 5) if tot else None,
                     "bp in such stretches that are not N runs": s.inter(lr),
                     "fraction (not-N stretches)": round(s.inter(lr) / tot, 5) if tot else None})
    return rows


# ----------------------------------------------------------------------------- output
def dumps(o, ind=0):
    sp = " " * ind
    if isinstance(o, dict):
        if not o:
            return "{}"
        return "{\n" + ",\n".join(f"{sp} {json.dumps(k)}: {dumps(v, ind + 1)}" for k, v in o.items()) + "\n" + sp + "}"
    if isinstance(o, list):
        if all(not isinstance(v, (dict, list)) for v in o):
            return json.dumps(o, separators=(",", ":"))
        return "[\n" + ",\n".join(f"{sp} {dumps(v, ind + 1)}" for v in o) + "\n" + sp + "]"
    return json.dumps(o)


def totals(recs):
    out = {"records": len(recs), "length": sum(r["length"] for r in recs)}
    out["2bit bytes"] = 16 + sum(r["2bit bytes"] - 16 for r in recs)      # one file header
    for f in ("leaves", "nodes", "unique leaf bytes", "unique node bytes", "soft-mask layer bytes"):
        out[f] = sum(r["tree"][f] for r in recs)
    out["bits/base (leaves + nodes)"] = round(8 * (out["unique leaf bytes"] + out["unique node bytes"]) / out["length"], 4)
    out["N fraction"] = round(sum(r["N fraction"] * r["length"] for r in recs) / out["length"], 6)
    return out


def main():
    t_start = time.perf_counter()
    only = [k for k in os.environ.get("B10_ONLY", "").split(",") if k]
    out = {"benchmark": "B10 species and repeat classes",
           "params": {"k": KMER, "Lmin": LMIN, "Lmax": LMAX, "theta": THETA, "G_MIN": G_MIN, "G_MAX": G_MAX,
                      "edits per stratum": {"SNV": EDITS, "indel": EDITS, "indel lengths": "1-20 (uniform), half "
                                            "deletions, half insertions of random A/C/G/T"},
                      "seed": SEED, "tandem scan": "periods 1-200, >= 80% of a 200-bp window (8-bp grid) equal "
                                                   "to the base p positions later, A/C/G/T only",
                      "compressors": "Python stdlib on the uppercase letters, 1 byte per base: gzip.compress(level 9), "
                                     "bz2.compress(9), lzma.compress(FORMAT_XZ, preset 9); no random access, ids or "
                                     "proofs",
                      "load average at start": list(os.getloadavg())},
           "model": model(), "data": {"roots": ROOTS, "files": []}, "genomes": {}, "edit locality": {},
           "repeat census": {}, "runtime": {}}
    rels = [g[1] for g in GENOMES] + [TE21, RMSK19]
    missing = [r for r in rels if find(r) is None]
    if missing:
        sys.exit("missing under GSQ_DATA (%s):\n  %s" % (os.pathsep.join(ROOTS), "\n  ".join(missing)))
    content = {g[1]: g[2] for g in GENOMES}
    content[TE21] = "RepeatMasker TE annotation of GRCh38 chr21 (5,000 records, 4.18 Mb: a subset)"
    content[RMSK19] = ("RepeatMasker annotation of mm10 chr19 (116,729 records; repeat names only, no class field); "
                       "lifted to the GRCm39 FASTA by B10")
    for rel in rels:
        out["data"]["files"].append(dict(path=rel, content=content[rel], **file_info(find(rel))))
    out["data"]["notes"] = DATA_NOTES
    for key, rel, label, erec, n_check in GENOMES:
        if only and key not in only:
            continue
        t0 = time.perf_counter()
        print(key, flush=True)
        recs = read_records(find(rel))
        g = {"file": rel, "description": label, "records": []}
        cat = []
        for i in range(len(recs)):
            name, seq = recs[i]
            recs[i] = (name, None)
            if len(recs) > 1:
                cat.append(seq.upper())
            keep = erec is not None and name == erec
            holder = [seq]
            del seq
            st, ctx = seq_stats(name, holder, keep)
            g["records"].append(st)
            print("  %s n=%d leaves=%d mean=%.0f Lmax%%=%s bits/base=%.3f build=%.1fs" % (
                name, st["length"], st["tree"]["leaves"], st["tree"]["mean leaf"],
                st["tree"]["cut at Lmax (% of all but last)"], st["tree"]["bits/base (leaves + nodes)"],
                st["tree"]["build seconds"]), flush=True)
            if ctx is not None:
                notes = {}
                b, c, x, census = annotations(key, st["length"], ctx, notes)
                out["edit locality"][key] = edit_locality(key, name, ctx, b, c, x, notes, n_check)
                if key in ("human_chr21", "mouse_chr19", "human_chr1"):
                    out["repeat census"][key] = census_rows(census, ctx)
                del ctx, b, c, x, census
                gc.collect()
        if len(recs) > 1:
            g["file totals"] = totals(g["records"])
            g["file totals"]["compressors (records concatenated)"] = compress(b"".join(cat))
        del recs, cat
        gc.collect()
        out["genomes"][key] = g
        out["runtime"][key + " seconds"] = round(time.perf_counter() - t0, 1)
        print("  done in %.1f s, peak RSS %d MB" % (time.perf_counter() - t0,
                                                     resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024), flush=True)
    # the sampling estimator of the compressors, checked on chr21 where the full value is known
    if not only or "human_chr21" in only:
        up = read_records(find(GENOMES[0][1]))[0][1].upper()
        est = compress(up, sample=True)
        full = out["genomes"]["human_chr21"]["records"][0]["compressors"]
        out["compressor sampling check (chr21)"] = {
            k: {"estimate bytes": est[k]["bytes"], "full bytes": full[k]["bytes"],
                "estimate / full": round(est[k]["bytes"] / full[k]["bytes"], 4)} for k, _ in COMPRESSORS}
        del up
    apply_model(out)
    out["runtime"]["total seconds"] = round(time.perf_counter() - t_start, 1)
    out["runtime"]["total cpu seconds"] = round(time.process_time(), 1)
    out["runtime"]["peak RSS MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
    out["runtime"]["load average at end"] = list(os.getloadavg())
    if only and "--merge" in sys.argv[1:]:          # rerun some sequences and merge them into the full results
        path = os.path.join(RESULTS, "b10_species.json")
        with open(path) as f:
            res = json.load(f)
        for key in out["genomes"]:
            res["genomes"][key] = out["genomes"][key]
            for part in ("edit locality", "repeat census"):
                if key in out[part]:
                    res[part][key] = out[part][key]
            res["runtime"][key + " seconds"] = out["runtime"][key + " seconds"]
        res["data"] = out["data"]
        res["runtime"].setdefault("merged reruns", []).append({
            "sequences": list(out["genomes"]), "seconds": out["runtime"]["total seconds"],
            "cpu seconds": out["runtime"]["total cpu seconds"], "peak RSS MB": out["runtime"]["peak RSS MB"],
            "load average at start": out["params"]["load average at start"],
            "load average at end": out["runtime"]["load average at end"]})
        apply_model(res)
        with open(path, "w") as f:
            f.write(dumps(res) + "\n")
        print("merged into", path)
        write_md(res)
        return
    path = os.path.join(RESULTS, "b10_species.json" if not only else "b10_species.partial.json")
    with open(path, "w") as f:
        f.write(dumps(out) + "\n")
    print("wrote", path)
    if not only:
        write_md(out)


# ----------------------------------------------------------------------------- markdown
def fmt(x, nd=0):
    if x is None:
        return "–"
    if isinstance(x, (int, float)):
        return f"{x:,.{nd}f}"
    return str(x)


def write_md(out):
    L = []
    w = L.append
    w("# B10. Species and repeat classes\n")
    w("Generated by `bench/b10_species.py` from `results/b10_species.json`; every number below is in the JSON.\n")
    m = out["model"]
    t7 = m["Theorem 7 expected re-cut leaves"]
    w("Model (random anchors, θ = 1/3072, k = 16, Lmin = 1,024, Lmax = 16,384): mean leaf %s, P(cut at Lmax) %.3f%%, "
      "%s anchor-free stretches > Lmax per Mb holding %.2f%% of bases. THEORY §6, Theorem 7 (exact): an SNV re-cuts "
      "%.5f leaves on average, a 1-bp insertion %.5f, a 20-bp insertion %.5f and a 20-bp deletion %.5f; the 1-20 bp "
      "indels used here (half insertions) %.5f, plus %.3f new nodes per tree level. Proposition 8: inside an "
      "anchor-free stretch an indel moves every later cut of the stretch.\n" % (
          fmt(m["mean leaf"], 1), 100 * m["P(leaf cut at Lmax)"], m["anchor-free stretches > Lmax per Mb"],
          100 * m["fraction of bases in anchor-free stretches > Lmax"], t7["SNV"], t7["insertion of 1"],
          t7["insertion of 20"], t7["deletion of 20"], t7["1-20 bp indels, half insertions (the mix used here)"],
          m["Theorem 7 new nodes per level (one child replaced)"]))
    w("## Methods\n")
    pr = out["params"]
    w("- **Tree statistics** come from `gl1seq.build` on each FASTA record (normalized as SPEC §2; lowercase becomes "
      "the soft-mask layer). Bits per base count unique leaves and unique nodes, plus the leaf-aligned soft-mask layer "
      "where the record has lowercase. Anchor density is counted over k-mer windows without N. An *anchor-free "
      "stretch* is the run of positions between two consecutive anchors; stretches longer than Lmax are split into "
      "N runs (at least half N) and real sequence.")
    w("- **Tandem scan** (%s): each tandem window marks [start, start + 200 + p); regions are the union of marks. "
      "Periods above 200 (for example alpha-satellite higher-order repeats) are out of range by design." % pr["tandem scan"])
    tv = out["edit locality"].get("mouse_chr19", {}).get("definitions", {}).get("tandem scan vs rmsk")
    rows = {r["class"]: r for r in out["repeat census"].get("mouse_chr19", [])}
    cl = [rows[c] for c in ("rmsk: Simple_repeat", "rmsk: Low_complexity", "rmsk: Satellite") if c in rows]
    if tv and cl:
        w("  It finds long tandem arrays, not short microsatellites: on mouse chr19 it covers %.1f%% of the %s bp that "
          "RepeatMasker calls simple repeat, low complexity or satellite (%.0f bp per merged record on average, below "
          "the 200-bp window), and %.0f%% of its own %s bp lie in some RepeatMasker record (%.0f%% soft-masked)." % (
              100 * tv["of which found by the scan"] / tv["rmsk simple/low-complexity/satellite bp"],
              fmt(tv["rmsk simple/low-complexity/satellite bp"]), sum(r["bp"] for r in cl) / sum(r["intervals"] for r in cl),
              100 * tv["scan bp inside any rmsk record"] / tv["scan bp"], fmt(tv["scan bp"]),
              100 * tv["scan bp soft-masked"] / tv["scan bp"]))
    tc = out["edit locality"].get("human_chr21", {}).get("definitions", {}).get("tandem scan vs soft mask")
    sat21 = next((r for r in out["repeat census"].get("human_chr21", []) if r["class"] == "TE GTF: Satellite"), None)
    if tc and sat21:
        w("  On chr21, %.0f%% of the scan's %s bp is soft-masked, and it covers %s of the %s bp of TE-GTF satellite records. "
          "Stratum (c) of the human chromosomes is therefore *long tandem arrays*; short microsatellites masked by "
          "RepeatMasker/TRF fall in (b) on chr1 and in the unsampled masked bases on chr21." % (
              100 * tc["scan bp soft-masked"] / tc["scan bp"], fmt(tc["scan bp"]), fmt(tc["TE GTF Satellite bp found by scan"]),
              fmt(sat21["bp"])))
    w("- **Strata** (disjoint; later rules win): (x, not sampled) other masked or annotated bases, (b) interspersed "
      "repeats, (c) simple repeats / low complexity / satellites, non-N bases of N-run stretches go to x, (d) non-N "
      "bases of real anchor-free stretches > Lmax, (e) N. Per sequence:")
    for key, el in out["edit locality"].items():
        dfn = el["definitions"]
        w("  - %s: (a) %s; (b) %s; (c) %s." % (key, dfn.get("a"), dfn.get("b"), dfn.get("c")))
    w("- **Mouse repeat classes**: the mm10 rmsk GTF gives repeat names only, so classes come from the names "
      "(RepeatMasker's `(XY)n` and `-rich` naming, the class the chr21 TE GTF gives the same name, and family-name rules; "
      "see `rmsk_class`); names left unclassified are listed in the JSON with their bp.")
    w("- **Edits**: %s; SNVs substitute a different random base (an N becomes a random base). Every edit starts from "
      "the original tree and runs `tree.edit_many`, reading old codes from memory as B6 does; the cyclic garbage "
      "collector is frozen over the tree's objects (`gc.freeze`). The JSON keeps every edit (`per_edit`: position, "
      "kind, length, anchor-free gap and stretch length, re-cut leaves, new objects and bytes, bases read, wall and "
      "CPU microseconds); *stretch* is the length of the anchor-free stretch holding the edit when it exceeds Lmax, "
      "else 0." % pr["edits per stratum"]["indel lengths"])
    w("- **Compressors**: %s.\n" % pr["compressors"])
    w("## Data\n")
    w("| File (under `data/`) | Content | Bytes | SHA-256 |\n|---|---|---:|---|")
    for f in out["data"]["files"]:
        w("| `%s` | %s | %s | `%s` |" % (f["path"], f.get("content", ""), fmt(f["bytes"]), f["sha256"]))
    w("")
    for note in out["data"].get("notes", []):
        w("- " + note)
    w("")
    w("## 1. Trees across genomes\n")
    w("| Sequence | Length | N % | Soft-masked % | Leaves | Mean leaf | Median | Lmax cuts % (N-free) | Nodes | Depth | "
      "Bits/base (+ mask) | Build s |\n|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---|---:|")
    for key, g in out["genomes"].items():
        for r in g["records"]:
            tr = r["tree"]
            w("| %s %s | %s | %.2f | %s | %s | %s | %s | %s (%s) | %s | %d | %.3f%s | %.2f |" % (
                key, "" if len(g["records"]) == 1 else "`%s`" % r["record"], fmt(r["length"]), 100 * r["N fraction"],
                "–" if r["soft-masked fraction"] is None else "%.1f" % (100 * r["soft-masked fraction"]),
                fmt(tr["leaves"]), fmt(tr["mean leaf"]), fmt(tr["median leaf (all but last)"]),
                fmt(tr["cut at Lmax (% of all but last)"], 2), fmt(tr["cut at Lmax (% of N-free leaves, all but last)"], 2),
                fmt(tr["nodes"]), tr["depth"], tr["bits/base (leaves + nodes)"],
                "" if tr["bits/base (+ soft-mask layer)"] is None else " (%.3f)" % tr["bits/base (+ soft-mask layer)"],
                tr["build seconds"]))
        if "file totals" in g:
            ft = g["file totals"]
            w("| %s, file total (%d records) | %s | %.2f | – | %s | – | – | – | %s | – | %.3f | – |" % (
                key, ft["records"], fmt(ft["length"]), 100 * ft["N fraction"], fmt(ft["leaves"]), fmt(ft["nodes"]),
                ft["bits/base (leaves + nodes)"]))
    w("")
    w("## 2. Anchors, repetitiveness and anchor-free stretches\n")
    w("Stretches longer than Lmax that are at least half N count as N runs; the others are *real*. Under the model a "
      "stretch longer than Lmax is %.1f kb long on average.\n" % ((LMAX + 1 / THETA) / 1000))
    w("| Sequence | Anchor density / θ (N-free) | Distinct 16-mers % | Tandem (scan) % | Stretches > Lmax: N runs | "
      "real: count | real: mean length | real: non-N bp | real: longest | real: % of non-N | model: expected count | model % |\n"
      "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for key, g in out["genomes"].items():
        for r in g["records"]:
            s = r["anchor-free stretches > Lmax"]
            w("| %s %s | %s | %s | %.2f | %d | %d | %s | %s | %s | %.2f | %s | %.2f |" % (
                key, "" if len(g["records"]) == 1 else "`%s`" % r["record"], fmt(r["anchors"]["density / theta"], 3),
                "–" if r["distinct 16-mers"]["fraction"] is None else "%.1f" % (100 * r["distinct 16-mers"]["fraction"]),
                100 * r["tandem scan"]["fraction"], s["N runs (>= 50% N): count"], s["real sequence: count"],
                fmt(s["real sequence: bp"] / s["real sequence: count"]) if s["real sequence: count"] else "–",
                fmt(s["real sequence: non-N bp"]), fmt(s["real sequence: longest"]),
                100 * s["real sequence: fraction of non-N bases"],
                fmt(s["model (random anchors) expected count on the N-free windows"], 2), 100 * s["model fraction of bases"]))
    w("")
    w("## 3. Compressors (context only: no random access, no ids, no proofs)\n")
    w("Bits per base over all bases (N included). gl1-seq = unique leaves + nodes (+ soft-mask layer where masked).\n")
    w("| Sequence | gzip -9 | bz2 -9 | xz -9 | .2bit | gl1-seq | gl1-seq + mask |\n|---|---:|---:|---:|---:|---:|---:|")
    for key, g in out["genomes"].items():
        rows = g["records"] if len(g["records"]) == 1 else []
        for r in rows:
            c = r["compressors"]
            w("| %s%s | %.3f | %.3f | %.3f | %.3f | %.3f | %s |" % (
                key, " (est.)" if "sample" in c else "", c["gzip -9"]["bits/base"], c["bz2 -9"]["bits/base"],
                c["xz -9"]["bits/base"], 8 * r["2bit bytes"] / r["length"], r["tree"]["bits/base (leaves + nodes)"],
                fmt(r["tree"]["bits/base (+ soft-mask layer)"], 3)))
        if len(g["records"]) > 1:
            ft = g["file totals"]
            c = ft["compressors (records concatenated)"]
            w("| %s (file, %d records) | %.3f | %.3f | %.3f | %.3f | %.3f | – |" % (
                key, ft["records"], c["gzip -9"]["bits/base"], c["bz2 -9"]["bits/base"], c["xz -9"]["bits/base"],
                8 * ft["2bit bytes"] / ft["length"], ft["bits/base (leaves + nodes)"]))
    if "compressor sampling check (chr21)" in out:
        ck = out["compressor sampling check (chr21)"]
        w("\nchr1 compressor sizes are estimates (12 evenly spaced blocks, 20%% of the chromosome, scaled by non-N "
          "bases); the same estimator on chr21 gives %s of the full sizes (gzip, bz2, xz).\n" % ", ".join(
              "%.3f" % ck[k]["estimate / full"] for k, _ in COMPRESSORS))
    w("## 4. Edit locality by sequence class\n")
    w("Real incremental edits (`tree.edit_many`) on the full-sequence tree, each from the original tree; positions "
      "uniform inside the stratum. *Re-cut* = leaves the editor produced (leaves of the edited tree that are not "
      "reused old leaves); *new objects/bytes* = leaves and nodes not already stored. Times are per edit, in memory, "
      "one process; wall-clock time was taken while other jobs shared the two cores, so CPU time is also given.\n")
    w("### Summary against Theorem 7\n")
    w("Mean re-cut leaves per edit next to Theorem 7's value for the same edits. Strata a-c exclude anchor-free "
      "stretches > Lmax by construction and d lies inside them, so the share of each stratum's edits in such stretches "
      "is fixed by design; the last column gives the share of each sequence's bases (that is, of uniformly placed "
      "edits) that lie in stretches > Lmax: real sequence + N runs.\n")
    w("| Sequence | Stratum | Share of sequence | SNV re-cut (Theorem 7) | Indel re-cut (Theorem 7) | Edits in stretches > Lmax | "
      "Sequence in stretches > Lmax |\n|---|---|---:|---:|---:|---:|---:|")
    for key, el in out["edit locality"].items():
        sh_ = el.get("share of bases in anchor-free stretches > Lmax (%)", {})
        first = True
        for sk, label in STRATA:
            st = el["strata"].get(sk)
            if st is None or "skipped" in st:
                continue
            S_, I_ = st["SNV"], st["indel"]
            w("| %s | (%s) %s | %.2f%% | %.3f (%.4f) | %.3f (%.4f) | %.0f%% | %s |" % (
                key if first else "", sk, label, 100 * st["fraction of sequence"], S_["recut"]["mean"],
                S_["Theorem 7 expectation (mean over these edits)"], I_["recut"]["mean"],
                I_["Theorem 7 expectation (mean over these edits)"], st["all"]["edits in anchor-free stretches > Lmax (%)"],
                ("%.2f%% + %.2f%%" % (sh_.get("real sequence", 0), sh_.get("N runs", 0))) if first else ""))
            first = False
        u = el.get("uniform positions outside N (strata a-d weighted by size)")
        if u:
            w("| | **a-d weighted by size** (uniform positions outside N; covers %.1f%% of non-N bases) | | **%.3f** (%.4f) | "
              "**%.3f** (%.4f) | %.1f%% | |" % (u["covers (% of non-N bases)"], u["SNV re-cut"], u["Theorem 7 SNV"],
                                               u["indel re-cut"], u["Theorem 7 indel"],
                                               u["in anchor-free stretches > Lmax (% of covered bases)"]))
    w("")
    for key, el in out["edit locality"].items():
        w("### %s (`%s`, %s bp, %s leaves, depth %d)\n" % (key, el["record"], fmt(el["n"]), fmt(el["leaves"]), el["depth"]))
        w("| Stratum | bp (%) | n SNV / indel | Re-cut SNV mean | Re-cut indel mean / p99 / max | Theorem 7 SNV / indel | "
          "New objects mean (SNV / indel) | New bytes mean (indel) | Wall ms p50 / p99 / max (indel) | CPU ms p50 / max (indel) | "
          "Mean stretch bp (indel) |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for sk, label in STRATA:
            st = el["strata"].get(sk)
            if st is None:
                continue
            if "skipped" in st:
                w("| (%s) %s | %s (%.2f) | – | %s | | | | | | | |" % (sk, label, fmt(st["bp"]), 100 * st["fraction of sequence"], st["skipped"]))
                continue
            S_, I_ = st["SNV"], st["indel"]
            w("| (%s) %s | %s (%.2f) | %d / %d | %.3f | %.3f / %s / %d | %.4f / %.4f | %.2f / %.2f | %s | %.2f / %.2f / %.1f | %.2f / %.1f | %s |" % (
                sk, label, fmt(st["bp"]), 100 * st["fraction of sequence"], S_["n"], I_["n"], S_["recut"]["mean"],
                I_["recut"]["mean"], fmt(I_["recut"]["p99"], 1), I_["recut"]["max"],
                S_["Theorem 7 expectation (mean over these edits)"], I_["Theorem 7 expectation (mean over these edits)"],
                S_["new_objects"]["mean"], I_["new_objects"]["mean"], fmt(I_["new_bytes"]["mean"]),
                I_["ms"]["p50"], I_["ms"]["p99"], I_["ms"]["max"], I_["cpu ms"]["p50"], I_["cpu ms"]["max"],
                fmt(I_["mean stretch bp (0 outside stretches > Lmax)"])))
        ok = el["rebuild checks passed"]
        w("\nRebuild checks: %d of %d edits gave the id and cuts of a full rebuild (%s).\n" % (
            ok, len(el["rebuild checks"]), "; ".join("%s %s at %s: rebuild %.1f s vs %.1f ms" % (
                c["stratum"], c["kind"], fmt(c["pos"]), c["rebuild seconds"], c["incremental ms"]) for c in el["rebuild checks"])))
    w("### Re-cut leaves against anchor-free stretch length (indels, all edit sequences)\n")
    w("Inside an anchor-free stretch of length R, cuts fall every Lmax, so an indel moves every later cut of the "
      "stretch (Proposition 8); with the leaf that holds the edit that is about 1 + R/(2·Lmax) re-cut leaves for a "
      "uniform position, to first order (the *expected* column, averaged over the same edits; Proposition 8's "
      "⌊(v − p)/Lmax⌋ counts only whole Lmax spans before the stretch end v). Outside stretches the expected column "
      "is Theorem 7's value for the same edits.\n")
    w("| Stratum | Stretch length | Indels | Mean stretch bp | Re-cut mean | Expected | Re-cut max | New objects mean | "
      "New bytes mean | CPU ms p50 / max |\n|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for row in recut_bins(out):
        w("| %s | %s | %d | %s | %.2f | %.2f | %d | %.2f | %s | %.2f / %.1f |" % (
            row["strata"], row["bin"], row["n"], fmt(row["mean stretch"]), row["recut mean"], row["expected"],
            row["recut max"], row["new objects mean"], fmt(row["new bytes mean"]), row["cpu ms p50"], row["cpu ms max"]))
    w("")
    w("## 5. Repeat census: share of each class inside anchor-free stretches > Lmax\n")
    for key, rows in out["repeat census"].items():
        w("### %s\n" % key)
        w("| Class | Intervals | bp | In stretches > Lmax (%) | In stretches that are not N runs (%) |\n|---|---:|---:|---:|---:|")
        for r in rows:
            w("| %s | %s | %s | %s (%.2f) | %s (%.2f) |" % (
                r["class"], fmt(r["intervals"]), fmt(r["bp"]), fmt(r["bp in anchor-free stretches > Lmax"]),
                100 * (r["fraction"] or 0), fmt(r["bp in such stretches that are not N runs"]),
                100 * (r["fraction (not-N stretches)"] or 0)))
        w("")
    w("## Findings\n")
    for line in findings(out):
        w("- " + line)
    w("\nRuntime %.1f min as one process on a 2-core machine shared with other jobs (load average %.1f at start, "
      "%.1f at end), peak RSS %s MB.%s\n" % (
        out["runtime"]["total seconds"] / 60, out["params"]["load average at start"][0],
        out["runtime"]["load average at end"][0], fmt(out["runtime"]["peak RSS MB"]),
        "".join(" Rerun and merged: %s, %.1f min (%.1f min CPU)." % (", ".join(m["sequences"]), m["seconds"] / 60,
                                                                  m["cpu seconds"] / 60)
                for m in out["runtime"].get("merged reruns", []))))
    with open(os.path.join(RESULTS, "b10_species.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", os.path.join(RESULTS, "b10_species.md"))


BINS = [(0, 0, "not in a stretch > Lmax"), (LMAX + 1, 32768, "16-32 kb"), (32769, 65536, "32-64 kb"),
        (65537, 131072, "64-128 kb"), (131073, 1_000_000, "128 kb-1 Mb"), (1_000_001, 1 << 62, "> 1 Mb")]


def recut_bins(out):
    """Indels of all edit sequences binned by the length of the anchor-free stretch holding them."""
    rows = []
    for strata_set, label in ((("a", "b", "c"), "a-c"), (("d",), "d"), (("e",), "e")):
        cols = {f: [] for f in ("stretch", "recut", "new_objects", "new_bytes", "cpu_us", "bound")}
        for el in out["edit locality"].values():
            for sk in strata_set:
                pe = el["per_edit"].get(sk)
                if not pe:
                    continue
                for i, kd in enumerate(pe["kind"]):
                    if kd in "DI":
                        for f in cols:
                            if f != "bound":
                                cols[f].append(pe[f][i])
                        cols["bound"].append(thm7(kd, pe["len"][i]))
        if not cols["stretch"]:
            continue
        v = {f: np.array(x, float) for f, x in cols.items()}
        for lo, hi, name in BINS:
            sel = (v["stretch"] >= lo) & (v["stretch"] <= hi)
            if not sel.any():
                continue
            exp = float(np.mean(v["stretch"][sel] / (2 * LMAX) + 1)) if lo > 0 else float(np.mean(v["bound"][sel]))
            rows.append({"strata": label, "bin": name, "n": int(sel.sum()), "mean stretch": float(v["stretch"][sel].mean()),
                         "recut mean": float(v["recut"][sel].mean()), "expected": exp, "recut max": int(v["recut"][sel].max()),
                         "new objects mean": float(v["new_objects"][sel].mean()),
                         "new bytes mean": float(v["new_bytes"][sel].mean()),
                         "cpu ms p50": float(np.percentile(v["cpu_us"][sel], 50)) / 1000,
                         "cpu ms max": float(v["cpu_us"][sel].max()) / 1000})
    return rows


SHORT = {"human_chr21": "chr21", "human_chr1": "chr1", "human_chr22": "chr22", "human_chr22_grch37": "chr22 (GRCh37)",
         "mouse_chr19": "mouse chr19", "kiwifruit_chr1_7mb": "the kiwifruit excerpt", "bfragilis": "B. fragilis",
         "hinfluenzae": "H. influenzae"}


def rng_(vals, nd=2, unit=""):
    lo, hi = min(vals), max(vals)
    return ("%.*f%s" % (nd, lo, unit)) if round(lo, nd) == round(hi, nd) else ("%.*f-%.*f%s" % (nd, lo, nd, hi, unit))


def findings(out):
    """Plain-language findings; every number is read from `out` (the JSON)."""
    G, EL, CS, M = out["genomes"], out["edit locality"], out["repeat census"], out["model"]
    big = [(k, r) for k, g in G.items() for r in g["records"] if r["length"] >= 1_000_000]
    rec = {k: g["records"][0] for k, g in G.items()}
    sh = lambda k: SHORT.get(k, k)
    F = []
    # 1. anchors and leaves
    vert = [k for k, _ in big if k.startswith(("human", "mouse")) and "2mb" not in k]
    F.append("Away from N, anchors occur at the model's rate in every sequence of at least 1 Mb (%s θ, %d sequences) "
             "and leaves without N are cut at Lmax in %s of cases (model %.2f%%). Counting N runs, the human and mouse "
             "chromosomes reach %s Lmax cuts: the excess is leaves that contain N." % (
                 rng_([r["anchors"]["density / theta"] for _, r in big]), len(big),
                 rng_([r["tree"]["cut at Lmax (% of N-free leaves, all but last)"] for _, r in big], 2, "%"),
                 100 * M["P(leaf cut at Lmax)"], rng_([rec[k]["tree"]["cut at Lmax (% of all but last)"] for k in vert], 1, "%")))
    # 2. anchor-free stretches
    keys = [k for k in ("human_chr21", "human_chr1", "mouse_chr19", "bfragilis", "kiwifruit_chr1_7mb") if k in rec]
    st = {k: rec[k]["anchor-free stretches > Lmax"] for k in keys}
    ratio = {k: st[k]["real sequence: count"] / st[k]["model (random anchors) expected count on the N-free windows"] for k in keys}
    pair = lambda k: "%s %d vs %.1f" % (sh(k), st[k]["real sequence: count"],
                                        st[k]["model (random anchors) expected count on the N-free windows"])
    near = [k for k in keys if 0.75 <= ratio[k] <= 1.25]
    far = [k for k in keys if k not in near]
    vv = [k for k in ("human_chr21", "human_chr1", "mouse_chr19") if k in st]
    mlen = {k: st[k]["real sequence: bp"] / st[k]["real sequence: count"] for k in vv}
    F.append("Real (non-N) anchor-free stretches longer than Lmax occur about as often as the model predicts (observed vs "
             "expected: %s)%s. On the human and mouse chromosomes they hold %s of non-N bases against %.2f%% predicted; "
             "their mean length is %s against %.1f kb for the model, and the longest is %.0f kb, about %d Lmax leaves." % (
                 ", ".join(pair(k) for k in near),
                 (", except in %s" % ", ".join("%s (%d vs %.1f)" % (
                     sh(k), st[k]["real sequence: count"], st[k]["model (random anchors) expected count on the N-free windows"])
                     for k in far)) if far else "",
                 rng_([100 * st[k]["real sequence: fraction of non-N bases"] for k in vv], 2, "%"),
                 100 * M["fraction of bases in anchor-free stretches > Lmax"],
                 ", ".join("%.1f kb (%s)" % (mlen[k] / 1000, sh(k)) for k in vv), (LMAX + 1 / THETA) / 1000,
                 max(st[k]["real sequence: longest"] for k in vv) / 1000,
                 -(-max(st[k]["real sequence: longest"] for k in vv) // LMAX)))
    # 3. ordinary strata
    ordin = [(k, sk, el["strata"][sk]) for k, el in EL.items() for sk in ("a", "b", "c")
             if sk in el["strata"] and "SNV" in el["strata"][sk]]
    F.append("Outside anchor-free stretches (strata a-c: %d genome-stratum pairs, %s edits) edits stay local as "
             "Theorem 7 predicts: SNVs re-cut %s leaves on average (Theorem 7: %.4f) and 1-20 bp indels %s "
             "(Theorem 7 for the same indels: %s), never more than %d leaves, with %s new objects per edit, about one "
             "leaf plus one node per tree level." % (
                 len(ordin), fmt(sum(x["all"]["n"] for _, _, x in ordin)),
                 rng_([x["SNV"]["recut"]["mean"] for _, _, x in ordin], 3), M["Theorem 7 expected re-cut leaves"]["SNV"],
                 rng_([x["indel"]["recut"]["mean"] for _, _, x in ordin], 3),
                 rng_([x["indel"]["Theorem 7 expectation (mean over these edits)"] for _, _, x in ordin], 4),
                 max(max(x["SNV"]["recut"]["max"], x["indel"]["recut"]["max"]) for _, _, x in ordin),
                 rng_([x["all"]["new_objects"]["mean"] for _, _, x in ordin], 1)))
    # 3b. like-for-like with Theorem 7: uniform positions outside N (strata a-d weighted by size)
    uall = [(k, el["uniform positions outside N (strata a-d weighted by size)"]) for k, el in EL.items()
            if "uniform positions outside N (strata a-d weighted by size)" in el]
    uu = [(k, u) for k, u in uall if u["covers (% of non-N bases)"] >= 95]
    ux = [(k, u) for k, u in uall if u["covers (% of non-N bases)"] < 95]
    if uu:
        F.append("Theorem 7 averages over uniformly random positions, including the ~3%% that fall into long anchor-free "
                 "gaps; weighting the strata by their size (uniform positions outside N) gives the like-for-like "
                 "figures: SNVs %s (Theorem 7: %.4f) and indels %s (Theorem 7: %s)%s." % (
                     ", ".join("%.3f %s" % (u["SNV re-cut"], sh(k)) for k, u in uu), M["Theorem 7 expected re-cut leaves"]["SNV"],
                     ", ".join("%.3f %s%s" % (u["indel re-cut"], sh(k), "" if u["covers (% of non-N bases)"] > 99 else
                                              " (sampled strata cover %.0f%% of its non-N bases)" % u["covers (% of non-N bases)"])
                               for k, u in uu),
                     rng_([u["Theorem 7 indel"] for _, u in uu], 4),
                     "".join([
                         ("; indels exceed the model where real anchor-free stretches cover more than its %.2f%% of bases (%s)" % (
                             100 * M["fraction of bases in anchor-free stretches > Lmax"],
                             ", ".join("%s %.2f%%" % (sh(k), u["in anchor-free stretches > Lmax (% of covered bases)"])
                                       for k, u in uu if u["indel re-cut"] > u["Theorem 7 indel"])))
                         if any(u["indel re-cut"] > u["Theorem 7 indel"] for _, u in uu) else "",
                         ("; they fall below it in %s (%s)" % (
                             ", ".join(sh(k) for k, u in uu if u["indel re-cut"] <= u["Theorem 7 indel"]),
                             ", ".join("%.2f%% in stretches" % u["in anchor-free stretches > Lmax (% of covered bases)"]
                                       for k, u in uu if u["indel re-cut"] <= u["Theorem 7 indel"])))
                         if any(u["indel re-cut"] <= u["Theorem 7 indel"] for _, u in uu) else "",
                         ("; %s is left out because its sampled strata cover only %s of its non-N bases" % (
                             ", ".join(sh(k) for k, _ in ux),
                             ", ".join("%.0f%%" % u["covers (% of non-N bases)"] for _, u in ux))) if ux else ""])))
    # 4. stratum d
    dd = [(k, el["strata"]["d"]) for k, el in EL.items() if "SNV" in el["strata"].get("d", {})]
    if dd:
        F.append("Inside real anchor-free stretches (stratum d: %s) the random-anchor assumption fails visibly for indels, "
                 "which shift the Lmax grid and re-cut the rest of the stretch (Proposition 8): %s leaves on average and up to %d, "
                 "while SNVs, which do not shift the grid, stay at %s. The re-cut leaves are distinct sequence, so new "
                 "objects rise with them (%s per indel against %s outside stretches)." % (
                     ", ".join("%s %.2f Mb" % (sh(k), d["bp"] / 1e6) for k, d in dd),
                     rng_([d["indel"]["recut"]["mean"] for _, d in dd]), max(d["indel"]["recut"]["max"] for _, d in dd),
                     rng_([d["SNV"]["recut"]["mean"] for _, d in dd], 3), rng_([d["indel"]["new_objects"]["mean"] for _, d in dd], 1),
                     rng_([x["indel"]["new_objects"]["mean"] for _, _, x in ordin], 1)))
    # 5. N runs
    ee = [(k, el["strata"]["e"]) for k, el in EL.items()
          if "SNV" in el["strata"].get("e", {}) and el["strata"]["e"]["indel"]["recut"]["max"] > 1]
    if ee:
        F.append("In N runs an indel re-cuts every leaf to the end of the run (%s), at up to %s of CPU per edit, yet adds "
                 "only %s new objects (%s kB) on average, because the re-cut all-N leaves are identical and already "
                 "stored (Proposition 8 (c)); an SNV in an N run re-cuts one leaf." % (
                     "; ".join("%s mean %.0f, max %d leaves" % (sh(k), e["indel"]["recut"]["mean"], e["indel"]["recut"]["max"])
                               for k, e in ee),
                     " / ".join("%.2f s" % (e["indel"]["cpu ms"]["max"] / 1000) for _, e in ee),
                     rng_([e["indel"]["new_objects"]["mean"] for _, e in ee], 1),
                     rng_([e["indel"]["new_bytes"]["mean"] / 1000 for _, e in ee], 1)))
    # 6. re-cut against stretch length
    bins = [r for r in recut_bins(out) if r["strata"] in ("d", "e") and r["mean stretch"] > 0 and r["n"] >= 10]
    if bins:
        F.append("Binned by stretch length R, re-cut leaves grow linearly with R and stay close to Proposition 8's "
                 "first-order expectation 1 + R/(2·Lmax) (observed vs expected: %s)." % ", ".join(
                     "%s %s %.1f vs %.1f" % ("not-N" if r["strata"] == "d" else "N", r["bin"], r["recut mean"], r["expected"])
                     for r in bins))
    # 7. census
    def frac(key, cls):
        for r in CS.get(key, []):
            if r["class"] == cls:
                return 100 * r["fraction (not-N stretches)"]
        return float("nan")
    parts = []
    if "human_chr21" in CS:
        parts.append("on chr21, %.1f%% of annotated satellite bases (TE GTF) and %.1f%% of tandem-scan bases lie in real "
                     "anchor-free stretches > Lmax, against %.1f%% of unmasked bases and %s of the LINE/SINE/LTR/DNA "
                     "records" % (frac("human_chr21", "TE GTF: Satellite"), frac("human_chr21", "tandem scan"),
                                  frac("human_chr21", "not soft-masked (non-N)"),
                                  rng_([frac("human_chr21", "TE GTF: " + c) for c in ("LINE", "SINE", "LTR", "DNA")], 1, "%")))
    if "human_chr1" in CS:
        parts.append("chr1 keeps the order (tandem scan %.1f%%, soft mask %.1f%%, unmasked %.1f%%)" % (
            frac("human_chr1", "tandem scan"), frac("human_chr1", "soft mask"), frac("human_chr1", "not soft-masked (non-N)")))
    if "mouse_chr19" in CS:
        sat = next((r for r in CS["mouse_chr19"] if r["class"] == "rmsk: Satellite"), None)
        parts.append("on mouse chr19 (%s kb of annotated satellite, %s in real stretches) the repeat classes sit at %s "
                     "against %.1f%% outside any repeat, so there the stretches follow no repeat class" % (
                         fmt(sat["bp"] / 1000) if sat else "0", fmt(sat["bp in such stretches that are not N runs"]) + " bp" if sat else "none",
                         rng_([frac("mouse_chr19", "rmsk: " + c) for c in ("LINE", "SINE", "LTR", "DNA", "Simple_repeat",
                                                                            "Low_complexity")], 1, "%"),
                         frac("mouse_chr19", "outside rmsk and soft mask (non-N)")))
    if parts:
        F.append("Repeat census: " + "; ".join(parts) + ".")
    # 8. compressors
    xz = {k: r["compressors"]["xz -9"]["bits/base"] for k, r in big}
    gl = {k: r["tree"]["bits/base (leaves + nodes)"] for k, r in big}
    if all(xz[k] <= gl[k] for k in xz):
        mic = [k for k in xz if k in ("bfragilis", "hinfluenzae")]
        F.append("As context, xz -9 is the smallest representation of every sequence of at least 1 Mb (%s bits/base on "
                 "the human and mouse chromosomes, %s on the two bacteria) against %s and %s for gl1-seq leaves + "
                 "nodes; the compressors give no random access, ids or proofs." % (
                     rng_([xz[k] for k in vert]), rng_([xz[k] for k in mic]), rng_([gl[k] for k in vert]), rng_([gl[k] for k in mic])))
    # 9. time
    tk = [k for k in ("human_chr21", "mouse_chr19", "human_chr1") if k in EL and "indel" in EL[k]["strata"].get("a", {})]
    if tk:
        F.append("Outside N runs the time per edit grows with the size of the tree rather than with the re-cut work "
                 "(median CPU per indel in unique sequence: %s), consistent with the list work the reference editor "
                 "does on every edit (it recomputes the cut offset of every leaf); a full rebuild of the same sequences "
                 "took %s of CPU." % (
                     ", ".join("%.2f ms for %s (%s leaves)" % (EL[k]["strata"]["a"]["indel"]["cpu ms"]["p50"], sh(k),
                                                             fmt(EL[k]["leaves"])) for k in tk),
                     ", ".join("%s s (%s)" % (rng_([c["rebuild cpu seconds"] for c in EL[k]["rebuild checks"]], 1), sh(k))
                               for k in tk if EL[k]["rebuild checks"])))
    nck = sum(len(el["rebuild checks"]) for el in EL.values())
    okk = sum(el["rebuild checks passed"] for el in EL.values())
    chk = ("%d of %d spot checks (edits in N runs, anchor-free stretches and ordinary sequence) gave exactly the id "
           "and cuts of a full rebuild." % (okk, nck))
    if tk:
        F[-1] += " " + chk
    else:
        F.append(chk)
    return F


if __name__ == "__main__":
    if "--md" in sys.argv[1:] or "--refresh-model" in sys.argv[1:]:
        path = os.path.join(RESULTS, "b10_species.json")
        with open(path) as f:
            res = json.load(f)
        if "--refresh-model" in sys.argv[1:]:        # recompute the model columns, keep every measurement
            apply_model(res)
            with open(path, "w") as f:
                f.write(dumps(res) + "\n")
            print("wrote", path)
        write_md(res)
    else:
        main()
