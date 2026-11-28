"""Certified reuse of downstream results across a certified change (THEORY §14, SPEC §15).

A result is y = f_v(R, a, θ): a semantics v (a versioned kernel defined here), a sequence R (by
its id), a record a (a transcript model, a variant on a transcript; gl1seq.annot) and parameters
θ. Given a verified splice certificate C from R to R' and a new record a', a reuse check decides
whether f_v(R', a', θ) = f_v(R, a, θ) can be asserted without recomputing. The checker derives
every dependency from v, θ, a and a' itself; it never reads a dependency list from whoever
produced the result:

* the *footprint* F_v(a, θ): the intervals of R whose symbols the kernel reads, in the order it
  reads them;
* the *structure* S_v(a, θ): everything else the output depends on, written without reference
  coordinates (strand, phase, genetic code, exceptions as CDS offsets, interval lengths, a
  variant's place in the footprint and its alleles).

A result is reused when S_v(a') = S_v(a) and every interval of F_v(a') is a proven image of the
matching interval of F_v(a) under C (a strict lift: the interval lies inside one copied piece, at
one offset). For *global* semantics, whose output also depends on how often k-mers occur anywhere
in the sequence (k-mer uniqueness, the candidate loci of a read), the checker also requires that
no k-mer of the footprint is *touched* by the change: no occurrence of it in R is deleted,
duplicated or broken by a seam, and no occurrence in R' lies outside a copied piece. The touched
set is computed from the certificate's seams and the symbols around them alone (O(change)).

Soundness (THEORY Theorem 18, 19): a reused result equals full recomputation, provided C verifies
and the old result was f_v(R, a, θ). Reuse transfers validity; it never creates it. A refused
result may still be unchanged (a synonymous change, a count that moves from 3 to 4): refusal sends
it to recomputation, so reuse is exact and conservative, never wrong.

Kernels (each a pure function of the footprint's symbols, the structure and θ):

    cds/1        the spliced CDS, read in transcript orientation
    protein/1    its translation from `phase` under genetic code `code` (1 or 11), with the
                 record's exceptions (a stop codon at an exception offset reads as its letter);
                 the trailing stop is dropped
    promoter/1   base composition of [tss - up, tss + down) in transcript orientation (θ: up, down)
    uniq/1       how many CDS positions start a canonical k-mer (k <= 32, no N) that occurs once
                 in the whole sequence, both strands (θ: k); global
    conseq/1     the consequence of a variant for a transcript: synonymous, missense (with the
                 protein change), stop gained, stop lost, start lost, frameshift, inframe indel,
                 splice site (touching the 2 bases beyond an internal CDS boundary), CDS boundary
                 (an indel across the start or end of the CDS), intronic, outside

Every kernel reads the record only through its footprint and structure; tests/test_reuse.py
checks this by changing each record field in turn (a field that changes the output must change the
footprint or the structure).
"""
from __future__ import annotations

import bisect
import itertools
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import certify as CE
from . import derive as DV
from .alphabet import DNA, PROTEIN, render
from .annot import check_transcript

Interval = Tuple[int, int]
Reader = Callable[[int, int], bytes]          # (start, end) -> nucleotide codes of the reference


class ReuseError(ValueError):
    pass


# ----------------------------------------------------------------------------- kernels
def _spliced(read: Reader, cds: Sequence[Sequence[int]], strand: str) -> bytes:
    c = b"".join(read(s, e) for s, e in cds)
    return c if strand == "+" else DV.revcomp(c)


def _translate_raw(cds_codes: bytes, rec: dict) -> str:
    """Every complete codon from `phase`, stops as "*", exceptions applied."""
    if rec["code"] not in (1, 11):
        raise ReuseError("genetic code %d is not supported by protein/1" % rec["code"])
    p = list(render(DV.translate(cds_codes, rec["phase"], rec["code"], False), PROTEIN))
    for off, aa in rec.get("exceptions", []):
        i = (off - rec["phase"]) // 3
        if (off - rec["phase"]) % 3 == 0 and 0 <= i < len(p) and p[i] == "*":
            p[i] = aa
    return "".join(p)


def _translate(cds_codes: bytes, rec: dict) -> str:
    s = _translate_raw(cds_codes, rec)
    return s[:-1] if s.endswith("*") else s


class Semantics:
    name = ""
    kind = "local"

    def footprint(self, rec: dict, params: dict) -> List[Interval]:
        raise NotImplementedError

    def structure(self, rec: dict, params: dict) -> tuple:
        raise NotImplementedError

    def compute(self, read: Reader, rec: dict, params: dict, n: int):
        raise NotImplementedError


class CDS(Semantics):
    name = "cds/1"

    def footprint(self, rec, params):
        return [(s, e) for s, e in check_transcript(rec)["cds"]]

    def structure(self, rec, params):
        return (rec["strand"], tuple(e - s for s, e in rec["cds"]))

    def compute(self, read, rec, params, n):
        return render(_spliced(read, rec["cds"], rec["strand"]), DNA)


class Protein(CDS):
    name = "protein/1"

    def structure(self, rec, params):
        return (rec["strand"], tuple(e - s for s, e in rec["cds"]), rec["phase"], rec["code"],
                tuple(tuple(x) for x in rec.get("exceptions", [])))

    def compute(self, read, rec, params, n):
        return _translate(_spliced(read, rec["cds"], rec["strand"]), rec)


class Promoter(Semantics):
    name = "promoter/1"

    def _window(self, rec, params):
        up, down = int(params.get("up", 1000)), int(params.get("down", 200))
        t = rec.get("tss")
        if t is None:
            raise ReuseError("no transcript start in the record")
        return (t - up, t + down) if rec["strand"] == "+" else (t - down, t + up)

    def footprint(self, rec, params):
        a, b = self._window(rec, params)
        if a < 0:
            raise ReuseError("promoter window starts before the sequence")
        return [(a, b)]

    def structure(self, rec, params):
        return (rec["strand"], int(params.get("up", 1000)), int(params.get("down", 200)))

    def compute(self, read, rec, params, n):
        a, b = self.footprint(rec, params)[0]
        if b > n:
            raise ReuseError("promoter window ends after the sequence")
        c = read(a, b)
        if rec["strand"] == "-":
            c = DV.revcomp(c)
        cnt = {x: c.count(bytes([x])) for x in (1, 2, 4, 8)}
        cpg = c.count(b"\x02\x04")
        return {"A": cnt[1], "C": cnt[2], "G": cnt[4], "T": cnt[8], "CpG": cpg, "other": len(c) - sum(cnt.values())}


class Uniq(Semantics):
    name = "uniq/1"
    kind = "global"

    def k(self, params) -> int:
        k = int(params.get("k", 32))
        if not 1 <= k <= 32:
            raise ReuseError("uniq/1 takes 1 <= k <= 32")
        return k

    def starts(self, rec) -> List[Interval]:
        return [(s, e) for s, e in check_transcript(rec)["cds"]]

    def footprint(self, rec, params):
        k = self.k(params)
        return [(s, e + k - 1) for s, e in self.starts(rec)]

    def structure(self, rec, params):
        return (tuple(e - s for s, e in rec["cds"]), self.k(params))

    def compute_with_counts(self, codes_window_list: List[bytes], params, count_of) -> dict:
        """codes_window_list: the footprint's symbols, one bytes per interval; count_of(array of
        canonical k-mers) -> array of occurrence counts in the whole sequence."""
        k = self.k(params)
        ks, valid = [], 0
        for c in codes_window_list:
            v, ok = kmers(np.frombuffer(c, np.uint8), k)
            ks.append(v[ok])
            valid += int(ok.sum())
        allk = np.concatenate(ks) if ks else np.zeros(0, np.uint64)
        cnt = count_of(allk) if len(allk) else np.zeros(0, np.int64)
        return {"positions": int(sum(len(c) - k + 1 for c in codes_window_list)), "valid": valid,
                "unique": int((cnt == 1).sum())}


class Conseq(Semantics):
    """Variant consequence for one transcript. Record: {"transcript": <transcript record>,
    "variant": {"pos": int, "ref": str, "alt": str}} (pos 0-based on the reference, alleles in
    upper-case A/C/G/T on the forward strand, ref non-empty)."""
    name = "conseq/1"

    @staticmethod
    def _parts(rec):
        t = check_transcript(rec["transcript"])
        v = rec["variant"]
        pos, ref, alt = int(v["pos"]), v["ref"], v["alt"]
        if not ref or any(ch not in "ACGT" for ch in ref + alt):
            raise ReuseError("variant alleles are A/C/G/T and ref is not empty")
        return t, pos, ref, alt

    def footprint(self, rec, params):
        t, pos, ref, alt = self._parts(rec)
        cds = [(s, e) for s, e in t["cds"]]
        return cds + self._flanks(cds) + [(pos, pos + len(ref))]   # flanks: the dinucleotides beyond internal CDS boundaries

    def _place(self, t, pos, ref):
        """Where the variant sits relative to the transcript's footprint, without coordinates."""
        cds = t["cds"]
        end = pos + len(ref)
        for i, (s, e) in enumerate(cds):
            if s <= pos and end <= e:
                return ("cds", i, pos - s)
        for i, (s, e) in enumerate(cds):
            if i > 0 and s - 2 <= pos < s and end <= s:
                return ("acceptor", i, pos - (s - 2))
            if i < len(cds) - 1 and e <= pos and end <= e + 2:
                return ("donor", i, pos - e)
        if cds[0][0] <= pos and end <= cds[-1][1]:
            for i in range(len(cds) - 1):
                if cds[i][1] + 2 <= pos and end <= cds[i + 1][0] - 2:
                    return ("intron", i, None)
        # across a boundary (3.3): a variant that overlaps a splice-site dinucleotide, or a CDS
        # interval it does not lie inside (an indel across the start or end of the CDS)
        if any(a < end and pos < b for a, b in self._flanks(cds)):
            return ("boundary", "splice", None)
        if any(s < end and pos < e for s, e in cds):
            return ("boundary", "cds", None)
        return ("other", None, None)

    @staticmethod
    def _flanks(cds):
        fl = []
        for i, (s, e) in enumerate(cds):
            if i > 0:
                fl.append((s - 2, s))
            if i < len(cds) - 1:
                fl.append((e, e + 2))
        return fl

    def structure(self, rec, params):
        t, pos, ref, alt = self._parts(rec)
        # start_nf decides start_lost, so it belongs to the structure (3.3; 3.3's first build left
        # it out, and a record that differed only in it could be reused wrongly)
        return (Protein().structure(t, params), bool(t.get("start_nf")), self._place(t, pos, ref), ref, alt)

    def compute(self, read, rec, params, n):
        t, pos, ref, alt = self._parts(rec)
        where, i, off = self._place(t, pos, ref)
        if where in ("acceptor", "donor"):
            return "splice_site"
        if where == "boundary":
            return "splice_site" if i == "splice" else "cds_boundary"
        if where == "intron":
            return "intronic"
        if where == "other":
            return "outside"
        if len(ref) != len(alt):
            return "frameshift" if (len(alt) - len(ref)) % 3 else "inframe_indel"
        cds = t["cds"]
        g = b"".join(read(s, e) for s, e in cds)
        off_g = sum(e - s for s, e in cds[:i]) + off            # offset in the forward-strand spliced CDS
        mut = bytes(g[:off_g]) + bytes({"A": 1, "C": 2, "G": 4, "T": 8}[x] for x in alt) + bytes(g[off_g + len(ref):])
        if t["strand"] == "-":
            g, mut = DV.revcomp(g), DV.revcomp(mut)
        p0 = _translate_raw(g, t)
        p1 = _translate_raw(mut, t)         # same length: equal-length alleles keep the CDS length
        if p0 == p1:
            return "synonymous"
        j = next(x for x in range(len(p0)) if p0[x] != p1[x])     # the first changed residue
        if j == 0 and not t.get("start_nf") and t["phase"] == 0 and p0[0] == "M":
            return "start_lost"
        a0, a1 = p0[j], p1[j]
        if a1 == "*" and a0 != "*":
            return "stop_gained:p.%s%d*" % (a0, j + 1)
        if a0 == "*" and a1 != "*":
            return "stop_lost:p.*%d%s" % (j + 1, a1)
        return "missense:p.%s%d%s" % (a0, j + 1, a1)


SEMANTICS: Dict[str, Semantics] = {s.name: s for s in (CDS(), Protein(), Promoter(), Uniq(), Conseq())}


def semantics(name: str) -> Semantics:
    try:
        return SEMANTICS[name]
    except KeyError:
        raise ReuseError("unknown semantics %r" % name)


# ----------------------------------------------------------------------------- k-mers
_TWO = np.full(256, 255, np.uint8)
for _c, _v in ((1, 0), (2, 1), (4, 2), (8, 3)):
    _TWO[_c] = _v


def _window_values(v: np.ndarray, k: int, rev: bool) -> np.ndarray:
    """Values of the length-k windows along the last axis of `v` (2-bit codes, uint64): the first
    symbol most significant (forward), or the value of the window's reverse complement (rev).
    Windows of 1, 2, 4, ... symbols are built by doubling and k is assembled from its binary
    digits: O(log k) array operations per window instead of O(k)."""
    three = np.uint64(3)
    p = {1: (three - v) if rev else v}
    s = 1
    while 2 * s <= k:
        a = p[s]
        n = a.shape[-1] - s
        if rev:
            p[2 * s] = a[..., :n] | (a[..., s:s + n] << np.uint64(2 * s))
        else:
            p[2 * s] = (a[..., :n] << np.uint64(2 * s)) | a[..., s:s + n]
        s *= 2
    m = v.shape[-1] - k + 1
    out, off = None, 0
    while off < k:
        s = 1 << ((k - off).bit_length() - 1)       # the largest power of two that still fits
        part = p[s][..., off:off + m]
        if out is None:
            out = part
        elif rev:
            out = out | (part << np.uint64(2 * off))
        else:
            out = (out << np.uint64(2 * s)) | part
        off += s
    return out


_REV4 = np.array([((b & 3) << 6) | (((b >> 2) & 3) << 4) | (((b >> 4) & 3) << 2) | (b >> 6) for b in range(256)],
                 np.uint8)


def _revcomp_values(fw: np.ndarray, k: int) -> np.ndarray:
    """2-bit values of the reverse complements of k-mers given by their forward values: complement
    every symbol (xor 3), reverse the 2-bit groups of the 64-bit word (byte swap, then the four
    groups of each byte by table) and move the k symbols back down."""
    y = fw ^ np.uint64((1 << (2 * k)) - 1)
    z = y.byteswap()
    if not z.flags.c_contiguous:
        z = np.ascontiguousarray(z)
    z8 = z.view(np.uint8)
    z8[...] = _REV4[z8]
    return z >> np.uint64(64 - 2 * k)


def canonical_windows(codes: np.ndarray, k: int) -> Tuple[np.ndarray, np.ndarray]:
    """Canonical k-mers (min of the 2-bit forward and reverse-complement values, k <= 32) at every
    start along the last axis of `codes` (nucleotide codes; 1-D or one row per read), and a mask of
    the starts whose window has only A/C/G/T."""
    m = codes.shape[-1] - k + 1
    if m <= 0:
        shape = codes.shape[:-1] + (0,)
        return np.zeros(shape, np.uint64), np.zeros(shape, bool)
    v = _TWO[codes]
    bad = (v == 255)
    v = np.where(bad, 0, v).astype(np.uint64)
    fw = _window_values(v, k, False)
    can = np.minimum(fw, _revcomp_values(fw, k))
    zeros = np.zeros(codes.shape[:-1] + (1,), np.int64)
    cb = np.concatenate((zeros, np.cumsum(bad, axis=-1, dtype=np.int64)), axis=-1)
    ok = (cb[..., k:k + m] - cb[..., :m]) == 0
    return can, ok


def kmers(codes: np.ndarray, k: int) -> Tuple[np.ndarray, np.ndarray]:
    """Canonical k-mers (min of the 2-bit forward and reverse-complement values, k <= 32) at every
    start of `codes` (nucleotide codes), and a mask of the starts whose window has only A/C/G/T."""
    return canonical_windows(np.asarray(codes), k)


class _Bits:
    """A bitmap prefilter for membership in a sorted key set: a miss is certain, a hit is checked
    against the keys."""

    def __init__(self, keys: np.ndarray):
        bits = int(min(31, max(16, int(np.ceil(np.log2(max(1, len(keys)) * 1024))))))
        self.shift = np.uint64(64 - bits)
        self.map = np.zeros(1 << (bits - 3), np.uint8)
        if len(keys):
            h = self._h(keys)
            np.bitwise_or.at(self.map, (h >> np.uint64(3)).astype(np.int64),
                             np.left_shift(np.uint8(1), (h & np.uint64(7)).astype(np.uint8)))

    def _h(self, x: np.ndarray) -> np.ndarray:
        return (x * np.uint64(0x9E3779B97F4A7C15)) >> self.shift          # wraps mod 2^64

    def maybe(self, x: np.ndarray) -> np.ndarray:
        h = self._h(x)
        return ((self.map[(h >> np.uint64(3)).astype(np.int64)] >> (h & np.uint64(7)).astype(np.uint8)) & 1) \
            .astype(bool)


class KmerCounts:
    """Occurrence counts of canonical k-mers in a whole sequence (both strands), or summed over the
    sequences of an assembly (a list of sequences; no k-mer spans two of them), as sorted keys and
    counts; `delta` overlays the changes of a certified update without rebuilding."""

    def __init__(self, codes, k: int, chunk: int = 1 << 22):
        parts = []
        for seq in ([codes] if isinstance(codes, (bytes, bytearray, memoryview)) else list(codes)):
            a = np.frombuffer(seq, np.uint8)
            n = len(a)
            for i in range(0, max(1, n - k + 1), chunk):
                j = min(n, i + chunk + k - 1)
                v, ok = kmers(a[i:j], k)
                parts.append(v[ok])
        allk = np.concatenate(parts) if parts else np.zeros(0, np.uint64)
        del parts
        self.keys, counts = np.unique(allk, return_counts=True)
        self.counts = counts.astype(np.uint32)
        self.k = k
        self.delta: Dict[int, int] = {}

    # ---- a cache of the old reference's counts, kept with the original analysis (3.3)
    #
    # The cache is trusted local state. Its label (sequence id, k) keeps one reference's counts
    # from being used for another, and its digest detects a file corrupted, truncated or edited
    # by mistake; neither proves that the counts were computed from that sequence: whoever can
    # write the file can write a matching digest. A cache received from another party is to be
    # recomputed, or accepted only under a manifest the recipient trusts (gsq manifest).
    @staticmethod
    def _digest(seq_id: bytes, k: int, keys: np.ndarray, counts: np.ndarray) -> bytes:
        import hashlib
        h = hashlib.sha256(b"gl1seq/v3/kmer-counts\x00" + bytes(seq_id) + int(k).to_bytes(1, "big"))
        h.update(np.ascontiguousarray(keys, "<u8").tobytes())
        h.update(np.ascontiguousarray(counts, "<u4").tobytes())
        return h.digest()

    def save(self, path: str, seq_id: bytes) -> bytes:
        """Write the counts with the id of the sequence they count and a SHA-256 digest of label
        and counts (uncompressed .npz); returns the digest."""
        d = self._digest(seq_id, self.k, self.keys, self.counts)
        with open(path, "wb") as f:
            np.savez(f, keys=self.keys, counts=self.counts, k=np.array([self.k], np.int64),
                     seq_id=np.frombuffer(bytes(seq_id), np.uint8), digest=np.frombuffer(d, np.uint8))
        return d

    @classmethod
    def load(cls, path: str, seq_id: bytes, k: int) -> "KmerCounts":
        """Read counts saved by `save`; refused unless they count `seq_id` with this k and match
        their digest (a corrupted or edited file; see the note above on what this does not prove)."""
        with np.load(path, allow_pickle=False) as z:
            if int(z["k"][0]) != k or bytes(z["seq_id"].tobytes()) != bytes(seq_id):
                raise ReuseError("%s holds counts of another sequence or k" % path)
            if "digest" not in z.files:
                raise ReuseError("%s has no digest (written before 3.3a3): delete it to rebuild" % path)
            keys, counts = z["keys"], z["counts"]
            if bytes(z["digest"].tobytes()) != cls._digest(seq_id, k, keys, counts):
                raise ReuseError("%s does not match its digest: corrupted or edited; delete it to rebuild" % path)
            self = cls.__new__(cls)
            self.keys, self.counts, self.k, self.delta = keys, counts, k, {}
        return self

    def count(self, q: np.ndarray) -> np.ndarray:
        i = np.searchsorted(self.keys, q)
        i2 = np.minimum(i, len(self.keys) - 1)
        c = np.where((len(self.keys) > 0) & (self.keys[i2] == q), self.counts[i2], 0).astype(np.int64)
        if self.delta:
            c = c + np.array([self.delta.get(int(x), 0) for x in q], np.int64)
        return c

    def nbytes(self) -> int:
        return int(self.keys.nbytes + self.counts.nbytes)


# ----------------------------------------------------------------------------- the change
def _ranges_complement(ranges: List[Interval], lo: int, hi: int) -> List[Interval]:
    out, cur = [], lo
    for a, b in sorted(ranges):
        if b <= cur:
            continue
        if a > cur:
            out.append((cur, min(a, hi)))
        cur = max(cur, b)
        if cur >= hi:
            break
    if cur < hi:
        out.append((cur, hi))
    return [(a, b) for a, b in out if a < b]


class Change:
    """A verified splice certificate from input `input` (R, length n) to its output (R', length
    n2), with the lookups reuse needs. Build it from a certificate (`Change.of`) or from segments
    already obtained by `certify.coordinate_map`."""

    def __init__(self, segments, n: int, n2: int, input: int = 0, input_id: Optional[bytes] = None,
                 output_id: Optional[bytes] = None):
        self.segments = list(segments)
        self.input = input
        self.n, self.n2 = n, n2
        # the ids a verified certificate proves; readers of R and R' must read exactly these
        # sequences (Service.reuse and the command-line tools check it; library callers must)
        self.input_id, self.output_id = input_id, output_id
        own = sorted((s, s + (o1 - o0), o0) for o0, o1, k, s in self.segments if k == input)
        self._own = own
        self._starts = [x[0] for x in own]
        self._reach = list(itertools.accumulate((x[1] for x in own), max))

    @classmethod
    def of(cls, cert: dict, input: int = 0, max_symbols=None, max_steps=None) -> "Change":
        summary, segs = CE.coordinate_map(cert, max_symbols, max_steps)
        n_in = int(cert["inputs"][input]["n"]) if isinstance(cert.get("inputs"), list) else None
        return cls(segs, n_in, int(summary["n"]), input, bytes.fromhex(summary["inputs"][input][2:]),
                   bytes.fromhex(summary["output"][2:]))

    def images(self, a: int, b: int) -> List[Interval]:
        """Strict images of R[a, b) in R' (one per copy that contains it)."""
        out = []
        i = bisect.bisect_right(self._starts, a) - 1
        while i >= 0 and self._reach[i] > a:
            s, e, o0 = self._own[i]
            if s <= a and b <= e:
                out.append((o0 + a - s, o0 + b - s))
            i -= 1
        return sorted(out)

    def part_images(self, a: int, b: int) -> List[Interval]:
        """Images in R' of the parts of R[a, b) that copied pieces contain (one per copy), in O(log n)
        plus the pieces visited, not a scan of every piece."""
        out = []
        i = bisect.bisect_left(self._starts, b) - 1      # the pieces that start before b
        while i >= 0 and self._reach[i] > a:
            s, e, o0 = self._own[i]
            lo, hi = max(a, s), min(b, e)
            if lo < hi:
                out.append((o0 + lo - s, o0 + hi - s))
            i -= 1
        return sorted(out)

    def maps(self, a: int, b: int, a2: int, b2: int) -> bool:
        return b - a == b2 - a2 and (a2, b2) in self.images(a, b)

    def moved_ranges(self) -> List[Interval]:
        """Input ranges of the pieces copied to another position (offset o0 - s != 0), merged: the
        occurrences there change coordinates, so a read with a k-mer there can meet ties ordered
        by position differently (the stationary rule re-maps it)."""
        out: List[List[int]] = []
        for s, e, o0 in self._own:
            if o0 != s and e > s:
                if out and s <= out[-1][1]:
                    out[-1][1] = max(out[-1][1], e)
                else:
                    out.append([s, e])
        return [(a, b) for a, b in out]

    def moved_length(self) -> int:
        return sum(b - a for a, b in self.moved_ranges())

    # touched k-mer occurrences ---------------------------------------------------------
    def touched_ranges(self, k: int) -> Tuple[List[Tuple[int, int, int]], List[Interval]]:
        """(R ranges of k-mer starts i with coverage c(i) != 1, as (a, b, c)), (R' ranges of k-mer
        starts not inside one copied piece). c(i) is the number of copied pieces whose input range
        contains [i, i + k)."""
        n, n2 = self.n, self.n2
        last = n - k                                 # last k-mer start in R
        ev = []
        for s, e, _ in self._own:
            if e - s >= k:
                ev.append((s, 1))
                ev.append((e - k + 1, -1))
        ev.sort()
        r_ranges, cur, c, pos = [], 0, 0, 0
        for x, d in ev + [(last + 1, 0)]:
            x = min(max(x, 0), last + 1)
            if x > pos:
                if c != 1:
                    r_ranges.append((pos, x, c))
                pos = x
            c += d
        if last >= 0 and pos <= last and c != 1:
            r_ranges.append((pos, last + 1, c))
        inside = [(o0, o1 - k + 1) for o0, o1, kk, s in self.segments if kk == self.input and o1 - o0 >= k]
        r2 = _ranges_complement(inside, 0, max(0, n2 - k + 1))
        return [r for r in r_ranges if r[0] < r[1]], r2

    def touched(self, k: int, read_old: Reader, read_new: Reader) -> Tuple[np.ndarray, Dict[int, int], int]:
        """(sorted canonical k-mers with a touched occurrence, their count changes, symbols read).
        Count change of x: sum over touched R occurrences of (c(i) - 1) plus the R' occurrences
        outside copied pieces (Theorem 19)."""
        r_ranges, r2 = self.touched_ranges(k)
        keys, delta, nread = [], {}, 0
        for a, b, c in r_ranges:
            codes = read_old(a, b + k - 1)
            nread += len(codes)
            v, ok = kmers(np.frombuffer(codes, np.uint8), k)
            v = v[ok]
            keys.append(v)
            if c != 1:
                u, cnt = np.unique(v, return_counts=True)
                for x, m in zip(u.tolist(), cnt.tolist()):
                    delta[x] = delta.get(x, 0) + m * (c - 1)
        for a, b in r2:
            codes = read_new(a, b + k - 1)
            nread += len(codes)
            v, ok = kmers(np.frombuffer(codes, np.uint8), k)
            v = v[ok]
            keys.append(v)
            u, cnt = np.unique(v, return_counts=True)
            for x, m in zip(u.tolist(), cnt.tolist()):
                delta[x] = delta.get(x, 0) + m
        allk = np.unique(np.concatenate(keys)) if keys else np.zeros(0, np.uint64)
        return allk, {x: d for x, d in delta.items() if d}, nread


def change_boundaries(change: "Change") -> List[int]:
    """Positions of R where the change has a seam: input-range ends of copied pieces that are not
    the sequence's own ends mapped to the output's ends."""
    out = []
    for s, e, o0 in change._own:
        if s > 0 or o0 > 0:
            out.append(s)
        if e < change.n or o0 + (e - s) < change.n2:
            out.append(e)
    return sorted(set(out))


def seed_reuse_set(change: "Change", k: int, window: int, read_old: Reader, read_new: Reader,
                   counts_old: Optional["KmerCounts"], max_occ: Optional[int]) -> Tuple[np.ndarray, dict]:
    """The canonical k-mers that make a read's result non-reusable for a seed-and-extend aligner
    whose seeds are k-mers (or minimizers drawn from them) used only when they occur at most
    `max_occ` times, and whose output for a read depends on the reference within `window` of its
    seed hits (alignment band, pairing distance, minimizer windows): the touched k-mers (Theorem
    19) and the k-mers with an occurrence within `window` of a seam or of a changed range, minus
    those filtered as too frequent in both sequences. A read none of whose canonical k-mers is in
    the set has the same candidate loci, at translated positions, with the same reference symbols
    around them (THEORY §14, aligner reuse). Returns (sorted set, stats)."""
    return seed_reuse_set_many([(change, read_old, read_new)], k, window, counts_old, max_occ)


def seed_reuse_set_many(changes: Sequence[Tuple["Change", Reader, Reader]], k: int, window: int,
                        counts_old: Optional["KmerCounts"], max_occ: Optional[int],
                        exact_max: Optional[int] = None) -> Tuple[np.ndarray, dict]:
    """`seed_reuse_set` for an assembly: one certified change per changed sequence (each sequence
    the input of at most one single-input certificate, so no symbol is copied across sequences),
    `counts_old` summed over all the old assembly's sequences. A k-mer's count change is the sum of
    its changes in every sequence, and its zones are taken in its own sequence; unchanged sequences
    contribute their occurrences to the counts only. `max_occ` None: no k-mer is exempt, however
    often it occurs, and the counts are not needed (align/minimap2-sr/2). `exact_max`: with no
    exemption, when the zones hold more k-mer starts than this, the set is a `KmerBloom` (a
    superset, 3 bytes per k-mer, no sort) instead of a sorted array (8 bytes per k-mer and a sort):
    a dense update of a whole genome stays within memory, at the price of re-mapping about 1% more
    of the pairs it would reuse."""
    if max_occ is None and exact_max is not None:
        plan = []
        for change, read_old, read_new in changes:
            r_ranges, _ = change.touched_ranges(k)
            bounds = change_boundaries(change)
            zones = [(a - window, b + k - 1 + window) for a, b, c in r_ranges]
            zones += [(x - window - k, x + window) for x in bounds]
            zones = sorted((max(0, a), min(change.n, b)) for a, b in zones if min(change.n, b) > max(0, a))
            merged: List[List[int]] = []
            for a, b in zones:
                if merged and a <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], b)
                else:
                    merged.append([a, b])
            plan.append((change, read_old, read_new, merged, bounds))
        zone_syms = sum(b - a for *_, merged, _ in plan for a, b in merged)
        if zone_syms > exact_max:
            bloom = KmerBloom(zone_syms + 1)
            st = {"touched": 0, "zone_symbols": 0, "boundaries": 0, "kind": "bloom"}
            for change, read_old, read_new, merged, bounds in plan:
                touched, _, _ = change.touched(k, read_old, read_new)
                bloom.add(touched)
                st["touched"] += int(len(touched))
                st["boundaries"] += len(bounds)
                for a, b in merged:
                    for i in range(a, b, 1 << 22):
                        codes = read_old(i, min(b, i + (1 << 22) + k - 1))
                        st["zone_symbols"] += min(b, i + (1 << 22)) - i
                        v, ok = kmers(np.frombuffer(codes, np.uint8), k)
                        bloom.add(v[ok])
            st.update({"candidates": bloom.n, "set": bloom.n, "bytes": bloom.nbytes()})
            return bloom, st
    parts: List[np.ndarray] = []
    dkeys: List[np.ndarray] = []
    dvals: List[np.ndarray] = []
    st = {"touched": 0, "zone_symbols": 0, "boundaries": 0}
    for change, read_old, read_new in changes:
        touched, d, nread = change.touched(k, read_old, read_new)
        if d and max_occ is not None:
            dkeys.append(np.fromiter(d.keys(), np.uint64, len(d)))
            dvals.append(np.fromiter(d.values(), np.int64, len(d)))
        r_ranges, _ = change.touched_ranges(k)
        bounds = change_boundaries(change)
        zones = [(a - window, b + k - 1 + window) for a, b, c in r_ranges]
        zones += [(x - window - k, x + window) for x in bounds]
        zones = sorted((max(0, a), min(change.n, b)) for a, b in zones if min(change.n, b) > max(0, a))
        merged: List[List[int]] = []
        for a, b in zones:
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        parts.append(touched)
        for a, b in merged:
            codes = read_old(a, b)
            st["zone_symbols"] += len(codes)
            v, ok = kmers(np.frombuffer(codes, np.uint8), k)
            parts.append(v[ok])
        st["touched"] += int(len(touched))
        st["boundaries"] += len(bounds)
    cand = unique_inplace(parts)
    if max_occ is None:                    # no exemption (align/minimap2-sr/2)
        st.update({"candidates": int(len(cand)), "set": int(len(cand))})
        return cand, st
    c_old = counts_old.count(cand)
    c_new = c_old.copy()
    if dkeys:
        # count changes summed over the certificates, looked up without a Python loop over the
        # candidates (a dense update has tens of millions of them)
        dk = np.concatenate(dkeys)
        dv = np.concatenate(dvals)
        order = np.argsort(dk, kind="stable")
        dk, dv = dk[order], dv[order]
        uk, start = np.unique(dk, return_index=True)
        uv = np.add.reduceat(dv, start) if len(dv) else dv
        i = np.minimum(np.searchsorted(uk, cand), max(0, len(uk) - 1))
        hit = (uk[i] == cand) if len(uk) else np.zeros(len(cand), bool)
        c_new += np.where(hit, uv[i] if len(uk) else 0, 0)
    keep = ~((c_old > max_occ) & (c_new > max_occ))
    st.update({"candidates": int(len(cand)), "set": int(keep.sum())})
    return cand[keep], st


class KmerBloom:
    """A Bloom filter of canonical k-mers: `n_hash` positions per k-mer by double hashing into 2^m
    bits. Membership is never missed, and a false hit only sends a read to re-mapping; since a read
    pair has about 160 k-mers, the rate per k-mer must be near 4e-5 for about 1% of reusable pairs
    to be re-mapped needlessly (24 bits and 8 positions per k-mer: 3 bytes instead of the sorted
    array's 8, and no sort). For block sets too large to sort in memory (zones of a dense update, the
    k-mers of a moved half genome)."""

    M1, M2 = np.uint64(0x9E3779B97F4A7C15), np.uint64(0xC2B2AE3D27D4EB4F)

    def __init__(self, n_estimate: int, bits_per_key: int = 24, n_hash: int = 8):
        m = int(np.ceil(np.log2(max(64, n_estimate * bits_per_key))))
        self.m = min(m, 36)               # at most 8 GiB: two such filters (zones, moved pieces) and the two
        #                                   references stay within a 32-GB machine; a fuller filter only
        #                                   sends more pairs to re-mapping (about 1% more at 3e9 k-mers)
        self.k = n_hash
        self.shift = np.uint64(64 - self.m)
        self.words = np.zeros(1 << max(0, self.m - 6), np.uint64)
        self.n = 0

    def _positions(self, x: np.ndarray):
        mask = np.uint64((1 << self.m) - 1)
        h1 = ((x ^ (x >> np.uint64(31))) * self.M1) >> self.shift          # wraps mod 2^64
        h2 = ((((x ^ (x >> np.uint64(29))) * self.M2) >> self.shift) | np.uint64(1))
        for i in range(self.k):
            h = (h1 + np.uint64(i) * h2) & mask
            yield (h >> np.uint64(6)).astype(np.int64), np.left_shift(np.uint64(1), h & np.uint64(63))

    def add(self, x: np.ndarray) -> None:
        x = np.unique(np.asarray(x, np.uint64))
        for w, b in self._positions(x):
            np.bitwise_or.at(self.words, w, b)
        self.n += int(x.size)

    def maybe(self, x: np.ndarray) -> np.ndarray:
        out = np.ones(x.shape, bool)
        for w, b in self._positions(x):
            out &= (self.words[w] & b) != 0
        return out

    def nbytes(self) -> int:
        return int(self.words.nbytes)


def unique_inplace(parts: List[np.ndarray]) -> np.ndarray:
    """np.unique of the concatenated parts with one copy fewer: sorted in place, then compacted."""
    a = np.concatenate(parts) if parts else np.zeros(0, np.uint64)
    parts.clear()
    if a.size < 2:
        return a
    a.sort()
    keep = np.empty(a.size, bool)
    keep[0] = True
    np.not_equal(a[1:], a[:-1], out=keep[1:])
    return a[keep]


def moved_block(changes: Sequence[Tuple["Change", Reader]], k: int, exact_max: int = 1_000_000_000):
    """The canonical k-mers with an occurrence in a piece copied to another position, over the
    changed sequences ((Change, reader of its old sequence) each): a sorted array when there are at
    most `exact_max` k-mer starts, else a `KmerBloom` (a superset, so never unsafe). Returns
    (keys or bloom, stats)."""
    ranges = [(ch, read, ch.moved_ranges()) for ch, read in changes]
    starts = sum(max(0, b - a - k + 1) for _, _, rr in ranges for a, b in rr)
    st = {"moved_bases": sum(b - a for _, _, rr in ranges for a, b in rr), "moved_kmer_starts": starts}
    if starts == 0:
        st["kind"] = "empty"
        return np.zeros(0, np.uint64), st
    bloom = KmerBloom(starts) if starts > exact_max else None
    parts: List[np.ndarray] = []
    chunk = 1 << 22
    for ch, read, rr in ranges:
        for a, b in rr:
            for i in range(a, max(a + 1, b - k + 1), chunk):
                j = min(b, i + chunk + k - 1)
                v, ok = kmers(np.frombuffer(read(i, j), np.uint8), k)
                v = v[ok]
                if bloom is not None:
                    bloom.add(v)
                else:
                    parts.append(v)
    if bloom is not None:
        st.update({"kind": "bloom", "bytes": bloom.nbytes()})
        return bloom, st
    keys = unique_inplace(parts)
    st.update({"kind": "exact", "set": int(keys.size), "bytes": int(keys.nbytes)})
    return keys, st


def as_block_set(x) -> "BlockSet":
    """A BlockSet from a sorted key array, a KmerBloom, a (keys or bloom, stats) pair, or a BlockSet."""
    if isinstance(x, tuple):
        x = x[0]
    if isinstance(x, BlockSet):
        return x
    if isinstance(x, KmerBloom):
        return BlockSet(np.zeros(0, np.uint64), x)
    return BlockSet(x)


def block_to_arrays(x) -> dict:
    """A block (sorted keys or a KmerBloom) as arrays for np.savez."""
    if isinstance(x, KmerBloom):
        return {"kind": np.array([1], np.int64), "words": x.words, "m": np.array([x.m, x.n, x.k], np.int64)}
    return {"kind": np.array([0], np.int64), "keys": np.asarray(x, np.uint64)}


def block_from_arrays(z, prefix: str = ""):
    if int(z[prefix + "kind"][0]) == 1:
        b = KmerBloom.__new__(KmerBloom)
        mm = z[prefix + "m"]
        b.m, b.n = int(mm[0]), int(mm[1])
        b.k = int(mm[2]) if mm.size > 2 else 8   # 3.3a5's caches did not record it: 8, KmerBloom's default
        b.shift = np.uint64(64 - b.m)
        b.words = np.asarray(z[prefix + "words"], np.uint64)   # no second copy of up to 8 GiB
        if b.words.size != 1 << max(0, b.m - 6):
            raise ReuseError("a cached Bloom filter of the wrong size")
        return b
    keys = np.asarray(z[prefix + "keys"], np.uint64)
    if keys.size > 1 and not bool((keys[1:] > keys[:-1]).all()):
        raise ReuseError("a cached block set that is not sorted")
    return keys


class BlockSet:
    """A sorted set of canonical k-mers with a bitmap prefilter, built once and queried with
    many batches of reads; optionally also a `KmerBloom` whose hits block too."""

    def __init__(self, keys: np.ndarray, bloom: Optional[KmerBloom] = None):
        self.keys = keys
        self.bits = _Bits(keys)
        self.bloom = bloom


def reads_reusable(seqs: Sequence[bytes], k: int, block, batch: int = 20000,
                   threads: Optional[int] = None) -> np.ndarray:
    """For reads (ASCII bases), True where none of the read's canonical k-mers is in `block` (a
    sorted array, or a BlockSet to reuse its prefilter). Reads of one pair are judged together by
    the caller. Batches run on `threads` threads (default: the processor count, at most 8); the
    array work releases the interpreter lock."""
    import os
    tr = np.full(256, 15, np.uint8)
    for ch, c in ((65, 1), (67, 2), (71, 4), (84, 8), (97, 1), (99, 2), (103, 4), (116, 8)):
        tr[ch] = c
    out = np.ones(len(seqs), bool)
    if isinstance(block, KmerBloom):
        block = BlockSet(np.zeros(0, np.uint64), block)
    elif not isinstance(block, BlockSet):
        block = BlockSet(block)
    bits, keys, bloom = block.bits, block.keys, block.bloom
    if not len(keys) and bloom is None:
        return out
    by_len: Dict[int, List[int]] = {}
    for i, s in enumerate(seqs):
        by_len.setdefault(len(s), []).append(i)
    jobs = [(L, idx[j:j + batch]) for L, idx in by_len.items() if L >= k for j in range(0, len(idx), batch)]

    def work(job):
        L, sub_idx = job
        sub = np.array(sub_idx)
        arr = tr[np.frombuffer(b"".join(seqs[i] for i in sub_idx), np.uint8).reshape(len(sub), L)]
        can, ok = canonical_windows(arr, k)
        bad = np.zeros(len(sub), bool)
        if bloom is not None:
            bad |= (bloom.maybe(can) & ok).any(axis=1)
        if len(keys):
            maybe = bits.maybe(can) & ok
            rows = np.nonzero(maybe.any(axis=1) & ~bad)[0]
            if len(rows):
                c2, m2 = can[rows], maybe[rows]
                pos = np.minimum(np.searchsorted(keys, c2), len(keys) - 1)
                hit = (keys[pos] == c2) & m2
                bad[rows[hit.any(axis=1)]] = True
        return sub[bad]
    n = threads if threads is not None else min(8, os.cpu_count() or 1)
    if n > 1 and len(jobs) > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(n) as ex:
            for bad in ex.map(work, jobs):
                out[bad] = False
    else:
        for job in jobs:
            out[work(job)] = False
    return out


# ----------------------------------------------------------------------------- reuse checks
def check(change: Change, sem: Semantics, old: dict, new: dict, params: dict,
          touched: Optional[np.ndarray] = None, read_old: Optional[Reader] = None,
          memo: Optional[dict] = None) -> Tuple[bool, str]:
    """Decide reuse of f_v(R, old) for f_v(R', new). Returns (reused, reason). `memo` caches
    interval mappings across calls (variants on one transcript share its intervals)."""
    try:
        if sem.structure(old, params) != sem.structure(new, params):
            return False, "structure differs"
        f0, f1 = sem.footprint(old, params), sem.footprint(new, params)
    except (ReuseError, ValueError, KeyError, TypeError) as e:
        return False, "record refused: %s" % e
    if len(f0) != len(f1):
        return False, "footprint shape differs"
    for (a, b), (a2, b2) in zip(f0, f1):
        if b > change.n or b2 > change.n2:
            return False, "footprint outside the sequence"
        if memo is not None:
            key = (a, b, a2, b2)
            m = memo.get(key)
            if m is None:
                m = memo[key] = change.maps(a, b, a2, b2)
        else:
            m = change.maps(a, b, a2, b2)
        if not m:
            return False, "footprint not a proven copy"
    if sem.kind == "global":
        if touched is None or read_old is None:
            raise ReuseError("global semantics need the touched k-mers and the old sequence")
        k = sem.k(params)
        for s, e in sem.starts(old):
            v, ok = kmers(np.frombuffer(read_old(s, e + k - 1), np.uint8), k)
            v = v[ok]
            if len(v) and len(touched):
                i = np.searchsorted(touched, v)
                i = np.minimum(i, len(touched) - 1)
                if bool((touched[i] == v).any()):
                    return False, "a k-mer of the footprint is touched"
    return True, "reused"


def reuse_all(change: Change, sem: Semantics, pairs: Sequence[Tuple[dict, dict]], params: dict,
              read_old: Optional[Reader] = None, read_new: Optional[Reader] = None) -> dict:
    """Run `check` over (old, new) record pairs. Returns decisions and, for global semantics, the
    touched set's size and the symbols read to compute it."""
    touched, delta, nread = None, {}, 0
    if sem.kind == "global":
        touched, delta, nread = change.touched(sem.k(params), read_old, read_new)
    memo: dict = {}
    dec = [check(change, sem, a, b, params, touched, read_old, memo) for a, b in pairs]
    return {"decisions": dec, "reused": sum(1 for d in dec if d[0]),
            "touched_kmers": None if touched is None else int(len(touched)), "delta": delta,
            "symbols_read_for_touched": nread}
