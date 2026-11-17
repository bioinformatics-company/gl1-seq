"""Certified reuse in read pipelines (THEORY §14, SPEC §15).

After a certified change of a reference, which read pairs must be re-mapped, and which regions must
be re-called? This module answers both from the certificate and plain text files, with Python and
numpy alone: FASTQ in, the pairs to re-map out; the old and the re-mapped SAM in, BED regions out;
and the merge of reused and re-mapped records.

The answers rest on declared semantics, not proofs (`align/minimap2-sr/2`, `call/bcftools-mpileup/3`):
a pair whose canonical k-mers are untouched and far from every seam keeps its alignment, and a call
far from every changed record and changed base keeps its record, provided the programs behave as
declared (deterministic, fixed parameters, reads independent, bounded windows). B20, B24 and B25
test both record for record against full reprocessing, and an audit (`audit_pick`,
`audit_alignments`) tests them on each run's own data. Under a certificate that moves coordinates,
reused records are moved by their piece's offset (`translate_sam_record`), and pairs whose
placement was not unique are re-mapped (`tied_pairs`), because minimap2 orders equal candidates by
reference position.
"""
from __future__ import annotations

import bisect
import hashlib
import os
import re
import struct
from array import array
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

import numpy as np

from . import reuse as RU

Interval = Tuple[int, int]
M64 = (1 << 64) - 1


def coordinate_preserving(change: RU.Change) -> bool:
    """True when the output has the input's length and every copied piece keeps its coordinates."""
    return change.n == change.n2 and all(k is None or o0 == s for o0, o1, k, s in change.segments)


def order_preserving(change: RU.Change) -> bool:
    """True when the copied pieces appear in the output in their input order, without overlap
    (insertions, deletions, substitutions; not moves or duplications): then positions of the input
    that are copied keep their relative order."""
    end = -1
    for o0, o1, k, s in change.segments:
        if k != change.input:
            continue
        if s < end:
            return False
        end = s + (o1 - o0)
    return True


def changed_reference_intervals(change: RU.Change) -> List[Interval]:
    """Output intervals that are not copies of the same input interval (letters, moved copies)."""
    same = sorted((o0, o1) for o0, o1, k, s in change.segments if k == change.input and o0 == s)
    out, cur = [], 0
    for a, b in same:
        if a > cur:
            out.append((cur, a))
        cur = max(cur, b)
    if cur < change.n2:
        out.append((cur, change.n2))
    return out


def merge_intervals(iv: Sequence[Interval], lo: int = 0, hi: Optional[int] = None) -> List[Interval]:
    out: List[List[int]] = []
    for a, b in sorted((max(lo, a), b if hi is None else min(hi, b)) for a, b in iv):
        if b <= a:
            continue
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


# ----------------------------------------------------------------------------- FASTQ
def open_reads(path: str):
    """A FASTQ file for reading bytes: gzip-compressed when its name ends in .gz (whole-genome read
    sets are kept compressed); the records read are the decompressed ones."""
    if path.endswith(".gz"):
        import gzip
        return gzip.open(path, "rb")
    return open(path, "rb")


def fastq_batches(path1: str, path2: Optional[str] = None, batch: int = 100000) -> Iterator[tuple]:
    """Batches of (raw records of file 1, raw records of file 2 or None, sequences 1, sequences 2):
    records are the four lines of each read, sequences ASCII bytes."""
    f1 = open_reads(path1)
    f2 = open_reads(path2) if path2 else None
    try:
        while True:
            raw1, raw2, s1, s2 = [], [], [], []
            for _ in range(batch):
                r = [f1.readline() for _ in range(4)]
                if not r[0]:
                    break
                if not r[0].startswith(b"@") or not r[2].startswith(b"+"):
                    raise ValueError("not a FASTQ record: %r" % r[0][:60])
                raw1.append(b"".join(r))
                s1.append(r[1].strip())
                if f2 is not None:
                    q = [f2.readline() for _ in range(4)]
                    if not q[0]:
                        raise ValueError("the second FASTQ file ends first")
                    raw2.append(b"".join(q))
                    s2.append(q[1].strip())
            if not raw1:
                return
            yield raw1, (raw2 if f2 is not None else None), s1, (s2 if f2 is not None else None)
    finally:
        f1.close()
        if f2 is not None:
            f2.close()


def block_set(change, old_codes: Optional[bytes] = None, new_codes: Optional[bytes] = None, k: int = 21,
              window: int = 2000, max_occ: Optional[int] = None, counts: Optional["RU.KmerCounts"] = None,
              exact_max: Optional[int] = 1_000_000_000):
    """The block set of a Change (with the old and new codes) or an AssemblyChange: (sorted
    canonical k-mers, or a KmerBloom past `exact_max` zone symbols, and stats), as `reads_to_remap`
    builds it; built once, it serves a sample (`sample_to_remap`) and the full classification."""
    if isinstance(change, AssemblyChange):
        changes = [(change.changes[nm], _reader(change.old[nm]), _reader(change.new[nm]))
                   for nm in change.names if nm in change.changes]
        seqs = [change.old[nm] for nm in change.names]
    else:
        changes = [(change, _reader(old_codes), _reader(new_codes))]
        seqs = old_codes
    if max_occ is not None and counts is None:
        counts = RU.KmerCounts(seqs, k)
    elif counts is not None and counts.k != k:
        raise ValueError("the k-mer counts are for k = %d" % counts.k)
    return RU.seed_reuse_set_many(changes, k, window, counts, max_occ, exact_max)


def moved_block(change, old_codes: Optional[bytes] = None, k: int = 21, exact_max: int = 1_000_000_000):
    """The k-mers with an occurrence in a piece copied to another position (RU.moved_block), for a
    Change (with its old codes) or an AssemblyChange: the stationary rule's extra block set.
    Returns (sorted keys or a KmerBloom, stats)."""
    if isinstance(change, AssemblyChange):
        parts = [(change.changes[nm], _reader(change.old[nm])) for nm in change.names if nm in change.changes]
    else:
        parts = [(change, _reader(old_codes))]
    return RU.moved_block(parts, k, exact_max)


def _hash_member(force, names: Sequence[bytes]) -> np.ndarray:
    """Which read names are in `force`: a set of names, or a sorted array of their `name_hash`."""
    if force is None or not len(names):
        return np.zeros(len(names), bool)
    if isinstance(force, np.ndarray):
        return _member(force, np.array([name_hash(x) for x in names], np.uint64))
    return np.array([x in force for x in names], bool)


def estimate_pairs(fq1: str, probe: int = 10000) -> Tuple[int, bool]:
    """The number of records of a FASTQ file: counted when it has at most `probe` records, else
    estimated from its size and the mean size of its first `probe` records. (n, exact)."""
    import os
    if fq1.endswith(".gz"):
        return _estimate_gz(fq1, probe)
    n = nbytes = 0
    with open(fq1, "rb") as f:
        for k, line in enumerate(f):
            nbytes += len(line)
            if k % 4 == 3:
                n += 1
                if n >= probe:
                    break
    if n < probe:
        return n, True
    return int(round(os.path.getsize(fq1) / (nbytes / n))), False


def _estimate_gz(path: str, probe: int, chunk: int = 1 << 24) -> Tuple[int, bool]:
    """Records of a gzip (or bgzip, many members) FASTQ file: counted when the first `chunk`
    compressed bytes hold the whole file, else from the records per compressed byte of that prefix."""
    import zlib
    size = os.path.getsize(path)
    with open(path, "rb") as f:
        data = f.read(chunk)
    lines, used, d = 0, 0, zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = data
    while buf:
        out = d.decompress(buf)
        lines += out.count(b"\n")
        if d.eof:
            used += len(buf) - len(d.unused_data)
            buf = d.unused_data
            d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        else:
            used += len(buf)
            buf = b""
    n = lines // 4
    if size <= chunk:
        return n, True
    return int(round(size * n / max(1, used))), False


def _decide(s1, s2, names, k, bs, bs_moved, force, threads, moving: Optional[str]):
    """Per pair: reusable (True) when no k-mer of either read is in the block set and, under a
    certificate that moves coordinates, either no k-mer is in the moved block (stationary) or the
    pair is not in `force` (the tie-free or unique rule's pairs to re-map, which are consulted only
    when the stationary test fails). Returns (reusable, re-mapped by the moving rule alone)."""
    ok = RU.reads_reusable(s1, k, bs, threads=threads)
    if s2 is not None:
        ok &= RU.reads_reusable(s2, k, bs, threads=threads)
    by_rule = np.zeros(len(ok), bool)
    if moving is None:
        return ok, by_rule
    cand = np.flatnonzero(ok)
    if bs_moved is None:                           # every k-mer counts as moved
        moved_bad = np.ones(len(cand), bool)
    else:
        st = RU.reads_reusable([s1[i] for i in cand], k, bs_moved, threads=threads)
        if s2 is not None:
            st &= RU.reads_reusable([s2[i] for i in cand], k, bs_moved, threads=threads)
        moved_bad = ~st
    sel = cand[moved_bad]
    if moving == "stationary":
        bad = sel
    else:
        bad = sel[_hash_member(force, [names[i] for i in sel])]
    ok[bad] = False
    by_rule[bad] = True
    return ok, by_rule


def sample_to_remap(fq1: str, fq2: Optional[str], k: int, block, key: bytes, fraction: float = 0.01,
                    force=None, threads: Optional[int] = None, moved=None, moving: Optional[str] = None) -> dict:
    """Classify a keyed random sample of the pairs (`audit_pick`) against a built block set, for
    deciding before classifying them all: the sampled pairs, those to re-map (blocked, or re-mapped
    by the moving rule; `_decide`), and the share with a 95% Wilson interval."""
    from .plan import sample_fraction
    bs = RU.as_block_set(block)
    bs_moved = _moved_set(moved)
    flags: List[bool] = []
    for raw1, raw2, s1, s2 in fastq_batches(fq1, fq2):
        idx = [i for i, r in enumerate(raw1) if audit_pick(key, fastq_name(r), fraction)]
        if not idx:
            continue
        ok, _ = _decide([s1[i] for i in idx], None if s2 is None else [s2[i] for i in idx],
                        [fastq_name(raw1[i]) for i in idx], k, bs, bs_moved, force, threads, moving)
        flags.extend((~ok).tolist())
    return {"sampled": len(flags), "to_remap": sum(flags), **sample_fraction(flags)}


def _moved_set(moved):
    return None if moved is None else RU.as_block_set(moved)


def copy_reads(fq1: str, fq2: Optional[str], out1: str, out2: Optional[str]) -> dict:
    """Write every pair to re-map (recomputation chosen before classifying), with the same counts,
    name digests and SHA-256 that `reads_to_remap` returns."""
    every = NameSet()
    every_h = array("Q")
    h = [hashlib.sha256(), hashlib.sha256()]
    n = 0
    with open(out1, "wb") as o1, (open(out2, "wb") if out2 and fq2 else open(os.devnull, "wb")) as o2:
        for raw1, raw2, _, _ in fastq_batches(fq1, fq2):
            b1 = b"".join(raw1)
            o1.write(b1)
            h[0].update(b1)
            if raw2 is not None:
                b2 = b"".join(raw2)
                o2.write(b2)
                h[1].update(b2)
            for r in raw1:
                x = name_hash(fastq_name(r))
                every.add_hash(x)
                every_h.append(x)
            n += len(raw1)
    k = 2 if fq2 else 1
    d = [x.hexdigest() for x in h[:k]]
    reads_d = [(_sha256_file(p) if p.endswith(".gz") else x) for p, x in zip([fq1, fq2][:k], d)]
    keys = _u64(every_h)
    keys.sort()
    return {"reads" if fq2 is None else "pairs": n, "reused": 0, "to_remap": n, "fraction_reused": 0.0,
            "sha256": {"reads": reads_d, "remap": list(d)}, "names": {"all": every.as_dict(), "remap": every.as_dict()},
            "remap_hashes": keys}


def reads_to_remap(change, old_codes: Optional[bytes], new_codes: Optional[bytes], fq1: str,
                   fq2: Optional[str] = None, out1: Optional[str] = None, out2: Optional[str] = None,
                   k: int = 21, window: int = 2000, max_occ: Optional[int] = None, threads: Optional[int] = None,
                   counts: Optional["RU.KmerCounts"] = None, names: bool = False,
                   force=None, digests: bool = False, audit: float = 0.0,
                   audit_key: bytes = b"", audit_n: int = 0, block=None, moved=None,
                   moving: Optional[str] = None) -> dict:
    """Write the read pairs (or reads) that must be re-mapped to `out1`/`out2`; the others keep
    their alignments. `change`: a verified Change of a one-sequence reference (with `old_codes` and
    `new_codes`), or an AssemblyChange (both None). Defaults are minimap2's short-read preset (k =
    21; 2-kb window around seams and changed ranges) with no exemption for frequent k-mers
    (align/minimap2-sr/2); `max_occ` = 5,000 exempts k-mers occurring more often in both sequences
    (align/minimap2-sr/1), which needs the old reference's k-mer counts (summed over its
    sequences): `counts`, kept from the original analysis (KmerCounts.load), else built here.
    `names`: also return order-free digests of the read names of all reads and of those to re-map
    (`NameSet`), which bind the SAM files of the later steps to these reads, and the sorted name
    hashes of the reads to re-map (`remap_hashes`, 8 bytes each). Under a certificate that moves
    coordinates (`moving`: "stationary", "tie-free" or "unique"; `_decide`), a pair whose k-mers
    are not blocked is still re-mapped when one of them is in `moved` (`moved_block`) and, under
    "tie-free" or "unique", the pair is in `force` (names, or their sorted hashes: the pairs whose old
    mapping met a tie, `tie_flagged_pairs`, or was not unique, `tied_pairs`). With `moving` None and
    `force` given (3.3a3 callers), forced pairs are re-mapped whatever their k-mers.
    `digests`: also the SHA-256 of the input and output FASTQ files, computed in
    the same pass (the files' exact bytes, record after record). `audit`: a fraction of the reusable
    pairs, chosen by a keyed hash of their names (`audit_pick`), is written out too, so that the
    merge step can compare their moved old records with re-mapping (`audit_alignments`); they still
    count as reused, and their names are returned (`audit_names`). `audit_n`: instead, exactly
    that many reusable pairs (all of them when there are fewer): those with the smallest keyed
    hashes (a bottom-k sample, uniform without replacement), written after the others."""
    if audit and audit_n:
        raise ValueError("an audit takes a fraction or a number of pairs, not both")
    if block is None:
        block = block_set(change, old_codes, new_codes, k, window, max_occ, counts)
    keys, st = block
    bs = RU.as_block_set(keys)
    bs_moved = _moved_set(moved)
    if moving is None and force is not None:
        moving, bs_moved = "forced", None          # every k-mer counts as moved: forced pairs re-mapped
    o1 = open(out1, "wb") if out1 else None
    o2 = open(out2, "wb") if out2 and fq2 else None
    n = kept = n_forced = 0
    forced_names: set = set()                # (names kept for small sets, as 3.3a3 returned them)
    audit_names: set = set()
    heap: list = []                      # bottom-k audit sample: (-hash, order, name, raw1, raw2)
    seen = 0
    every, redo = NameSet(), NameSet()
    redo_h = array("Q")                  # the re-mapped reads' name hashes (8 bytes each), for the later steps
    h_in = [hashlib.sha256(), hashlib.sha256()] if digests else None
    h_out = [hashlib.sha256(), hashlib.sha256()] if digests else None
    try:
        for raw1, raw2, s1, s2 in fastq_batches(fq1, fq2):
            if digests:
                h_in[0].update(b"".join(raw1))
                if raw2 is not None:
                    h_in[1].update(b"".join(raw2))
            if moving is None:
                ok, by_rule = _decide(s1, s2, None, k, bs, None, None, threads, None)
            else:
                ok, by_rule = _decide(s1, s2, [fastq_name(r) for r in raw1], k, bs, bs_moved, force, threads,
                                      "tie-free" if moving == "forced" else moving)
            if by_rule.any():
                n_forced += int(by_rule.sum())
                if force is not None and not isinstance(force, np.ndarray) and len(forced_names) < 100000:
                    forced_names.update(fastq_name(raw1[i]) for i in np.flatnonzero(by_rule))
            n += len(raw1)
            kept += int(ok.sum())
            write = ~ok
            if audit > 0:
                for i in np.nonzero(ok)[0]:
                    nm = fastq_name(raw1[i])
                    if audit_pick(audit_key, nm, audit):
                        write[i] = True
                        audit_names.add(nm)
            elif audit_n > 0:
                import heapq
                for i in np.nonzero(ok)[0]:
                    nm = fastq_name(raw1[i])
                    h = audit_hash(audit_key, nm)
                    seen += 1
                    item = (-h, seen, nm, raw1[i], raw2[i] if raw2 is not None else None)
                    if len(heap) < audit_n:
                        heapq.heappush(heap, item)
                    elif h < -heap[0][0]:
                        heapq.heapreplace(heap, item)
            if names:
                for i, r in enumerate(raw1):
                    x = name_hash(fastq_name(r))
                    every.add_hash(x)
                    if write[i]:
                        redo.add_hash(x)
                        redo_h.append(x)
            for i in np.nonzero(write)[0]:
                if o1:
                    o1.write(raw1[i])
                    if digests:
                        h_out[0].update(raw1[i])
                if o2:
                    o2.write(raw2[i])
                    if digests:
                        h_out[1].update(raw2[i])
        for _, _, nm, r1, r2 in sorted(heap, key=lambda x: x[1]):     # the bottom-k sample, in input order
            audit_names.add(nm)
            if names:
                x = name_hash(nm)
                redo.add_hash(x)
                redo_h.append(x)
            if o1:
                o1.write(r1)
                if digests:
                    h_out[0].update(r1)
            if o2 and r2 is not None:
                o2.write(r2)
                if digests:
                    h_out[1].update(r2)
    finally:
        if o1:
            o1.close()
        if o2:
            o2.close()
    out = {"reads" if fq2 is None else "pairs": n, "reused": kept, "to_remap": n - kept,
           "fraction_reused": kept / max(1, n), "k": k, "window": window, "max_occ": max_occ,
           "semantics": "align/minimap2-sr/2" if max_occ is None else "align/minimap2-sr/1", **st}
    if force is not None or moving is not None:
        out["forced"] = n_forced
        if force is not None and not isinstance(force, np.ndarray):
            out["forced_names"] = forced_names
    if moving is not None and moving != "forced":
        out["moving_rule"] = moving
    if audit > 0 or audit_n > 0:
        out["audited"], out["audit_names"] = len(audit_names), audit_names
    if digests:
        k = 2 if fq2 is not None else 1
        reads_d = [h.hexdigest() for h in h_in[:k]]
        for i, path in enumerate([fq1, fq2][:k]):     # a compressed file is bound by its own bytes
            if path.endswith(".gz"):
                reads_d[i] = _sha256_file(path)
        out["sha256"] = {"reads": reads_d, "remap": [h.hexdigest() for h in h_out[:k]] if out1 else []}
    if names:
        out["names"] = {"all": every.as_dict(), "remap": redo.as_dict()}
        keys = _u64(redo_h)
        keys.sort()
        out["remap_hashes"] = keys
    return out


def _reader(codes):
    return lambda a, b: codes[a:b]


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------- audits
def audit_hash(key: bytes, name: bytes) -> int:
    """The keyed 64-bit BLAKE2b hash of a read name, as a little-endian integer."""
    import hashlib
    return int.from_bytes(hashlib.blake2b(name, key=key, digest_size=8).digest(), "little")


def audit_size(bound: float, confidence: float = 0.95) -> int:
    """The smallest number of audited pairs that, with none differing, bounds the rate of wrong
    reuse below `bound` with this confidence: (1 - bound)^n <= 1 - confidence."""
    import math
    if not 0 < bound < 1 or not 0 < confidence < 1:
        raise ValueError("the bound and the confidence must lie strictly between 0 and 1")
    return math.ceil(math.log(1 - confidence) / math.log(1 - bound))


def audit_pick(key: bytes, name: bytes, fraction: float) -> bool:
    """Whether a read (pair) belongs to an audit sample: its keyed 64-bit BLAKE2b hash, read as a
    little-endian integer, is below `fraction` * 2^64. With a key chosen at random for the run,
    whether a pair is sampled is independent of whether its reuse is right."""
    import hashlib
    h = int.from_bytes(hashlib.blake2b(name, key=key, digest_size=8).digest(), "little")
    return h < int(fraction * 18446744073709551616)


def binomial_upper(d: int, n: int, conf: float = 0.95) -> float:
    """Clopper-Pearson upper confidence bound on a rate after `d` events in `n` independent trials
    (for d = 0, 1 - (1 - conf)^(1/n), about 3/n at 95%)."""
    import math
    if n <= 0 or d >= n:
        return 1.0
    alpha = 1.0 - conf
    if d == 0:
        return 1.0 - alpha ** (1.0 / n)

    def cdf(p):
        lp, lq = math.log(p), math.log1p(-p)
        t = [math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * lp + (n - k) * lq
             for k in range(d + 1)]
        m = max(t)
        return math.exp(m) * sum(math.exp(x - m) for x in t)
    lo, hi = d / n, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if cdf(mid) > alpha:
            lo = mid
        else:
            hi = mid
    return hi


def _moved_key(line: bytes, tr: Optional["Translator"]) -> bytes:
    """An old record moved into the new coordinates, as `canonical_record` (marked when it has no image)."""
    if tr is None:
        return canonical_record(line)
    try:
        return canonical_record(translate_sam_record(line, tr))
    except RU.ReuseError:
        return b"(no image) " + line.rstrip(b"\r\n")


def _audit_result(old: Dict[bytes, list], new: Dict[bytes, list], names, examples: int = 3,
                  confidence: float = 0.95) -> dict:
    """A read differs when the multisets of its records differ: the order of a read's records is not
    output (a coordinate-sorted old file holds a pair's records in another order than the aligner
    wrote them; the 3.3a3 comparison, in file order, reported every such pair as differing)."""
    differ, ex = 0, []
    for nm in sorted(names):
        a, b = old.get(nm, []), new.get(nm, [])
        if sorted(a) != sorted(b):
            differ += 1
            if len(ex) < examples:
                ex.append({"name": nm.decode(errors="replace"), "moved": [x.decode(errors="replace") for x in a],
                           "remapped": [x.decode(errors="replace") for x in b]})
    n = len(names)
    return {"sampled": n, "differing": differ, "confidence": confidence,
            "rate_upper": binomial_upper(differ, n, confidence), "rate_upper_95": binomial_upper(differ, n),
            "examples": ex}


def audit_alignments(asm: "AssemblyChange", old_sam: str, new_sam: str, names: set, examples: int = 3,
                     confidence: float = 0.95) -> dict:
    """Compare, for every read (pair) of an audit sample, its old records moved into the new
    coordinates with its re-mapped records, as multisets of text records (`_audit_result`). Returns
    the number sampled and differing and a 95% upper bound on the rate at which reused pairs
    differ from re-mapping (`binomial_upper`); a nonzero count means the declaration failed on
    these data. Records are compared as `canonical_record`. (reuse-merge does this in its own
    passes over the files: `merge_alignments_assembly` with `audit_names`.)"""
    tr = Translator(asm)
    old: Dict[bytes, list] = {}
    for line in _records(old_sam):
        nm = _sam_name(line)
        if nm in names:
            old.setdefault(nm, []).append(_moved_key(line, tr))
    new: Dict[bytes, list] = {}
    for line in _records(new_sam):
        nm = _sam_name(line)
        if nm in names:
            new.setdefault(nm, []).append(canonical_record(line))
    return _audit_result(old, new, names, examples, confidence)


AMBIGUITY = ("mapq0", "chain_tie", "part_tie", "alt_chain", "split", "below60", "untagged")
# Rules for the pairs re-mapped rather than moved under a certificate that moves coordinates, weakest
# first; B25 measures each. "unique" (every reason) is the rule used.
TIE_RULES = {"none": (), "chain-tie": ("chain_tie",), "ties": ("mapq0", "chain_tie", "part_tie"),
             "other-chain": ("mapq0", "chain_tie", "part_tie", "alt_chain"), "unique": AMBIGUITY}


def ambiguity(old_sam: str) -> Dict[bytes, frozenset]:
    """For each read (pair) whose old placement was not unique, the reasons: a primary or
    supplementary record with MAPQ 0 (`mapq0`) or below 60 (`below60`), a chain tie (tag s2, the
    best overlapping other chain's score, at least s1: `chain_tie`), any overlapping other chain
    (s2 > 0: `alt_chain`), a supplementary record (`split`), two records of one read with equal s1
    (`part_tie`), or a primary record without the s1 and s2 tags minimap2 writes (`untagged`), which
    leaves the rest unknown. Unmapped and secondary records are ignored."""
    out: Dict[bytes, set] = {}
    s1_of: Dict[bytes, list] = {}
    for line in _records(old_sam):
        c = line.rstrip(b"\r\n").split(b"\t")
        f = int(c[1])
        if f & (4 | 256):
            continue
        nm = _sam_name(line)
        s1 = s2 = None
        for t in c[11:]:
            if t.startswith(b"s1:i:"):
                s1 = int(t[5:])
            elif t.startswith(b"s2:i:"):
                s2 = int(t[5:])
        why = []
        q = int(c[4])
        if q == 0:
            why.append("mapq0")
        if q < 60:
            why.append("below60")
        if f & 2048:
            why.append("split")
        if s1 is not None and s2 is not None:
            if s2 >= s1:
                why.append("chain_tie")
            if s2 > 0:
                why.append("alt_chain")
        elif not f & 2048:
            why.append("untagged")
        if why:
            out.setdefault(nm, set()).update(why)
        if s1 is not None:
            s1_of.setdefault(nm + (b"/2" if f & 128 else b"/1"), []).append(s1)
    for key, v in s1_of.items():
        if len(v) > 1 and len(set(v)) < len(v):
            out.setdefault(key[:-2], set()).add("part_tie")
    return {k: frozenset(v) for k, v in out.items()}


def _names_out(names, as_hashes: bool):
    if not as_hashes:
        return names
    keys = np.array(sorted({name_hash(x) for x in names}), np.uint64)
    return keys


def tied_pairs(old_sam: str, detail: bool = False, reasons=AMBIGUITY, as_hashes: bool = False):
    """Names of the reads (pairs) whose old placement was not unique (`ambiguity`; rule "unique",
    which B25 found not to be exact: an explicit choice since 3.3a4). minimap2 orders equally
    scoring chains, alignments and pairings by a hash of reference positions (hit.c mm_gen_regs,
    mm_hit_sort; pe.c mm_pair), so moving a locus can change which of two equal candidates is
    reported. A read has a single candidate when its primary record has no overlapping other chain
    (s2 = 0), no other part (no supplementary record) and was not lifted from a secondary by
    pairing, which leaves MAPQ at most 48 (pe.c); requiring MAPQ 60 covers that. B25 found reads in
    a tandem repeat, MAPQ 60 with a weaker second chain, whose reported chain changed when their
    locus moved. With `detail`, also the counts by reason; `as_hashes`: a sorted array of the
    names' `name_hash` (8 bytes each) instead of a set of names."""
    amb = ambiguity(old_sam)
    keep = set(reasons)
    out = {nm for nm, why in amb.items() if why & keep}
    if not detail:
        return _names_out(out, as_hashes)
    counts = {r: sum(1 for why in amb.values() if r in why) for r in AMBIGUITY}
    return _names_out(out, as_hashes), counts


# minimap2 2.28 with gsq's tie report (bench/minimap2_ht): the version its SAM header names. ht2
# (3.3a3) missed ties an independent source review found (bits 64-1024 of ht3); its files are read
# only by the benchmarks that reproduce 3.3a3's results, never by reuse-reads.
TIE_REPORT_VERSION = "2.28-r1209-gsq-ht3"
TIE_REPORT_VERSIONS = ("2.28-r1209-gsq-ht2", "2.28-r1209-gsq-ht3")
TIE_BITS = {1: "chains", 2: "alignments", 4: "pairing", 8: "rechaining", 16: "caps_and_order", 32: "anchor_order",
            64: "stale_parent", 128: "backtrack_order", 256: "pairing_keys", 512: "key_overflow",
            1024: "inversion_neighbours"}
# orders taken from a hash of positions, or from positions themselves (any certificate that moves coordinates)
TIE_MASK_HASH = 1 | 2 | 4 | 8 | 16 | 64 | 256 | 512
# and orders of anchors and candidates by their place in the reference (a certificate that reorders pieces)
TIE_MASK_ALL = TIE_MASK_HASH | 32 | 128 | 1024
# minimap2 packs a pairing key as rs << 1 in an int: from 2^30 the key loses its sequence (ht3 bit
# 512); a pair on a sequence that long in either assembly is never moved by the tie report
TIE_FREE_MAX_LEN = 1 << 30


def tie_mask(asm) -> int:
    """The tie-report bits that matter under an assembly change: hash and position ties always;
    orders of anchors and chain ends by their place in the reference too when a certificate
    reorders copied pieces, since only then can other loci of a read change sides (THEORY
    Proposition 21)."""
    return TIE_MASK_HASH if asm.order_preserving() else TIE_MASK_ALL


def tie_flagged_pairs(old_sam: str, detail: bool = False, mask: int = TIE_MASK_ALL,
                      versions: Sequence[str] = (TIE_REPORT_VERSION,), long_names: Sequence[str] = (),
                      as_hashes: bool = False):
    """Names of the reads (pairs) whose old mapping met a tie that decided something, from the tag
    ht:i:N that minimap2 with gsq's tie report (bench/minimap2_ht, version TIE_REPORT_VERSION)
    writes on every mapped record: N & `mask` != 0 when an order among candidates of equal score,
    which minimap2 takes from a hash of reference positions or from their place in the reference,
    decided a primary, a parent, a pair or a kept candidate (bits in TIE_BITS; THEORY Proposition
    21; `tie_mask` gives the bits that matter under a change). Also every pair with a record on a
    sequence in `long_names` (TIE_FREE_MAX_LEN). Moving such a pair's records into new coordinates
    may not give what re-mapping gives; moving the others does, when their k-mers are not blocked
    and the report is complete (THEORY 14.9: a reported condition). Refuses a file the patched
    aligner did not write: a mapped record without the tag, or a minimap2 @PG line of a version not
    in `versions`. With `detail`, also the pairs by bit (all bits); `as_hashes`: a sorted array of
    the names' `name_hash` instead of a set."""
    out: set = set()
    by_bit = {b: set() for b in TIE_BITS}
    longs = {x.encode() if isinstance(x, str) else x for x in long_names}
    with open(old_sam, "rb") as f:
        for line in f:
            if line.startswith(b"@"):
                if line.startswith(b"@PG"):
                    fields = dict(x.split(b":", 1) for x in line.rstrip(b"\r\n").split(b"\t")[1:] if b":" in x)
                    if fields.get(b"ID", b"").startswith(b"minimap2") and fields.get(b"VN", b"").decode() not in versions:
                        raise ValueError("%s was written by minimap2 %s, not by %s (bench/minimap2_ht): it reports no "
                                         "ties, or not all of them" % (old_sam, fields.get(b"VN", b"?").decode(),
                                                                     " or ".join(versions)))
                continue
            c = line.rstrip(b"\r\n").split(b"\t")
            if int(c[1]) & 4:
                continue
            ht = None
            for t in c[11:]:
                if t.startswith(b"ht:i:"):
                    ht = int(t[5:])
                    break
            if ht is None:
                raise ValueError("a mapped record of %s has no ht tag: map with minimap2 %s (bench/minimap2_ht), "
                                 "or use the stationary rule" % (c[0].decode(errors="replace"), TIE_REPORT_VERSION))
            nm = c[0][:-2] if c[0].endswith((b"/1", b"/2")) else c[0]
            if ht & mask or (longs and (c[2] in longs or c[6] in longs)):
                out.add(nm)
            if detail and ht:
                for b in TIE_BITS:
                    if ht & b:
                        by_bit[b].add(nm)
    if not detail:
        return _names_out(out, as_hashes)
    return _names_out(out, as_hashes), {TIE_BITS[b]: len(v) for b, v in by_bit.items()}


# ----------------------------------------------------------------------------- read names
def fastq_name(record: bytes) -> bytes:
    """The read name of a FASTQ record as aligners write it in SAM: the header's first word,
    without a trailing /1 or /2."""
    words = record[1:record.index(b"\n")].split(None, 1)
    nm = words[0] if words else b""
    return nm[:-2] if nm.endswith((b"/1", b"/2")) else nm


def name_hash(name: bytes) -> int:
    """The 64-bit BLAKE2b hash of a read name, as a little-endian integer: what `NameSet` sums and
    what the sorted name arrays of the later steps hold (8 bytes per read, not a Python set)."""
    return int.from_bytes(hashlib.blake2b(name, digest_size=8).digest(), "little")


class NameSet:
    """An order-free digest of a multiset of read names: their count and the sum, modulo 2^64, of
    `name_hash` of each. Two files hold the same read names (with overwhelming probability, against
    accidental differences; a deliberate forgery needs the SHA-256 bindings) when count and sum
    agree; it binds an alignment file to a read set without keeping the names."""

    def __init__(self):
        self.count, self.sum = 0, 0

    def add(self, name: bytes) -> None:
        self.add_hash(name_hash(name))

    def add_hash(self, h: int) -> None:
        self.count += 1
        self.sum = (self.sum + h) & M64

    def as_dict(self) -> dict:
        return {"count": self.count, "digest": "%016x" % self.sum}

    @classmethod
    def of_sam(cls, path: str) -> "NameSet":
        """The names of a SAM file's primary records of read 1 (or of unpaired reads). This digest
        alone does not show that every pair is complete; `SamCheck` does."""
        out = cls()
        for line in _records(path):
            c = line.split(b"\t", 2)
            f = int(c[1])
            if f & (256 | 2048) or (f & 1 and not f & 64):
                continue
            out.add(_sam_name(line))
        return out


class SamCheckError(ValueError):
    pass


def _member(keys: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Which of `x` occur in the sorted array `keys`."""
    if keys.size == 0 or x.size == 0:
        return np.zeros(x.shape, bool)
    i = np.searchsorted(keys, x)
    i[i == keys.size] = 0
    return keys[i] == x


def _u64(a) -> np.ndarray:
    return np.frombuffer(a, dtype=np.uint64).copy() if len(a) else np.zeros(0, np.uint64)


class SamCheck:
    """Checks a SAM file's records, in one pass, for what merging them with another file's records
    relies on: read pairs (FLAG 0x1, each record exactly one of 0x40 and 0x80) or single reads
    (neither), never a mixture; one primary record (FLAG without 0x100 and 0x800) per read, so for a
    pair one of each mate; the mate fields of each primary record (RNEXT, PNEXT, flags 0x20 and 0x8,
    TLEN) equal to its mate's own (RNAME, POS, 0x10, 0x4, -TLEN), compared as an order-free sum of
    keyed 64-bit hashes; and every secondary or supplementary record belonging to a read with a
    primary record. `finish` refuses the file otherwise and returns the order-free digest of the
    reads (`NameSet` of the primary records of read 1 or of the single reads), which must equal the
    one a reuse record names. Memory: 8 bytes per read when `expected` (the sorted name hashes the
    file must hold) is not given, plus 8 bytes per secondary or supplementary record."""

    def __init__(self, what: str, paired: Optional[bool] = None, expected: Optional[np.ndarray] = None,
                 members: bool = True):
        self.what, self.paired, self.expected, self.members = what, paired, expected, members
        self.records = self.secondary = self.supplementary = 0
        self.prim = [NameSet(), NameSet()]
        self.mates = 0                       # sum of claims minus sum of actuals, modulo 2^64
        self.bad: Optional[str] = None
        self.prim_h = array("Q") if members and expected is None else None
        self.other_h = array("Q") if members else None
        self.names: Optional[np.ndarray] = None

    def add(self, c: list, h: int) -> None:
        """One record: its fields split at the first nine tabs (c[0]..c[8], then the rest) and the
        `name_hash` of its read name."""
        self.records += 1
        if len(c) < 10:
            if self.bad is None:
                self.bad = "a record has fewer than 11 fields (%r)" % c[0][:60]
            return
        f = int(c[1])
        paired = bool(f & 1)
        if self.paired is None:
            self.paired = paired
        if paired != self.paired or (paired and (f & 0xC0) not in (0x40, 0x80)) or (not paired and f & 0xC0):
            if self.bad is None:
                self.bad = ("record %s has FLAG %d: %s" % (c[0].decode(errors="replace"), f,
                            "a pair's record must be read 1 or read 2 (one of 0x40, 0x80)" if paired == self.paired
                            else "the file mixes paired and single reads"))
            return
        if f & 0x900:
            if f & 0x100:
                self.secondary += 1
            else:
                self.supplementary += 1
            if self.other_h is not None:
                self.other_h.append(h)
            return
        s = 1 if f & 0x80 else 0
        self.prim[s].add_hash(h)
        if s == 0 and self.prim_h is not None:
            self.prim_h.append(h)
        if paired:
            rname, rnext, t = c[2], c[6], int(c[8])
            if rnext == b"=":
                rnext = rname
            nm = c[0][:-2] if c[0].endswith((b"/1", b"/2")) else c[0]
            claim = hash(b"%b\t%d\t%b\t%b\t%d\t%d\t%d" % (nm, 1 - s, rnext, c[7], f >> 5 & 1, f >> 3 & 1, -t))
            actual = hash(b"%b\t%d\t%b\t%b\t%d\t%d\t%d" % (nm, s, rname, c[3], f >> 4 & 1, f >> 2 & 1, t))
            self.mates = (self.mates + claim - actual) & M64

    def config(self) -> tuple:
        """What a check of part of the file needs (`partial`): the same mode and arrays."""
        return (self.what, self.paired, self.prim_h is not None, self.other_h is not None)

    @classmethod
    def partial(cls, cfg: tuple) -> "SamCheck":
        """A check of a part of a file, whose `state` the whole file's check `absorb`s."""
        what, paired, prim, other = cfg
        c = cls(what, paired, members=False)
        c.prim_h = array("Q") if prim else None
        c.other_h = array("Q") if other else None
        return c

    def state(self) -> tuple:
        return (self.records, self.secondary, self.supplementary, self.prim[0].count, self.prim[0].sum,
                self.prim[1].count, self.prim[1].sum, self.mates, self.bad,
                self.prim_h.tobytes() if self.prim_h is not None else b"",
                self.other_h.tobytes() if self.other_h is not None else b"")

    def absorb(self, st: tuple) -> None:
        """Add the `state` of a partial check of the next part of the file. Every quantity is a count
        or a sum modulo 2^64 and the first problem is kept, so absorbing the parts in file order gives
        the check of the whole file."""
        r, sec, sup, c0, s0, c1, s1, m, bad, ph, oh = st
        self.records += r
        self.secondary += sec
        self.supplementary += sup
        self.prim[0].count += c0
        self.prim[0].sum = (self.prim[0].sum + s0) & M64
        self.prim[1].count += c1
        self.prim[1].sum = (self.prim[1].sum + s1) & M64
        self.mates = (self.mates + m) & M64
        if self.bad is None:
            self.bad = bad
        if ph and self.prim_h is not None:
            self.prim_h.frombytes(ph)
        if oh and self.other_h is not None:
            self.other_h.frombytes(oh)

    def finish(self, want: Optional[dict] = None, label: str = "reads") -> dict:
        if self.bad:
            raise SamCheckError("%s: %s" % (self.what, self.bad))
        r1 = self.prim[0].as_dict()
        if self.paired:
            r2 = self.prim[1].as_dict()
            if r1 != r2:
                raise SamCheckError("%s: the primary records of first and second mates do not pair up (%d first, "
                                    "%d second mates): a mate is missing or repeated" % (self.what, r1["count"], r2["count"]))
            if self.mates:
                raise SamCheckError("%s: the mate fields of primary records (RNEXT, PNEXT, TLEN, flags 0x8 and 0x20) "
                                    "disagree with their mates' records" % self.what)
        if want is not None and r1 != want:
            raise SamCheckError("%s does not hold the %s the reuse record names (%d %s, digest %s; expected %d, %s)"
                                % (self.what, label, r1["count"], "pairs" if self.paired else "reads", r1["digest"],
                                   want["count"], want["digest"]))
        if self.members:
            if self.expected is not None:
                keys = self.expected
            else:
                keys = _u64(self.prim_h)
                keys.sort()
                if keys.size > 1 and bool((keys[1:] == keys[:-1]).any()):
                    raise SamCheckError("%s: a read has two primary records" % self.what)
                self.prim_h = None
            other = _u64(self.other_h)
            stray = int((~_member(keys, other)).sum()) if other.size else 0
            if stray:
                raise SamCheckError("%s: %d secondary or supplementary records belong to no read with a primary record"
                                    % (self.what, stray))
            self.names = keys
        return {"records": self.records, "paired": bool(self.paired), ("pairs" if self.paired else "reads"): r1["count"],
                "secondary": self.secondary, "supplementary": self.supplementary, "names": r1}


# ----------------------------------------------------------------------------- SAM
def _sam_name(line: bytes) -> bytes:
    name = line.split(b"\t", 1)[0]
    return name[:-2] if name.endswith((b"/1", b"/2")) else name


def _qname(field: bytes) -> bytes:
    return field[:-2] if field.endswith((b"/1", b"/2")) else field


def names_digest(keys: np.ndarray) -> dict:
    """The `NameSet` digest of a sorted array of name hashes."""
    return {"count": int(keys.size), "digest": "%016x" % (int(keys.sum(dtype=np.uint64)) if keys.size else 0)}


def sam_header_lines(path: str) -> List[bytes]:
    out = []
    with open(path, "rb") as f:
        for line in f:
            if not line.startswith(b"@"):
                break
            out.append(line)
    return out


def merged_header(new_header: Sequence[bytes], old_header: Sequence[bytes], command: Optional[str] = None,
                  version: str = "") -> List[bytes]:
    """The header of a merged SAM file: the new file's, with @HD saying SO:unsorted (records of
    two files follow each other) and GO:query only when both files were grouped by read, and a @PG
    line for gsq's merge, chained (PP) to the new file's last program."""
    def grouped(hdr):
        return any(line.startswith(b"@HD") and b"GO:query" in line.rstrip(b"\r\n").split(b"\t") for line in hdr)
    both = grouped(new_header) and grouped(old_header)
    out, ids, last = [], set(), None
    for line in new_header:
        if line.startswith(b"@HD"):
            f = [x for x in line.rstrip(b"\r\n").split(b"\t") if not x.startswith((b"SO:", b"GO:", b"SS:"))]
            line = b"\t".join(f + [b"SO:unsorted"] + ([b"GO:query"] if both else [])) + b"\n"
        elif line.startswith(b"@PG"):
            for x in line.rstrip(b"\r\n").split(b"\t"):
                if x.startswith(b"ID:"):
                    last = x[3:]
                    ids.add(last)
        out.append(line)
    pid, k = b"gsq.reuse-merge", 1
    while pid in ids:
        pid, k = b"gsq.reuse-merge.%d" % k, k + 1
    pg = b"@PG\tID:" + pid + b"\tPN:gsq"
    if last is not None:
        pg += b"\tPP:" + last
    if version:
        pg += b"\tVN:" + version.encode()
    if command:
        pg += b"\tCL:" + command.replace("\t", " ").replace("\n", " ").encode()
    out.append(pg + b"\n")
    return out


def _span(line: bytes) -> Optional[Interval]:
    c = line.split(b"\t", 6)
    if int(c[1]) & 4 or c[2] == b"*":
        return None
    pos, ln, num = int(c[3]) - 1, 0, 0
    for ch in c[5].decode():
        if ch.isdigit():
            num = num * 10 + ord(ch) - 48
        else:
            if ch in "MDN=X":
                ln += num
            num = 0
    return pos, pos + max(1, ln)


def _records(path: str) -> Iterator[bytes]:
    with open(path, "rb") as f:
        for line in f:
            if line and not line.startswith(b"@"):
                yield line if line.endswith(b"\n") else line + b"\n"


class _Spans:
    """Intervals per sequence name in flat integer arrays (16 bytes each, not Python tuples)."""

    def __init__(self):
        self.a: Dict[str, array] = {}
        self.b: Dict[str, array] = {}

    def add(self, name: str, a: int, b: int) -> None:
        if name not in self.a:
            self.a[name], self.b[name] = array("q"), array("q")
        self.a[name].append(a)
        self.b[name].append(b)

    def merged(self, name: str, pad: int, lo: int, hi: int, extra: Sequence[Interval] = ()) -> List[Interval]:
        """The intervals of `name` and `extra`, each widened by `pad`, clipped to [lo, hi) and merged
        (touching intervals join, as `merge_intervals`)."""
        a = np.frombuffer(self.a[name], np.int64) if name in self.a and len(self.a[name]) else np.zeros(0, np.int64)
        b = np.frombuffer(self.b[name], np.int64) if name in self.b and len(self.b[name]) else np.zeros(0, np.int64)
        if extra:
            a = np.concatenate([a, np.array([x for x, _ in extra], np.int64)])
            b = np.concatenate([b, np.array([y for _, y in extra], np.int64)])
        return merge_intervals_np(a - pad, b + pad, lo, hi)


def merge_intervals_np(a: np.ndarray, b: np.ndarray, lo: int = 0, hi: Optional[int] = None) -> List[Interval]:
    """`merge_intervals` on arrays of starts and ends, for millions of intervals."""
    a = np.maximum(a, lo)
    if hi is not None:
        b = np.minimum(b, hi)
    keep = b > a
    a, b = a[keep], b[keep]
    if a.size == 0:
        return []
    o = np.argsort(a, kind="stable")
    a, b = a[o], b[o]
    run = np.maximum.accumulate(b)
    first = np.empty(a.size, bool)
    first[0] = True
    first[1:] = a[1:] > run[:-1]
    idx = np.flatnonzero(first)
    return list(zip(a[idx].tolist(), np.maximum.reduceat(b, idx).tolist()))


def recall_regions(change: RU.Change, old_sam: str, new_sam: str, pad: int = 1000, guard: int = 2000,
                   unchecked_tools: bool = False, jobs: int = 1) -> dict:
    """Regions where calls can change after re-mapping: both spans of every re-mapped pair whose
    records changed, and every changed reference interval, widened by `pad` and merged
    (`regions`); the caller runs on `compute` (the regions widened by `guard`) and its records
    are kept inside `regions` only. Needs a coordinate-preserving certificate."""
    if not coordinate_preserving(change):
        raise ValueError("call reuse needs a certificate that keeps coordinates")
    for path, n, what in ((old_sam, change.n, "input"), (new_sam, change.n2, "output")):
        lengths = sam_reference_lengths(path)
        if lengths and n not in lengths:
            raise ValueError("%s was not mapped to a sequence of the certificate's %s length (%d; @SQ LN %s)"
                             % (path, what, n, ", ".join(str(x) for x in sorted(lengths))))
    from . import binding as BD
    bind = BD.aligner_binding(BD.sam_header(old_sam), BD.sam_header(new_sam), None, unchecked_tools)
    sp = _Spans()

    def on(line):
        s = _span(line)
        if s:
            sp.add("", s[0], s[1])
    st = changed_records(old_sam, new_sam, on_old=on, on_new=on, jobs=jobs)
    ref = changed_reference_intervals(change)
    regions = sp.merged("", pad, 0, change.n2, [(a, b) for a, b in ref])
    compute = merge_intervals([(a - guard, b + guard) for a, b in regions], 0, change.n2)
    return {"remapped_pairs": st["remapped"], "changed_pairs": st["changed"], "changed_reference_intervals": len(ref),
            "regions": regions, "compute": compute, "region_bases": sum(b - a for a, b in regions),
            "fraction_of_sequence": sum(b - a for a, b in regions) / max(1, change.n2), "checks": st["checks"],
            "tools": bind}


_FLOAT_TAG = re.compile(rb"\t([A-Za-z][A-Za-z0-9]):f:([^\t\r\n]*)")


def _canon_float(m) -> bytes:
    try:
        v = struct.unpack("<f", struct.pack("<f", float(m.group(2))))[0]
    except (ValueError, OverflowError, struct.error):
        return m.group(0)
    return b"\t" + m.group(1) + b":f:" + (b"%.9g" % v)


def canonical_record(line: bytes) -> bytes:
    """A SAM record as a comparison key: without its line end, and with every float tag written as
    its 32-bit value to nine significant digits. BAM keeps float tags in 32 bits, and minimap2
    writes de:f:0.0200 where samtools, printing the same record from BAM, writes 0.02; with this
    key, aligner text and text printed from a BAM compare equal when the records are."""
    line = line.rstrip(b"\r\n")
    if b":f:" not in line:
        return line
    return _FLOAT_TAG.sub(_canon_float, line)


def _record_hashes(lines) -> np.ndarray:
    return np.array([hash(canonical_record(x)) & M64 for x in lines], np.uint64)


# ----------------------------------------------------------------------------- passes over SAM files
# The merge and region steps read every record of the old SAM, which for a 30x human genome is about
# 620 million records. They do it in blocks of whole lines, each handled by a task function: in this
# process, or in worker processes forked from it (`jobs`), which inherit `_PAR` and this process's
# hash key. Every check is a count or a sum modulo 2^64 (`SamCheck.absorb`), so results are the same
# for any number of workers, and the output is written in file order.
_BLOCK = 1 << 25                      # bytes of SAM text per task
_PAR: dict = {}                       # what the task functions read; set before a pass
_NO_IDX = np.zeros(0, np.int64)
_NO_U64 = np.zeros(0, np.uint64)


def _spans(path: str, size: Optional[int] = None) -> Iterator[Tuple[str, int, int]]:
    """A text file as byte ranges of whole lines, about `size` bytes each (only the bytes after each
    cut are read here: the task that handles a range reads it, `_read_span`)."""
    size = size or _BLOCK
    n = os.path.getsize(path)
    with open(path, "rb") as f:
        a = 0
        while a < n:
            b = a + size
            if b < n:
                f.seek(b)
                while True:
                    buf = f.read(1 << 16)
                    if not buf:
                        b = n
                        break
                    i = buf.find(b"\n")
                    if i >= 0:
                        b += i + 1
                        break
                    b += len(buf)
            b = min(b, n)
            yield path, a, b
            a = b


def _read_span(span: Tuple[str, int, int]) -> bytes:
    """The bytes of a range of `_spans`, the last line completed with a newline."""
    path, a, b = span
    with open(path, "rb") as f:
        f.seek(a)
        data = f.read(b - a)
    return data if data.endswith(b"\n") or not data else data + b"\n"


def _block_records(block: bytes) -> List[bytes]:
    """The records of a block of whole SAM lines (header lines dropped), without their newlines."""
    parts = block.split(b"\n")
    parts.pop()
    if block.startswith(b"@") or b"\n@" in block:
        return [p for p in parts if not p.startswith(b"@")]
    return parts


def _joined(lines: List[bytes]) -> bytes:
    return b"\n".join(lines) + b"\n" if lines else b""


def _parsed(lines: List[bytes]):
    """Fields split at the first nine tabs, and the `name_hash` of each read name (list and array)."""
    fields = [x.split(b"\t", 9) for x in lines]
    hl = [name_hash(_qname(c[0])) for c in fields]
    return fields, hl, np.array(hl, np.uint64)


def _can_fork() -> bool:
    import multiprocessing as mp
    return "fork" in mp.get_all_start_methods()


def _map_blocks(path: str, fn, jobs: int = 1, size: Optional[int] = None) -> Iterator:
    """`fn` of each block of whole lines of `path` (a byte range that the task reads itself), in
    file order: in this process, or in `jobs` forked worker processes with at most 2 × `jobs` blocks
    in flight (memory stays bounded however large the file). An exception in a task is raised here,
    at that block."""
    blocks = _spans(path, size)
    if not jobs or jobs <= 1 or not _can_fork():
        for b in blocks:
            yield fn(b)
        return
    import multiprocessing as mp
    from collections import deque
    pool = mp.get_context("fork").Pool(jobs)
    try:
        q: deque = deque()
        for b in blocks:
            q.append(pool.apply_async(fn, (b,)))
            if len(q) >= 2 * jobs:
                yield q.popleft().get()
        while q:
            yield q.popleft().get()
        pool.close()
        pool.join()
    finally:
        pool.terminate()


def _peek_paired(path: str, limit: int = 1000) -> Optional[bool]:
    """Whether the first record with ten fields or more is paired (FLAG 0x1): what `SamCheck.add`
    decides from it for the whole file, needed before parts of the file are checked apart."""
    n = 0
    with open(path, "rb") as f:
        for line in f:
            if not line or line.startswith(b"@"):
                continue
            c = line.split(b"\t", 10)
            if len(c) >= 10:
                return bool(int(c[1]) & 1)
            n += 1
            if n >= limit:
                break
    return None


def _check_task(span: tuple) -> tuple:
    """A partial check (`_PAR["check"]`) of a block's records."""
    fields, hl, _ = _parsed(_block_records(_read_span(span)))
    c = SamCheck.partial(_PAR["check"])
    for x, h in zip(fields, hl):
        c.add(x, h)
    return c.state()


def _changed_new_task(span: tuple) -> tuple:
    """For the new SAM: a partial check (when its names are not known yet), and each record's read
    (its index among the re-mapped reads' sorted name hashes) with the hash of the record."""
    P = _PAR
    lines = _block_records(_read_span(span))
    fields, hl, hs = _parsed(lines)
    nc = SamCheck.partial(P["new"]) if P["new"] is not None else None
    if nc is not None:
        for c, h in zip(fields, hl):
            nc.add(c, h)
    if not lines:
        return (nc.state() if nc is not None else None), _NO_IDX, _NO_U64
    keys = P["keys"]
    n = int(keys.size)
    if n == 0:
        raise SamCheckError("the new SAM %s holds records of reads that were not re-mapped" % P["new_sam"])
    idx = np.searchsorted(keys, hs)
    idx[idx == n] = 0
    if not bool((keys[idx] == hs).all()):
        raise SamCheckError("the new SAM %s holds records of reads that were not re-mapped" % P["new_sam"])
    return (nc.state() if nc is not None else None), idx, _record_hashes(lines)


def _changed_old_task(span: tuple) -> tuple:
    """For the old SAM: a partial check, and the old records of re-mapped reads, moved by
    `_PAR["old_map"]`, as (read index, record hash)."""
    P = _PAR
    lines = _block_records(_read_span(span))
    fields, hl, hs = _parsed(lines)
    oc = SamCheck.partial(P["old"])
    for c, h in zip(fields, hl):
        oc.add(c, h)
    keys = P["keys"]
    hit = _member(keys, hs)
    if not hit.any():
        return oc.state(), _NO_IDX, _NO_U64
    sel = np.flatnonzero(hit)
    idx = np.searchsorted(keys, hs[sel])
    old_map = P["old_map"]
    if old_map is None:
        ks = _record_hashes([lines[i] for i in sel])
    else:
        moved = []
        for i in sel.tolist():
            t = old_map(lines[i])
            moved.append(t if t is not None else b"\x00no image\x00" + lines[i])
        ks = _record_hashes(moved)
    return oc.state(), idx, ks


def _changed_lines_task(span: tuple) -> List[bytes]:
    """The records of the reads in `_PAR["changed"]`."""
    lines = _block_records(_read_span(span))
    if not lines:
        return []
    hs = np.array([name_hash(_qname(x.split(b"\t", 1)[0])) for x in lines], np.uint64)
    return [lines[i] + b"\n" for i in np.flatnonzero(_member(_PAR["changed"], hs)).tolist()]


def changed_records(old_sam: str, new_sam: str, old_map=None, on_old=None, on_new=None, paired: Optional[bool] = None,
                    reads: Optional[dict] = None, remap: Optional[dict] = None,
                    remap_names: Optional[np.ndarray] = None, chunk: int = 100000, jobs: int = 1) -> dict:
    """The re-mapped reads whose records changed. Each re-mapped read's records are compared as a
    multiset (count and a sum of 64-bit hashes of `canonical_record`) with its old records, each
    moved by `old_map` (None when it has no image, which counts as changed); then `on_old` and
    `on_new` receive every record of the changed reads (old records as they are). Memory: 20 bytes
    per re-mapped read (sorted name hashes, differences of record counts and of hash sums) and 8
    per read for the old file's check, not Python objects, so that a dense update that re-maps most
    pairs of a genome fits; `remap_names` (the sorted name hashes reuse-reads wrote) saves a pass.
    Both files' structure and read sets are checked on the way (`SamCheck`; `reads`, `remap`: the
    digests they must hold). `jobs` worker processes share the passes (`_map_blocks`); the result is
    the same for any number. Returns {"remapped", "changed", "checks"}."""
    new_check = SamCheck("the new SAM " + new_sam, paired, expected=remap_names)
    checks = {}
    try:
        if remap_names is None:
            if new_check.paired is None:
                new_check.paired = _peek_paired(new_sam)
            _PAR.clear()
            _PAR["check"] = new_check.config()
            for st in _map_blocks(new_sam, _check_task, jobs):
                new_check.absorb(st)
            checks["new"] = new_check.finish(remap, "re-mapped reads")
            keys = new_check.names
        else:
            keys = remap_names
            if remap is not None and names_digest(keys) != remap:
                raise SamCheckError("the re-mapped reads' name file does not hold the reads the reuse record names")
            if new_check.paired is None:
                new_check.paired = _peek_paired(new_sam)
        n = int(keys.size)
        dsum = np.zeros(n, np.uint64)
        dcnt = np.zeros(n, np.int64)
        _PAR.clear()
        _PAR.update(keys=keys, new_sam=new_sam, new=(new_check.config() if "new" not in checks else None))
        for st, idx, rh in _map_blocks(new_sam, _changed_new_task, jobs):
            if st is not None:
                new_check.absorb(st)
            np.add.at(dsum, idx, rh)
            np.add.at(dcnt, idx, 1)
        if "new" not in checks:
            checks["new"] = new_check.finish(remap, "re-mapped reads")
        old_check = SamCheck("the old SAM " + old_sam, paired if paired is not None else new_check.paired)
        if old_check.paired is None:
            old_check.paired = _peek_paired(old_sam)
        _PAR.clear()
        _PAR.update(keys=keys, old=old_check.config(), old_map=old_map)
        for st, idx, ks in _map_blocks(old_sam, _changed_old_task, jobs):
            old_check.absorb(st)
            np.subtract.at(dsum, idx, ks)
            np.subtract.at(dcnt, idx, 1)
        checks["old"] = old_check.finish(reads, "reads")
        if new_check.paired is not None and old_check.paired is not None and new_check.paired != old_check.paired:
            raise SamCheckError("the old SAM holds %s and the new SAM %s" % (
                "pairs" if old_check.paired else "single reads", "pairs" if new_check.paired else "single reads"))
        del old_check
        changed = keys[(dcnt != 0) | (dsum != 0)]
        del dsum, dcnt
        _PAR.clear()
        _PAR["changed"] = changed
        for path, fn in ((old_sam, on_old), (new_sam, on_new)):
            if fn is None or changed.size == 0:
                continue
            for lines in _map_blocks(path, _changed_lines_task, jobs):
                for line in lines:
                    fn(line)
    finally:
        _PAR.clear()
    return {"remapped": n, "changed": int(changed.size), "checks": checks}


def sam_reference_lengths(path: str) -> set:
    """The LN values of a SAM file's @SQ lines (empty when it has no header). The SAM files of call
    reuse are bound to the certificate by length only; a recipient who needs more binds them with
    the M5 tags samtools can add, or keeps them with the certificate's ids in a manifest."""
    out = set()
    with open(path, "rb") as f:
        for line in f:
            if not line.startswith(b"@"):
                break
            if line.startswith(b"@SQ"):
                for field in line.rstrip(b"\r\n").split(b"\t")[1:]:
                    if field.startswith(b"LN:"):
                        out.add(int(field[3:]))
    return out


def merge_alignments(old_sam: str, new_sam: str, out_sam: str, **kw) -> dict:
    """The new SAM's header, then the old records of every read the new SAM does not hold and the new
    records, in the old SAM's read order (`order`): reused and re-mapped alignments in one file (sort
    it afterwards). Without a reuse
    record the read sets cannot be compared with the ones classified; the files' structure and the
    merged file's completeness are still checked (`merge_alignments_assembly`)."""
    return merge_alignments_assembly(None, old_sam, new_sam, out_sam, **kw)


def write_bed(path: str, name: str, intervals: Sequence[Interval]) -> None:
    with open(path, "w") as f:
        for a, b in intervals:
            f.write("%s\t%d\t%d\n" % (name, a, b))


# ----------------------------------------------------------------------------- assemblies
class AssemblyChange:
    """A certified change of a multi-sequence reference: the old assembly's sequence names in order
    and, for each changed sequence, a verified single-input certificate whose input is that
    sequence (identified by id, whatever its name); the new assembly has the same names in the same
    order, each changed sequence replaced by its certificate's output. No sequence is the input of
    two certificates, so no symbol is copied from one sequence into another, and the count changes
    of k-mers add up over sequences. `old`/`new` hold the sequences' codes where reads must be
    classified; the steps after mapping need only the names, lengths and certificates."""

    def __init__(self, names: Sequence[str], changes: Dict[str, RU.Change], n_old: Dict[str, int],
                 old: Optional[Dict[str, bytes]] = None, new: Optional[Dict[str, bytes]] = None,
                 old_ids: Optional[Dict[str, bytes]] = None, new_ids: Optional[Dict[str, bytes]] = None):
        self.names = list(names)
        if len(set(self.names)) != len(self.names):
            raise ValueError("duplicate sequence names")
        unknown = set(changes) - set(self.names)
        if unknown:
            raise ValueError("certificates for unknown sequences: %s" % ", ".join(sorted(unknown)))
        self.changes = dict(changes)
        self.n_old = {nm: int(n_old[nm]) for nm in self.names}
        for nm, ch in self.changes.items():
            if ch.n != self.n_old[nm]:
                raise ValueError("%s has %d symbols; its certificate's input has %d" % (nm, self.n_old[nm], ch.n))
        self.n_new = {nm: (self.changes[nm].n2 if nm in self.changes else self.n_old[nm]) for nm in self.names}
        self.old, self.new = old, new
        self.old_ids, self.new_ids = dict(old_ids or {}), dict(new_ids or {})
        self.cert_order = list(self.changes)      # the changed sequences, in the order of their certificates

    @classmethod
    def single(cls, change: RU.Change, old_codes: Optional[bytes] = None, new_codes: Optional[bytes] = None,
               name: str = "seq") -> "AssemblyChange":
        return cls([name], {name: change}, {name: change.n},
                   None if old_codes is None else {name: old_codes}, None if new_codes is None else {name: new_codes},
                   {name: change.input_id} if change.input_id else None,
                   {name: change.output_id} if change.output_id else None)

    @classmethod
    def of(cls, certs: Sequence[dict], names: Sequence[str], old: Sequence[bytes], ids: Sequence[bytes],
           max_symbols: Optional[int] = None, max_steps: Optional[int] = None) -> "AssemblyChange":
        """From verified certificates and the recipient's copy of the old assembly (names, codes and
        the ids it computed for them): each certificate applies to the sequence with its input id
        (refused if none or several have it, or if two certificates name the same one), and the new
        sequence is built from the certificate and the old one (certify.materialize)."""
        from . import certify as CE
        by_id: Dict[bytes, List[str]] = {}
        for nm, i in zip(names, ids):
            by_id.setdefault(bytes(i), []).append(nm)
        old_d = dict(zip(names, old))
        new_d = dict(old_d)
        changes: Dict[str, RU.Change] = {}
        order: List[str] = []
        new_ids = dict(zip(names, (bytes(i) for i in ids)))
        for cert in certs:
            if not isinstance(cert.get("inputs"), list) or len(cert["inputs"]) != 1:
                raise ValueError("read reuse takes certificates with one input (one per changed sequence)")
            ch = RU.Change.of(cert, 0, max_symbols, max_steps)
            hits = by_id.get(ch.input_id, [])
            if not hits:
                raise ValueError("no sequence of the old reference has the certificate's input id 0x%s"
                                 % ch.input_id.hex())
            if len(hits) > 1:
                raise ValueError("the certificate's input occurs under several names: %s" % ", ".join(hits))
            nm = hits[0]
            if nm in changes:
                raise ValueError("two certificates change %s" % nm)
            summary, codes = CE.materialize(cert, [old_d[nm]], max_symbols, max_steps, input_ids=[ch.input_id])
            changes[nm], new_d[nm], new_ids[nm] = ch, codes, ch.output_id
            order.append(nm)
        obj = cls(names, changes, {nm: len(c) for nm, c in old_d.items()}, old_d, new_d,
                  dict(zip(names, (bytes(i) for i in ids))), new_ids)
        obj.cert_order = order
        return obj

    def coordinate_preserving(self) -> bool:
        return all(coordinate_preserving(c) for c in self.changes.values())

    def order_preserving(self) -> bool:
        return all(order_preserving(c) for c in self.changes.values())

    def moved_bases(self) -> int:
        """Old symbols in pieces copied to another position (the stationary rule re-maps reads with
        a k-mer there)."""
        return sum(c.moved_length() for c in self.changes.values())

    def stationary_fraction(self) -> float:
        total = sum(self.n_old.values())
        return 1.0 - self.moved_bases() / max(1, total)

    def describe(self, which: str = "old") -> List[dict]:
        ids, ns = (self.old_ids, self.n_old) if which == "old" else (self.new_ids, self.n_new)
        return [{"name": nm, "n": ns[nm], "id": "0x" + ids[nm].hex() if nm in ids else None} for nm in self.names]


# ----------------------------------------------------------------------------- bwa's view of the reference
_LCG_A, _LCG_C, _M48 = 0x5DEECE66D, 0xB, (1 << 48) - 1


def lrand48_bits(seed: int, n: int, block: int = 1 << 20) -> np.ndarray:
    """The first n values of POSIX lrand48() after srand48(seed), & 3 (what bwa index draws for each
    ambiguous base): X <- (a X + c) mod 2^48 from X0 = seed << 16 | 0x330E, value X >> 17. Vectorized
    by jumping ahead: X_{b+i} = A_i X_b + C_i (mod 2^48), whose products wrap mod 2^64, a multiple."""
    out = np.empty(n, np.uint8)
    if n == 0:
        return out
    A = np.empty(min(n, block), np.uint64)
    C = np.empty(min(n, block), np.uint64)
    a_i, c_i = 1, 0
    for i in range(len(A)):
        a_i, c_i = (_LCG_A * a_i) & _M48, (_LCG_A * c_i + _LCG_C) & _M48
        A[i], C[i] = a_i, c_i
    x = ((seed & 0xFFFFFFFF) << 16 | 0x330E) & _M48
    m48 = np.uint64(_M48)
    for b in range(0, n, len(A)):
        k = min(len(A), n - b)
        with np.errstate(over="ignore"):
            xs = (A[:k] * np.uint64(x) + C[:k]) & m48
        out[b:b + k] = ((xs >> np.uint64(17)) & np.uint64(3)).astype(np.uint8)
        x = int(xs[k - 1])
    return out


_NT4_CODE = np.array([1, 2, 4, 8], np.uint8)


def bwa_effective(seqs: Sequence[bytes]) -> List[bytes]:
    """The sequences as bwa index stores them: every code other than A, C, G, T replaced by the base
    of the next lrand48() & 3 after srand48(11), in reference order across the sequences (bntseq.c
    add1). bwa aligns to these bases, so where they differ between two references the reference
    changed for bwa even if the certified sequences agree there."""
    arrays = [np.frombuffer(x, np.uint8) for x in seqs]
    amb = [~np.isin(a, _NT4_CODE) for a in arrays]
    vals = lrand48_bits(11, int(sum(int(m.sum()) for m in amb)))
    out, j = [], 0
    for a, m in zip(arrays, amb):
        b = a.copy()
        cnt = int(m.sum())
        b[m] = _NT4_CODE[vals[j:j + cnt]]
        j += cnt
        out.append(b.tobytes())
    return out


def bwa_changed_ambiguity(asm: "AssemblyChange") -> Dict[str, List[int]]:
    """Old-coordinate positions, per sequence, of ambiguous bases whose replacement in bwa's index
    differs between the old and the new reference (`bwa_effective`), in copied pieces and in
    unchanged sequences: a change that adds or removes ambiguous bases moves the random stream for
    every later one. These positions are changed for bwa; `bwa_block_extra` blocks reads near them."""
    old_e = dict(zip(asm.names, bwa_effective([asm.old[nm] for nm in asm.names])))
    new_e = dict(zip(asm.names, bwa_effective([asm.new[nm] for nm in asm.names])))
    out: Dict[str, List[int]] = {}
    for nm in asm.names:
        o = np.frombuffer(asm.old[nm], np.uint8)
        amb_old = ~np.isin(o, _NT4_CODE)
        if not amb_old.any():
            continue
        eo, en = np.frombuffer(old_e[nm], np.uint8), np.frombuffer(new_e[nm], np.uint8)
        ch = asm.changes.get(nm)
        pos = []
        if ch is None:
            pos = np.flatnonzero(amb_old & (eo != en)).tolist()
        else:
            for s0, e0, o0 in ch._own:              # copied pieces: input [s0, e0) -> output [o0, ...)
                seg = slice(s0, e0)
                d = amb_old[seg] & (eo[seg] != en[o0:o0 + (e0 - s0)])
                pos += (np.flatnonzero(d) + s0).tolist()
        if pos:
            out[nm] = sorted(set(pos))
    return out


def bwa_block_extra(asm: "AssemblyChange", k: int, window: int) -> np.ndarray:
    """Canonical k-mers to block for bwa's view of the reference: those within `window` of an
    ambiguous base whose replacement changed (`bwa_changed_ambiguity`), read from bwa's effective
    old and new sequences."""
    changed = bwa_changed_ambiguity(asm)
    eff_old = dict(zip(asm.names, bwa_effective([asm.old[nm] for nm in asm.names])))
    parts = []
    for nm, pos in changed.items():
        zones = merge_intervals([(p - window - k, p + window + k) for p in pos], 0, asm.n_old[nm])
        for a, b in zones:
            v, ok = RU.kmers(np.frombuffer(eff_old[nm][a:b], np.uint8), k)
            parts.append(v[ok])
    eff_new = dict(zip(asm.names, bwa_effective([asm.new[nm] for nm in asm.names])))
    for nm, pos in changed.items():
        ch = asm.changes.get(nm)
        imgs: List[Interval] = []
        for a, b in merge_intervals([(p, p + 1) for p in pos], 0, asm.n_old[nm]):     # runs, then their images
            imgs += [(a, b)] if ch is None else ch.part_images(a, b)
        for a, b in merge_intervals([(x - window - k, y + window + k) for x, y in imgs], 0, asm.n_new[nm]):
            v, ok = RU.kmers(np.frombuffer(eff_new[nm][a:b], np.uint8), k)
            parts.append(v[ok])
    return RU.unique_inplace(parts)


def kmer_label(ids: Sequence[bytes]) -> bytes:
    """The label of k-mer counts summed over sequences with these ids (KmerCounts.save): the id itself
    for one sequence, else a SHA-256 of the sorted ids (counts depend neither on names nor order)."""
    import hashlib
    ids = [bytes(i) for i in ids]
    if len(ids) == 1:
        return ids[0]
    return hashlib.sha256(b"gl1seq/v3/assembly-kmers\x00" + b"".join(sorted(ids))).digest()


# ----------------------------------------------------------------------------- coordinates
def changed_output_intervals(change: RU.Change) -> List[Interval]:
    """Output intervals that are not copies (letters), and, as empty intervals [x, x), the seams of
    copied pieces that do not continue the input where the previous piece ended (a deletion, a moved
    piece, or a sequence end that is not the input's end). For a certificate that keeps coordinates
    these are the letters alone, the intervals `changed_reference_intervals` gives."""
    out: List[Interval] = []
    expect: Optional[int] = 0             # the input position a contiguous copy would continue from
    last_copy = False
    for o0, o1, k, s in sorted(change.segments, key=lambda x: (x[0], x[1])):
        if k != change.input:
            out.append((o0, o1))
            expect, last_copy = None, False
            continue
        if expect is not None and s != expect:
            out.append((o0, o0))
        expect, last_copy = s + (o1 - o0), True
    if last_copy and expect != change.n:
        out.append((change.n2, change.n2))
    return sorted(set(out))


class Translator:
    """Old coordinates to new ones through an assembly change, for records that the reuse rules
    keep: every position must lie in exactly one copied piece (a reused read lies more than the
    window from every seam, and its k-mers are not touched, so it lies in one piece and that piece
    is copied once). Unchanged sequences translate to themselves."""

    def __init__(self, asm: AssemblyChange):
        self.asm = asm

    def shift(self, name: str, a: int, b: int) -> int:
        ch = self.asm.changes.get(name)
        if ch is None:
            return 0
        im = ch.images(a, b)
        if len(im) != 1:
            raise RU.ReuseError("%s:%d-%d has %d images in the new sequence; it cannot be reused" % (name, a, b, len(im)))
        return im[0][0] - a

    def point(self, name: str, p: int) -> int:
        return p + self.shift(name, p, p + 1)


def _ref_len(cigar: bytes) -> int:
    ln = num = 0
    for ch in cigar:
        if 48 <= ch <= 57:
            num = num * 10 + ch - 48
        else:
            if ch in b"MDN=X":
                ln += num
            num = 0
    return ln


def translate_sam_record(line: bytes, tr: Translator) -> bytes:
    """A reused SAM record in the new coordinates: POS and PNEXT moved by their pieces' offsets,
    TLEN recomputed as minimap2 computes it between the mates' 5' ends (each mate lies in one piece
    and moves with it), and the positions of SA (supplementary alignment) entries. Every other field
    is the old one: the reference symbols around a reused record are unchanged."""
    if not tr.asm.changes:
        return line
    end = b"\n" if line.endswith(b"\n") else b""
    c = line.rstrip(b"\r\n").split(b"\t")
    flag, rname, pos = int(c[1]), c[2].decode(), int(c[3])
    s_self = s_mate = 0
    if rname != "*" and pos > 0 and rname in tr.asm.changes:
        a = pos - 1
        b = a + (max(1, _ref_len(c[5])) if not flag & 4 and c[5] != b"*" else 1)
        s_self = tr.shift(rname, a, b)
        c[3] = b"%d" % (pos + s_self)
    mate = rname if c[6] == b"=" else c[6].decode()
    pnext = int(c[7])
    if mate != "*" and pnext > 0 and mate in tr.asm.changes:
        s_mate = tr.shift(mate, pnext - 1, pnext)
        c[7] = b"%d" % (pnext + s_mate)
    tlen = int(c[8])
    if mate == rname and rname != "*" and pnext > 0 and (s_self or s_mate):
        # minimap2 writes TLEN = d + 1, d - 1 or 0 for d = mate's 5' end - this record's 5' end on one
        # sequence; both 5' ends move with their alignments, so d moves by s_mate - s_self and TLEN
        # follows, a sign change included (a move that reverses the order of the mates)
        d = tlen - 1 if tlen > 0 else (tlen + 1 if tlen < 0 else 0)
        d2 = d + (s_mate - s_self)
        c[8] = b"%d" % (d2 + 1 if d2 > 0 else (d2 - 1 if d2 < 0 else 0))
    for j in range(11, len(c)):
        if c[j].startswith(b"SA:Z:"):
            parts = []
            for e in c[j][5:].split(b";"):
                if not e:
                    continue
                f = e.split(b",")
                nm, p = f[0].decode(), int(f[1])
                if nm in tr.asm.changes:
                    f[1] = b"%d" % (p + tr.shift(nm, p - 1, p - 1 + max(1, _ref_len(f[3]))))
                parts.append(b",".join(f))
            c[j] = b"SA:Z:" + b"".join(x + b";" for x in parts)
    return b"\t".join(c) + end


def sam_header_sequences(path: str) -> List[Tuple[str, int]]:
    """(name, length) of a SAM file's @SQ lines, in order (empty without a header)."""
    out = []
    with open(path, "rb") as f:
        for line in f:
            if not line.startswith(b"@"):
                break
            if line.startswith(b"@SQ"):
                nm, ln = None, None
                for field in line.rstrip(b"\r\n").split(b"\t")[1:]:
                    if field.startswith(b"SN:"):
                        nm = field[3:].decode()
                    elif field.startswith(b"LN:"):
                        ln = int(field[3:])
                out.append((nm, ln))
    return out


def check_sam_header(path: str, names: Sequence[str], lengths: Dict[str, int], what: str,
                     headerless_ok: bool = False) -> None:
    """Refuse a SAM file whose @SQ lines are not the assembly's names and lengths, in order; a file
    without a header only when `headerless_ok` (bound some other way, e.g. by a manifest)."""
    sq = sam_header_sequences(path)
    if not sq:
        if headerless_ok:
            return
        raise ValueError("%s has no @SQ header: bind it with a manifest (--manifest) or add the header" % path)
    want = [(nm, lengths[nm]) for nm in names]
    if sq != want:
        raise ValueError("%s was not mapped to the %s assembly (@SQ %s; expected %s)"
                         % (path, what, ", ".join("%s:%s" % x for x in sq[:4]), ", ".join("%s:%d" % x for x in want[:4])))


def vcf_header_contigs(path: str) -> List[Tuple[str, Optional[int]]]:
    """(ID, length or None) of a VCF file's ##contig lines, in order (empty without them)."""
    out = []
    with open(path, "rb") as f:
        for line in f:
            if not line.startswith(b"#"):
                break
            if line.startswith(b"##contig=<"):
                body = line.rstrip(b"\r\n")[10:].rstrip(b">").decode()
                kv = dict(x.split("=", 1) for x in body.split(",") if "=" in x)
                out.append((kv.get("ID", ""), int(kv["length"]) if kv.get("length", "").isdigit() else None))
    return out


def check_vcf_header(path: str, names: Sequence[str], lengths: Dict[str, int], what: str) -> bool:
    """Refuse a VCF file whose ##contig lines name a sequence of the assembly with another length,
    or leave one out; True when the header was checked, False when it has no ##contig lines."""
    contigs = vcf_header_contigs(path)
    if not contigs:
        return False
    got = dict(contigs)
    for nm in names:
        if nm not in got:
            raise ValueError("%s has no ##contig line for %s: it was not called on the %s assembly" % (path, nm, what))
        if got[nm] is not None and got[nm] != lengths[nm]:
            raise ValueError("%s was not called on the %s assembly (##contig %s length %s; expected %d)"
                             % (path, what, nm, got[nm], lengths[nm]))
    return True


def vcf_records_outside(path: str, regions: Dict[str, List[Interval]]) -> int:
    """Records of a VCF file outside `regions` (0-based half-open, per sequence name)."""
    n = 0
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b"#") or not line.strip():
                continue
            c = line.split(b"\t", 2)
            if not in_regions(regions, c[0].decode(), int(c[1]) - 1):
                n += 1
    return n


class _KeptInPlace:
    """For changes that keep coordinates: a reused record moves by zero, so it is written as it is,
    once every interval `translate_sam_record` would move (its span, its mate's position, its SA
    entries) is checked to lie inside one copied piece; where one does not, the translation's own
    error is raised. About three times faster than translating, which rewrites every record."""

    def __init__(self, asm: "AssemblyChange"):
        self.tr = Translator(asm)
        self.pieces: Dict[bytes, tuple] = {}
        for nm, ch in asm.changes.items():
            cp = sorted((s, s + (o1 - o0)) for o0, o1, k, s in ch.segments if k == ch.input)
            self.pieces[nm.encode()] = ([a for a, _ in cp], [b for _, b in cp])

    def _inside(self, nm: bytes, a: int, b: int) -> None:
        st, en = self.pieces[nm]
        i = bisect.bisect_right(st, a) - 1
        if i < 0 or b > en[i]:
            self.tr.shift(nm.decode(), a, b)          # raises RU.ReuseError, as translating would

    def check(self, c: list) -> None:
        """`c`: a record's fields split at the first nine tabs."""
        P = self.pieces
        flag, rname, pos = int(c[1]), c[2], int(c[3])
        if rname != b"*" and pos > 0 and rname in P:
            a = pos - 1
            self._inside(rname, a, a + (max(1, _ref_len(c[5])) if not flag & 4 and c[5] != b"*" else 1))
        mate = rname if c[6] == b"=" else c[6]
        pnext = int(c[7])
        int(c[8])
        if mate != b"*" and pnext > 0 and mate in P:
            self._inside(mate, pnext - 1, pnext)
        if len(c) > 9 and b"SA:Z:" in c[9]:
            for t in c[9].rstrip(b"\r\n").split(b"\t")[2:]:
                if t.startswith(b"SA:Z:"):
                    for e in t[5:].split(b";"):
                        if e:
                            f = e.split(b",")
                            if f[0] in P:
                                p = int(f[1])
                                self._inside(f[0], p - 1, p - 1 + max(1, _ref_len(f[3])))


def _merge_old_task(span: tuple) -> tuple:
    """For the old SAM: a partial check of every record; the records of reads that were not
    re-mapped, moved into the new coordinates, and a partial check of them as merged output; and
    the audited reads' moved records."""
    P = _PAR
    lines = _block_records(_read_span(span))
    fields, hl, hs = _parsed(lines)
    oc, xc = SamCheck.partial(P["old"]), SamCheck.partial(P["out"])
    for c, h in zip(fields, hl):
        oc.add(c, h)
    tr, aud, kip = P["tr"], P["audit"], P["kept_in_place"]
    out, au, kept = [], [], 0
    for line, c, h, g in zip(lines, fields, hl, _member(P["drop"], hs).tolist()):
        if g:
            if aud:
                nm = _qname(c[0])
                if nm in aud:
                    au.append((nm, _moved_key(line, tr)))
            continue
        if kip is not None:
            kip.check(c)
        elif tr is not None:
            line = translate_sam_record(line, tr)
            c = line.split(b"\t", 9)
        out.append(line)
        xc.add(c, h)
        kept += 1
    return _joined(out), oc.state(), xc.state(), kept, au


def _merge_new_lines(lines: List[bytes]) -> tuple:
    """Partial checks of new-SAM records (as the new file, when its names are not known yet, and as
    merged output) and the audited reads' records."""
    P = _PAR
    fields, hl, _ = _parsed(lines)
    nc = SamCheck.partial(P["new"]) if P["new"] is not None else None
    xc = SamCheck.partial(P["out"])
    aud = P["audit"]
    au = []
    for line, c, h in zip(lines, fields, hl):
        if nc is not None:
            nc.add(c, h)
        if aud:
            nm = _qname(c[0])
            if nm in aud:
                au.append((nm, canonical_record(line)))
        xc.add(c, h)
    return (nc.state() if nc is not None else None), xc.state(), au, hl


def _merge_new_task(span: tuple) -> tuple:
    """For the new SAM: its records as merged output, partial checks of them (as the new file, when
    its names are not known yet, and as merged output) and the audited reads' records."""
    lines = _block_records(_read_span(span))
    nst, xst, au, _ = _merge_new_lines(lines)
    return _joined(lines), nst, xst, len(lines), au


# ----------------------------------------------------------------------------- the merged file in read order
# A coordinate sort keeps records with the same sequence, position and strand in their input order
# (samtools sort: a stable radix sort per block, blocks merged by input position), and some callers
# depend on that order: bcftools mpileup skips the reads that start at the current column once its
# per-file depth cap (-d) is reached, and keeps a random 255 of a deeper column's bases (htslib
# errmod_cal), so which reads count depends on their order. Written in the reads' input order, the
# merged SAM sorts to the full arm's BAM record for record and in order (THEORY §14.7).
ORDER_NOTE = ("the merged SAM is written in the old SAM's read order, each re-mapped read's new records in the place "
              "of its old ones; this needs the new SAM to hold the re-mapped reads in that order (apart from an audit "
              "sample written after them), as reuse-reads writes them and the aligner keeps them")


def _merge_old_task_ordered(span: tuple) -> tuple:
    """`_merge_old_task`, with the output cut where re-mapped reads were: `parts`, the kept records
    between them (one more than `holes`), and `holes`, the name hash of each re-mapped read in
    file order (a read's consecutive records make one hole)."""
    P = _PAR
    lines = _block_records(_read_span(span))
    fields, hl, hs = _parsed(lines)
    oc, xc = SamCheck.partial(P["old"]), SamCheck.partial(P["out"])
    for c, h in zip(fields, hl):
        oc.add(c, h)
    tr, aud, kip = P["tr"], P["audit"], P["kept_in_place"]
    parts, holes, cur, au, kept = [], [], [], [], 0
    last = None
    for line, c, h, g in zip(lines, fields, hl, _member(P["drop"], hs).tolist()):
        if g:
            if aud:
                nm = _qname(c[0])
                if nm in aud:
                    au.append((nm, _moved_key(line, tr)))
            if h != last:
                parts.append(_joined(cur))
                holes.append(h)
                cur, last = [], h
            continue
        if kip is not None:
            kip.check(c)
        elif tr is not None:
            line = translate_sam_record(line, tr)
            c = line.split(b"\t", 9)
        cur.append(line)
        last = None
        xc.add(c, h)
        kept += 1
    parts.append(_joined(cur))
    runs = (1 + int(np.count_nonzero(hs[1:] != hs[:-1]))) if len(hl) else 0
    return parts, holes, oc.state(), xc.state(), kept, au, (runs, hl[0] if hl else None, hl[-1] if hl else None)


def _merge_new_task_ordered(span: tuple) -> tuple:
    """`_merge_new_task`, with the records as (name hash, records, byte offset of the first record)
    per read, in file order."""
    path, a, _ = span
    parts = _read_span(span).split(b"\n")
    parts.pop()
    lines, offs, pos = [], [], a
    for x in parts:
        if not x.startswith(b"@"):
            lines.append(x)
            offs.append(pos)
        pos += len(x) + 1
    nst, xst, au, hl = _merge_new_lines(lines)
    groups: list = []
    last, cur, at = None, [], 0
    for line, h, o in zip(lines, hl, offs):
        if h != last and cur:
            groups.append((last, _joined(cur), at))
            cur = []
        if not cur:
            at = o
        cur.append(line)
        last = h
    if cur:
        groups.append((last, _joined(cur), at))
    return groups, nst, xst, len(lines), au


def _block_feed(pool, path: str, fn, depth: int) -> Iterator:
    """`fn` of each block of `path`, in file order: on `pool` with at most `depth` blocks in flight
    (two feeds can share one pool), or here, one block at a time (`pool` None)."""
    if pool is None:
        for b in _spans(path):
            yield fn(b)
        return
    from collections import deque
    q: deque = deque()
    for b in _spans(path):
        q.append(pool.apply_async(fn, (b,)))
        if len(q) >= depth:
            yield q.popleft().get()
    while q:
        yield q.popleft().get()


def _group_stream(feed: Iterator, on_block, skip: frozenset, tail_start: int) -> Iterator[Tuple[int, bytes]]:
    """(name hash, records) of each read of the new SAM in file order, a read cut by a block
    boundary joined again; `on_block` takes each block's checks. Reads in `skip` that start at
    `tail_start` or later (the audit tail, placed from `_audit_tail`) are left out; anywhere else
    they come out like the others, so that a read whose records are apart is refused."""
    pend = None
    for groups, nst, xst, n, au in feed:
        on_block(nst, xst, n, au)
        if not groups:
            continue
        if pend is not None:
            if groups[0][0] == pend[0]:
                groups[0] = (pend[0], pend[1] + groups[0][1], pend[2])
            elif not (pend[0] in skip and pend[2] >= tail_start):
                yield pend[0], pend[1]
        for g in groups[:-1]:
            if not (g[0] in skip and g[2] >= tail_start):
                yield g[0], g[1]
        pend = groups[-1]
    if pend is not None and not (pend[0] in skip and pend[2] >= tail_start):
        yield pend[0], pend[1]


def _audit_tail(path: str, audit: set, step: int = 1 << 20) -> Tuple[Dict[int, bytes], int]:
    """The records of the reads at the end of a SAM file whose names are in `audit` (by name hash),
    and the byte offset where they start: reuse-reads writes its bottom-k audit sample after the
    other pairs, in input order, so these reads come out of the stream's order and are placed from
    here."""
    found: Dict[int, List[bytes]] = {}
    size = os.path.getsize(path)
    pos, rest, start = size, b"", size
    with open(path, "rb") as f:
        while pos > 0:
            n = min(step, pos)
            pos -= n
            f.seek(pos)
            buf = f.read(n) + rest
            lines = buf.split(b"\n")
            offs, o = [], pos
            for x in lines:
                offs.append(o)
                o += len(x) + 1
            if pos > 0:
                rest = lines.pop(0)
                offs.pop(0)
            else:
                rest = b""
            stop = False
            for line, o in zip(reversed(lines), reversed(offs)):
                if not line:
                    continue
                if line.startswith(b"@"):
                    stop = True
                    break
                nm = _qname(line.split(b"\t", 1)[0])
                if nm not in audit:
                    stop = True
                    break
                found.setdefault(name_hash(nm), []).append(line)
                start = o
            if stop:
                break
    return {h: _joined(v[::-1]) for h, v in found.items()}, start


class _OrderError(SamCheckError):
    """The new SAM is not the re-mapped reads in the old SAM's order (raised once the new SAM has
    been read through, so that a count or digest check can name a missing or extra read instead)."""


def _write_in_read_order(out, old_sam: str, new_sam: str, jobs: int, on_old, on_new, audit: Optional[set],
                         audit_tail: bool, n_remapped: int) -> int:
    """The merged body in the old SAM's read order (ORDER_NOTE); `on_old` and `on_new` take each
    block's checks. One worker pool serves both files. `audit_tail`: the audit sample follows the
    other re-mapped reads (reuse-reads' bottom-k sample) and is placed from `_audit_tail`. Returns
    the number of runs of consecutive records with one name in the old SAM, which the caller
    compares with its number of reads: more runs than reads means a read's records lie apart."""
    tail, tail_start = _audit_tail(new_sam, audit) if (audit and audit_tail) else ({}, 0)
    pool = None
    if jobs and jobs > 1 and _can_fork():
        import multiprocessing as mp
        pool = mp.get_context("fork").Pool(jobs)
    try:
        stream = _group_stream(_block_feed(pool, new_sam, _merge_new_task_ordered, 2 * jobs if pool else 1),
                               on_new, frozenset(tail), tail_start)
        last, since, placed, runs, prev = None, True, 0, 0, None
        problem = None
        for parts, holes, ost, xst, n, au, (r, first, final) in _block_feed(pool, old_sam, _merge_old_task_ordered,
                                                                             2 * jobs if pool else 1):
            on_old(ost, xst, n, au)
            if r:
                runs += r - (1 if first == prev else 0)
                prev = final
            buf = []
            for part, h in zip(parts, holes):
                if part:
                    buf.append(part)
                    since = True
                if h == last and not since:
                    continue                     # the same read, its records cut by a block boundary
                placed += 1
                if h in tail:
                    buf.append(tail.pop(h))
                else:
                    g = next(stream, None)
                    if g is None or g[0] != h:
                        problem = "ends" if g is None else "holds another read there"
                        break
                    buf.append(g[1])
                last, since = h, False
            if problem:
                break
            if parts[-1]:
                buf.append(parts[-1])
                since = True
            out.write(b"".join(buf))
        if problem is None and (next(stream, None) is not None or tail):
            problem = "holds more reads after the last one the old SAM calls for"
        if problem:
            for _ in stream:                     # read through, so that the count checks see every record
                pass
            raise _OrderError("at re-mapped read %d of %d, the new SAM %s: it lacks re-mapped reads, holds others, or "
                              "holds them in another order than the old SAM (%s); if only the order differs, --order "
                              "appended merges them (the old records, then the new ones)"
                              % (placed, n_remapped, problem, ORDER_NOTE))
        if pool is not None:
            pool.close()
            pool.join()
    finally:
        if pool is not None:
            pool.terminate()
    return runs


def merge_alignments_assembly(asm: Optional[AssemblyChange], old_sam: str, new_sam: str, out_sam: str,
                              paired: Optional[bool] = None, reads: Optional[dict] = None,
                              remap: Optional[dict] = None, remap_names: Optional[np.ndarray] = None,
                              audit_names: Optional[set] = None, command: Optional[str] = None,
                              version: str = "", chunk: int = 100000, confidence: float = 0.95,
                              manifest_program: Optional[dict] = None, unchecked_tools: bool = False,
                              semantics: Optional[str] = None, k: Optional[int] = None, jobs: int = 1,
                              order: str = "input", audit_tail: bool = True) -> dict:
    """`merge_alignments` through an assembly change: the old records of reads the new SAM does not
    hold, moved into the new coordinates (`asm` None: kept as they are), and the new records, under
    the new SAM's header (`merged_header`). `order` "input": in the old SAM's read order, each
    re-mapped read's new records where its old ones were (ORDER_NOTE; refused when the new SAM holds
    the re-mapped reads in another order), so that the sorted file is the full arm's, in order too;
    "appended": the kept old records, then all the new ones (3.3a5). One pass over each file; memory
    is 8 bytes per read (sorted name hashes), not a set of names, plus the audit sample's records;
    `jobs` worker processes share the passes and the output is the same, byte for byte, for any
    number (`_map_blocks`). `audit_tail` (with `audit_names`): the audit sample follows the other
    re-mapped reads in the new SAM, as reuse-reads writes its bottom-k sample (False for a sample
    drawn by fraction, which comes in input order with the others).

    Checked on the way, and the output is written to a temporary file that replaces `out_sam` only
    when every check passes (`SamCheck`): each input's structure (pairs or single reads, one primary
    record per read and mate, mate fields that agree with the mates' records, no secondary or
    supplementary record without its read); that the old SAM holds `reads` and the new SAM `remap`
    (digests of the reuse record; `remap_names`, the sorted name hashes reuse-reads wrote, must hold
    `remap` too); and that the merged file holds every read once with both mates and consistent mate
    fields after moving (`reads` again). `audit_names`: reads whose old records, moved, are
    compared with their re-mapped ones (`audit_alignments`), in the same passes. First of all, the
    two files must name the same aligner, version, options and read groups (binding.aligner_binding;
    `manifest_program` stands for a headerless old SAM's @PG; `unchecked_tools` skips this, and the
    result says so)."""
    from . import binding as BD
    bind = BD.aligner_binding(BD.sam_header(old_sam), BD.sam_header(new_sam), manifest_program, unchecked_tools,
                              semantics, k)
    tr = Translator(asm) if asm is not None and asm.changes else None
    checks: Dict[str, dict] = {}
    new_check = SamCheck("the new SAM " + new_sam, paired, expected=remap_names)
    au_old: Dict[bytes, list] = {}
    au_new: Dict[bytes, list] = {}
    kept = added = 0
    tmp = "%s.tmp%d" % (out_sam, os.getpid())
    try:
        if remap_names is None:
            if new_check.paired is None:
                new_check.paired = _peek_paired(new_sam)
            _PAR.clear()
            _PAR["check"] = new_check.config()
            for st in _map_blocks(new_sam, _check_task, jobs):
                new_check.absorb(st)
            checks["new"] = new_check.finish(remap, "re-mapped reads")
            drop = new_check.names
        else:
            drop = remap_names
            if remap is not None and names_digest(drop) != remap:
                raise SamCheckError("the re-mapped reads' name file does not hold the reads the reuse record names")
        mode = paired if paired is not None else new_check.paired
        old_check = SamCheck("the old SAM " + old_sam, mode)
        if old_check.paired is None:
            old_check.paired = _peek_paired(old_sam)
        # the merged file starts with the old file's kept records: when the old file is consistent, its
        # mode is theirs; when it is not, its own check refuses the merge first
        out_check = SamCheck("the merged SAM", mode if mode is not None else old_check.paired, members=False)
        if "new" not in checks and new_check.paired is None:
            new_check.paired = _peek_paired(new_sam)
        _PAR.clear()
        _PAR.update(old=old_check.config(), out=out_check.config(), drop=drop, tr=tr, audit=audit_names or None,
                    new=(new_check.config() if "new" not in checks else None),
                    kept_in_place=(_KeptInPlace(asm) if tr is not None and asm.coordinate_preserving() else None))
        if order not in ("input", "appended"):
            raise ValueError("order is input or appended, not %r" % (order,))
        counts = {"kept": 0, "added": 0}
        runs = 0

        def on_old(ost, xst, n, au):
            old_check.absorb(ost)
            out_check.absorb(xst)
            counts["kept"] += n
            for nm, key in au:
                au_old.setdefault(nm, []).append(key)

        def on_new(nst, xst, n, au):
            if nst is not None:
                new_check.absorb(nst)
            out_check.absorb(xst)
            counts["added"] += n
            for nm, key in au:
                au_new.setdefault(nm, []).append(key)
        with open(tmp, "wb") as out:
            out.writelines(merged_header(sam_header_lines(new_sam), sam_header_lines(old_sam), command, version))
            out.flush()                   # forked workers must not inherit buffered output
            if order == "input":
                try:
                    runs = _write_in_read_order(out, old_sam, new_sam, jobs, on_old, on_new, audit_names or None,
                                                audit_tail, int(drop.size))
                except _OrderError:
                    if "new" not in checks:      # a missing or extra re-mapped read is named as such
                        new_check.finish(remap, "re-mapped reads")
                    raise
            else:
                for data, ost, xst, n, au in _map_blocks(old_sam, _merge_old_task, jobs):
                    out.write(data)
                    on_old(ost, xst, n, au)
                for data, nst, xst, n, au in _map_blocks(new_sam, _merge_new_task, jobs):
                    out.write(data)
                    on_new(nst, xst, n, au)
        kept, added = counts["kept"], counts["added"]
        _PAR.clear()
        if "new" not in checks:
            checks["new"] = new_check.finish(remap, "re-mapped reads")
        checks["old"] = old_check.finish(reads, "reads")
        if new_check.paired is not None and old_check.paired is not None and new_check.paired != old_check.paired:
            raise SamCheckError("the old SAM holds %s and the new SAM %s" % (
                "pairs" if old_check.paired else "single reads", "pairs" if new_check.paired else "single reads"))
        checks["merged"] = out_check.finish(reads, "reads")
        if reads is None and checks["merged"]["names"] != checks["old"]["names"]:
            raise SamCheckError("the merged SAM does not hold the old SAM's reads")
        if order == "input" and runs != checks["old"]["names"]["count"]:
            raise SamCheckError("the old SAM holds a read's records apart (%d runs of one name for %d reads; sorted by "
                                "coordinate?), so the reads' order cannot be kept; --order appended merges it (the old "
                                "records, then the new ones)" % (runs, checks["old"]["names"]["count"]))
    except BaseException:
        _PAR.clear()
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    os.replace(tmp, out_sam)
    res = {"old_records_kept": kept, "new_records": added, "remapped_reads": int(drop.size), "checks": checks,
           "tools": bind, "order": order}
    if audit_names is not None:
        res["audit"] = _audit_result(au_old, au_new, audit_names, confidence=confidence)
    return res


def _image_intervals(ch: Optional[RU.Change], a: int, b: int) -> List[Interval]:
    """New intervals that are images of the parts of old [a, b) that copied pieces contain."""
    if ch is None:
        return [(a, b)]
    return ch.part_images(a, b)


def recall_regions_assembly(asm: AssemblyChange, old_sam: str, new_sam: str, pad: int = 1000, guard: int = 2000,
                            headerless_ok: bool = False, paired: Optional[bool] = None, reads: Optional[dict] = None,
                            remap: Optional[dict] = None, remap_names: Optional[np.ndarray] = None,
                            manifest_program: Optional[dict] = None, unchecked_tools: bool = False,
                            semantics: Optional[str] = None, k: Optional[int] = None, jobs: int = 1) -> dict:
    """`recall_regions` for an assembly change, which may move coordinates (insertions, deletions,
    moved pieces): per sequence name, the new-coordinate regions where calls can change. Changed
    spans are the new records' spans of every re-mapped read whose records changed, the images of
    its old records' spans (the parts copied pieces contain), and every changed output interval
    (letters, and seams between pieces that are not consecutive in the input), each widened by
    `pad`; `compute` widens the merged regions by `guard`. Old calls outside the regions are kept,
    translated (merge_calls). The SAM files are checked as `changed_records` checks them (with
    `reads`, `remap` and `remap_names` from a reuse record), after the aligner binding
    (`merge_alignments_assembly`); `jobs` worker processes share the passes."""
    from . import binding as BD
    check_sam_header(old_sam, asm.names, asm.n_old, "old", headerless_ok)
    check_sam_header(new_sam, asm.names, asm.n_new, "new", headerless_ok)
    bind = BD.aligner_binding(BD.sam_header(old_sam), BD.sam_header(new_sam), manifest_program, unchecked_tools,
                              semantics, k)
    sp = _Spans()
    known = set(asm.names)

    def on_new(line):
        s = _span(line)
        if s:
            rn = line.split(b"\t", 3)[2].decode()
            if rn in known:
                sp.add(rn, s[0], s[1])

    def on_old(line):
        s = _span(line)
        if s:
            rn = line.split(b"\t", 3)[2].decode()
            if rn in known:
                for a, b in _image_intervals(asm.changes.get(rn), *s):
                    sp.add(rn, a, b)
    old_map = None
    if not asm.coordinate_preserving():
        tr = Translator(asm)

        def old_map(line):
            try:
                return translate_sam_record(line, tr)
            except RU.ReuseError:
                return None
    st = changed_records(old_sam, new_sam, old_map, on_old, on_new, paired, reads, remap, remap_names, jobs=jobs)
    regions, compute, nref = {}, {}, 0
    for nm in asm.names:
        n2 = asm.n_new[nm]
        ref = changed_output_intervals(asm.changes[nm]) if nm in asm.changes else []
        nref += len(ref)
        r = sp.merged(nm, pad, 0, n2, ref)
        if r:
            regions[nm] = r
            compute[nm] = merge_intervals([(a - guard, b + guard) for a, b in r], 0, n2)
    rb = sum(b - a for v in regions.values() for a, b in v)
    total = sum(asm.n_new.values())
    return {"remapped_pairs": st["remapped"], "changed_pairs": st["changed"], "changed_reference_intervals": nref,
            "regions": regions, "compute": compute, "region_bases": rb, "fraction_of_sequence": rb / max(1, total),
            "checks": st["checks"], "tools": bind}


def in_regions(regions: Dict[str, List[Interval]], name: str, p: int) -> bool:
    import bisect
    iv = regions.get(name)
    if not iv:
        return False
    i = bisect.bisect_right(iv, (p, float("inf"))) - 1
    return i >= 0 and iv[i][0] <= p < iv[i][1]


def merge_calls(asm: AssemblyChange, old_vcf: str, new_vcf: str, regions: Dict[str, List[Interval]],
                out_vcf: str, rename: Optional[Dict[str, str]] = None, unchecked_tools: bool = False,
                old_files: Optional[Dict[str, str]] = None, new_base: Optional[str] = None) -> dict:
    """Calls after reuse: the new VCF's header; the old records outside the regions, translated into
    the new coordinates; the new records inside them (the caller ran on `compute`, so records
    outside the regions are dropped); sorted by sequence (in assembly order) and position. VCF text,
    one record per line; positions are 1-based.

    The old records are written under the new header, so the two files must have the same samples
    in the same order (`rename`: old name -> new name, when the same samples are named differently,
    an explicit choice), the same INFO, FORMAT, FILTER and ALT definitions, and the same caller,
    version and options, and files that define the calls with the same content (binding.caller_binding;
    `old_files`: the SHA-256 the original analysis' manifest records for them; `unchecked_tools`
    skips only the caller comparison, and the result says so); otherwise nothing is written."""
    from . import binding as BD
    bind = BD.caller_binding(BD.vcf_header(old_vcf), BD.vcf_header(new_vcf), rename, unchecked_tools,
                             old_files, new_base)
    tr = Translator(asm)
    order = {nm: i for i, nm in enumerate(asm.names)}
    header, recs = [], []
    kept = fresh = 0
    with open(new_vcf, "rb") as f:
        for line in f:
            if line.startswith(b"#"):
                header.append(line)
                continue
            c = line.split(b"\t", 2)
            nm, p = c[0].decode(), int(c[1])
            if in_regions(regions, nm, p - 1):
                recs.append((order.get(nm, len(order)), p, line))
                fresh += 1
    with open(old_vcf, "rb") as f:
        for line in f:
            if line.startswith(b"#"):
                continue
            c = line.split(b"\t", 4)
            nm, p, ref = c[0].decode(), int(c[1]), c[3]
            if nm in asm.changes:
                try:
                    s = tr.shift(nm, p - 1, p - 1 + max(1, len(ref)))
                except RU.ReuseError:
                    continue                     # no unique image: inside the regions, recomputed
                p2 = p + s
            else:
                p2 = p
            if in_regions(regions, nm, p2 - 1):
                continue
            if p2 != p:
                line = c[0] + b"\t" + (b"%d" % p2) + b"\t" + b"\t".join(c[2:])
            recs.append((order.get(nm, len(order)), p2, line))
            kept += 1
    recs.sort(key=lambda x: (x[0], x[1]))
    tmp = "%s.tmp%d" % (out_vcf, os.getpid())
    with open(tmp, "wb") as out:
        out.writelines(header)
        out.writelines(r[2] for r in recs)
    os.replace(tmp, out_vcf)
    return {"records_kept": kept, "records_recomputed": fresh, "records": kept + fresh, "binding": bind}


def audit_windows(regions: Dict[str, List[Interval]], lengths: Dict[str, int], names: Sequence[str], count: int,
                  bases: int, key: bytes) -> Dict[str, List[Interval]]:
    """`count` windows of `bases` bases drawn uniformly (with replacement, from a generator seeded by
    `key`) among the windows that lie wholly outside the regions, where calls are reused: the
    caller recomputes them too, so that the merge step can test the caller's declaration there."""
    import hashlib
    import random
    starts = []                                   # (sequence, first start, number of starts)
    total = 0
    for nm in names:
        pos = 0
        for a, b in merge_intervals(regions.get(nm, []), 0, lengths[nm]) + [(lengths[nm], lengths[nm])]:
            k = (a - pos) - bases + 1
            if k > 0:
                starts.append((nm, pos, k))
                total += k
            pos = max(pos, b)
    if total == 0 or count <= 0:
        return {}
    rng = random.Random(int.from_bytes(hashlib.sha256(b"gl1seq/v3/call-audit\x00" + key).digest(), "little"))
    out: Dict[str, List[Interval]] = {}
    for _ in range(count):
        x = rng.randrange(total)
        for nm, s0, k in starts:
            if x < k:
                out.setdefault(nm, []).append((s0 + x, s0 + x + bases))
                break
            x -= k
    return {nm: sorted(v) for nm, v in out.items()}


def audit_calls(asm: "AssemblyChange", old_vcf: str, new_vcf: str, windows: Dict[str, List[Interval]],
                confidence: float = 0.95) -> dict:
    """Compare, in each audit window (new coordinates), the caller's new records with the old ones
    moved into the new coordinates, line for line; a window differs when any record does. Returns
    the counts and the Clopper-Pearson bound on the share of reused windows whose calls differ."""
    tr = Translator(asm)
    flat = [(nm, a, b) for nm, v in windows.items() for a, b in v]
    new_rec: Dict[int, list] = {i: [] for i in range(len(flat))}
    old_rec: Dict[int, list] = {i: [] for i in range(len(flat))}

    def hits(nm, p):
        return [i for i, (n2, a, b) in enumerate(flat) if n2 == nm and a <= p < b]
    with open(new_vcf, "rb") as f:
        for line in f:
            if line.startswith(b"#") or not line.strip():
                continue
            c = line.split(b"\t", 2)
            for i in hits(c[0].decode(), int(c[1]) - 1):
                new_rec[i].append(line.rstrip(b"\r\n"))
    with open(old_vcf, "rb") as f:
        for line in f:
            if line.startswith(b"#") or not line.strip():
                continue
            c = line.split(b"\t", 4)
            nm, p, ref = c[0].decode(), int(c[1]), c[3]
            if nm in asm.changes:
                try:
                    p2 = p + tr.shift(nm, p - 1, p - 1 + max(1, len(ref)))
                except RU.ReuseError:
                    continue
                line = c[0] + b"\t" + (b"%d" % p2) + b"\t" + b"\t".join(c[2:])
            else:
                p2 = p
            for i in hits(nm, p2 - 1):
                old_rec[i].append(line.rstrip(b"\r\n"))
    bad = [i for i in range(len(flat)) if sorted(new_rec[i]) != sorted(old_rec[i])]
    n = len(flat)
    return {"windows": n, "records_compared": sum(len(v) for v in old_rec.values()), "differing_windows": len(bad),
            "differing_records": sum(len(set(new_rec[i]) ^ set(old_rec[i])) for i in bad), "confidence": confidence,
            "rate_upper": binomial_upper(len(bad), n, confidence),
            "examples": [{"window": list(flat[i]), "old": [x.decode(errors="replace") for x in old_rec[i]][:3],
                          "new": [x.decode(errors="replace") for x in new_rec[i]][:3]} for i in bad[:3]]}


def write_bed_assembly(path: str, regions: Dict[str, List[Interval]], names: Sequence[str]) -> None:
    with open(path, "w") as f:
        for nm in names:
            for a, b in regions.get(nm, []):
                f.write("%s\t%d\t%d\n" % (nm, a, b))
