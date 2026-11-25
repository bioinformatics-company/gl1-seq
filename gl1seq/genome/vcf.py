"""Phased VCF genotypes as per-haplotype edits against a reference (no third-party code).

Each requested sample's genotype gives one allele per haplotype (`0|1`: haplotype 1 keeps the
reference, haplotype 2 takes the first ALT). As `bcftools consensus -H 1` / `-H 2` do, an unphased
genotype (`0/1`) is taken in the order written, and counted (`unphased`), so that a consumer knows
how much of the phase is the caller's and how much is the file's order. A haploid genotype (`1`, as
on a male X) gives one haplotype.

5.11.19: a sequence a sample carries once (`haploid`: a male's chrX) gives one haplotype whatever the
file writes: a genotype's allele is taken when every allele of it is that one allele (`1`, `1|1`), and
a heterozygous genotype there is skipped and counted, never guessed: in a pseudoautosomal region
(`par`) the second copy is the Y's, so which allele the X carries is not known
(`heterozygous_par`); elsewhere a male has one X, so the genotype contradicts it
(`heterozygous_haploid`). The 1000 Genomes 30x panel writes males' chrX as diploid genotypes in
places, heterozygous ones among them. Skipped and counted, never guessed: records whose FILTER is not
PASS (unless all filters are allowed), symbolic or spanning-deletion alleles (`<DEL>`, `*`),
missing alleles (`.`), a REF that differs from the reference, contigs the reference does not have,
and an allele that overlaps an earlier one on the same haplotype (`overlap`, as bcftools consensus
skips it).

Each haplotype's edits are then normalized (SPEC §8.2, `gl1seq.delta.normalize`: common suffix and
prefix trimmed, pure indels shifted left inside repeats, never into the previous edit), so that two
files describing the same haplotype give the same canonical edit script, and so the same delta.
"""
from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterator, List, Optional, Sequence, Tuple

from ..alphabet import normalize as normalize_letters
from ..delta import Edit, canonicalize, normalize as normalize_edits

SKIP_REASONS = ("filter", "symbolic", "missing", "ref_mismatch", "unknown_contig", "overlap", "malformed")
HAPLOID_REASONS = ("heterozygous_haploid", "heterozygous_par")    # 5.11.19: only where a sample is haploid


def open_text(path: str):
    """A VCF as text lines, plain or gzip/BGZF."""
    with open(path, "rb") as f:
        magic = f.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="\n")
    return open(path, "r", encoding="utf-8", errors="replace", newline="\n")


@dataclass
class SampleStats:
    records: int = 0                 # records with a non-reference allele on some haplotype
    alleles: int = 0                 # haplotype alleles applied
    unphased: int = 0                # heterozygous genotypes without phase, taken in GT order
    haploid: int = 0
    skipped: Dict[str, int] = field(default_factory=lambda: {k: 0 for k in SKIP_REASONS})
    haploid_sequences: List[str] = field(default_factory=list)   # 5.11.19: read as one copy

    def to_json(self) -> dict:
        out = {"records": self.records, "alleles": self.alleles, "unphased_heterozygous": self.unphased,
               "haploid_genotypes": self.haploid, "skipped": dict(self.skipped)}
        if self.haploid_sequences:
            out["haploid_sequences"] = list(self.haploid_sequences)
        return out


@dataclass
class ChromEdits:
    """One contig of one sample: the normalized canonical edits of each haplotype (1-based keys)."""
    chrom: str
    haplotypes: Dict[int, List[Edit]]


class VcfReader:
    """Streams a VCF once and yields, contig after contig, every requested sample's edits."""

    def __init__(self, path: str, samples: Sequence[str], all_filters: bool = False,
                 haploid: Optional[Dict[str, Sequence[str]]] = None,
                 par: Optional[Dict[str, Sequence[Tuple[int, int]]]] = None):
        """`haploid`: {sample: contigs the sample carries once} (a male's chrX); `par`: {contig:
        [(start, end), ...]} its pseudoautosomal regions, 0-based and half-open (5.11.19)."""
        self.path, self.samples, self.all_filters = path, list(samples), all_filters
        self.haploid = {s: frozenset((haploid or {}).get(s) or ()) for s in self.samples}
        self.par = {c: [(int(a), int(b)) for a, b in v] for c, v in (par or {}).items()}
        self.header: List[str] = []
        self.columns: List[str] = []
        self.stats = {s: SampleStats() for s in self.samples}
        self.contigs_seen: List[str] = []
        self._one: Dict[str, bool] = {}           # samples haploid on the current contig

    def chromosomes(self, codes_of: Callable[[str], Optional[bytes]]) -> Iterator[Tuple[str, Dict[str, ChromEdits]]]:
        """For each contig in file order: {sample: ChromEdits}. `codes_of(chrom)` gives the
        reference codes (None for a contig the reference does not have)."""
        cols: Dict[str, int] = {}
        cur: Optional[str] = None
        ref: Optional[bytes] = None
        raw: Dict[str, Dict[int, List[Tuple[int, int, bytes]]]] = {}
        ploidy: Dict[str, int] = {}
        with open_text(self.path) as f:
            for line in f:
                if line.startswith("##"):
                    self.header.append(line.rstrip("\n"))
                    continue
                if line.startswith("#CHROM"):
                    self.columns = line.rstrip("\n").split("\t")
                    for s in self.samples:
                        if s not in self.columns[9:]:
                            raise ValueError("%s: sample %s is not in the file" % (self.path, s))
                        cols[s] = self.columns.index(s)
                    continue
                if not line.strip():
                    continue
                if not cols:
                    raise ValueError("%s: no #CHROM header line before the records" % self.path)
                t = line.rstrip("\n").split("\t")
                if len(t) < 10:
                    for s in self.samples:
                        self.stats[s].skipped["malformed"] += 1
                    continue
                chrom = t[0]
                if chrom != cur:
                    if cur is not None and ref is not None:
                        yield cur, self._finish(cur, ref, raw, ploidy)
                    if chrom in self.contigs_seen:
                        raise ValueError("%s: the records of %s are not together (sort the file)" % (self.path, chrom))
                    self.contigs_seen.append(chrom)
                    cur, ref = chrom, codes_of(chrom)
                    raw = {s: {1: [], 2: []} for s in self.samples}
                    ploidy = {s: 0 for s in self.samples}
                    self._one = {s: chrom in self.haploid[s] for s in self.samples}
                    for s in self.samples:
                        if self._one[s] and ref is not None and chrom not in self.stats[s].haploid_sequences:
                            self.stats[s].haploid_sequences.append(chrom)
                            for k in HAPLOID_REASONS:
                                self.stats[s].skipped.setdefault(k, 0)
                self._record(t, ref, cols, raw, ploidy)
        if cur is not None and ref is not None:
            yield cur, self._finish(cur, ref, raw, ploidy)

    def _record(self, t: List[str], ref: Optional[bytes], cols: Dict[str, int], raw, ploidy) -> None:
        fmt = t[8].split(":")
        if not fmt or fmt[0] != "GT":
            for s in self.samples:
                self.stats[s].skipped["malformed"] += 1
            return
        alts = t[4].split(",") if t[4] != "." else []
        flt = t[6]
        for s in self.samples:
            gt = t[cols[s]].split(":", 1)[0]
            phased = "|" in gt
            alleles = gt.replace("|", "/").split("/")
            st = self.stats[s]
            if self._one.get(s):
                ploidy[s] = 1
                alleles = self._one_copy(t, alleles, st)
                if alleles is None:
                    continue
                phased = True
            if len(alleles) == 1:
                ploidy[s] = max(ploidy[s], 1)
                st.haploid += any(a not in ("0", ".") for a in alleles)
            else:
                ploidy[s] = max(ploidy[s], 2)
            if all(a in ("0", ".") for a in alleles):
                if any(a == "." for a in alleles):
                    st.skipped["missing"] += 1
                continue
            if ref is None:
                st.skipped["unknown_contig"] += 1
                continue
            if not self.all_filters and flt not in ("PASS", "."):
                st.skipped["filter"] += 1
                continue
            try:
                pos0 = int(t[1]) - 1
            except ValueError:
                st.skipped["malformed"] += 1
                continue
            rcodes = normalize_letters(t[3].upper(), "dna")[0] if t[3] not in (".", "") else b""
            if not rcodes or pos0 < 0 or pos0 + len(rcodes) > len(ref) or bytes(ref[pos0:pos0 + len(rcodes)]) != rcodes:
                st.skipped["ref_mismatch"] += 1
                continue
            if len(alleles) == 2 and not phased and alleles[0] != alleles[1] and "." not in alleles:
                st.unphased += 1
            used = False
            for h, a in enumerate(alleles[:2], start=1):
                if a in ("0",):
                    continue
                if a == ".":
                    st.skipped["missing"] += 1
                    continue
                try:
                    alt = alts[int(a) - 1]
                except (ValueError, IndexError):
                    st.skipped["malformed"] += 1
                    continue
                if alt.startswith("<") or alt == "*" or "[" in alt or "]" in alt:
                    st.skipped["symbolic"] += 1
                    continue
                try:
                    acodes = normalize_letters(alt.upper(), "dna")[0]
                except ValueError:
                    st.skipped["malformed"] += 1
                    continue
                raw[s][h].append((pos0, len(rcodes), acodes))
                st.alleles += 1
                used = True
            st.records += used

    def _one_copy(self, t: List[str], alleles: List[str], st: SampleStats) -> Optional[List[str]]:
        """A genotype on a sequence the sample carries once: its one allele (as a haploid genotype), or
        None when it is skipped (counted). `1`, `1|1` and `1/1` give `1`; `0` and `0|0` give `0`; a
        genotype with a missing allele is missing (as everywhere); a heterozygous one is skipped."""
        called = [a for a in alleles if a != "."]
        if len(called) != len(alleles):
            st.skipped["missing"] += 1
            return None
        if len(set(called)) > 1:
            try:
                pos0 = int(t[1]) - 1
            except ValueError:
                st.skipped["malformed"] += 1
                return None
            inside = any(a <= pos0 < b for a, b in self.par.get(t[0], ()))
            st.skipped["heterozygous_par" if inside else "heterozygous_haploid"] += 1
            return None
        return [called[0]]

    def _finish(self, chrom: str, ref: bytes, raw, ploidy) -> Dict[str, ChromEdits]:
        out = {}
        for s in self.samples:
            haps = {}
            for h in ((1,) if ploidy[s] == 1 else (1, 2)):
                if ploidy[s] == 0:
                    break
                haps[h] = self._haplotype(s, ref, raw[s][h])
            out[s] = ChromEdits(chrom, haps)
        return out

    def _haplotype(self, s: str, ref: bytes, alleles: List[Tuple[int, int, bytes]]) -> List[Edit]:
        """Drop each allele whose REF span starts inside the previous applied one's (as bcftools
        consensus does), trim the rest to their edits, normalize."""
        st = self.stats[s]
        edits: List[Edit] = []
        raw_end = -1
        for pos0, dl, ins in sorted(alleles, key=lambda a: (a[0], a[1])):
            if pos0 < raw_end:
                st.skipped["overlap"] += 1
                st.alleles -= 1
                continue
            raw_end = pos0 + dl
            # common suffix, then prefix: the edit the allele makes (inside its REF span)
            r, a, p = bytes(ref[pos0:pos0 + dl]), ins, pos0
            while r and a and r[-1] == a[-1]:
                r, a = r[:-1], a[:-1]
            while r and a and r[0] == a[0]:
                r, a, p = r[1:], a[1:], p + 1
            if r or a:
                edits.append(Edit(p, len(r), a))
        return normalize_edits(ref, canonicalize(edits, len(ref)))


def classify(e: Edit) -> str:
    if e.dellen == 1 and len(e.ins) == 1:
        return "snv"
    if e.dellen == 0:
        return "ins"
    if not e.ins:
        return "del"
    return "complex"


def counts(edits: Sequence[Edit]) -> Dict[str, int]:
    c = {"snv": 0, "ins": 0, "del": 0, "complex": 0}
    for e in edits:
        c[classify(e)] += 1
    return c
