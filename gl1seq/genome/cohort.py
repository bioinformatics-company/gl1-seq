"""One transcript across many genomes (genome/README.md, "Genes and proteins across genomes").

    analyse(ref, gene, t, haps, chrom)   every variant of the haplotypes on the transcript, annotated
                                   (Sequence Ontology terms and impact, HGVS g./c./n./p., exon or intron,
                                   cDNA, CDS and protein positions, codons, amino acids), with its
                                   carriers, allele count, number and frequency; every haplotype's
                                   consequence and protein (read through the 3' UTR when the stop is lost
                                   or the frame shifts); the distinct proteins and coding sequences with
                                   their carriers
    alignment(result)              the distinct proteins aligned to the reference protein from the edits
                                   (no alignment search): substitutions in place, in-frame insertions and
                                   deletions as gaps, frameshifted tails in the columns they replace
    tsv / vcf / fasta / aligned_fasta / clustal / to_json    exports of a result

The reference is a `Ref` (codes of a window, indexed by absolute position) or `Pieces` (several
windows: `needed_reads` names them, the region of the transcript and every edit on it with MARGIN
bases on each side); `haps` lists each haplotype's edits (gl1seq.delta.Edit, sorted, as a genome's delta
holds them). A 3' shift that runs into the edge of what was read is recorded in the reference's `hits`:
read more there and analyse again (genome/compare.py does). Coordinates are 0-based and half-open
inside; outputs use the conventions of their formats (VCF and HGVS positions are 1-based).

What the annotation follows. Descriptions are HGVS's (hgvs-nomenclature.org): substitution, del, dup
(an insertion that repeats the bases 5' of it), ins, delins and inv, each shifted as far 3' as the bases
allow within its exon or intron (a genomic description along the chromosome), intronic positions
numbered from the nearer exon (+ when equidistant), c.-N and c.*N in the UTRs and beyond, n. for
non-coding transcripts, protein changes predicted from the coding sequence and so given in
parentheses (a new stop after a frameshift counted from the first changed residue, after a lost stop
from the first residue past it). Consequence terms, their order and impact are Ensembl VEP's use of the
Sequence Ontology, with VEP's exclusions: splice donor and acceptor (the two intronic bases at each end
of an intron), donor 5th base, donor region (+3 to +6, not the 5th base), splice region (1-3 exonic or
3-8 intronic bases from an exon's edge, unless one of the former applies), polypyrimidine tract (-3 to
-17), intron (+3 to -3); an insertion touches a region when the bases on both sides of it lie in it;
coding terms come from the predicted change of the protein. A variant's own description is that of
the variant alone on the reference; a haplotype's protein is that of all its edits together, which
differs when edits act together (two changes in one codon, a frameshift and the edit that restores the
frame): such haplotypes are marked `in_cis`.
"""
from __future__ import annotations

import json
from typing import Dict, List, Optional, Sequence, Tuple

from ..alphabet import normalize
from ..delta import Edit
from ..tree import build as build_tree
from . import genes as GN

NUC = "-ACMGRSVTWYHKDBN"
COMP = GN.COMPLEMENT
MARGIN = 128                   # reference bases read beyond the region and each edit
SPLICE_FLANK = 8               # intronic bases of the splice region
REGION_FLANK = 20              # intronic bases analysed beyond each exon (the polypyrimidine tract is -3 to -17)
FLANK = 5000                   # upstream / downstream gene variants

# Sequence Ontology terms in Ensembl VEP's order of severity, with VEP's impact
TERMS = [
    ("splice_acceptor_variant", "HIGH"), ("splice_donor_variant", "HIGH"), ("stop_gained", "HIGH"),
    ("frameshift_variant", "HIGH"), ("stop_lost", "HIGH"), ("start_lost", "HIGH"),
    ("inframe_insertion", "MODERATE"), ("inframe_deletion", "MODERATE"), ("missense_variant", "MODERATE"),
    ("protein_altering_variant", "MODERATE"),
    ("splice_donor_5th_base_variant", "LOW"), ("splice_region_variant", "LOW"), ("splice_donor_region_variant", "LOW"),
    ("splice_polypyrimidine_tract_variant", "LOW"), ("incomplete_terminal_codon_variant", "LOW"),
    ("start_retained_variant", "LOW"), ("stop_retained_variant", "LOW"), ("synonymous_variant", "LOW"),
    ("coding_sequence_variant", "MODIFIER"), ("5_prime_UTR_variant", "MODIFIER"), ("3_prime_UTR_variant", "MODIFIER"),
    ("non_coding_transcript_exon_variant", "MODIFIER"), ("intron_variant", "MODIFIER"), ("NMD_transcript_variant", "MODIFIER"),
    ("non_coding_transcript_variant", "MODIFIER"), ("upstream_gene_variant", "MODIFIER"), ("downstream_gene_variant", "MODIFIER"),
]
RANK = {t: i for i, (t, _) in enumerate(TERMS)}
IMPACT = dict(TERMS)
IMPACTS = ("HIGH", "MODERATE", "LOW", "MODIFIER")
CODING_TERM = {"missense": "missense_variant", "stop_gained": "stop_gained", "stop_lost": "stop_lost",
               "start_lost": "start_lost", "frameshift": "frameshift_variant", "inframe_deletion": "inframe_deletion",
               "inframe_insertion": "inframe_insertion", "inframe_indel": "protein_altering_variant",
               "protein_altering": "protein_altering_variant"}
NEUTRAL = ("same", "synonymous")


class Ref:
    """Reference codes of [start, start + len(codes)), indexed and sliced by absolute position.
    `length`: the whole sequence's, when known (a shift that reaches the window's edge before it is
    recorded in `hits`)."""

    def __init__(self, codes: bytes, start: int = 0, length: Optional[int] = None):
        self.codes, self.start, self.end = bytes(codes), start, start + len(codes)
        self.length = length
        self.hits: List[int] = []

    def bounds(self, x: int) -> Tuple[int, int]:
        if not self.start <= x < self.end:
            raise IndexError("the reference read [%d, %d) does not cover %d" % (self.start, self.end, x))
        return self.start, self.end

    def __getitem__(self, k):
        if isinstance(k, slice):
            a = self.start if k.start is None else k.start
            b = self.end if k.stop is None else k.stop
            if b <= a:
                return b""
            if a < self.start or b > self.end:
                raise IndexError("the reference read [%d, %d) does not cover [%d, %d)" % (self.start, self.end, a, b))
            return self.codes[a - self.start:b - self.start]
        if not self.start <= k < self.end:
            raise IndexError("the reference read [%d, %d) does not cover %d" % (self.start, self.end, k))
        return self.codes[k - self.start]


class Pieces:
    """Reference codes of several disjoint stretches (sorted [(start, codes)]): a slice must lie in one."""

    def __init__(self, pieces: Sequence[Tuple[int, bytes]], length: Optional[int] = None):
        self.p = sorted((s, bytes(c)) for s, c in pieces)
        self.start = self.p[0][0] if self.p else 0
        self.end = max((s + len(c) for s, c in self.p), default=0)
        self.length = length
        self.hits: List[int] = []

    def _find(self, a: int, b: int) -> Tuple[int, bytes]:
        for s, c in self.p:
            if s <= a and b <= s + len(c):
                return s, c
        raise IndexError("no stretch of the reference read covers [%d, %d)" % (a, b))

    def bounds(self, x: int) -> Tuple[int, int]:
        s, c = self._find(x, x + 1)
        return s, s + len(c)

    def __getitem__(self, k):
        if isinstance(k, slice):
            if k.stop <= k.start:
                return b""
            s, c = self._find(k.start, k.stop)
            return c[k.start - s:k.stop - s]
        s, c = self._find(k, k + 1)
        return c[k - s]


def ratio(c: int, n: int) -> float:
    """c / n rounded to six decimals, half up, in exact integer arithmetic (the browser computes the
    same number: Math.floor((2c·10^6 + n) / 2n) / 10^6)."""
    return ((2 * c * 10 ** 6 + n) // (2 * n)) / 10 ** 6 if n else 0.0


def num(x: float) -> str:
    """A ratio as text: fixed point, at most six decimals, no trailing zeros."""
    return ("%.6f" % x).rstrip("0").rstrip(".")


def letters(codes: bytes) -> str:
    return "".join(NUC[c] for c in codes)


def rc(codes: bytes) -> bytes:
    return bytes(COMP[c] for c in reversed(codes))


def _a3(x: str) -> str:
    return GN.AA3.get(x, "Xaa")


# ----------------------------------------------------------------------------- transcript geometry
class TxMap:
    """A transcript's exons in transcript order (5' to 3') and the HGVS coordinates of positions."""

    def __init__(self, gene: GN.Gene, t: GN.Transcript):
        self.gene, self.t = gene, t
        self.minus = gene.strand == "-"
        ex = sorted(t.exons)
        self.ex = list(reversed(ex)) if self.minus else ex
        self.cum = [0]
        for s, e in self.ex:
            self.cum.append(self.cum[-1] + e - s)
        self.length = self.cum[-1]
        self.n = len(self.ex)
        self.coding = t.coding
        if t.coding:
            self.c1 = self.tpos(t.cds_end - 1 if self.minus else t.cds_start)       # transcript coordinate of c.1
            self.clast = self.tpos(t.cds_start if self.minus else t.cds_end - 1)    # of the stop codon's last base

    def exon_of(self, x: int) -> int:
        for k, (s, e) in enumerate(self.ex):
            if s <= x < e:
                return k
        return -1

    def tpos(self, x: int) -> int:
        """1-based transcript coordinate of an exonic position."""
        k = self.exon_of(x)
        if k < 0:
            raise ValueError("%d is not exonic" % x)
        s, e = self.ex[k]
        return self.cum[k] + ((e - 1 - x) if self.minus else (x - s)) + 1

    def where(self, x: int) -> Tuple[str, int]:
        """('exon', k); ('intron', k) between exons k and k + 1 (transcript order); ('up', d) d bases 5'
        of the transcript; ('down', d) d bases 3' of it."""
        k = self.exon_of(x)
        if k >= 0:
            return ("exon", k)
        first, last = self.ex[0], self.ex[-1]
        if self.minus:
            if x >= first[1]:
                return ("up", x - first[1] + 1)
            if x < last[0]:
                return ("down", last[0] - x)
            for k in range(self.n - 1):
                if self.ex[k + 1][1] <= x < self.ex[k][0]:
                    return ("intron", k)
        else:
            if x < first[0]:
                return ("up", first[0] - x)
            if x >= last[1]:
                return ("down", x - last[1] + 1)
            for k in range(self.n - 1):
                if self.ex[k][1] <= x < self.ex[k + 1][0]:
                    return ("intron", k)
        raise ValueError("position %d not placed" % x)

    def intron(self, k: int) -> Tuple[int, int]:
        """Genomic [start, end) of intron k (between exons k and k + 1, transcript order)."""
        return (self.ex[k + 1][1], self.ex[k][0]) if self.minus else (self.ex[k][1], self.ex[k + 1][0])

    def intron_offsets(self, k: int, x: int) -> Tuple[int, int]:
        """(d, a): x is the d-th base of intron k from its donor (5') end and the a-th from its acceptor."""
        s, e = self.intron(k)
        return (e - x, x - s + 1) if self.minus else (x - s + 1, e - x)

    def cnum(self, tp: int) -> str:
        """c. (or n.) number of a transcript coordinate, which may lie beyond the transcript."""
        if not self.coding:
            return "-%d" % (1 - tp) if tp < 1 else ("*%d" % (tp - self.length) if tp > self.length else str(tp))
        if tp < self.c1:
            return "-%d" % (self.c1 - tp)
        if tp > self.clast:
            return "*%d" % (tp - self.clast)
        return str(tp - self.c1 + 1)

    def pos_text(self, x: int) -> str:
        w, k = self.where(x)
        if w == "exon":
            return self.cnum(self.tpos(x))
        if w == "intron":
            d, a = self.intron_offsets(k, x)
            up = self.ex[k][0] if self.minus else self.ex[k][1] - 1            # the last base of exon k
            down = self.ex[k + 1][1] - 1 if self.minus else self.ex[k + 1][0]  # the first base of exon k + 1
            return (self.cnum(self.tpos(up)) + "+%d" % d) if d <= a else (self.cnum(self.tpos(down)) + "-%d" % a)
        if w == "up":
            return self.cnum(1 - k)
        return self.cnum(self.length + k)

    def segment(self, x: int) -> Optional[Tuple[int, int]]:
        """Genomic bounds of the exon or intron holding x; None beyond the transcript."""
        w, k = self.where(x)
        if w == "exon":
            return self.ex[k]
        if w == "intron":
            return self.intron(k)
        return None

    def label(self, x: int) -> str:
        w, k = self.where(x)
        if w == "exon":
            return "exon %d/%d" % (k + 1, self.n)
        if w == "intron":
            return "intron %d/%d" % (k + 1, self.n - 1)
        return "upstream" if w == "up" else "downstream"

    def span_label(self, xs: Sequence[int]) -> str:
        """Where the bases xs lie: upstream, exon(s), intron(s), downstream ("exon 1/3, intron 1/2")."""
        ex, intr, up, down = set(), set(), False, False
        for x in xs:
            w, k = self.where(x)
            if w == "exon":
                ex.add(k + 1)
            elif w == "intron":
                intr.add(k + 1)
            elif w == "up":
                up = True
            else:
                down = True
        parts = ["upstream"] if up else []
        if ex:
            parts.append("exon %s/%d" % (str(min(ex)) if len(ex) == 1 else "%d-%d" % (min(ex), max(ex)), self.n))
        if intr:
            parts.append("intron %s/%d" % (str(min(intr)) if len(intr) == 1 else "%d-%d" % (min(intr), max(intr)), self.n - 1))
        if down:
            parts.append("downstream")
        return ", ".join(parts)

    def edge(self, x: int, k: int) -> bool:
        """Whether exonic x is within 3 bases of an edge of exon k that borders an intron."""
        s, e = self.ex[k]
        to5 = (e - 1 - x) if self.minus else (x - s)
        to3 = (x - s) if self.minus else (e - 1 - x)
        return (k > 0 and to5 < 3) or (k < self.n - 1 and to3 < 3)


# ----------------------------------------------------------------------------- shifting and describing
def shift(ref, pos: int, dl: int, ins: bytes, lo: int, hi: int, right: bool) -> Tuple[int, int, bytes]:
    """A pure insertion or deletion moved as far as it stays the same change, right or left, inside
    [lo, hi) and the stretch of reference read around it (stopping at that stretch's edge first is
    recorded in ref.hits); anything else returned as it is."""
    if not ((dl > 0 and not ins) or (dl == 0 and ins)):
        return pos, dl, ins
    try:
        a, b = ref.bounds(pos - 1 if (dl == 0 and not right) else pos)
    except IndexError:
        return pos, dl, ins
    L, H = max(lo, a), min(hi, b)
    if dl > 0:
        if right:
            while pos + dl < H and ref[pos] == ref[pos + dl]:
                pos += 1
            stopped = pos + dl == H
        else:
            while pos - 1 >= L and ref[pos - 1] == ref[pos + dl - 1]:
                pos -= 1
            stopped = pos == L
    else:
        s = bytes(ins)
        if right:
            while L <= pos < H and ref[pos] == s[0]:
                s = s[1:] + bytes([ref[pos]])
                pos += 1
            stopped = pos == H
        else:
            while L < pos <= H and ref[pos - 1] == s[-1]:
                s = bytes([ref[pos - 1]]) + s[:-1]
                pos -= 1
            stopped = pos == L
        ins = s
    if stopped and hasattr(ref, "hits"):
        if right:
            short = H == b and b < hi and (ref.length is None or b < ref.length)
        else:
            short = L == a and a > lo and a > 0
        if short:
            ref.hits.append(pos)
    return pos, dl, ins


def kind_of(dl: int, ins: bytes) -> str:
    if dl == 1 and len(ins) == 1:
        return "snv"
    if dl == 0:
        return "ins"
    if not ins:
        return "del"
    return "mnv" if dl == len(ins) else "delins"


def _covers(ref, a: int, b: int) -> bool:
    try:
        ref[a:b]
        return True
    except IndexError:
        return False


def hgvs_g(ref, chrom: str, e: Edit) -> str:
    """The genomic description (the chromosome's name as the reference sequence), 3' shifted."""
    pos, dl, ins = shift(ref, e.pos, e.dellen, bytes(e.ins), 0, 1 << 62, True)
    k = kind_of(dl, ins)
    if k == "snv":
        return "%s:g.%d%s>%s" % (chrom, pos + 1, NUC[ref[pos]], NUC[ins[0]])
    if k == "del":
        return "%s:g.%d%sdel" % (chrom, pos + 1, "" if dl == 1 else "_%d" % (pos + dl))
    if k == "ins":
        n = len(ins)
        if _covers(ref, pos - n, pos) and ref[pos - n:pos] == ins:
            return "%s:g.%d%sdup" % (chrom, pos - n + 1, "" if n == 1 else "_%d" % pos)
        return "%s:g.%d_%dins%s" % (chrom, pos, pos + 1, letters(ins))
    if dl >= 2 and ins == rc(ref[pos:pos + dl]):
        return "%s:g.%d_%dinv" % (chrom, pos + 1, pos + dl)
    return "%s:g.%d%sdelins%s" % (chrom, pos + 1, "" if dl == 1 else "_%d" % (pos + dl), letters(ins))


def hgvs_tx(ref, m: TxMap, e: Edit) -> str:
    """The c. (or n.) description of an edit on a transcript, 3' shifted within its exon or intron."""
    pre = "c." if m.coding else "n."
    pos, dl, ins = e.pos, e.dellen, bytes(e.ins)
    if dl == 0 or not ins:
        x = pos if dl else (pos - 1 if m.minus else pos)        # the base the change moves across first
        seg = m.segment(x) or (0, 1 << 62)
        if seg[0] <= pos and pos + dl <= seg[1]:
            pos, dl, ins = shift(ref, pos, dl, ins, seg[0], seg[1], not m.minus)
    k = kind_of(dl, ins)
    first_last = (lambda a, b: (b - 1, a)) if m.minus else (lambda a, b: (a, b - 1))
    tx_ins = rc(ins) if m.minus else ins
    if k == "snv":
        r = ref[pos]
        return "%s%s%s>%s" % (pre, m.pos_text(pos), NUC[COMP[r]] if m.minus else NUC[r], letters(tx_ins))
    if k == "ins":
        n = len(ins)
        # the bases 5' of the insertion in transcript order: left of it on +, right of it on -
        if m.minus:
            if _covers(ref, pos, pos + n) and ref[pos:pos + n] == ins:
                a, b = first_last(pos, pos + n)
                return "%s%s%sdup" % (pre, m.pos_text(a), "" if n == 1 else "_" + m.pos_text(b))
            return "%s%s_%sins%s" % (pre, m.pos_text(pos), m.pos_text(pos - 1), letters(tx_ins))
        if _covers(ref, pos - n, pos) and ref[pos - n:pos] == ins:
            a, b = first_last(pos - n, pos)
            return "%s%s%sdup" % (pre, m.pos_text(a), "" if n == 1 else "_" + m.pos_text(b))
        return "%s%s_%sins%s" % (pre, m.pos_text(pos - 1), m.pos_text(pos), letters(tx_ins))
    a, b = first_last(pos, pos + dl)
    span = m.pos_text(a) + ("" if dl == 1 else "_" + m.pos_text(b))
    if k == "del":
        return "%s%sdel" % (pre, span)
    if dl >= 2 and ins == rc(ref[pos:pos + dl]):
        return "%s%sinv" % (pre, span)
    return "%s%sdelins%s" % (pre, span, letters(tx_ins))


def vcf_alleles(ref, e: Edit) -> Tuple[int, str, str]:
    """VCF POS (1-based), REF and ALT, with the base before a pure insertion or deletion (after it at
    the sequence's first base)."""
    pos, dl, ins = e.pos, e.dellen, bytes(e.ins)
    r, a = letters(ref[pos:pos + dl]), letters(ins)
    if dl and ins:
        return pos + 1, r, a
    if pos > 0:
        b = NUC[ref[pos - 1]]
        return pos, b + r, b + a
    b = NUC[ref[pos + dl]]
    return 1, r + b, a + b


# ----------------------------------------------------------------------------- the coding region read on
def ext_ivs(gene: GN.Gene, t: GN.Transcript) -> List[Tuple[int, int]]:
    """Exonic intervals from the first coding base through the transcript's 3' end (genomic order):
    the coding sequence and the 3' UTR, where a protein whose stop is lost or whose frame shifts ends."""
    out = []
    for s, e in sorted(t.exons):
        a, b = (s, min(e, t.cds_end)) if gene.strand == "-" else (max(s, t.cds_start), e)
        if b > a:
            out.append((a, b))
    return out


def ext_codes(ref, gene: GN.Gene, t: GN.Transcript) -> bytes:
    c = b"".join(ref[s:e] for s, e in ext_ivs(gene, t))
    return rc(c) if gene.strand == "-" else c


def ext_edits(gene: GN.Gene, t: GN.Transcript, edits: Sequence[Edit]) -> Tuple[List[Tuple[int, int, bytes]], int]:
    """Edits inside the extended coding region, in its transcript-order coordinates (as cds_edits; equal
    offsets inside the CDS), and the number of edits that cross an exon's edge there (left out)."""
    ivs = ext_ivs(gene, t)
    total = sum(e - s for s, e in ivs)
    out, acc, across = [], 0, 0
    for s, e in ivs:
        for ed in edits:
            a, b = ed.pos, ed.pos + ed.dellen
            if (ed.dellen > 0 and s <= a and b <= e) or (ed.dellen == 0 and s < a < e):
                if gene.strand == "-":
                    out.append((total - (acc + (b - s)), ed.dellen, rc(ed.ins)))
                else:
                    out.append((acc + (a - s), ed.dellen, bytes(ed.ins)))
            elif ed.dellen > 0 and a < e and b > s:
                across += 1
        acc += e - s
    out.sort(key=lambda x: (x[0], x[1]))
    return out, across


def _ex(sec: Sequence[int], phase: int) -> List[int]:
    return [o - phase for o in sec if o >= phase]


def read_protein(ext: bytes, phase: int, table: int, sec: Sequence[int]) -> Tuple[str, bool]:
    """Residues from `phase` up to the first stop (excluded): (protein, whether a stop ended it)."""
    aa = GN.translate(ext[phase:], table, _ex(sec, phase))
    k = aa.find("*")
    return (aa, False) if k < 0 else (aa[:k], True)


def hap_protein(ref, gene: GN.Gene, t: GN.Transcript, edits: Sequence[Edit], ext0: Optional[bytes] = None) -> dict:
    """The protein all of a haplotype's edits give together, read through the 3' UTR when its stop is
    lost or the frame shifts: {protein, complete (a stop ends it), cds (the bases translated, stop
    included), edits (in the extended region's coordinates), uncertain (edits on splice sites or across
    an exon's edge, whose effect on splicing is not predicted)}."""
    ext0 = ext_codes(ref, gene, t) if ext0 is None else ext0
    ee, across = ext_edits(gene, t, edits)
    alt = GN.apply_cds_edits(ext0, ee)
    sec = GN._sec_after(t.sec, ee) if ee else list(t.sec)
    p, complete = read_protein(alt, t.phase, t.code, sec)
    _, splice, across_cds = GN.hap_cds(ref, edits, gene, t)
    n = t.phase + 3 * (len(p) + (1 if complete else 0))
    return {"protein": p, "complete": complete, "cds": alt[:n], "edits": ee, "uncertain": bool(splice or across or across_cds)}


def refine(pc: dict, ref_cds: bytes, ext0: bytes, ce: Sequence[Tuple[int, int, bytes]], t: GN.Transcript) -> dict:
    """A change named by genes.protein_change (of the coding edits `ce`, which the extended coding
    region `ext0` shares offsets with) completed: the new stop of a frameshift or a lost stop found in the
    3' UTR when the coding sequence has none, an in-frame deletion of the stop codon named as the loss of
    the stop it is, and a synonymous change named at its residue (p.(Leu54=))."""
    if pc["class"] == "same":
        return pc
    rp = GN.translate(ref_cds[t.phase:], t.code, _ex(t.sec, t.phase))
    sec_alt = GN._sec_after(t.sec, ce)
    alt_cds = GN.apply_cds_edits(ref_cds, ce)
    lost = (rp.endswith("*") and "*" not in rp[:-1] and pc["class"] not in ("frameshift", "stop_lost", "stop_gained", "start_lost")
            and "*" not in GN.translate(alt_cds[t.phase:], t.code, _ex(sec_alt, t.phase)))
    if pc["hgvs"].endswith("Ter?)") or lost:
        aa = GN.translate(GN.apply_cds_edits(ext0, ce)[t.phase:], t.code, _ex(sec_alt, t.phase))
        if lost:
            i = 0
            while i < min(len(rp), len(aa)) and rp[i] == aa[i]:
                i += 1
            q = aa.find("*", i)
            if i < len(rp) and rp[i] == "*":
                desc = "p.(Ter%d%sextTer%s)" % (i + 1, _a3(aa[i]) if i < len(aa) else "", (q - i) if q >= 0 else "?")
            else:
                tail = aa[i:q] if q >= 0 else aa[i:]
                desc = "p.(%s%d_Ter%ddelins%s%s)" % (_a3(rp[i]), i + 1, len(rp), "".join(_a3(x) for x in tail), "Ter" if q >= 0 else "")
            return {"class": "stop_lost", "hgvs": desc, "pos": i + 1}
        i = pc["pos"] - 1
        q = aa.find("*", i)
        if q >= 0:
            pc = dict(pc, hgvs=pc["hgvs"][:-len("?)")] + "%d)" % (q - i + (1 if pc["class"] == "frameshift" else 0)))
    if pc["class"] == "synonymous" and ce:
        k = (ce[0][0] - t.phase) // 3
        if 0 <= k < len(rp):
            pc = dict(pc, hgvs="p.(%s%d=)" % (_a3(rp[k]), k + 1), pos=k + 1)
    return pc


def protein_change(ref, gene: GN.Gene, t: GN.Transcript, edits: Sequence[Edit], ref_cds: Optional[bytes] = None,
                   ext0: Optional[bytes] = None) -> dict:
    """The protein change of edits applied together to the reference (genes.protein_change, refined)."""
    ref_cds = GN.cds_codes(ref, gene, t) if ref_cds is None else ref_cds
    ext0 = ext_codes(ref, gene, t) if ext0 is None else ext0
    ce = GN.cds_edits(edits, gene, t)
    pc = GN.protein_change(ref_cds, GN.apply_cds_edits(ref_cds, ce), t.phase, t.code, t.sec, GN._sec_after(t.sec, ce))
    return refine(pc, ref_cds, ext0, ce, t)


def _codons(ref_cds: bytes, alt_cds: bytes, o: int, dl: int, n_ins: int, phase: int, table: int) -> Tuple[str, str, str, str]:
    """VEP's Codons (the codons a change touches, the bases it deletes or inserts upper case, '-' for
    none), Amino_acids, Protein_position and CDS_position of a change at CDS offset o (0-based, phase
    included), as given (VEP does not shift a change for these)."""
    a = o - phase
    if dl == 0 and a % 3 == 0:                 # an insertion between two codons: no reference codon
        k0, k1 = a // 3, a // 3 - 1
    else:
        k0, k1 = a // 3, (a + max(dl, 1) - 1) // 3
    if k1 >= k0:
        r0, r1 = phase + 3 * k0, phase + 3 * (k1 + 1)
        rseg, aseg = ref_cds[r0:r1], alt_cds[r0:r1 + n_ins - dl]
        off = o - r0
        rtxt = letters(rseg[:off]).lower() + letters(rseg[off:off + dl]) + letters(rseg[off + dl:]).lower()
        atxt = letters(aseg[:off]).lower() + letters(aseg[off:off + n_ins]) + letters(aseg[off + n_ins:]).lower()
    else:
        rseg, aseg = b"", alt_cds[o:o + n_ins]
        rtxt, atxt = "", letters(aseg)

    def tr(s: bytes) -> str:
        return (GN.translate(s, table) + ("X" if len(s) % 3 else "")) if s else "-"
    ppos = ("%d" % (k0 + 1) if k1 == k0 else "%d-%d" % (k0 + 1, k1 + 1)) if k1 >= k0 else "%d-%d" % (k0, k0 + 1)
    cpos = ("%d" % (o + 1) if dl == 1 else "%d-%d" % (o + 1, o + dl)) if dl else "%d-%d" % (o, o + 1)
    ra, aa = tr(rseg), tr(aseg)
    return "%s/%s" % (rtxt or "-", atxt or "-"), (ra if ra == aa else "%s/%s" % (ra, aa)), ppos, cpos


# ----------------------------------------------------------------------------- one variant on one transcript
def _touch(ins: bool, offs: Sequence[int], lo: int, hi: int) -> bool:
    """Whether a change touches the bases [lo, hi]: one of its bases lies there or, for an insertion,
    the bases on both sides of it do (VEP's overlap of an insertion)."""
    if ins:
        return lo <= min(offs) and max(offs) <= hi
    return any(lo <= o <= hi for o in offs)


def _codon_bases(m: TxMap, first: bool) -> set:
    """Genomic positions of the start codon (first) or of the stop codon (the last three coding bases)."""
    ivs = m.t.cds_intervals()
    tx_order = list(reversed(ivs)) if m.minus else list(ivs)
    walk = tx_order if first else list(reversed(tx_order))
    pos: List[int] = []
    for s, e in walk:
        backwards = m.minus == first           # minus strand from its 5' end, plus strand from its 3' end
        for x in (range(e - 1, s - 1, -1) if backwards else range(s, e)):
            pos.append(x)
            if len(pos) == 3:
                return set(pos)
    return set(pos)


def annotate(ref, m: TxMap, e: Edit, ref_cds: Optional[bytes] = None, ext0: Optional[bytes] = None) -> dict:
    """One variant on one transcript (the variant alone on the reference): terms, impact, HGVS c./n.
    and p., location, cDNA, CDS and protein positions, codons and amino acids."""
    t, gene = m.t, m.gene
    ins = e.dellen == 0
    xs = [e.pos - 1, e.pos] if ins else list(range(e.pos, e.pos + e.dellen))
    places = [m.where(x) for x in xs]
    v: Dict[str, object] = {"hgvs_c": hgvs_tx(ref, m, e), "location": m.span_label(xs)}
    terms = set()
    kinds = [w for w, _ in places]
    # beyond the transcript
    if ins:
        if "up" in kinds and set(kinds) <= {"up", "exon"}:
            terms.add("upstream_gene_variant")
        elif "down" in kinds and set(kinds) <= {"down", "exon"}:
            terms.add("downstream_gene_variant")
    else:
        if "up" in kinds:
            terms.add("upstream_gene_variant")
        if "down" in kinds:
            terms.add("downstream_gene_variant")
    # introns
    by: Dict[int, List[Tuple[int, int]]] = {}
    for x, (w, k) in zip(xs, places):
        if w == "intron":
            by.setdefault(k, []).append(m.intron_offsets(k, x))
    for k, offs in by.items():
        if ins and len(offs) < 2:
            continue
        ds, as_ = [d for d, _ in offs], [a for _, a in offs]
        donor, acceptor = _touch(ins, ds, 1, 2), _touch(ins, as_, 1, 2)
        if donor:
            terms.add("splice_donor_variant")
        if acceptor:
            terms.add("splice_acceptor_variant")
        if (ins and not (donor or acceptor)) or (not ins and any(d >= 3 and a >= 3 for d, a in offs)):
            terms.add("intron_variant")
        if _touch(ins, ds, 5, 5):
            terms.add("splice_donor_5th_base_variant")
        if _touch(ins, ds, 3, 6):
            terms.add("splice_donor_region_variant")
        if _touch(ins, ds, 3, SPLICE_FLANK) or _touch(ins, as_, 3, SPLICE_FLANK):
            terms.add("splice_region_variant")
        if _touch(ins, as_, 3, 17):
            terms.add("splice_polypyrimidine_tract_variant")
    # exons
    exon_ins = ins and kinds[0] == kinds[1] == "exon"
    if ins and "exon" in kinds and "intron" in kinds:
        terms.add("splice_region_variant")                          # an insertion at an exon's edge
    exonic = [(x, k) for x, (w, k) in zip(xs, places) if w == "exon"]
    if (exon_ins and all(m.edge(x, k) for x, k in exonic)) or (not ins and any(m.edge(x, k) for x, k in exonic)):
        terms.add("splice_region_variant")
    pc = None
    if exonic and (exon_ins or not ins):
        tps = sorted(m.tpos(x) for x, _ in exonic)
        v["cdna_pos"] = str(tps[0]) if tps[0] == tps[-1] else "%d-%d" % (tps[0], tps[-1])
        if not m.coding:
            terms.add("non_coding_transcript_exon_variant")
        else:
            in_cds = False
            if ins:
                if any(s < e.pos < en for s, en in t.cds_intervals()):
                    in_cds = True
                else:
                    five = (e.pos >= t.cds_end) if m.minus else (e.pos <= t.cds_start)
                    terms.add("5_prime_UTR_variant" if five else "3_prime_UTR_variant")
            else:
                for x, _ in exonic:
                    if t.cds_start <= x < t.cds_end:
                        in_cds = True
                    else:
                        five = (x >= t.cds_end) if m.minus else (x < t.cds_start)
                        terms.add("5_prime_UTR_variant" if five else "3_prime_UTR_variant")
            if in_cds:
                ref_cds = GN.cds_codes(ref, gene, t) if ref_cds is None else ref_cds
                ext0 = ext_codes(ref, gene, t) if ext0 is None else ext0
                ce = GN.cds_edits([e], gene, t)
                if not ce:                       # across a coding interval's edge
                    span = set(xs)
                    if span & _codon_bases(m, True) and not (t.flags & GN.F_START_NF) and t.phase == 0:
                        terms.add("start_lost")
                    elif span & _codon_bases(m, False) and not (t.flags & GN.F_END_NF):
                        terms.add("stop_lost")
                    else:
                        terms.add("coding_sequence_variant")
                else:
                    pc = protein_change(ref, gene, t, [e], ref_cds, ext0)
                    o, dl, cins = ce[0]
                    n_cod = (len(ref_cds) - t.phase) // 3
                    k0 = (o - t.phase) // 3
                    k1 = (o - t.phase + max(dl, 1) - 1) // 3
                    if pc["class"] in NEUTRAL:
                        if k1 >= n_cod - 1 and not (t.flags & GN.F_END_NF):
                            terms.add("stop_retained_variant")
                        elif k0 == 0 and not (t.flags & GN.F_START_NF) and t.phase == 0:
                            terms.add("start_retained_variant")
                        else:
                            terms.add("synonymous_variant")
                    else:
                        terms.add(CODING_TERM.get(pc["class"], "coding_sequence_variant"))
                    alt_cds = GN.apply_cds_edits(ref_cds, ce)
                    v["codons"], v["amino_acids"], v["protein_pos"], v["cds_pos"] = _codons(ref_cds, alt_cds, o, dl, len(cins), t.phase, t.code)
                    alt_aa = str(v["amino_acids"]).split("/")[-1]
                    net = len(cins) - dl
                    if pc["class"] in ("stop_gained", "stop_lost") and net and net % 3 == 0:
                        terms.add("inframe_insertion" if net > 0 else "inframe_deletion")
                    if pc["class"] == "frameshift" and "*" in alt_aa:
                        terms.add("stop_gained")
                    if (len(ref_cds) - t.phase) % 3 and k1 >= n_cod:
                        terms.add("incomplete_terminal_codon_variant")
    # VEP's exclusions
    if "splice_donor_5th_base_variant" in terms:
        terms.discard("splice_donor_region_variant")
    if terms & {"splice_donor_variant", "splice_acceptor_variant", "splice_donor_region_variant", "splice_donor_5th_base_variant"}:
        terms.discard("splice_region_variant")
    inside_tx = terms - {"upstream_gene_variant", "downstream_gene_variant"}
    if t.biotype == "nonsense_mediated_decay" and inside_tx:
        terms.add("NMD_transcript_variant")
    if not m.coding and inside_tx:
        terms.add("non_coding_transcript_variant")
    v["terms"] = sorted(terms, key=lambda x: RANK[x])
    v["impact"] = min((IMPACT[x] for x in v["terms"]), key=IMPACTS.index) if v["terms"] else "MODIFIER"
    if pc is not None and pc["class"] != "same":
        v["hgvs_p"] = pc["hgvs"]
    return v


# ----------------------------------------------------------------------------- many haplotypes
class Hap:
    """One haplotype of one genome: its edits on (and near) the analysed region, in order."""

    def __init__(self, genome: str, hap: int, edits: Sequence[Edit], ploidy: int = 2):
        self.genome, self.hap, self.edits, self.ploidy = genome, hap, list(edits), ploidy


def _merge(ivs) -> List[Tuple[int, int]]:
    out: List[List[int]] = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def region_of(gene: GN.Gene, t: GN.Transcript, mode: str = "exons", flank: int = REGION_FLANK) -> List[Tuple[int, int]]:
    """The intervals analysed: 'exons' (each exon with `flank` intronic bases, merged), 'transcript'
    (its whole span with `flank`), or 'gene' (the gene's span with FLANK bases on each side)."""
    if mode == "transcript":
        return [(max(0, t.start - flank), t.end + flank)]
    if mode == "gene":
        return [(max(0, min(gene.start, t.start) - FLANK), max(gene.end, t.end) + FLANK)]
    if mode != "exons":
        raise ValueError("region mode %r (exons, transcript, gene)" % mode)
    return _merge((max(0, s - flank), e + flank) for s, e in t.exons)


def inside(e: Edit, ivs: Sequence[Tuple[int, int]]) -> bool:
    if e.dellen == 0:
        return any(x <= e.pos <= y for x, y in ivs)
    return any(e.pos < y and e.pos + e.dellen > x for x, y in ivs)


def needed_reads(gene: GN.Gene, t: GN.Transcript, edit_lists: Sequence[Sequence[Edit]], mode: str = "exons",
                 flank: int = REGION_FLANK, margin: int = MARGIN, length: Optional[int] = None) -> List[Tuple[int, int]]:
    """The reference stretches an analysis reads: the region, the transcript's exons (its protein is
    read from them) and every edit on the region, each with `margin` bases on both sides, merged."""
    ivs = region_of(gene, t, mode, flank)
    want = [(s - margin, e + margin) for s, e in ivs] + [(s - margin, e + margin) for s, e in t.exons]
    for edits in edit_lists:
        for e in edits:
            if inside(e, ivs):
                want.append((e.pos - margin, e.pos + e.dellen + margin))
    top = length if length is not None else 1 << 62
    return _merge((max(0, s), min(top, e)) for s, e in want)


def protein_id(p: str) -> str:
    """The protein's gl1-seq sequence id (profile 3), as the proteins layer names UniProt's."""
    codes, _ = normalize(p, "protein")
    return "0x" + build_tree(codes, 3).id.hex() if codes else ""


def shift3(seq: bytes, edits: Sequence[Tuple[int, int, bytes]]) -> List[Tuple[int, int, bytes]]:
    """Sorted edits of `seq` (offset, deleted length, inserted codes) with each pure insertion or
    deletion moved as far 3' as it stays the same change, short of the next edit (the alignment then
    puts a gap where HGVS puts the change)."""
    out = []
    for i, (o, dl, ins) in enumerate(edits):
        nxt = edits[i + 1][0] if i + 1 < len(edits) else len(seq)
        if dl > 0 and not ins:
            while o + dl < nxt and seq[o] == seq[o + dl]:
                o += 1
        elif dl == 0 and ins:
            s = bytes(ins)
            while o < nxt and seq[o] == s[0]:
                s = s[1:] + bytes([seq[o]])
                o += 1
            ins = s
        out.append((o, dl, ins))
    return out


def _hap_row(ref, gene: GN.Gene, t: GN.Transcript, edits: Sequence[Edit], ext0: bytes, ref_cds: bytes) -> dict:
    """A haplotype's consequence (genes.consequence) and, on a coding transcript, its protein and
    whether its edits act together."""
    c = GN.consequence(ref, edits, gene, t)
    changes = [{"class": z["class"], "hgvs": z["hgvs"], "pos": z["pos"]} for z in c.get("changes", [])]
    hgvs = c.get("hgvs", "")
    if changes:
        # each change refined as refine() names a variant's (the haplotype's changes are genes.protein_events',
        # one per group of edits that act together, up to the first that ends the protein)
        k = 0
        for grp in GN.edit_groups(GN.cds_edits(edits, gene, t), t.phase):
            if k >= len(changes):
                break
            pc = GN.protein_change(ref_cds, GN.apply_cds_edits(ref_cds, grp), t.phase, t.code, t.sec, GN._sec_after(t.sec, grp))
            if pc["class"] in NEUTRAL:
                continue
            z = refine(dict(changes[k]), ref_cds, ext0, grp, t)
            changes[k] = {"class": z["class"], "hgvs": z["hgvs"], "pos": z["pos"]}
            k += 1
        worst = max(changes, key=lambda z: GN.SEVERITY.get(z["class"], 0))
        hgvs = changes[0]["hgvs"] if len(changes) == 1 else "p.[" + ";".join(z["hgvs"][2:] for z in changes) + "]"
        cls = c["class"] if c["class"] == "splice" else worst["class"]
    else:
        cls = c["class"]
    row = {"class": cls, "hgvs": hgvs, "changes": changes, "splice": c.get("splice", 0)}
    if t.coding:
        hp = hap_protein(ref, gene, t, edits, ext0)
        row["complete"], row["uncertain"] = hp["complete"], hp["uncertain"]
        row["_protein"], row["_cds"], row["_ee"] = hp["protein"], hp["cds"], shift3(ext0, hp["edits"])
        cis = False
        for grp in GN.edit_groups(GN.cds_edits(edits, gene, t), t.phase):
            if len(grp) < 2:
                continue
            together = GN.protein_change(ref_cds, GN.apply_cds_edits(ref_cds, grp), t.phase, t.code, t.sec, GN._sec_after(t.sec, grp))
            alone = [GN.protein_change(ref_cds, GN.apply_cds_edits(ref_cds, [x]), t.phase, t.code, t.sec, GN._sec_after(t.sec, [x]))
                     for x in grp]
            if together["class"] not in NEUTRAL or any(a["class"] not in NEUTRAL for a in alone):
                cis = True
        row["in_cis"] = cis
    return row


def analyse(ref, gene: GN.Gene, t: GN.Transcript, haps: Sequence[Hap], chrom: str, mode: str = "exons",
            flank: int = REGION_FLANK, uniprot: Optional[str] = None, ids: bool = True) -> dict:
    """Every haplotype's variants on the transcript (in the region `mode` names), annotated, with
    carriers and frequencies; every haplotype's consequence and protein; the distinct proteins and coding
    sequences. `uniprot`: the UniProt entry's sequence for the gene, compared with each protein."""
    m = TxMap(gene, t)
    ivs = region_of(gene, t, mode, flank)
    H = list(haps)
    seen: Dict[Tuple[int, int, bytes], List[int]] = {}
    edit_of: Dict[Tuple[int, int, bytes], Edit] = {}
    rows: List[List[Edit]] = []
    for hi, h in enumerate(H):
        mine = [e for e in h.edits if inside(e, ivs)]
        for e in mine:
            k = (e.pos, e.dellen, bytes(e.ins))
            seen.setdefault(k, []).append(hi)
            edit_of.setdefault(k, e)
        rows.append(mine)
    order = sorted(seen)
    genomes: List[str] = []
    for h in H:
        if h.genome not in genomes:
            genomes.append(h.genome)
    by_genome = {g: [i for i, h in enumerate(H) if h.genome == g] for g in genomes}
    an = len(H)
    ref_cds = GN.cds_codes(ref, gene, t) if t.coding else b""
    ext0 = ext_codes(ref, gene, t) if t.coding else b""
    out_vars = []
    for k in order:
        e = edit_of[k]
        v: Dict[str, object] = {"pos": e.pos, "del": e.dellen, "ins": letters(e.ins), "ref": letters(ref[e.pos:e.pos + e.dellen]),
                                "kind": kind_of(e.dellen, bytes(e.ins))}
        vp, vr, va = vcf_alleles(ref, e)
        v["vcf"] = {"pos": vp, "ref": vr, "alt": va}
        v["hgvs_g"] = hgvs_g(ref, chrom, e)
        v.update(annotate(ref, m, e, ref_cds, ext0))
        car = sorted(set(seen[k]))
        cs = set(car)
        v["carriers"], v["ac"], v["an"] = car, len(car), an
        v["af"] = ratio(len(car), an)
        hom = het = hemi = 0
        for idx in by_genome.values():
            n = sum(1 for i in idx if i in cs)
            if n:
                if len(idx) == 1:
                    hemi += 1
                elif n == len(idx):
                    hom += 1
                else:
                    het += 1
        v["hom"], v["het"], v["hemi"] = hom, het, hemi
        out_vars.append(v)
    index_of = {k: i for i, k in enumerate(order)}
    ref_prot = read_protein(ext0, t.phase, t.code, t.sec)[0] if t.coding else ""
    cache: Dict[tuple, dict] = {}
    haplos = []
    for hi, h in enumerate(H):
        key = tuple((e.pos, e.dellen, bytes(e.ins)) for e in rows[hi])
        if key not in cache:
            cache[key] = _hap_row(ref, gene, t, rows[hi], ext0, ref_cds)
        haplos.append(dict(cache[key], genome=h.genome, hap=h.hap, ploidy=h.ploidy, variants=[index_of[x] for x in key]))
    result = {"chrom": chrom, "region": {"mode": mode, "flank": flank, "intervals": [list(x) for x in ivs]},
              "gene": {"id": gene.id, "symbol": gene.symbol, "biotype": gene.biotype, "strand": gene.strand,
                       "start": gene.start, "end": gene.end, "description": gene.description},
              "transcript": {"id": t.id, "name": t.name, "biotype": t.biotype, "coding": t.coding, "protein_id": t.protein_id,
                             "exons": len(t.exons), "tags": t.tags, "start": t.start, "end": t.end, "phase": t.phase, "code": t.code},
              "genomes": [{"name": g, "haplotypes": [H[i].hap for i in by_genome[g]]} for g in genomes],
              "haplotypes": haplos, "variants": out_vars, "reference_protein": ref_prot, "_ext_len": len(ext0)}
    if t.coding:
        result["proteins"] = _distinct(ref_prot, haplos, uniprot, ids)
        label = {(p["sequence"], p["complete"]): p["label"] for p in result["proteins"]}
        for row in haplos:
            row["allele"] = label[(row["_protein"], row["complete"])]
        ref_read = hap_protein(ref, gene, t, [], ext0)["cds"]
        counts: Dict[bytes, int] = {}
        for row in haplos:
            counts[row["_cds"]] = counts.get(row["_cds"], 0) + 1
        cds_label: Dict[bytes, str] = {ref_read: "C0"}
        for c in sorted(counts, key=lambda c: (-counts[c], c)):
            if c not in cds_label:
                cds_label[c] = "C%d" % len(cds_label)
        for row in haplos:
            row["cds_allele"] = cds_label[row["_cds"]]
        result["coding_sequences"] = len(counts)
    result["summary"] = _summary(result)
    return result


def _distinct(ref_prot: str, haplos: List[dict], uniprot: Optional[str], ids: bool) -> List[dict]:
    groups: Dict[Tuple[str, bool], List[int]] = {}
    for i, r in enumerate(haplos):
        groups.setdefault((r["_protein"], r["complete"]), []).append(i)
    n = len(haplos)
    refkey = (ref_prot, True) if (ref_prot, True) in groups else ((ref_prot, False) if (ref_prot, False) in groups else None)
    items = sorted(groups.items(), key=lambda kv: (kv[0] != refkey, -len(kv[1]), _first_diff(ref_prot, kv[0][0]), kv[0][0], not kv[0][1]))
    out = []
    if refkey is None:          # no haplotype keeps the reference protein: listed all the same, carried by none
        out.append({"label": "P0", "reference": True, "sequence": ref_prot, "complete": True, "length": len(ref_prot), "count": 0,
                    "af": 0.0, "carriers": [], "class": "same", "hgvs": "p.(=)", "changes": [], "uncertain": 0, "in_cis": 0})
    k = 1
    for (p, c), mem in items:
        rep = haplos[mem[0]]
        is_ref = (p, c) == refkey
        out.append({"label": "P0" if is_ref else "P%d" % k, "reference": is_ref, "sequence": p, "complete": c, "length": len(p),
                    "count": len(mem), "af": ratio(len(mem), n), "carriers": mem,
                    "class": "same" if is_ref else rep["class"], "hgvs": "p.(=)" if is_ref else rep["hgvs"],
                    "changes": [] if is_ref else rep["changes"],
                    "uncertain": sum(1 for i in mem if haplos[i]["uncertain"]), "in_cis": sum(1 for i in mem if haplos[i]["in_cis"])})
        if not is_ref:
            k += 1
    for row in out:
        if uniprot is not None:
            row["uniprot"] = row["sequence"] == uniprot
        if ids:
            row["id"] = protein_id(row["sequence"])
    return out


def _first_diff(a: str, b: str) -> int:
    i = 0
    while i < min(len(a), len(b)) and a[i] == b[i]:
        i += 1
    return i


def _summary(r: dict) -> dict:
    s = {"genomes": len(r["genomes"]), "haplotypes": len(r["haplotypes"]), "variants": len(r["variants"]),
         "by_impact": {k: sum(1 for v in r["variants"] if v["impact"] == k) for k in IMPACTS}}
    if "proteins" in r:
        s["proteins"] = len([p for p in r["proteins"] if p["count"]])
        s["coding_sequences"] = r.get("coding_sequences", 0)
        s["reference_protein_haplotypes"] = next((p["count"] for p in r["proteins"] if p["reference"]), 0)
        s["in_cis_haplotypes"] = sum(1 for h in r["haplotypes"] if h.get("in_cis"))
    return s


# ----------------------------------------------------------------------------- the protein alignment
def _base_map(ref_len: int, edits: Sequence[Tuple[int, int, bytes]]) -> List[Optional[int]]:
    """For each base of the edited sequence, the reference base it stands for (None: inserted)."""
    out: List[Optional[int]] = []
    r = 0
    for o, dl, ins in edits:
        out.extend(range(r, o))
        out.extend(range(o, o + dl) if len(ins) == dl else [None] * len(ins))
        r = o + dl
    out.extend(range(r, ref_len))
    return out


def residue_map(ref_len: int, edits: Sequence[Tuple[int, int, bytes]], phase: int, alt_res: int, ref_res: int) -> List[Optional[int]]:
    """For each residue of an alternative protein, the reference residue it stands for, or None
    (inserted, or read in another frame): a residue whose codon's first base is a reference base at a
    codon start; strictly increasing where given."""
    bm = _base_map(ref_len, edits)
    out: List[Optional[int]] = []
    last = -1
    for j in range(alt_res):
        b = phase + 3 * j
        r = bm[b] if b < len(bm) else None
        i = None
        if r is not None and r >= phase and (r - phase) % 3 == 0:
            i = (r - phase) // 3
            if i >= ref_res or i <= last:
                i = None
        if i is not None:
            last = i
        out.append(i)
    return out


def place(rmap: Sequence[Optional[int]], ref_res: int) -> Tuple[List[Optional[int]], Dict[int, List[int]], int]:
    """Where an alternative protein's residues go among the reference residues' columns: the residue
    in each reference residue's column (None: a gap), the residues inserted after each reference residue
    (-1: before the first), and the last reference residue the protein reaches. Between two residues
    that stand for reference residues, the others fill the reference columns in order (a substitution
    in place, or a frameshifted tail), the rest are insertions or gaps."""
    col: List[Optional[int]] = [None] * ref_res
    ins: Dict[int, List[int]] = {}
    anchors = [(j, i) for j, i in enumerate(rmap) if i is not None] + [(len(rmap), ref_res)]
    pj, pi = -1, -1
    for aj, ai in anchors:
        A = list(range(pj + 1, aj))
        R = list(range(pi + 1, ai))
        for k in range(min(len(A), len(R))):
            col[R[k]] = A[k]
        if len(A) > len(R):
            ins.setdefault(R[-1] if R else pi, []).extend(A[len(R):])
        if ai < ref_res:
            col[ai] = aj
        pj, pi = aj, ai
    used = [i for i in range(ref_res) if col[i] is not None]
    reach = used[-1] if used else -1
    if ins:
        reach = max(reach, max(ins))
    return col, ins, reach


def alignment(result: dict, uniprot: Optional[str] = None) -> dict:
    """The distinct proteins aligned to the reference protein: {columns: [[kind, reference residue, k]],
    rows: [{label, cells, identity}]}: a cell is a residue, '-' (a gap) or '' (after the protein's end);
    identity is the share of reference residues matched in their columns. With `uniprot` of the
    reference's length and different from it, its row is added (residue for residue)."""
    refp = result["reference_protein"]
    R = len(refp)
    phase = result["transcript"].get("phase", 0)
    placed = []
    for p in result.get("proteins", []):
        if p["reference"] or not p["count"]:
            continue
        rep = result["haplotypes"][p["carriers"][0]]
        ee = rep.get("_ee", [])
        rmap = residue_map(max(result.get("_ext_len", 0), max([o + dl for o, dl, _ in ee] + [0])), ee, phase, len(p["sequence"]), R)
        placed.append((p, place(rmap, R)))
    width = {i: 0 for i in range(-1, R)}
    for _, (_, ins, _) in placed:
        for i, js in ins.items():
            width[i] = max(width[i], len(js))
    columns = [["ins", -1, k] for k in range(width[-1])]
    for i in range(R):
        columns.append(["ref", i, 0])
        columns.extend(["ins", i, k] for k in range(width[i]))
    rows = [{"label": "P0", "cells": [refp[c[1]] if c[0] == "ref" else "-" for c in columns], "identity": 1.0 if R else 0.0}]
    if uniprot is not None and len(uniprot) == R and uniprot != refp:
        rows.append({"label": "UniProt", "cells": [uniprot[c[1]] if c[0] == "ref" else "-" for c in columns],
                     "identity": ratio(sum(1 for a, b in zip(uniprot, refp) if a == b), R)})
    for p, (col, ins, _) in placed:
        s = p["sequence"]
        cells = []
        same = 0
        for kind, i, k in columns:
            if kind == "ref":
                j = col[i]
                cells.append(s[j] if j is not None else "-")
                if j is not None and s[j] == refp[i]:
                    same += 1
            else:
                js = ins.get(i, [])
                cells.append(s[js[k]] if k < len(js) else "-")
        last = max((c for c, x in enumerate(cells) if x != "-"), default=-1)
        cells = cells[:last + 1] + [""] * (len(cells) - last - 1)
        rows.append({"label": p["label"], "cells": cells, "identity": ratio(same, R)})
    return {"columns": columns, "rows": rows}


# ----------------------------------------------------------------------------- exports
def _gts(result: dict) -> List[List[int]]:
    """For each genome, the indices of its haplotypes (in the order listed)."""
    pos: Dict[str, List[int]] = {}
    for i, h in enumerate(result["haplotypes"]):
        pos.setdefault(h["genome"], []).append(i)
    return [pos.get(g["name"], []) for g in result["genomes"]]


def _gt(idx: Sequence[int], cs: set) -> str:
    return "|".join("1" if i in cs else "0" for i in idx) if idx else "."


def tsv(result: dict) -> str:
    """The variants, one per line: position, alleles, descriptions, terms, impact, location, positions,
    codons, amino acids, counts, and each genome's phased genotype."""
    cols = ["chrom", "pos", "ref", "alt", "hgvs_g", "hgvs_c", "hgvs_p", "consequence", "impact", "location", "cdna_pos", "cds_pos",
            "protein_pos", "amino_acids", "codons", "ac", "an", "af", "hom", "het", "hemi"]
    gts = _gts(result)
    out = ["\t".join(cols + [g["name"] for g in result["genomes"]])]
    for v in result["variants"]:
        cs = set(v["carriers"])
        row = [result["chrom"], str(v["vcf"]["pos"]), v["vcf"]["ref"], v["vcf"]["alt"], v["hgvs_g"], result["transcript"]["id"] + ":" + v["hgvs_c"],
               v.get("hgvs_p", ""), ",".join(v["terms"]), v["impact"], v["location"], v.get("cdna_pos", ""), v.get("cds_pos", ""),
               v.get("protein_pos", ""), v.get("amino_acids", ""), v.get("codons", ""), str(v["ac"]), str(v["an"]), num(v["af"]),
               str(v["hom"]), str(v["het"]), str(v["hemi"])]
        out.append("\t".join(row + [_gt(idx, cs) for idx in gts]))
    return "\n".join(out) + "\n"


VCF_ESCAPE = {"%": "%25", ";": "%3B", "=": "%3D", ",": "%2C", " ": "%20", "\t": "%09", "\n": "%0A", "\r": "%0D"}


def _enc(s: str) -> str:
    """A VCF 4.3 INFO value with its special characters percent-encoded."""
    return "".join(VCF_ESCAPE.get(c, c) for c in s)


def _vcf_bases(s: str) -> str:
    """VCF's REF and ALT bases: A, C, G, T or N (an IUPAC ambiguity code is written N)."""
    return "".join(c if c in "ACGTN" else "N" for c in s)


CSQ_FIELDS = "Allele|Consequence|IMPACT|SYMBOL|Feature|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|EXON_INTRON"


def vcf(result: dict, assembly: str = "", contig_len: Optional[int] = None, source: str = "gl1seq") -> str:
    """VCF 4.3 of the variants, with each genome's phased genotype and the consequence on the transcript
    in VEP's CSQ layout (CSQ_FIELDS)."""
    tx = result["transcript"]["id"]
    pid = result["transcript"]["protein_id"]
    sym = result["gene"]["symbol"] or result["gene"]["id"]
    lines = ["##fileformat=VCFv4.3", "##source=%s" % source]
    if assembly:
        lines.append("##reference=%s" % assembly)
    lines.append("##contig=<ID=%s%s>" % (result["chrom"], (",length=%d" % contig_len) if contig_len else ""))
    lines += ['##INFO=<ID=AC,Number=A,Type=Integer,Description="Haplotypes that carry the allele">',
              '##INFO=<ID=AN,Number=1,Type=Integer,Description="Haplotypes analysed">',
              '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency among the haplotypes analysed">',
              '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from gl1-seq. Format: %s">' % CSQ_FIELDS,
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype, phased: the genome\'s haplotype deltas">',
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(g["name"] for g in result["genomes"])]
    gts = _gts(result)
    rows = []
    for v in result["variants"]:
        ref_b, alt_b = _vcf_bases(v["vcf"]["ref"]), _vcf_bases(v["vcf"]["alt"])
        hp = v.get("hgvs_p", "")
        csq = "|".join(_enc(str(x)) for x in [alt_b, "&".join(v["terms"]), v["impact"], sym, tx, tx + ":" + v["hgvs_c"],
                                              ((pid + ":") if pid and hp else "") + hp, v.get("cdna_pos", ""), v.get("cds_pos", ""),
                                              v.get("protein_pos", ""), v.get("amino_acids", ""), v.get("codons", ""),
                                              v["location"].replace(" ", "_")])
        info = "AC=%d;AN=%d;AF=%s;CSQ=%s" % (v["ac"], v["an"], num(v["af"]), csq)
        cs = set(v["carriers"])
        rows.append((v["vcf"]["pos"], ref_b, alt_b, "%s\t%d\t.\t%s\t%s\t.\t.\t%s\tGT\t%s" % (
            result["chrom"], v["vcf"]["pos"], ref_b, alt_b, info, "\t".join(_gt(idx, cs) for idx in gts))))
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    return "\n".join(lines + [r[3] for r in rows]) + "\n"


def _carriers_text(result: dict, idx: Sequence[int], limit: int = 12) -> str:
    hs = result["haplotypes"]
    names = ["%s.%d" % (hs[i]["genome"], hs[i]["hap"]) for i in idx]
    return ",".join(names[:limit]) + (",...(%d)" % len(names) if len(names) > limit else "")


def fasta(result: dict, width: int = 60) -> str:
    """The distinct proteins, the reference's first: label, gene, transcript, carriers, change, id."""
    g, t = result["gene"], result["transcript"]
    out = []
    n = len(result["haplotypes"])
    for p in result.get("proteins", []):
        desc = "%s %s %s n=%d/%d %s%s%s" % (p["label"], g["symbol"] or g["id"], t["id"], p["count"], n, p["hgvs"],
                                          "" if p["complete"] else " no-stop", (" gl1seq=" + p["id"]) if p.get("id") else "")
        if p["carriers"]:
            desc += " carriers=" + _carriers_text(result, p["carriers"])
        out.append(">" + desc.replace("\n", " "))
        s = p["sequence"]
        out.extend(s[i:i + width] for i in range(0, len(s), width))
    return "\n".join(out) + "\n"


def aligned_fasta(result: dict, aln: Optional[dict] = None, width: int = 60) -> str:
    aln = aln or alignment(result)
    out = []
    for r in aln["rows"]:
        s = "".join(c if c else "-" for c in r["cells"])
        out.append(">" + r["label"])
        out.extend(s[i:i + width] for i in range(0, len(s), width))
    return "\n".join(out) + "\n"


STRONG = ["STA", "NEQK", "NHQK", "NDEQ", "QHRK", "MILV", "MILF", "HY", "FYW"]
WEAK = ["CSA", "ATV", "SAG", "STNK", "STPA", "SGND", "SNDEQK", "NDEQHK", "NEQHRK", "FVLIM", "HFY"]


def conservation(col: Sequence[str]) -> str:
    """Clustal's mark of a column: * identical, : strongly similar, . weakly similar."""
    s = set(col)
    if "-" in s or "" in s or not s:
        return " "
    if len(s) == 1:
        return "*"
    if any(s <= set(g) for g in STRONG):
        return ":"
    if any(s <= set(g) for g in WEAK):
        return "."
    return " "


def clustal(result: dict, aln: Optional[dict] = None, width: int = 60) -> str:
    aln = aln or alignment(result)
    rows = [(r["label"], "".join(c if c else "-" for c in r["cells"])) for r in aln["rows"]]
    L = len(rows[0][1]) if rows else 0
    pad = max([len(x) for x, _ in rows] + [4]) + 4
    out = ["CLUSTAL W (gl1-seq %s %s) multiple sequence alignment" % (result["gene"]["symbol"] or result["gene"]["id"], result["transcript"]["id"]), "", ""]
    for i in range(0, L, width):
        for lab, s in rows:
            out.append(lab.ljust(pad) + s[i:i + width])
        out.append(" " * pad + "".join(conservation([s[k] for _, s in rows]) for k in range(i, min(L, i + width))))
        out.append("")
    return "\n".join(out) + "\n"


def public(result: dict) -> dict:
    """The result without the private fields (those starting with an underscore)."""
    clean = {k: v for k, v in result.items() if not k.startswith("_")}
    clean["haplotypes"] = [{k: v for k, v in h.items() if not k.startswith("_")} for h in result["haplotypes"]]
    return clean


def to_json(result: dict) -> str:
    return json.dumps(public(result), indent=1, sort_keys=True)
