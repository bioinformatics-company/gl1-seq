"""Genes, transcripts and proteins as layers of an assembly (genome/README.md, "Genes and proteins").

    read_annotation(path, names)   GTF or GFF3 (GENCODE, Ensembl, RefSeq or UCSC conversions) to genes
                                   with their transcripts, per sequence of the assembly
    read_hgnc(path)                HGNC complete set (TSV): approved names by symbol and Ensembl id
    read_uniprot(path)             UniProt FASTA: accession, entry, gene, protein name, reviewed, sequence
    gene_records(genes)            a sequence's gene layer: a gene record, then its transcript records
    index_records(meta, rows)      the assembly's gene index (by symbol), after a metadata record
    protein_records(meta, rows)    the assembly's proteins (UniProt entries as protein sequences)

Coordinates are 0-based and half-open, as everywhere in gl1-seq. A transcript's coding part is the
part of its exons inside [cds_start, cds_end), stop codon included: Ensembl and GENCODE GTF files
list the stop codon apart from the CDS, GFF3 files inside it, and where an annotation gives neither
(UCSC conversions) the codon after the CDS is taken when the reference has a stop codon there
(flag STOP_FROM_SEQUENCE). Genetic codes are NCBI's tables, written as their reassignments of the
standard code; translation reads IUPAC codes as the residue all their expansions share, else X.
"""
from __future__ import annotations

import gzip
import json
import re
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple
from urllib.parse import unquote

from ..delta import read_uvarint, uvarint

LAYER_GENES, LAYER_GENE_INDEX, LAYER_PROTEINS = 3, 4, 5
ASSEMBLY_WIDE = "*"                      # the layers-list name of a layer for the whole assembly

TAG_BITS = {"basic": 1, "mane_select": 2, "mane_plus_clinical": 4, "ensembl_canonical": 8, "ccds": 16,
            "refseq_select": 32, "appris_principal": 64, "gencode_primary": 128}
F_START_NF, F_END_NF, F_STOP_FROM_SEQUENCE, F_CODING = 1, 2, 4, 8
STRANDS = {"+": 0, "-": 1, ".": 2}
STRAND_OF = {0: "+", 1: "-", 2: "."}

# ----------------------------------------------------------------------------- genetic codes
_BASES = "TCAG"
STANDARD = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
# NCBI genetic code tables as reassignments of the standard code (table 11 differs in starts only)
REASSIGN = {
    1: {}, 11: {},
    2: {"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"},                 # vertebrate mitochondrial
    3: {"ATA": "M", "CTT": "T", "CTC": "T", "CTA": "T", "CTG": "T", "TGA": "W"},   # yeast mitochondrial
    4: {"TGA": "W"},                                                       # mold, protozoan, mycoplasma
    5: {"AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"},                 # invertebrate mitochondrial
    6: {"TAA": "Q", "TAG": "Q"},                                           # ciliate nuclear
    9: {"AAA": "N", "AGA": "S", "AGG": "S", "TGA": "W"},                 # echinoderm, flatworm mito
    10: {"TGA": "C"},                                                      # euplotid nuclear
    12: {"CTG": "S"},                                                      # alternative yeast nuclear
    13: {"AGA": "G", "AGG": "G", "ATA": "M", "TGA": "W"},                # ascidian mitochondrial
    14: {"AAA": "N", "AGA": "S", "AGG": "S", "TAA": "Y", "TGA": "W"},    # alternative flatworm mito
    16: {"TAG": "L"},                                                      # chlorophycean mitochondrial
    21: {"TGA": "W", "ATA": "M", "AGA": "S", "AGG": "S", "AAA": "N"},    # trematode mitochondrial
    22: {"TCA": "*", "TAG": "L"},                                          # Scenedesmus mitochondrial
    23: {"TTA": "*"},                                                      # Thraustochytrium mito
    24: {"AGA": "S", "AGG": "K", "TGA": "W"},                             # Rhabdopleuridae mito
    25: {"TGA": "G"},                                                      # SR1 and Gracilibacteria
    26: {"CTG": "A"},                                                      # Pachysolen nuclear
}
NUC_BIT = {"A": 1, "C": 2, "G": 4, "T": 8}


def code_table(table: int) -> str:
    """The 64 residues of NCBI table `table`, codons in TCAG order."""
    if table not in REASSIGN:
        raise ValueError("genetic code table %d is not supported (%s)" % (table, ", ".join(map(str, sorted(REASSIGN)))))
    aa = list(STANDARD)
    for codon, r in REASSIGN[table].items():
        aa[_BASES.index(codon[0]) * 16 + _BASES.index(codon[1]) * 4 + _BASES.index(codon[2])] = r
    return "".join(aa)


_LUTS: Dict[int, bytes] = {}


def codon_lut(table: int) -> bytes:
    """Residue letter (ASCII) of every triple of gl1-seq nucleotide codes: c1 << 8 | c2 << 4 | c3."""
    lut = _LUTS.get(table)
    if lut is not None:
        return lut
    t = code_table(table)
    one = {}
    for i, a in enumerate(_BASES):
        for j, b in enumerate(_BASES):
            for k, c in enumerate(_BASES):
                one[(NUC_BIT[a] << 8) | (NUC_BIT[b] << 4) | NUC_BIT[c]] = t[i * 16 + j * 4 + k]
    expand = lambda x: [b for b in (1, 2, 4, 8) if x & b]
    out = bytearray(b"X" * 4096)
    for c1 in range(1, 16):
        for c2 in range(1, 16):
            for c3 in range(1, 16):
                seen = {one[(x << 8) | (y << 4) | z] for x in expand(c1) for y in expand(c2) for z in expand(c3)}
                if len(seen) == 1:
                    out[(c1 << 8) | (c2 << 4) | c3] = ord(seen.pop())
    _LUTS[table] = bytes(out)
    return _LUTS[table]


def translate(codes: bytes, table: int = 1, exceptions: Sequence[int] = ()) -> str:
    """Residues of nucleotide codes read from their first base; `exceptions`: codon offsets read as U."""
    lut = codon_lut(table)
    aa = bytearray(lut[(codes[i] << 8) | (codes[i + 1] << 4) | codes[i + 2]] for i in range(0, len(codes) - 2, 3))
    for off in exceptions:
        if off % 3 == 0 and off // 3 < len(aa):
            aa[off // 3] = ord("U")
    return aa.decode()


COMPLEMENT = bytes([0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15])     # gl1-seq IUPAC codes


def revcomp(codes: bytes) -> bytes:
    return bytes(COMPLEMENT[c] for c in reversed(codes))


# ----------------------------------------------------------------------------- the model
@dataclass
class Transcript:
    id: str
    name: str = ""
    biotype: str = ""
    tags: int = 0
    protein_id: str = ""
    start: int = 0
    end: int = 0
    exons: List[Tuple[int, int]] = field(default_factory=list)
    cds_start: int = 0
    cds_end: int = 0                  # equal to cds_start when the transcript has no coding part
    phase: int = 0
    code: int = 1
    flags: int = 0
    sec: List[int] = field(default_factory=list)    # selenocysteine codons: offsets in the spliced CDS

    @property
    def coding(self) -> bool:
        return self.cds_end > self.cds_start

    def cds_intervals(self) -> List[Tuple[int, int]]:
        return [(max(s, self.cds_start), min(e, self.cds_end)) for s, e in self.exons
                if min(e, self.cds_end) > max(s, self.cds_start)]


@dataclass
class Gene:
    id: str
    symbol: str
    biotype: str
    description: str
    start: int
    end: int
    strand: str
    transcripts: List[Transcript] = field(default_factory=list)


def spliced(codes: bytes, intervals: Sequence[Tuple[int, int]], strand: str) -> bytes:
    """The bases of `intervals` joined in transcript order (reverse complement on the minus strand)."""
    b = b"".join(bytes(codes[s:e]) for s, e in intervals)
    return revcomp(b) if strand == "-" else b


def cds_codes(codes: bytes, gene: Gene, t: Transcript) -> bytes:
    return spliced(codes, t.cds_intervals(), gene.strand)


def protein(codes: bytes, gene: Gene, t: Transcript) -> str:
    """The transcript's translation on the reference, from its phase (stops shown as *)."""
    if not t.coding:
        return ""
    c = cds_codes(codes, gene, t)
    return translate(c[t.phase:], t.code, [o - t.phase for o in t.sec if o >= t.phase])


# ----------------------------------------------------------------------------- reading annotations
def _open(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else \
        open(path, encoding="utf-8", errors="replace")


def _gtf_attrs(s: str) -> Dict[str, List[str]]:
    out: Dict[str, List[str]] = {}
    for part in s.split(";"):
        part = part.strip()
        if not part:
            continue
        k, _, v = part.partition(" ")
        v = v.strip()
        if len(v) >= 2 and v[0] == v[-1] == '"':
            v = v[1:-1]
        out.setdefault(k, []).append(v)
    return out


def _gff_attrs(s: str) -> Dict[str, List[str]]:
    out: Dict[str, List[str]] = {}
    for part in s.split(";"):
        if not part.strip() or "=" not in part:
            continue
        k, _, v = part.strip().partition("=")
        out.setdefault(k, []).extend(unquote(x) for x in v.split(","))
    return out


def _first(a: Dict[str, List[str]], *keys: str) -> str:
    for k in keys:
        if a.get(k):
            return a[k][0]
    return ""


def name_map(names: Iterable[str]) -> Dict[str, str]:
    """Sequence names as annotations write them -> the assembly's (chr21 <-> 21, chrM <-> MT)."""
    m: Dict[str, str] = {}
    for n in names:
        m[n] = n
        if n.startswith("chr"):
            m.setdefault(n[3:], n)
            if n == "chrM":
                m.setdefault("MT", n)
        else:
            m.setdefault("chr" + n, n)
            if n == "MT":
                m.setdefault("chrM", n)
    return m


def _tag_bits(tags: Iterable[str]) -> int:
    b = 0
    for t in tags:
        k = t.strip().lower().replace(" ", "_").replace("-", "_")
        if k.startswith("appris_principal"):
            k = "appris_principal"
        b |= TAG_BITS.get(k, 0)
    return b


def _clean_description(d: str) -> str:
    return re.sub(r"\s*\[Source:[^\]]*\]\s*$", "", d).strip()


@dataclass
class _Tx:
    seq: str
    gene_key: Tuple[str, str]
    id: str
    strand: str
    name: str = ""
    biotype: str = ""
    tags: set = field(default_factory=set)
    protein_id: str = ""
    exons: List[Tuple[int, int]] = field(default_factory=list)
    cds: List[Tuple[int, int, int]] = field(default_factory=list)     # start, end, frame
    stops: List[Tuple[int, int]] = field(default_factory=list)
    other: List[Tuple[int, int]] = field(default_factory=list)        # UTRs, start codons
    sec: List[int] = field(default_factory=list)
    span: List[Optional[int]] = field(default_factory=lambda: [None, None])


TRANSCRIPT_LIKE = {"transcript", "mrna", "lnc_rna", "ncrna", "snrna", "snorna", "mirna", "rrna", "trna", "scrna", "scarna",
                   "primary_transcript", "pseudogenic_transcript", "unconfirmed_transcript", "processed_transcript",
                   "v_gene_segment", "d_gene_segment", "j_gene_segment", "c_gene_segment", "guide_rna", "antisense_rna",
                   "telomerase_rna", "vault_rna", "y_rna", "rnase_mrp_rna", "rnase_p_rna", "srp_rna", "misc_rna"}
GENE_LIKE = {"gene", "ncrna_gene", "pseudogene", "transposable_element_gene"}
PARTS = {"exon", "cds", "five_prime_utr", "three_prime_utr", "utr", "start_codon", "stop_codon", "selenocysteine"}


def read_annotation(path: str, names: Iterable[str]) -> Tuple[Dict[str, List[Gene]], dict]:
    """Genes with their transcripts, per sequence of the assembly (named as the assembly names them),
    sorted by start; and what was read and skipped."""
    nm = name_map(names)
    genes: Dict[Tuple[str, str], dict] = {}
    txs: Dict[Tuple[str, str], _Tx] = {}
    stats = {"lines": 0, "other_sequences": 0, "genes": 0, "transcripts": 0, "coding": 0,
             "cds_outside_exons": 0, "stop_from_sequence": 0}
    gff = None
    parents: Dict[str, Tuple[str, str]] = {}                 # GFF3: feature ID -> (kind, key)
    pending: List[Tuple[str, str, int, int, str, str, Dict[str, List[str]]]] = []
    with _open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                if line.startswith("##gff-version"):
                    gff = True
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            stats["lines"] += 1
            if gff is None:
                gff = "=" in c[8] and '"' not in c[8]
            seq = nm.get(c[0])
            if seq is None:
                stats["other_sequences"] += 1
                continue
            kind, s, e, strand, frame = c[2], int(c[3]) - 1, int(c[4]), c[6], c[7]
            a = _gff_attrs(c[8]) if gff else _gtf_attrs(c[8])
            if gff:
                pending.append((seq, kind, s, e, strand, frame, a))
                continue
            gid = _first(a, "gene_id")
            if not gid:
                continue
            gk = (seq, gid)
            if kind == "gene":
                genes[gk] = {"id": gid, "symbol": _first(a, "gene_name", "gene"), "biotype": _first(a, "gene_type", "gene_biotype"),
                             "description": _clean_description(_first(a, "description")), "start": s, "end": e, "strand": strand}
                continue
            genes.setdefault(gk, {"id": gid, "symbol": _first(a, "gene_name", "gene") or gid, "biotype": _first(a, "gene_type", "gene_biotype"),
                                  "description": "", "start": None, "end": None, "strand": strand, "synthetic": True})
            tid = _first(a, "transcript_id")
            if not tid:
                continue
            t = txs.get((seq, tid))
            if t is None:
                t = txs[(seq, tid)] = _Tx(seq, gk, tid, strand)
            _fill_tx(t, kind, s, e, frame, a)
    if gff:
        _read_gff(pending, genes, txs, parents)
    return _finish(genes, txs, stats), stats


def _fill_tx(t: _Tx, kind: str, s: int, e: int, frame: str, a: Dict[str, List[str]]) -> None:
    t.name = t.name or _first(a, "transcript_name", "Name")
    t.biotype = t.biotype or _first(a, "transcript_type", "transcript_biotype", "biotype")
    t.protein_id = t.protein_id or _first(a, "protein_id")
    t.tags.update(a.get("tag", []))
    k = kind.lower()
    if k == "exon":
        t.exons.append((s, e))
    elif k == "cds":
        t.cds.append((s, e, int(frame) if frame in ("0", "1", "2") else 0))
    elif k == "stop_codon":
        t.stops.append((s, e))
    elif k in ("five_prime_utr", "three_prime_utr", "utr", "start_codon"):
        t.other.append((s, e))
    elif k == "selenocysteine":
        t.sec.append(s)
    lo, hi = t.span
    t.span = [s if lo is None else min(lo, s), e if hi is None else max(hi, e)]


def _read_gff(pending, genes, txs, parents) -> None:
    by_id = {}
    for seq, kind, s, e, strand, frame, a in pending:
        fid = _first(a, "ID")
        if fid:
            by_id[fid] = (seq, kind, s, e, strand, a)
    # genes: gene-like features, and features that are the parent of a transcript-like one
    for seq, kind, s, e, strand, frame, a in pending:
        k = kind.lower()
        fid = _first(a, "ID")
        if k in GENE_LIKE and fid:
            gid = _first(a, "gene_id") or re.sub(r"^gene[:-]", "", fid)
            genes[(seq, gid)] = {"id": gid, "symbol": _first(a, "gene_name", "Name", "gene") or gid,
                                 "biotype": _first(a, "gene_type", "gene_biotype", "biotype") or ("pseudogene" if k == "pseudogene" else ""),
                                 "description": _clean_description(_first(a, "description")), "start": s, "end": e, "strand": strand}
            parents[fid] = ("gene", (seq, gid))
    for seq, kind, s, e, strand, frame, a in pending:
        k = kind.lower()
        fid = _first(a, "ID")
        par = a.get("Parent", [])
        if not fid or not par or parents.get(par[0], ("",))[0] != "gene" or k in GENE_LIKE or k in PARTS:
            continue
        gk = parents[par[0]][1]
        tid = _first(a, "transcript_id") or re.sub(r"^(transcript|rna)[:-]", "", fid)
        t = txs.setdefault((seq, tid), _Tx(seq, gk, tid, strand))
        t.biotype = t.biotype or _first(a, "transcript_type", "transcript_biotype", "biotype") or k
        t.name = t.name or _first(a, "transcript_name", "Name")
        t.tags.update(a.get("tag", []))
        parents[fid] = ("tx", (seq, tid))
    for seq, kind, s, e, strand, frame, a in pending:
        for p in a.get("Parent", []):
            kp = parents.get(p)
            if kp and kp[0] == "tx" and kind.lower() not in TRANSCRIPT_LIKE:
                _fill_tx(txs[kp[1]], kind, s, e, frame, a)


def _merge(iv: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def _finish(genes, txs, stats) -> Dict[str, List[Gene]]:
    by_gene: Dict[Tuple[str, str], List[_Tx]] = {}
    for t in txs.values():
        by_gene.setdefault(t.gene_key, []).append(t)
    out: Dict[str, List[Gene]] = {}
    for gk, g in genes.items():
        ts = by_gene.get(gk, [])
        built = []
        for t in ts:
            exons = _merge(t.exons or [(s, e) for s, e, _ in t.cds] + t.stops + t.other)
            if not exons:
                continue
            tr = Transcript(id=t.id, name=t.name, biotype=t.biotype, tags=_tag_bits(t.tags), protein_id=t.protein_id,
                            start=exons[0][0], end=exons[-1][1], exons=exons)
            low = {x.lower() for x in t.tags}
            if t.cds and "cds_start_nf" in low:
                tr.flags |= F_START_NF
            if t.cds and "cds_end_nf" in low:
                tr.flags |= F_END_NF
            if t.cds:
                cs = [(s, e) for s, e, _ in t.cds] + t.stops
                lo, hi = min(s for s, _ in cs), max(e for _, e in cs)
                if any(not any(xs <= s and e <= xe for xs, xe in exons) for s, e in cs):
                    stats["cds_outside_exons"] += 1
                else:
                    tr.cds_start, tr.cds_end = lo, hi
                    first = min(t.cds) if t.strand == "+" else max(t.cds, key=lambda x: x[1])
                    tr.phase = first[2]
                    tr.flags |= F_CODING
                    tr.stops_given = bool(t.stops)
                    tr.sec_positions = sorted(set(t.sec))
            if not tr.biotype:
                tr.biotype = "protein_coding" if tr.coding else ("non_coding" if re.match(r"^[NX]R_", t.id) else "")
            built.append(tr)
        if not built and g.get("synthetic"):
            continue
        strand = g["strand"] if g["strand"] in STRANDS else "."
        # a gene without its own line (GTF conversions) is its transcripts' span; transcripts with one
        # gene id at loci far apart (a symbol used twice) make one gene per locus
        if g.get("synthetic"):
            loci: List[List[Transcript]] = []
            for tr in sorted(built, key=lambda x: (x.start, x.end)):
                if loci and tr.start < max(x.end for x in loci[-1]):
                    loci[-1].append(tr)
                else:
                    loci.append([tr])
            groups = loci
        else:
            groups = [built]
        for grp in groups:
            gs = min([x.start for x in grp] + ([g["start"]] if g["start"] is not None and len(groups) == 1 else []))
            ge = max([x.end for x in grp] + ([g["end"]] if g["end"] is not None and len(groups) == 1 else []))
            biot = g["biotype"] or ("protein_coding" if any(x.coding for x in grp) else (grp[0].biotype if grp else ""))
            gene = Gene(id=g["id"], symbol=g["symbol"] or g["id"], biotype=biot, description=g["description"],
                        start=gs, end=ge, strand=strand, transcripts=sorted(grp, key=lambda x: (-(x.tags & 2), -(x.tags & 8), x.start, x.id)))
            out.setdefault(gk[0], []).append(gene)
    for seq in out:
        out[seq].sort(key=lambda g: (g.start, g.end, g.id))
        stats["genes"] += len(out[seq])
        for g in out[seq]:
            stats["transcripts"] += len(g.transcripts)
            stats["coding"] += sum(1 for t in g.transcripts if t.coding)
    return out


def complete_cds(genes: Sequence[Gene], codes: bytes, chrom: str, stats: dict) -> None:
    """Genetic codes (2 on a mitochondrion), selenocysteine offsets, and the stop codon where the
    annotation leaves it out and the reference has one right after the CDS."""
    mito = chrom in ("chrM", "MT", "M", "chrMT")
    for g in genes:
        for t in g.transcripts:
            if not t.coding:
                continue
            t.code = 2 if mito else 1
            ivs = t.cds_intervals()
            total = sum(e - s for s, e in ivs)
            if not getattr(t, "stops_given", False) and not t.flags & F_END_NF:
                # the three exonic bases after the CDS, in transcript order
                pos = _after(t, g.strand, 3)
                if pos is not None and len(pos) == 3:
                    cod = bytes(codes[p] for p in pos)
                    if g.strand == "-":
                        cod = bytes(COMPLEMENT[x] for x in cod)
                    if codon_lut(t.code)[(cod[0] << 8) | (cod[1] << 4) | cod[2]] == ord("*"):
                        last = translate(cds_codes(codes, g, t)[t.phase:][-3:], t.code) if total - t.phase >= 3 else ""
                        if last != "*":
                            if g.strand == "+":
                                t.cds_end = pos[-1] + 1
                            else:
                                t.cds_start = pos[-1]
                            t.flags |= F_STOP_FROM_SEQUENCE
                            stats["stop_from_sequence"] += 1
            secs = getattr(t, "sec_positions", [])
            if secs:
                ivs = t.cds_intervals()
                order = ivs if g.strand == "+" else list(reversed(ivs))
                for sp in secs:
                    first = sp if g.strand == "+" else sp + 2
                    acc = 0
                    for s, e in order:
                        if s <= first < e:
                            off = acc + ((first - s) if g.strand == "+" else (e - 1 - first))
                            t.sec.append(off)
                            break
                        acc += e - s
                t.sec = sorted(set(t.sec))


def _after(t: Transcript, strand: str, k: int) -> Optional[List[int]]:
    """The k exonic positions after the CDS end in transcript order, or None if the exons end first."""
    out: List[int] = []
    if strand == "+":
        for s, e in t.exons:
            p = max(s, t.cds_end)
            while p < e and len(out) < k:
                out.append(p)
                p += 1
    else:
        for s, e in reversed(t.exons):
            p = min(e, t.cds_start) - 1
            while p >= s and len(out) < k:
                out.append(p)
                p -= 1
    return out if len(out) == k else None


# ----------------------------------------------------------------------------- descriptions and proteins
def read_hgnc(path: str) -> Dict[str, dict]:
    """HGNC complete set (hgnc_complete_set.txt): by symbol and by Ensembl gene id, the approved name,
    HGNC id and UniProt accessions."""
    out: Dict[str, dict] = {}
    with _open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        col = {k: i for i, k in enumerate(head)}
        need = ("symbol", "name")
        if not all(k in col for k in need):
            raise ValueError("%s is not the HGNC complete set (no symbol and name columns)" % path)
        for line in f:
            c = line.rstrip("\n").split("\t")
            get = lambda k: c[col[k]] if k in col and col[k] < len(c) else ""
            e = {"hgnc": get("hgnc_id"), "name": get("name"), "uniprot": [x for x in get("uniprot_ids").strip('"').split("|") if x]}
            out[get("symbol")] = e
            if get("ensembl_gene_id"):
                out[get("ensembl_gene_id")] = e
    return out


_UP = re.compile(r"^>(sp|tr)\|([^|]+)\|(\S+)\s+(.*?)\s+OS=.*?(?:\sGN=(\S+))?(?:\s+PE=|\s*$)")


def read_uniprot(path: str) -> List[dict]:
    """UniProt FASTA entries: accession, entry name, gene, protein name, reviewed, sequence."""
    out: List[dict] = []
    cur = None
    seq: List[str] = []
    with _open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    cur["sequence"] = "".join(seq)
                    out.append(cur)
                m = _UP.match(line.rstrip())
                seq = []
                cur = None if m is None else {"reviewed": m.group(1) == "sp", "accession": m.group(2), "entry": m.group(3),
                                              "name": m.group(4), "gene": m.group(5) or ""}
            elif cur is not None:
                seq.append(line.strip())
    if cur is not None:
        cur["sequence"] = "".join(seq)
        out.append(cur)
    return out


# ----------------------------------------------------------------------------- records
def _s8(x: str) -> bytes:
    b = x.encode("utf-8")
    while len(b) > 255:
        x = x[:-1]
        b = x.encode("utf-8")
    return bytes([len(b)]) + b


def _s16(x: str, limit: int = 1000) -> bytes:
    b = x.encode("utf-8")
    while len(b) > limit:
        x = x[:-1]
        b = x.encode("utf-8")
    return len(b).to_bytes(2, "big") + b


def _u40(x: int) -> bytes:
    return x.to_bytes(5, "big")


def gene_record(g: Gene) -> bytes:
    """0x01 | start:u40 | end:u40 | strand:u8 | s8 id | s8 symbol | s8 biotype | s16 description | ntx:u16"""
    return (b"\x01" + _u40(g.start) + _u40(g.end) + bytes([STRANDS[g.strand]]) + _s8(g.id) + _s8(g.symbol) + _s8(g.biotype)
            + _s16(g.description) + len(g.transcripts).to_bytes(2, "big"))


def transcript_record(t: Transcript) -> bytes:
    """0x02 | s8 id | s8 name | s8 biotype | tags:u16 | s8 protein id | start:u40 | end:u40 | cds_start:u40 |
    cds_end:u40 | phase:u8 | code:u8 | flags:u8 | nexon:u16 | nexon x (uvarint gap, uvarint length) |
    nsec:u8 | nsec x uvarint offset"""
    b = bytearray(b"\x02" + _s8(t.id) + _s8(t.name) + _s8(t.biotype) + t.tags.to_bytes(2, "big") + _s8(t.protein_id)
                  + _u40(t.start) + _u40(t.end) + _u40(t.cds_start if t.coding else t.start) + _u40(t.cds_end if t.coding else t.start)
                  + bytes([t.phase, t.code, t.flags]) + len(t.exons).to_bytes(2, "big"))
    prev = t.start
    for s, e in t.exons:
        b += uvarint(s - prev) + uvarint(e - s)
        prev = e
    b += bytes([len(t.sec)]) + b"".join(uvarint(o) for o in t.sec)
    if len(b) > 4096:
        raise ValueError("transcript %s: a record of %d bytes (more than 4,096)" % (t.id, len(b)))
    return bytes(b)


def gene_records(genes: Sequence[Gene]) -> List[bytes]:
    out: List[bytes] = []
    for g in genes:
        out.append(gene_record(g))
        out += [transcript_record(t) for t in g.transcripts]
    return out


def meta_record(meta: dict) -> bytes:
    return b"\x00" + json.dumps(meta, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")


def index_records(meta: dict, rows: Sequence[Tuple[str, str, int, int, str, int]]) -> List[bytes]:
    """The gene index: a metadata record, then per gene (by symbol, case-folded):
    0x01 | s8 symbol | s8 sequence | start:u40 | end:u40 | s8 gene id | record:u32 (its gene record in
    that sequence's gene layer)"""
    recs = [meta_record(meta)]
    for sym, seq, s, e, gid, rec in sorted(rows, key=lambda r: (r[0].upper(), r[1], r[2], r[4])):
        recs.append(b"\x01" + _s8(sym) + _s8(seq) + _u40(s) + _u40(e) + _s8(gid) + rec.to_bytes(4, "big"))
    return recs


def protein_records(meta: dict, rows: Sequence[dict]) -> List[bytes]:
    """The proteins: a metadata record, then per entry (by gene, reviewed first):
    0x01 | s8 accession | s8 entry | s8 gene | reviewed:u8 | s16 name | n:u32 | top:32 (its protein
    sequence tree; id = K(0x02 | 3 | 0x03 | n | top))"""
    recs = [meta_record(meta)]
    for r in sorted(rows, key=lambda r: (r["gene"].upper(), not r["reviewed"], r["accession"])):
        recs.append(b"\x01" + _s8(r["accession"]) + _s8(r["entry"]) + _s8(r["gene"]) + bytes([1 if r["reviewed"] else 0])
                    + _s16(r["name"], 500) + r["n"].to_bytes(4, "big") + r["top"])
    return recs


# ----------------------------------------------------------------------------- parsing them back
class _R:
    def __init__(self, b: bytes, i: int = 0):
        self.b, self.i = b, i

    def u(self, n: int) -> int:
        if self.i + n > len(self.b):
            raise ValueError("record ends early")
        v = int.from_bytes(self.b[self.i:self.i + n], "big")
        self.i += n
        return v

    def s(self, n: int = 1) -> str:
        ln = self.u(n)
        if self.i + ln > len(self.b):
            raise ValueError("record ends early")
        v = self.b[self.i:self.i + ln].decode("utf-8")
        self.i += ln
        return v

    def v(self) -> int:
        x, self.i = read_uvarint(self.b, self.i)
        return x

    def end(self) -> None:
        if self.i != len(self.b):
            raise ValueError("%d bytes after the record's fields" % (len(self.b) - self.i))


def parse_gene_layer(records: Sequence[bytes]) -> List[Gene]:
    genes: List[Gene] = []
    want = 0
    for r in records:
        if r[:1] == b"\x01":
            if want:
                raise ValueError("gene %s: %d transcript records missing" % (genes[-1].id, want))
            x = _R(r, 1)
            start, end, strand = x.u(5), x.u(5), STRAND_OF.get(x.u(1), ".")
            g = Gene(id=x.s(), symbol=x.s(), biotype=x.s(), description=x.s(2), start=start, end=end, strand=strand)
            want = x.u(2)
            x.end()
            genes.append(g)
        elif r[:1] == b"\x02":
            if not want:
                raise ValueError("a transcript record without its gene")
            x = _R(r, 1)
            t = Transcript(id=x.s(), name=x.s(), biotype=x.s(), tags=x.u(2), protein_id=x.s())
            t.start, t.end, t.cds_start, t.cds_end = x.u(5), x.u(5), x.u(5), x.u(5)
            t.phase, t.code, t.flags = x.u(1), x.u(1), x.u(1)
            prev = t.start
            for _ in range(x.u(2)):
                gap, ln = x.v(), x.v()
                t.exons.append((prev + gap, prev + gap + ln))
                prev += gap + ln
            t.sec = [x.v() for _ in range(x.u(1))]
            x.end()
            genes[-1].transcripts.append(t)
            want -= 1
        else:
            raise ValueError("a gene layer record of kind %d" % r[0])
    if want:
        raise ValueError("the gene layer ends inside a gene")
    return genes


def parse_meta(r: bytes) -> dict:
    if r[:1] != b"\x00":
        raise ValueError("the first record is not the layer's metadata")
    return json.loads(r[1:].decode("utf-8"))


def parse_index(records: Sequence[bytes]) -> Tuple[dict, List[dict]]:
    meta = parse_meta(records[0])
    out = []
    for r in records[1:]:
        x = _R(r, 1)
        out.append({"symbol": x.s(), "sequence": x.s(), "start": x.u(5), "end": x.u(5), "gene": x.s(), "record": x.u(4)})
        x.end()
    return meta, out


def parse_proteins(records: Sequence[bytes]) -> Tuple[dict, List[dict]]:
    meta = parse_meta(records[0])
    out = []
    for r in records[1:]:
        x = _R(r, 1)
        e = {"accession": x.s(), "entry": x.s(), "gene": x.s(), "reviewed": bool(x.u(1)), "name": x.s(2), "n": x.u(4)}
        e["top"] = x.b[x.i:x.i + 32]
        x.i += 32
        x.end()
        out.append(e)
    return meta, out


# ----------------------------------------------------------------------------- variants in transcripts
AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
       "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
       "Y": "Tyr", "V": "Val", "U": "Sec", "O": "Pyl", "X": "Xaa", "*": "Ter", "B": "Asx", "Z": "Glx", "J": "Xle"}


def splice_sites(t: Transcript) -> List[Tuple[int, int]]:
    """The two intronic bases at each internal exon boundary (donor and acceptor sites)."""
    out = []
    for k in range(len(t.exons) - 1):
        e, s2 = t.exons[k][1], t.exons[k + 1][0]
        out.append((e, min(e + 2, s2)))
        out.append((max(s2 - 2, e), s2))
    return out


def hap_cds(ref: bytes, edits, gene: Gene, t: Transcript) -> Tuple[bytes, int, int]:
    """The transcript's coding bases on a haplotype, in transcript order: (codes, splice, across).
    Edits inside a coding interval are applied (an insertion only strictly inside it); `splice`
    counts edits on the two intronic bases of an exon boundary, `across` those that cross the edge
    of a coding interval, which are left out (how they splice is not known from the sequence)."""
    ivs = t.cds_intervals()
    sites = splice_sites(t)
    lo, hi = (ivs[0][0] - 2, ivs[-1][1] + 2) if ivs else (0, 0)
    near = [ed for ed in edits if ed.pos + ed.dellen >= lo and ed.pos <= hi]
    splice = sum(1 for ed in near if any((x <= ed.pos <= y) if ed.dellen == 0 else (ed.pos < y and ed.pos + ed.dellen > x)
                                         for x, y in sites))
    across = 0
    parts = []
    for s, e in ivs:
        seg = bytearray()
        p = s
        for ed in near:
            a, b = ed.pos, ed.pos + ed.dellen
            if (ed.dellen > 0 and s <= a and b <= e) or (ed.dellen == 0 and s < a < e):
                seg += ref[p:a]
                seg += ed.ins
                p = b
            elif ed.dellen > 0 and a < e and b > s:
                across += 1
        seg += ref[p:e]
        parts.append(bytes(seg))
    c = b"".join(parts)
    return (revcomp(c) if gene.strand == "-" else c), splice, across


def _a3(x: str) -> str:
    return AA3.get(x, "Xaa")


def protein_change(ref_cds: bytes, alt_cds: bytes, phase: int, table: int, sec: Sequence[int] = (),
                   sec_alt: Optional[Sequence[int]] = None) -> dict:
    """The protein-level consequence of one change of the coding bases (one group of edits,
    `protein_events`): a class and an HGVS-style description (p.(Arg175His), p.(Gln12Ter),
    p.(Pro72ArgfsTer9), p.(Lys10del), p.(Lys3dup), p.(=)); `pos` is the first residue changed
    (1-based). `sec_alt`: the selenocysteine offsets in the alternative coding sequence."""
    if alt_cds == ref_cds:
        return {"class": "same", "hgvs": "p.(=)", "pos": 0}
    ex = [o - phase for o in sec if o >= phase]
    ex_alt = ex if sec_alt is None else [o - phase for o in sec_alt if o >= phase]
    rp, ap = translate(ref_cds[phase:], table, ex), translate(alt_cds[phase:], table, ex_alt)
    if rp == ap:
        return {"class": "synonymous", "hgvs": "p.(=)", "pos": 0}
    i = 0
    while i < min(len(rp), len(ap)) and rp[i] == ap[i]:
        i += 1
    if i == 0 and rp[:1] == "M":
        return {"class": "start_lost", "hgvs": "p.(Met1?)", "pos": 1}
    if i >= len(rp):                       # the reference protein ends first (no stop in its CDS)
        return {"class": "protein_altering", "hgvs": "p.(?)", "pos": i + 1}
    r = rp[i]
    if (len(alt_cds) - len(ref_cds)) % 3:
        if i < len(ap) and ap[i] == "*":
            return {"class": "frameshift", "hgvs": "p.(%s%dTer)" % (_a3(r), i + 1), "pos": i + 1}
        q = ap.find("*", i)
        tail = ("Ter%d" % (q - i + 1)) if q >= 0 else "Ter?"
        return {"class": "frameshift", "hgvs": "p.(%s%d%sfs%s)" % (_a3(r), i + 1, _a3(ap[i]) if i < len(ap) else "", tail), "pos": i + 1}
    if i < len(ap) and ap[i] == "*":
        return {"class": "stop_gained", "hgvs": "p.(%s%dTer)" % (_a3(r), i + 1), "pos": i + 1}
    if r == "*":
        q = ap.find("*", i)
        return {"class": "stop_lost", "hgvs": "p.(Ter%d%sextTer%s)" % (i + 1, _a3(ap[i]) if i < len(ap) else "", (q - i) if q >= 0 else "?"),
                "pos": i + 1}
    rs, as_ = rp.split("*")[0], ap.split("*")[0]
    if len(rs) == len(as_):
        diffs = [k for k in range(len(rs)) if rs[k] != as_[k]]
        if not diffs:
            return {"class": "synonymous", "hgvs": "p.(=)", "pos": 0}
        k0, k1 = diffs[0], diffs[-1]
        if k0 == k1:
            return {"class": "missense", "hgvs": "p.(%s%d%s)" % (_a3(rs[k0]), k0 + 1, _a3(as_[k0])), "pos": k0 + 1}
        return {"class": "missense", "hgvs": "p.(%s%d_%s%ddelins%s)" % (_a3(rs[k0]), k0 + 1, _a3(rs[k1]), k1 + 1,
                                                                       "".join(_a3(x) for x in as_[k0:k1 + 1])), "pos": k0 + 1}
    j = 0                                   # in frame: the shortest differing middle, as far 3' as it goes
    while j < min(len(rs), len(as_)) - i and rs[len(rs) - 1 - j] == as_[len(as_) - 1 - j]:
        j += 1
    rmid, amid = rs[i:len(rs) - j], as_[i:len(as_) - j]
    if not amid:
        d = "%s%d" % (_a3(rs[i]), i + 1) + ("" if len(rmid) == 1 else "_%s%d" % (_a3(rs[i + len(rmid) - 1]), i + len(rmid)))
        return {"class": "inframe_deletion", "hgvs": "p.(%sdel)" % d, "pos": i + 1}
    if not rmid:
        n = len(amid)
        if i >= n and rs[i - n:i] == amid:
            d = "%s%d" % (_a3(rs[i - n]), i - n + 1) + ("" if n == 1 else "_%s%d" % (_a3(rs[i - 1]), i))
            return {"class": "inframe_insertion", "hgvs": "p.(%sdup)" % d, "pos": i - n + 1}
        if i == 0:
            return {"class": "inframe_insertion", "hgvs": "p.(?)", "pos": 1}
        return {"class": "inframe_insertion", "hgvs": "p.(%s%d_%s%dins%s)" % (_a3(rs[i - 1]), i, _a3(rs[i]) if i < len(rs) else "Ter", i + 1,
                                                                               "".join(_a3(x) for x in amid)), "pos": i + 1}
    return {"class": "inframe_indel", "hgvs": "p.(%s%d_%s%ddelins%s)" % (_a3(rs[i]), i + 1, _a3(rs[i + len(rmid) - 1]), i + len(rmid),
                                                                         "".join(_a3(x) for x in amid)), "pos": i + 1}


# how much a class changes the protein (the worst change of a haplotype names its class)
SEVERITY = {"stop_gained": 9, "frameshift": 9, "start_lost": 8, "stop_lost": 8, "splice": 7, "inframe_indel": 6,
            "inframe_deletion": 6, "inframe_insertion": 6, "protein_altering": 5, "missense": 5, "synonymous": 2,
            "utr": 1, "non_coding_exon": 1, "none": 0}
ENDS_PROTEIN = ("stop_gained", "frameshift", "start_lost")


def cds_edits(edits, gene: Gene, t: Transcript) -> List[Tuple[int, int, bytes]]:
    """The edits hap_cds applies, in coding-sequence coordinates (transcript order, 0 at the first
    coding base, phase included): [(offset, deleted length, inserted codes)], inserted codes reverse
    complemented on the minus strand."""
    ivs = t.cds_intervals()
    lo, hi = (ivs[0][0] - 2, ivs[-1][1] + 2) if ivs else (0, 0)
    near = [ed for ed in edits if ed.pos + ed.dellen >= lo and ed.pos <= hi]
    total = sum(e - s for s, e in ivs)
    out = []
    acc = 0                                   # coding bases before this interval, in genomic order
    for s, e in ivs:
        for ed in near:
            a, b = ed.pos, ed.pos + ed.dellen
            if (ed.dellen > 0 and s <= a and b <= e) or (ed.dellen == 0 and s < a < e):
                if gene.strand == "-":
                    out.append((total - (acc + (b - s)), ed.dellen, revcomp(ed.ins)))
                else:
                    out.append((acc + (a - s), ed.dellen, bytes(ed.ins)))
        acc += e - s
    out.sort(key=lambda x: (x[0], x[1]))
    return out


def apply_cds_edits(cds: bytes, edits: Sequence[Tuple[int, int, bytes]]) -> bytes:
    out, last = bytearray(), 0
    for o, dl, ins in edits:
        out += cds[last:o]
        out += ins
        last = o + dl
    out += cds[last:]
    return bytes(out)


def edit_groups(edits: Sequence[Tuple[int, int, bytes]], phase: int) -> List[List[Tuple[int, int, bytes]]]:
    """Edits in coding-sequence order, grouped into changes that act together: an edit joins the
    group before it while the reading frame is shifted, or when it touches a codon the group touches
    (an insertion touches the codons on both sides of it). Each group but the last restores the frame."""
    groups: List[list] = []
    shift, top = 0, None
    for o, dl, ins in edits:
        a = o - phase
        lo = (a - 1) // 3 if dl == 0 else a // 3
        hi = (a + max(dl, 1) - 1) // 3
        if groups and (shift % 3 or lo <= top):
            groups[-1].append((o, dl, ins))
            top = max(top, hi)
        else:
            groups.append([(o, dl, ins)])
            top = hi
        shift += len(ins) - dl
    return groups


def _sec_after(sec: Sequence[int], group) -> List[int]:
    """Selenocysteine offsets moved by a group's edits; a codon the group changes is read as it reads."""
    out = []
    for o in sec:
        if any((dl > 0 and p < o + 3 and p + dl > o) or (dl == 0 and o < p < o + 3) for p, dl, _ in group):
            continue
        out.append(o + sum(len(ins) - dl for p, dl, ins in group if p + dl <= o and (p < o or dl == 0)))
    return out


def protein_events(ref_cds: bytes, edits: Sequence[Tuple[int, int, bytes]], phase: int, table: int, sec: Sequence[int] = ()) -> dict:
    """What a haplotype's coding edits do to the protein, change by change: each group of edits
    (edit_groups) is applied alone to the reference's coding sequence and named (protein_change),
    in order, up to the first that ends the protein (a stop gained, a frameshift, a start lost).
    The class is the worst change's; the description is the change's, or HGVS's list of changes in
    cis, p.[(Glu134Gln);(Pro732Leu)]; `changes` lists each change; `pos` is the first one's residue."""
    if not edits:
        return {"class": "same", "hgvs": "p.(=)", "pos": 0, "changes": []}
    changes = []
    for grp in edit_groups(edits, phase):
        c = protein_change(ref_cds, apply_cds_edits(ref_cds, grp), phase, table, sec, _sec_after(sec, grp))
        if c["class"] in ("same", "synonymous"):
            continue
        changes.append(c)
        if c["class"] in ENDS_PROTEIN:
            break
    if not changes:
        same = apply_cds_edits(ref_cds, edits) == ref_cds
        return {"class": "same" if same else "synonymous", "hgvs": "p.(=)", "pos": 0, "changes": []}
    worst = changes[0]
    for c in changes[1:]:
        if SEVERITY.get(c["class"], 0) > SEVERITY.get(worst["class"], 0):
            worst = c
    hgvs = changes[0]["hgvs"] if len(changes) == 1 else "p.[" + ";".join(c["hgvs"][2:] for c in changes) + "]"
    return {"class": worst["class"], "hgvs": hgvs, "pos": changes[0]["pos"], "changes": changes}


def consequence(ref: bytes, edits, gene: Gene, t: Transcript) -> dict:
    """What a haplotype's edits (sorted, gl1seq.delta.Edit) do to one transcript. Classes: none (no
    edit on its exons or splice sites), utr, synonymous, missense, stop_gained, stop_lost, start_lost,
    frameshift, inframe_deletion, inframe_insertion, inframe_indel, protein_altering, splice (an edit
    on a splice site or across a coding exon's edge, the protein otherwise unchanged), non_coding_exon."""
    lo, hi = t.start - 2, t.end + 2
    near = [e for e in edits if e.pos + e.dellen >= lo and e.pos <= hi]
    on_exon = any((e.pos < xe and e.pos + max(e.dellen, 1) > xs) for e in near for xs, xe in t.exons)
    sites = splice_sites(t)
    on_site = any(((x <= e.pos <= y) if e.dellen == 0 else (e.pos < y and e.pos + e.dellen > x)) for e in near for x, y in sites)
    if not t.coding:
        if on_exon:
            return {"class": "non_coding_exon", "hgvs": "", "pos": 0, "splice": int(on_site)}
        return {"class": "splice" if on_site else "none", "hgvs": "", "pos": 0, "splice": int(on_site)}
    _, splice, across = hap_cds(ref, near, gene, t)
    pc = protein_events(cds_codes(ref, gene, t), cds_edits(near, gene, t), t.phase, t.code, t.sec)
    pc["splice"], pc["across"] = splice, across
    if pc["class"] in ("same", "synonymous") and (splice or across):
        pc["class"] = "splice"
    elif pc["class"] == "same":
        pc["class"] = "utr" if on_exon else "none"
    return pc
