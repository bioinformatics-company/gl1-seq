"""Compare a gene across genomes: its variants, their consequences and frequencies, the proteins they
make and those proteins aligned (gl1seq.genome.cohort), read from a genome pack or the chain.

    python3 -m gl1seq.genome.compare --pack genome.gsqpack --gene BRCA1
    python3 -m gl1seq.genome.compare --pack genome.gsqpack --gene TP53 --format vcf -o tp53.vcf
    python3 -m gl1seq.genome.compare --rpc URL --registry 0x.. --gene CFTR --genomes HG00096,NA12878 --format json

Formats: summary (default: the gene, the distinct proteins with their carriers and the variants by
impact), json (everything, with the alignment), tsv (one variant a line, every genome's genotype),
vcf (VCF 4.3 with phased genotypes and VEP-style CSQ), fasta (the distinct proteins), aln (them
aligned, FASTA), clustal (them aligned, Clustal). --transcript picks a transcript by id or name (by
default the MANE Select, else Ensembl canonical, else the first coding one); --mode exons (default:
exons and 20 intronic bases each side), transcript or gene (its span and 5 kb each side).

Only the objects of the region are read: the reference's leaves there and, per haplotype, the delta
pages that hold its edits there (gl1seq.genome.reader.region_edits), each object checked against its
id. Comparing a gene across a thousand genomes reads a few megabytes.
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from typing import List, Optional, Sequence

from . import cohort as C
from . import genes as GN
from .reader import Genomes, ReadError

TAGS = {v: k for k, v in GN.TAG_BITS.items()}


class CompareError(ValueError):
    pass


def pick_transcript(gene: GN.Gene, want: Optional[str] = None) -> GN.Transcript:
    ts = gene.transcripts
    if not ts:
        raise CompareError("gene %s has no transcripts" % gene.symbol)
    if want:
        key = want.upper()
        hit = [t for t in ts if t.id.upper() == key or t.id.split(".")[0].upper() == key.split(".")[0] or t.name.upper() == key]
        if not hit:
            raise CompareError("gene %s has no transcript %r (it has %s)" % (gene.symbol, want, ", ".join(t.id for t in ts)))
        return hit[0]
    for bit in (GN.TAG_BITS["mane_select"], GN.TAG_BITS["ensembl_canonical"]):
        hit = [t for t in ts if t.tags & bit]
        if hit:
            return hit[0]
    return next((t for t in ts if t.coding), ts[0])


def tag_names(t: GN.Transcript) -> List[str]:
    return [name for bit, name in sorted(TAGS.items()) if t.tags & bit]


def uniprot_for(gs: Genomes, gene: GN.Gene) -> Optional[dict]:
    """The proteins layer's entry for the gene (reviewed first), with its sequence."""
    _, rows = gs.proteins()
    hit = [r for r in rows if r["gene"].upper() == gene.symbol.upper()]
    if not hit:
        return None
    hit.sort(key=lambda r: (not r["reviewed"], r["accession"]))
    r = dict(hit[0])
    r["sequence"] = gs.protein_letters(r)
    r.pop("top", None)
    return r


def haplotypes(gs: Genomes, chrom: str, lo: int, hi: int, genomes: Optional[Sequence[str]] = None, workers: int = 1) -> List[C.Hap]:
    """Every haplotype of `chrom` in the genomes (all by default), with its edits that touch [lo, hi]."""
    entries = gs.entries(chrom, list(genomes) if genomes else None)
    ploidy = {}
    for name, _ in entries:
        ploidy[name] = ploidy.get(name, 0) + 1

    def one(x):
        name, e = x
        return C.Hap(name, e["hap"], gs.edits_in(e, lo, hi), ploidy[name])
    if workers > 1:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            return list(ex.map(one, entries))
    return [one(x) for x in entries]


def compare(gs: Genomes, gene_name: str, transcript: Optional[str] = None, genomes: Optional[Sequence[str]] = None,
            mode: str = "exons", flank: int = C.REGION_FLANK, workers: int = 1, with_alignment: bool = True) -> dict:
    """The cohort analysis of one transcript of a gene across the genomes (cohort.analyse), with the
    gene's UniProt entry compared, the alignment, and what was read."""
    chrom, gene = gs.find_gene(gene_name)
    t = pick_transcript(gene, transcript)
    ivs = C.region_of(gene, t, mode, flank)
    lo, hi = min(s for s, _ in ivs), max(e for _, e in ivs)
    n = gs.length(chrom)
    haps = haplotypes(gs, chrom, lo, hi, genomes, workers)
    up = uniprot_for(gs, gene) if t.coding else None
    margin = C.MARGIN
    while True:
        reads = C.needed_reads(gene, t, [h.edits for h in haps], mode, flank, margin, length=n)
        ref = C.Pieces([(a, gs.window(chrom, a, b)) for a, b in reads], length=n)
        r = C.analyse(ref, gene, t, haps, chrom, mode, flank, uniprot=up["sequence"] if up else None)
        if not ref.hits or margin > n:
            break
        margin *= 8                      # a 3' shift ran into the edge of what was read: read more
    r["transcript"]["tag_names"] = tag_names(t)
    r["assembly"] = {"name": gs.assembly["name"], "id": gs.assembly["id"]}
    r["reference_length"] = n
    if up:
        r["uniprot"] = {k: up[k] for k in ("accession", "entry", "gene", "reviewed", "name")}
        r["uniprot"]["length"] = len(up["sequence"])
        r["uniprot"]["equals_reference"] = up["sequence"] == r["reference_protein"]
    r["read"] = {"reference_bases": sum(b - a for a, b in reads), "objects": getattr(gs.get, "reads", None)}
    if with_alignment and t.coding:
        r["_alignment"] = C.alignment(r, up["sequence"] if up else None)
    return r


def as_json(r: dict) -> str:
    out = C.public(r)
    if "_alignment" in r:
        out["alignment"] = {"columns": r["_alignment"]["columns"],
                            "rows": [{"label": x["label"], "sequence": "".join(c if c else "-" for c in x["cells"]), "identity": x["identity"]}
                                     for x in r["_alignment"]["rows"]]}
    return json.dumps(out, indent=1, sort_keys=True)


def summary(r: dict, limit: int = 40) -> str:
    g, t = r["gene"], r["transcript"]
    s = r["summary"]
    lines = ["%s %s %s:%d-%d (%s) %s" % (g["symbol"], g["id"], r["chrom"], g["start"] + 1, g["end"], g["strand"], g["description"]),
             "transcript %s %s%s, %d exons%s" % (t["id"], t["name"], (" (" + ", ".join(t["tag_names"]) + ")") if t.get("tag_names") else "", t["exons"],
                                                   (", protein %s %d aa" % (t["protein_id"], len(r["reference_protein"]))) if t["coding"] else ", non-coding"),
             "region: %s (%s), %d haplotypes of %d genomes" % (r["region"]["mode"], ", ".join("%d-%d" % (a + 1, b) for a, b in r["region"]["intervals"][:4])
                                                                + (" ..." if len(r["region"]["intervals"]) > 4 else ""), s["haplotypes"], s["genomes"]),
             "variants: %d (%s)" % (s["variants"], ", ".join("%s %d" % (k, v) for k, v in s["by_impact"].items() if v) or "none")]
    if r.get("uniprot"):
        u = r["uniprot"]
        lines.append("UniProt %s %s (%s, %d aa): %s the reference's translation" % (
            u["accession"], u["entry"], "reviewed" if u["reviewed"] else "unreviewed", u["length"], "equals" if u["equals_reference"] else "differs from"))
    if "proteins" in r:
        lines.append("")
        lines.append("proteins: %d distinct from %d coding sequences%s" % (s["proteins"], s["coding_sequences"],
                                                                              (", %d haplotypes with edits acting in cis" % s["in_cis_haplotypes"]) if s["in_cis_haplotypes"] else ""))
        for p in r["proteins"]:
            if not p["count"] and not p["reference"]:
                continue
            flags = [] if p["complete"] else ["no stop"]
            if p["uncertain"]:
                flags.append("%d at splice sites" % p["uncertain"])
            if p["in_cis"]:
                flags.append("%d in cis" % p["in_cis"])
            if p.get("uniprot"):
                flags.append("= UniProt")
            lines.append("  %-4s %6d %7.2f%%  %4d aa  %-18s %s%s" % (p["label"], p["count"], 100 * p["af"], p["length"], p["class"], p["hgvs"],
                                                                (" [" + "; ".join(flags) + "]") if flags else ""))
    if r["variants"]:
        lines.append("")
        lines.append("variants, most severe first:")
        order = sorted(r["variants"], key=lambda v: (C.IMPACTS.index(v["impact"]), C.RANK[v["terms"][0]] if v["terms"] else 99, v["pos"]))
        for v in order[:limit]:
            lines.append("  %-28s %-22s %-24s %-9s %s  AC %d/%d (%.2f%%) hom %d het %d%s" % (
                v["hgvs_g"], v["hgvs_c"], v.get("hgvs_p", ""), v["impact"], ",".join(v["terms"]), v["ac"], v["an"], 100 * v["af"],
                v["hom"], v["het"], (" hemi %d" % v["hemi"]) if v["hemi"] else ""))
        if len(order) > limit:
            lines.append("  ... %d more (--format tsv or vcf lists them all)" % (len(order) - limit))
    return "\n".join(lines) + "\n"


def render(r: dict, fmt: str) -> str:
    if fmt == "summary":
        return summary(r)
    if fmt == "json":
        return as_json(r)
    if fmt == "tsv":
        return C.tsv(r)
    if fmt == "vcf":
        return C.vcf(r, assembly=r["assembly"]["name"], contig_len=r.get("reference_length"))
    if not r["transcript"]["coding"]:
        raise CompareError("%s is non-coding: no proteins to write as %s" % (r["transcript"]["id"], fmt))
    if fmt == "fasta":
        return C.fasta(r)
    aln = r.get("_alignment") or C.alignment(r)
    if fmt == "aln":
        return C.aligned_fasta(r, aln)
    if fmt == "clustal":
        return C.clustal(r, aln)
    raise CompareError("format %r" % fmt)


FORMATS = ("summary", "json", "tsv", "vcf", "fasta", "aln", "clustal")


def open_source(pack: Optional[str] = None, rpc: Optional[str] = None, registry: Optional[str] = None,
                assembly: Optional[str] = None) -> Genomes:
    if pack:
        from .pack import Pack
        return Genomes(Pack(pack), assembly)
    if rpc and registry:
        from .chain_source import Chain, ChainPack
        return Genomes(ChainPack(Chain(rpc, registry), assembly), assembly)
    raise CompareError("a pack (--pack) or a chain (--rpc and --registry) to read from")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_argument_group("source (one of)")
    src.add_argument("--pack", help="a genome pack (prepared, or a mirror of the chain)")
    src.add_argument("--rpc", help="a node's JSON-RPC URL (with --registry)")
    src.add_argument("--registry", help="the GenomeRegistry's address")
    ap.add_argument("--assembly", help="the assembly by name or id (default: the first)")
    ap.add_argument("--gene", required=True, help="a gene symbol or Ensembl gene id")
    ap.add_argument("--transcript", help="a transcript id or name (default: MANE Select, else canonical)")
    ap.add_argument("--genomes", help="comma-separated genome names (default: every genome)")
    ap.add_argument("--mode", choices=("exons", "transcript", "gene"), default="exons")
    ap.add_argument("--flank", type=int, default=C.REGION_FLANK, help="intronic bases beyond each exon (exons mode; default 20)")
    ap.add_argument("--format", choices=FORMATS, default="summary")
    ap.add_argument("--workers", type=int, default=0, help="haplotypes read at once (default: 1 from a pack, 16 from a chain)")
    ap.add_argument("-o", "--out", default="-", help="output file (default: standard output)")
    a = ap.parse_args(argv)
    gs = None
    try:
        gs = open_source(a.pack, a.rpc, a.registry, a.assembly)
        workers = a.workers or (16 if a.rpc else 1)
        r = compare(gs, a.gene, a.transcript, a.genomes.split(",") if a.genomes else None, a.mode, a.flank, workers,
                    with_alignment=a.format in ("json", "aln", "clustal"))
        text = render(r, a.format)
    except (CompareError, ReadError, KeyError, ValueError, OSError) as e:
        print("compare: %s" % e, file=sys.stderr)
        return 1
    finally:
        if gs is not None and hasattr(gs.pack, "close"):
            gs.pack.close()
    if a.out == "-":
        sys.stdout.write(text)
    else:
        with open(a.out, "w") as f:
            f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
