"""Genes, transcripts and proteins as layers of an assembly (gl1seq.genome.genes, prepare --genes).

On designed genes whose proteins are known (tests/genome_genes_data.py): the three annotation
dialects (Ensembl/GENCODE GTF, a UCSC-style GTF without stop codons, Ensembl GFF3) give the same
transcripts, stop codon included; translations equal the designed proteins, with selenocysteine and
the vertebrate mitochondrial code; descriptions come from GFF3, HGNC or UniProt in that order; the
gene layers, the gene index and the proteins read back from the pack as written, every protein a
protein sequence whose id is recomputed; and every designed variant has its designed consequence.
"""
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from genome_genes_data import synthetic_genes                     # noqa: E402
from gl1seq.genome import genes as GN                             # noqa: E402
from gl1seq.genome.pack import Pack                               # noqa: E402
from gl1seq.genome.prepare import prepare                         # noqa: E402
from gl1seq.genome.reader import Genomes, checked, records        # noqa: E402
from gl1seq.alphabet import normalize                             # noqa: E402
from gl1seq.tree import build as build_tree, seq_id               # noqa: E402


def expected_protein(g) -> str:
    p = g["protein"]
    if g["sec"] is not None:
        p = p[:g["sec"]] + "U" + p[g["sec"] + 1:]
    return p


class Genes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-genes-")
        cls.fx = synthetic_genes(cls.tmp)
        cls.codes = {k: normalize(v, "dna")[0] for k, v in cls.fx["refs"].items()}
        cls.out = os.path.join(cls.tmp, "out")
        cls.report = prepare(os.path.join(cls.tmp, "genes.fa"), cls.out, "Genes", [{"name": "G", "vcf": [os.path.join(cls.tmp, "genes.vcf")]}],
                             log=lambda *a: None, annotation=os.path.join(cls.tmp, "genes.gtf"), hgnc=os.path.join(cls.tmp, "hgnc.txt"),
                             uniprot=os.path.join(cls.tmp, "uniprot.fa"), annotation_meta={"release": "synthetic 1"})
        cls.pack = Pack(os.path.join(cls.out, "genome.gsqpack"))
        cls.G = Genomes(cls.pack)

    @classmethod
    def tearDownClass(cls):
        cls.pack.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def read(self, path):
        by, st = GN.read_annotation(os.path.join(self.tmp, path), self.fx["refs"].keys())
        for seq, gs in by.items():
            GN.complete_cds(gs, self.codes[seq], seq, st)
        return by, st

    def test_dialects_agree(self):
        base, _ = self.read("genes.gtf")
        for other in ("genes.ucsc.gtf", "genes.gff3"):
            by, st = self.read(other)
            for seq in base:
                a = [(g.symbol, g.strand, [(t.exons, t.cds_start, t.cds_end, t.phase, t.code) for t in g.transcripts]) for g in base[seq]]
                b = [(g.symbol, g.strand, [(t.exons, t.cds_start, t.cds_end, t.phase, t.code) for t in g.transcripts]) for g in by[seq]]
                self.assertEqual(a, b, other)
            if other == "genes.ucsc.gtf":     # no stop codon lines: taken from the reference after the CDS
                self.assertEqual(st["stop_from_sequence"], 11)

    def test_proteins_translate_as_designed(self):
        by, _ = self.read("genes.gtf")
        want = {g["name"]: g for g in self.fx["genes"]}
        n = 0
        for seq, gs in by.items():
            for g in gs:
                t = g.transcripts[0]
                w = want[g.symbol]
                self.assertEqual((g.start, g.end, g.strand), (w["start"], w["end"], w["strand"]))
                self.assertEqual(t.exons, w["exons"])
                if not w["coding"]:
                    self.assertFalse(t.coding)
                    continue
                self.assertEqual((t.cds_start, t.cds_end), w["cds_abs"])
                self.assertEqual(GN.protein(self.codes[seq], g, t), expected_protein(w), g.symbol)
                n += 1
        self.assertEqual(n, 11)
        mt = by["chrM"][0].transcripts[0]
        self.assertEqual(mt.code, 2)                       # TGA is Trp, ATA Met, AGA a stop
        p = GN.protein(self.codes["chrM"], by["chrM"][0], mt)
        self.assertEqual((p[10], p[20], p[-1]), ("W", "M", "*"))

    def test_genetic_codes(self):
        self.assertEqual(GN.code_table(1), GN.STANDARD)
        self.assertEqual(GN.code_table(2), "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG")
        self.assertEqual(GN.code_table(11), GN.STANDARD)
        codes = normalize("ATGNNNTGARTA", "dna")[0]          # RTA: ATA or GTA, Ile or Val: X
        self.assertEqual(GN.translate(codes, 1), "MX*X")
        self.assertEqual(GN.translate(normalize("YTA", "dna")[0], 1), "L")   # CTA, TTA: Leu both

    def test_layers_read_back(self):
        recs = lambda top, count: records(checked(lambda oid: self.pack.get(oid, verify=False)), top, count)
        asm = self.pack.header["assemblies"][0]
        layers = recs(bytes.fromhex(asm["layers_top"][2:]), asm["layers_count"])
        kinds = {}
        for r in layers:
            nl = r[1]
            kinds[(r[2:2 + nl].decode(), r[2 + nl])] = (int.from_bytes(r[3 + nl:11 + nl], "big"), r[11 + nl:43 + nl])
        self.assertIn(("chrG", GN.LAYER_GENES), kinds)
        self.assertIn(("chrM", GN.LAYER_GENES), kinds)
        cnt, top = kinds[("chrG", GN.LAYER_GENES)]
        genes = GN.parse_gene_layer(recs(top, cnt))
        by, _ = self.read("genes.gtf")
        self.assertEqual([(g.id, g.symbol, g.start, g.end, len(g.transcripts)) for g in genes],
                         [(g.id, g.symbol, g.start, g.end, len(g.transcripts)) for g in by["chrG"]])
        self.assertEqual([t.exons for g in genes for t in g.transcripts], [t.exons for g in by["chrG"] for t in g.transcripts])
        sec = [t for g in genes for t in g.transcripts if t.sec]
        self.assertEqual(len(sec), 1)
        self.assertEqual(sec[0].sec, [36])                  # codon 13 of GSEC
        desc = {g.symbol: g.description for g in genes}
        self.assertEqual(desc["GMIS"], "gmis gene, designed")             # HGNC
        self.assertEqual(desc["GSYN"], "Gsyn protein")                    # UniProt: GSYN is not in the HGNC table
        cnt, top = kinds[("*", GN.LAYER_GENE_INDEX)]
        meta, rows = GN.parse_index(recs(top, cnt))
        self.assertEqual(meta["release"], "synthetic 1")
        self.assertEqual(meta["genes"], 12)
        self.assertEqual([r["symbol"] for r in rows], sorted([g["name"] for g in self.fx["genes"]], key=str.upper))
        r = next(x for x in rows if x["symbol"] == "GDEL")
        cnt2, top2 = kinds[(r["sequence"], GN.LAYER_GENES)]
        layer = GN.parse_gene_layer(recs(top2, cnt2))
        k = 0
        for g in layer:
            if k == r["record"]:
                self.assertEqual(g.symbol, "GDEL")
                break
            k += 1 + len(g.transcripts)
        else:
            self.fail("the index points at no gene record")
        cnt, top = kinds[("*", GN.LAYER_PROTEINS)]
        meta, prots = GN.parse_proteins(recs(top, cnt))
        self.assertIn("CC BY 4.0", meta["sources"]["proteins"]["source"])
        self.assertEqual(len(prots), 11)
        for p in prots:
            sid = seq_id(3, p["n"], p["top"])
            from gl1seq.genome.reader import sequence
            codes = sequence(checked(lambda oid: self.pack.get(oid, verify=False)), p["top"], p["n"])
            got = "".join("-ACDEFGHIKLMNPQRSTVWYBZJUOX*"[c] for c in codes)
            w = next(g for g in self.fx["genes"] if g["name"] == p["gene"])
            want = expected_protein(w).rstrip("*")
            if p["gene"] == "GSTOP":
                self.assertNotEqual(got, want)              # the entry that differs at one residue
                self.assertEqual(sum(1 for a, b in zip(got, want) if a != b), 1)
            else:
                self.assertEqual(got, want)
            self.assertEqual(build_tree(codes, 3).id, sid)

    def test_gff3_descriptions(self):
        by, _ = self.read("genes.gff3")
        g = by["chrG"][0]
        self.assertEqual(g.description, "%s gene, designed" % g.symbol)     # URL-decoded, the [Source:...] cut

    def test_consequences(self):
        by, _ = self.read("genes.gtf")
        man = {(e["name"], e["hap"]): e for e in self.G.manifest("G")}
        got, got2 = {}, {}
        for seq, gs in by.items():
            e1 = self.G.edits(man[(seq, 1)]) if (seq, 1) in man else []      # no genotypes on chrM: the reference
            e2 = self.G.edits(man[(seq, 2)]) if (seq, 2) in man else []
            for g in gs:
                t = g.transcripts[0]
                got[g.symbol] = GN.consequence(self.codes[seq], e1, g, t)
                got2[g.symbol] = GN.consequence(self.codes[seq], e2, g, t)
                if t.coding:                   # the edits in coding coordinates rebuild hap_cds's sequence
                    for e in (e1, e2):
                        alt = GN.hap_cds(self.codes[seq], e, g, t)[0]
                        self.assertEqual(GN.apply_cds_edits(GN.cds_codes(self.codes[seq], g, t), GN.cds_edits(e, g, t)), alt, g.symbol)
        for sym, cls in self.fx["expect"].items():
            self.assertEqual(got[sym]["class"], cls, "%s: %s" % (sym, got[sym]))
        # haplotype 2: several changes in one gene, each named on its own, the worst naming the class
        for sym, (cls, n) in self.fx["expect2"].items():
            c = got2[sym]
            self.assertEqual((c["class"], len(c["changes"])), (cls, n), "%s: %s" % (sym, c))
            if n > 1:
                self.assertTrue(c["hgvs"].startswith("p.[(") and c["hgvs"].count(";") == n - 1, c["hgvs"])
            else:
                self.assertTrue(c["hgvs"].startswith("p.(") and "delins" not in c["hgvs"] or sym == "GFS", c["hgvs"])
        for sym in set(got2) - set(self.fx["expect2"]):
            self.assertEqual(got2[sym]["class"], "none", sym)
        self.assertTrue(got2["GSTOP"]["hgvs"].endswith(";(Gln20Ter)]"), got2["GSTOP"]["hgvs"])
        self.assertTrue(got2["GDUP"]["hgvs"].endswith("fsTer%s)]" % got2["GDUP"]["hgvs"].split("fsTer")[-1][:-2]), got2["GDUP"]["hgvs"])
        self.assertIn("del", got2["GSEC"]["changes"][0]["hgvs"])           # the Sec codon, moved, is still read as U
        self.assertEqual(got2["GSEC"]["changes"][1]["class"], "missense")  # two changes in one codon: one missense
        gfs = got2["GFS"]["changes"][0]                                    # a frameshift restored a codon later
        self.assertEqual(gfs["class"], "missense")
        self.assertEqual(got["GSTOP"]["hgvs"], "p.(Trp7Ter)")
        self.assertEqual(got["GDEL"]["hgvs"], "p.(Lys8del)")
        self.assertEqual(got["GDUP"]["hgvs"], "p.(Trp5dup)")
        self.assertEqual(got["GSTART"]["hgvs"], "p.(Met1?)")
        self.assertTrue(got["GMIS"]["hgvs"].startswith("p.(Arg6"))
        self.assertTrue(got["GFS"]["hgvs"].startswith("p.(") and "fs" in got["GFS"]["hgvs"])
        self.assertEqual(got["MTGENE"]["class"], "none")

    def test_report_and_plan(self):
        parts = self.report["parts"]
        for k in ("gene layers", "gene index", "proteins"):
            self.assertGreater(parts[k]["objects"], 0, k)
        self.assertEqual(self.report["genes"]["proteins"], 11)


if __name__ == "__main__":
    unittest.main()
