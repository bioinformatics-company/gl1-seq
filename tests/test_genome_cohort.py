"""5.8: one transcript across many genomes (gl1seq/genome/cohort.py). A three-exon transcript designed
base by base, with every expected description written out: HGVS c./g./p. (substitutions, del, dup,
ins, delins, inv, intronic and UTR positions, frameshifts and extensions read into the 3' UTR), VEP's
consequence terms and impacts (with its splice exclusions), codons, amino acids and positions. The
same transcript mirrored onto the minus strand must give the same transcript-relative annotation for
the mirrored edits. Then a cohort: carriers, allele counts and frequencies, genotypes, distinct
proteins and coding sequences, edits acting in cis, the protein alignment, and the exports."""
import os
import random
import re
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from gl1seq.delta import Edit  # noqa: E402
from gl1seq.genome import cohort as C  # noqa: E402
from gl1seq.genome import genes as GN  # noqa: E402

NUC = C.NUC
COMPL = {"A": "T", "C": "G", "G": "C", "T": "A"}
CODE1 = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def codes(s: str) -> bytes:
    return bytes(NUC.index(c) for c in s)


def rcs(s: str) -> str:
    return "".join(COMPL[c] for c in reversed(s))


def translate(s: str) -> str:
    return "".join(CODE1[s[i:i + 3]] for i in range(0, len(s) - 2, 3))


# ----------------------------------------------------------------------------- the designed transcript
CODONS = ["ATG", "GCT", "GAA", "AAA", "AAG", "TGG", "CTG", "CGT", "GAT", "GAT", "TCT", "CAG", "GGC", "ACC", "GTC",
          "CCA", "GAG", "CTC", "ATC", "TTC", "GGA", "AAC", "TAC", "CAC", "GCC", "GAC", "ATG", "TGC", "CGC", "AGC",
          "GTG", "CTT", "GGT", "CCG", "ACA", "GAC", "TTG", "GCA", "AAT", "GTT", "CAG", "TAA"]
CDS = "".join(CODONS)
PROTEIN = translate(CDS)[:-1]
UTR5 = "GCTTCGCAGTCGATCCGACC"


def design():
    """Letters of a 600-base reference and its plus-strand transcript:
        [0, 100)    filler                       [100, 160) exon 1: 5' UTR (20), c.1-40
        [160, 260)  intron 1 (GTAAGT ... CTTTTCCTCTTTCCAG)
        [260, 320)  exon 2: c.41-100            [320, 420) intron 2
        [420, 500)  exon 3: c.101-126, 3' UTR (54; GCA TTC CGA TGA first)
        [500, 600)  filler"""
    R = random.Random(11)

    def rnd(n):
        out = ""
        while len(out) < n:
            c = R.choice("ACGT")
            if len(out) >= 2 and out[-1] == out[-2] == c:
                continue                          # no runs of three: no accidental 3' shifts
            out += c
        return out
    utr3 = "GCATTCCGATGA" + rnd(42)
    intron1 = "GTAAGT" + "CT" + rnd(76) + "CTTTTCCTCTTTCCAG"
    intron2 = "GTGAGT" + rnd(78) + "TCTCTTTTCCCTGCAG"
    exon1 = UTR5 + CDS[:40]
    exon2 = CDS[40:100]
    exon3 = CDS[100:] + utr3
    s = rnd(100) + exon1 + intron1 + exon2 + intron2 + exon3 + rnd(100)
    assert len(s) == 600 and len(exon1) == 60 and len(intron1) == 100 and len(exon3) == 80
    return s, utr3


SEQ, UTR3 = design()
N = len(SEQ)


def plus_gene(biotype="protein_coding", coding=True):
    t = GN.Transcript(id="TX1", name="GP-201", biotype=biotype, protein_id="PX1" if coding else "", start=100, end=500,
                      exons=[(100, 160), (260, 320), (420, 500)], cds_start=120 if coding else 0, cds_end=446 if coding else 0)
    g = GN.Gene(id="G1", symbol="GP", biotype=biotype, description="designed", start=100, end=500, strand="+", transcripts=[t])
    return g, t


def minus_gene(biotype="protein_coding"):
    t = GN.Transcript(id="TX1", name="GP-201", biotype=biotype, protein_id="PX1", start=N - 500, end=N - 100,
                      exons=sorted((N - b, N - a) for a, b in [(100, 160), (260, 320), (420, 500)]), cds_start=N - 446, cds_end=N - 120)
    g = GN.Gene(id="G1", symbol="GP", biotype=biotype, description="designed", start=N - 500, end=N - 100, strand="-", transcripts=[t])
    return g, t


REF_P = C.Ref(codes(SEQ), 0, N)
REF_M = C.Ref(codes(rcs(SEQ)), 0, N)


def mirror(e: Edit) -> Edit:
    """The same change on the reverse complement of the reference."""
    return Edit(N - e.pos - e.dellen, e.dellen, codes(rcs(C.letters(e.ins))))


def E(pos, dl, ins=""):
    return Edit(pos, dl, codes(ins))


def mrna(edit_tx=None) -> str:
    """The plus transcript's spliced letters, with an optional change in transcript coordinates
    (offset in the mRNA, deleted length, inserted letters)."""
    m = "".join(SEQ[s:e] for s, e in [(100, 160), (260, 320), (420, 500)])
    if edit_tx:
        o, dl, ins = edit_tx
        m = m[:o] + ins + m[o + dl:]
    return m


def tail_after(edit_tx, first_changed):
    """An independent oracle for a frameshift: the protein read from c.1 of the edited mRNA, and the
    HGVS count of its new stop (the first changed residue counted as 1)."""
    m = mrna(edit_tx)[20:]
    aa = ""
    for i in range(0, len(m) - 2, 3):
        x = CODE1[m[i:i + 3]]
        if x == "*":
            return aa, len(aa) - first_changed + 2
        aa += x
    return aa, None


# c. position -> genomic position on the plus strand
def g(c: int) -> int:
    return 119 + c if c <= 40 else (219 + c if c <= 100 else 319 + c)


class Geometry(unittest.TestCase):
    def test_design(self):
        self.assertEqual(PROTEIN, "MAEKKWLRDDSQGTVPELIFGNYHADMCRSVLGPTDLANVQ")
        gene, t = plus_gene()
        self.assertEqual(GN.protein(codes(SEQ), gene, t), PROTEIN + "*")
        gm, tm = minus_gene()
        self.assertEqual(GN.protein(codes(rcs(SEQ)), gm, tm), PROTEIN + "*")
        for c in (1, 23, 40, 41, 100, 101, 124):
            self.assertEqual(SEQ[g(c)], CDS[c - 1])

    def test_positions(self):
        m = C.TxMap(*plus_gene())
        self.assertEqual([m.pos_text(x) for x in (100, 119, 120, 159, 160, 209, 210, 259, 260, 445, 446, 499, 500, 99, 90)],
                         ["-20", "-1", "1", "40", "40+1", "40+50", "41-50", "41-1", "41", "126", "*1", "*54", "*55", "-21", "-30"])
        self.assertEqual(m.label(130), "exon 1/3")
        self.assertEqual(m.label(200), "intron 1/2")
        self.assertEqual(m.label(50), "upstream")
        mm = C.TxMap(*minus_gene())
        for x in (100, 119, 120, 159, 160, 209, 210, 259, 260, 445, 446, 499, 500, 99, 90):
            self.assertEqual(mm.pos_text(N - 1 - x), m.pos_text(x))
        nc = C.TxMap(*plus_gene(biotype="lncRNA", coding=False))
        self.assertEqual([nc.pos_text(x) for x in (100, 159, 189, 270, 499, 500, 99)], ["1", "60", "60+30", "71", "200", "*1", "-1"])


# expected annotations of single variants on the plus transcript (the delta's left-normalized edit)
def cases():
    b = SEQ
    return [
        ("missense", E(g(23), 1, "A"), {"hgvs_c": "c.23G>A", "location": "exon 1/3", "terms": ["missense_variant"], "impact": "MODERATE",
                                        "hgvs_p": "p.(Arg8His)", "codons": "cGt/cAt", "amino_acids": "R/H", "protein_pos": "8",
                                        "cds_pos": "23", "cdna_pos": "43"}, "chrT:g.143G>A", (143, "G", "A")),
        ("synonymous", E(g(21), 1, "A"), {"hgvs_c": "c.21G>A", "location": "exon 1/3", "terms": ["synonymous_variant"], "impact": "LOW",
                                          "hgvs_p": "p.(Leu7=)", "codons": "ctG/ctA", "amino_acids": "L", "protein_pos": "7",
                                          "cds_pos": "21", "cdna_pos": "41"}, "chrT:g.141G>A", (141, "G", "A")),
        ("stop gained", E(g(34), 1, "T"), {"hgvs_c": "c.34C>T", "location": "exon 1/3", "terms": ["stop_gained"], "impact": "HIGH",
                                           "hgvs_p": "p.(Gln12Ter)", "codons": "Cag/Tag", "amino_acids": "Q/*", "protein_pos": "12",
                                           "cds_pos": "34", "cdna_pos": "54"}, "chrT:g.154C>T", (154, "C", "T")),
        ("frameshift del", E(g(8), 1), {"hgvs_c": "c.14del", "location": "exon 1/3", "terms": ["frameshift_variant"], "impact": "HIGH",
                                        "hgvs_p": "p.(Lys5SerfsTer%d)" % tail_after((20 + 7, 1, ""), 5)[1], "codons": "gAa/ga",
                                        "amino_acids": "E/X", "protein_pos": "3", "cds_pos": "8", "cdna_pos": "28"},
         "chrT:g.134del", (127, "GA", "G")),
        ("frameshift dup", E(g(8), 0, "A"), {"hgvs_c": "c.14dup", "location": "exon 1/3", "terms": ["frameshift_variant"], "impact": "HIGH",
                                             "hgvs_p": "p.(Trp6ValfsTer%d)" % tail_after((20 + 7, 0, "A"), 6)[1], "codons": "gaa/gAaa",
                                             "amino_acids": "E/EX", "protein_pos": "3", "cds_pos": "7-8", "cdna_pos": "27-28"},
         "chrT:g.134dup", (127, "G", "GA")),
        ("in-frame insertion", E(g(22), 0, "GGA"), {"hgvs_c": "c.21_22insGGA", "location": "exon 1/3", "terms": ["inframe_insertion"],
                                                    "impact": "MODERATE", "hgvs_p": "p.(Leu7_Arg8insGly)", "codons": "-/GGA",
                                                    "amino_acids": "-/G", "protein_pos": "7-8", "cds_pos": "21-22", "cdna_pos": "41-42"},
         "chrT:g.141_142insGGA", (141, "G", "GGGA")),
        ("in-frame deletion", E(g(24), 3), {"hgvs_c": "c.28_30del", "location": "exon 1/3", "terms": ["inframe_deletion"], "impact": "MODERATE",
                                            "hgvs_p": "p.(Asp10del)", "codons": "cgTGAt/cgt", "amino_acids": "RD/R", "protein_pos": "8-9",
                                            "cds_pos": "24-26", "cdna_pos": "44-46"}, "chrT:g.148_150del", (143, "GTGA", "G")),
        ("mnv", E(g(23), 2, "AA"), {"hgvs_c": "c.23_24delinsAA", "location": "exon 1/3", "terms": ["missense_variant"], "impact": "MODERATE",
                                    "hgvs_p": "p.(Arg8Gln)", "codons": "cGT/cAA", "amino_acids": "R/Q", "protein_pos": "8",
                                    "cds_pos": "23-24", "cdna_pos": "43-44"}, "chrT:g.143_144delinsAA", (143, "GT", "AA")),
        ("two-base inversion", E(g(23), 2, "AC"), {"hgvs_c": "c.23_24inv", "location": "exon 1/3", "terms": ["missense_variant"],
                                                   "impact": "MODERATE", "hgvs_p": "p.(Arg8His)", "codons": "cGT/cAC", "amino_acids": "R/H",
                                                   "protein_pos": "8", "cds_pos": "23-24", "cdna_pos": "43-44"}, "chrT:g.143_144inv", None),
        ("inversion", E(g(25), 4, "CATC"), {"hgvs_c": "c.25_28inv", "location": "exon 1/3", "terms": ["missense_variant"], "impact": "MODERATE",
                                            "hgvs_p": "p.(Asp9_Asp10delinsHisHis)", "codons": "GATGat/CATCat", "amino_acids": "DD/HH",
                                            "protein_pos": "9-10", "cds_pos": "25-28", "cdna_pos": "45-48"}, "chrT:g.145_148inv", (145, "GATG", "CATC")),
        ("stop lost", E(g(124), 1, "C"), {"hgvs_c": "c.124T>C", "location": "exon 3/3", "terms": ["stop_lost"], "impact": "HIGH",
                                          "hgvs_p": "p.(Ter42GlnextTer4)", "codons": "Taa/Caa", "amino_acids": "*/Q", "protein_pos": "42",
                                          "cds_pos": "124", "cdna_pos": "144"}, "chrT:g.444T>C", (444, "T", "C")),
        ("stop retained", E(g(126), 1, "G"), {"hgvs_c": "c.126A>G", "location": "exon 3/3", "terms": ["stop_retained_variant"], "impact": "LOW",
                                              "hgvs_p": "p.(Ter42=)", "codons": "taA/taG", "amino_acids": "*", "protein_pos": "42",
                                              "cds_pos": "126", "cdna_pos": "146"}, "chrT:g.446A>G", (446, "A", "G")),
        ("start lost", E(g(3), 1, "A"), {"hgvs_c": "c.3G>A", "location": "exon 1/3", "terms": ["start_lost"], "impact": "HIGH",
                                         "hgvs_p": "p.(Met1?)", "codons": "atG/atA", "amino_acids": "M/I", "protein_pos": "1",
                                         "cds_pos": "3", "cdna_pos": "23"}, "chrT:g.123G>A", (123, "G", "A")),
        ("stop codon deleted", E(g(121), 6), {"hgvs_c": "c.121_126del", "location": "exon 3/3", "terms": ["stop_lost", "inframe_deletion"],
                                              "impact": "HIGH", "hgvs_p": "p.(Gln41_Ter42delinsAlaPheArgTer)", "codons": "CAGTAA/-",
                                              "amino_acids": "Q*/-", "protein_pos": "41-42", "cds_pos": "121-126", "cdna_pos": "141-146"},
         "chrT:g.441_446del", (440, "TCAGTAA", "T")),
        ("5' UTR", E(115, 1, "T"), {"hgvs_c": "c.-5C>T", "location": "exon 1/3", "terms": ["5_prime_UTR_variant"], "impact": "MODIFIER",
                                    "cdna_pos": "16"}, "chrT:g.116C>T", (116, "C", "T")),
        ("3' UTR", E(465, 1, "A" if b[465] != "A" else "C"), {"hgvs_c": "c.*20%s>%s" % (b[465], "A" if b[465] != "A" else "C"),
                                                             "location": "exon 3/3", "terms": ["3_prime_UTR_variant"], "impact": "MODIFIER",
                                                             "cdna_pos": "166"}, None, None),
        ("upstream", E(90, 1, "A" if b[90] != "A" else "C"), {"hgvs_c": "c.-30%s>%s" % (b[90], "A" if b[90] != "A" else "C"),
                                                             "location": "upstream", "terms": ["upstream_gene_variant"], "impact": "MODIFIER"},
         None, None),
        ("donor +1", E(160, 1, "A"), {"hgvs_c": "c.40+1G>A", "location": "intron 1/2", "terms": ["splice_donor_variant"], "impact": "HIGH"},
         "chrT:g.161G>A", None),
        ("donor region +4 del", E(162, 1), {"hgvs_c": "c.40+4del", "location": "intron 1/2",
                                            "terms": ["splice_donor_region_variant", "intron_variant"], "impact": "LOW"}, "chrT:g.164del", (162, "TA", "T")),
        ("donor 5th base", E(164, 1, "A"), {"hgvs_c": "c.40+5G>A", "location": "intron 1/2",
                                            "terms": ["splice_donor_5th_base_variant", "intron_variant"], "impact": "LOW"}, None, None),
        ("donor +7", E(166, 1, "T"), {"hgvs_c": "c.40+7C>T", "location": "intron 1/2", "terms": ["splice_region_variant", "intron_variant"],
                                      "impact": "LOW"}, None, None),
        ("deep intron", E(189, 1, "A" if b[189] != "A" else "C"), {"hgvs_c": "c.40+30%s>%s" % (b[189], "A" if b[189] != "A" else "C"),
                                                                  "location": "intron 1/2", "terms": ["intron_variant"], "impact": "MODIFIER"},
         None, None),
        ("acceptor -2", E(258, 1, "G"), {"hgvs_c": "c.41-2A>G", "location": "intron 1/2", "terms": ["splice_acceptor_variant"], "impact": "HIGH"},
         None, None),
        ("acceptor -5", E(255, 1, "G"), {"hgvs_c": "c.41-5T>G", "location": "intron 1/2",
                                         "terms": ["splice_region_variant", "splice_polypyrimidine_tract_variant", "intron_variant"], "impact": "LOW"},
         None, None),
        ("polypyrimidine -10", E(250, 1, "A"), {"hgvs_c": "c.41-10C>A", "location": "intron 1/2",
                                                "terms": ["splice_polypyrimidine_tract_variant", "intron_variant"], "impact": "LOW"}, None, None),
        ("poly-T deletion", E(245, 1), {"hgvs_c": "c.41-12del", "location": "intron 1/2",
                                        "terms": ["splice_polypyrimidine_tract_variant", "intron_variant"], "impact": "LOW"}, "chrT:g.249del", None),
        ("poly-T duplication", E(245, 0, "T"), {"hgvs_c": "c.41-12dup", "location": "intron 1/2",
                                                "terms": ["splice_polypyrimidine_tract_variant", "intron_variant"], "impact": "LOW"},
         "chrT:g.249dup", (245, "C", "CT")),
        ("exonic splice region", E(g(39), 1, "T"), {"hgvs_c": "c.39C>T", "location": "exon 1/3", "terms": ["splice_region_variant", "synonymous_variant"],
                                                    "impact": "LOW", "hgvs_p": "p.(Gly13=)", "codons": "ggC/ggT", "amino_acids": "G",
                                                    "protein_pos": "13", "cds_pos": "39", "cdna_pos": "59"}, None, None),
        ("exon 2 first base", E(g(41), 1, "A"), {"hgvs_c": "c.41C>A", "location": "exon 2/3", "terms": ["missense_variant", "splice_region_variant"],
                                                 "impact": "MODERATE", "hgvs_p": "p.(Thr14Asn)", "codons": "aCc/aAc", "amino_acids": "T/N",
                                                 "protein_pos": "14", "cds_pos": "41", "cdna_pos": "61"}, None, None),
        ("across the donor", E(158, 4), {"hgvs_c": "c.39_40+2del", "location": "exon 1/3, intron 1/2", "terms": ["splice_donor_variant", "coding_sequence_variant"],
                                         "impact": "HIGH", "cdna_pos": "59-60"}, None, None),
        ("start codon from the UTR", E(118, 4), {"hgvs_c": "c.-2_2del", "location": "exon 1/3", "terms": ["start_lost", "5_prime_UTR_variant"],
                                                 "impact": "HIGH", "cdna_pos": "19-22"}, None, None),
    ]


class OneVariant(unittest.TestCase):
    def test_plus_strand(self):
        gene, t = plus_gene()
        m = C.TxMap(gene, t)
        for name, e, want, hg, vc in cases():
            with self.subTest(name):
                got = C.annotate(REF_P, m, e)
                self.assertEqual(got, want)
                if hg:
                    self.assertEqual(C.hgvs_g(REF_P, "chrT", e), hg)
                if vc:
                    self.assertEqual(C.vcf_alleles(REF_P, e), vc)
                pos, r, a = C.vcf_alleles(REF_P, e)
                self.assertEqual(SEQ[pos - 1:pos - 1 + len(r)], r)

    def test_minus_strand_mirrors(self):
        """Every transcript-relative field of a mirrored edit on the minus-strand transcript equals the
        plus strand's (HGVS shifts 3' along the transcript, so the left-normalized edit and its mirror
        describe the same change)."""
        gene, t = plus_gene()
        gm, tm = minus_gene()
        m, mm = C.TxMap(gene, t), C.TxMap(gm, tm)
        for name, e, want, _, _ in cases():
            with self.subTest(name):
                self.assertEqual(C.annotate(REF_M, mm, mirror(e)), C.annotate(REF_P, m, e))

    def test_frameshift_tails(self):
        """The frameshift read into the 3' UTR, against the oracle: a deletion in the last coding codon."""
        gene, t = plus_gene()
        m = C.TxMap(gene, t)
        e = E(g(122), 1)
        prot, n = tail_after((20 + 121, 1, ""), 41)
        got = C.annotate(REF_P, m, e)
        self.assertEqual(got["hgvs_c"], "c.122del")
        want = "p.(Gln41%sfsTer%s)" % (C._a3(prot[40]), n) if n else "p.(Gln41%sfsTer?)" % C._a3(prot[40])
        self.assertEqual(got["hgvs_p"], want)
        hp = C.hap_protein(REF_P, gene, t, [e])
        self.assertEqual(hp["protein"], prot)
        self.assertEqual(hp["complete"], n is not None)

    def test_non_coding_and_nmd(self):
        gene, t = plus_gene(biotype="lncRNA", coding=False)
        m = C.TxMap(gene, t)
        x = "A" if SEQ[270] != "A" else "C"
        self.assertEqual(C.annotate(REF_P, m, E(270, 1, x)), {"hgvs_c": "n.71%s>%s" % (SEQ[270], x), "location": "exon 2/3",
                                                               "terms": ["non_coding_transcript_exon_variant", "non_coding_transcript_variant"],
                                                               "impact": "MODIFIER", "cdna_pos": "71"})
        y = "A" if SEQ[189] != "A" else "C"
        self.assertEqual(C.annotate(REF_P, m, E(189, 1, y))["terms"], ["intron_variant", "non_coding_transcript_variant"])
        self.assertEqual(C.annotate(REF_P, m, E(189, 1, y))["hgvs_c"], "n.60+30%s>%s" % (SEQ[189], y))
        gene, t = plus_gene(biotype="nonsense_mediated_decay")
        self.assertEqual(C.annotate(REF_P, C.TxMap(gene, t), E(g(23), 1, "A"))["terms"], ["missense_variant", "NMD_transcript_variant"])

    def test_insertion_overlap_rules(self):
        """An insertion touches a splice region when the bases on both sides of it lie in it."""
        gene, t = plus_gene()
        m = C.TxMap(gene, t)
        between_1_2 = C.annotate(REF_P, m, E(161, 0, "C"))           # between +1 and +2
        self.assertEqual(between_1_2["terms"], ["splice_donor_variant"])
        at_edge = C.annotate(REF_P, m, E(160, 0, "C"))               # between c.40 and +1
        self.assertEqual(at_edge["terms"], ["splice_region_variant"])
        self.assertNotIn("hgvs_p", at_edge)
        donor_region = C.annotate(REF_P, m, E(163, 0, "C"))          # between +3 and +4
        self.assertEqual(donor_region["terms"], ["splice_donor_region_variant", "intron_variant"])
        before_tx = C.annotate(REF_P, m, E(100, 0, "C"))             # just before the transcript's first base
        self.assertEqual(before_tx["terms"], ["upstream_gene_variant"])
        utr_cds = C.annotate(REF_P, m, E(120, 0, "C"))               # between c.-1 and c.1
        self.assertEqual(utr_cds["terms"], ["5_prime_UTR_variant"])

    def test_shift_records_short_reads(self):
        """A 3' shift that reaches the edge of what was read before the bases stop repeating is
        recorded, so the caller reads more; with the whole run read it goes to its true end."""
        s = codes("C" + "A" * 50 + "G")
        short = C.Pieces([(0, s[:20])], length=len(s))
        self.assertEqual(C.shift(short, 1, 1, b"", 0, len(s), True)[0], 19)
        self.assertEqual(short.hits, [19])
        full = C.Ref(s, 0, len(s))
        self.assertEqual(C.shift(full, 1, 1, b"", 0, len(s), True)[0], 50)
        self.assertEqual(full.hits, [])


def cohort():
    """Six genomes: G1 het missense (and a 3' UTR variant on its other haplotype), G2 hom missense, G3 a
    frameshift and a stop gained, G4 synonymous and synonymous + missense, G5 haploid missense, G6 two
    edits in codon 8 that make a stop together (each alone: missense, synonymous)."""
    mis, syn, stop, fs = E(g(23), 1, "A"), E(g(21), 1, "A"), E(g(34), 1, "T"), E(g(8), 1)
    utr = E(465, 1, "A" if SEQ[465] != "A" else "C")
    c22, c24 = E(g(22), 1, "T"), E(g(24), 1, "A")
    return [C.Hap("G1", 0, [mis]), C.Hap("G1", 1, [utr]), C.Hap("G2", 0, [mis]), C.Hap("G2", 1, [mis]),
            C.Hap("G3", 0, [fs]), C.Hap("G3", 1, [stop]), C.Hap("G4", 0, [syn]), C.Hap("G4", 1, [syn, mis]),
            C.Hap("G5", 0, [mis], ploidy=1), C.Hap("G6", 0, [c22, c24]), C.Hap("G6", 1, [])]


def mirrored(haps):
    return [C.Hap(h.genome, h.hap, sorted((mirror(e) for e in h.edits), key=lambda e: (e.pos, e.dellen)), h.ploidy) for h in haps]


class Cohort(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gene, cls.t = plus_gene()
        cls.r = C.analyse(REF_P, cls.gene, cls.t, cohort(), "chrT", uniprot=PROTEIN)

    def test_variants_and_counts(self):
        r = self.r
        self.assertEqual([v["hgvs_c"] for v in r["variants"]], ["c.14del", "c.21G>A", "c.22C>T", "c.23G>A", "c.24T>A", "c.34C>T",
                                                               r["variants"][-1]["hgvs_c"]])
        mis = r["variants"][3]
        self.assertEqual((mis["carriers"], mis["ac"], mis["an"], mis["af"], mis["hom"], mis["het"], mis["hemi"]),
                         ([0, 2, 3, 7, 8], 5, 11, 0.454545, 1, 2, 1))
        self.assertEqual(r["variants"][4]["hgvs_p"], "p.(Arg8=)")
        self.assertEqual(r["variants"][2]["hgvs_p"], "p.(Arg8Cys)")
        self.assertEqual(r["summary"]["by_impact"], {"HIGH": 2, "MODERATE": 2, "LOW": 2, "MODIFIER": 1})
        self.assertEqual(r["summary"]["genomes"], 6)
        self.assertEqual(r["summary"]["haplotypes"], 11)

    def test_haplotypes(self):
        hs = self.r["haplotypes"]
        self.assertEqual([h["class"] for h in hs], ["missense", "utr", "missense", "missense", "frameshift", "stop_gained",
                                                    "synonymous", "missense", "missense", "stop_gained", "none"])
        self.assertEqual(hs[9]["hgvs"], "p.(Arg8Ter)")
        self.assertEqual([h["in_cis"] for h in hs], [False] * 9 + [True, False])
        self.assertEqual(hs[9]["variants"], [2, 4])
        for h in hs:
            self.assertEqual(h["class"], GN.consequence(codes(SEQ), [e for e in cohort()[hs.index(h)].edits], self.gene, self.t)["class"])

    def test_distinct_proteins(self):
        ps = self.r["proteins"]
        self.assertEqual([(p["label"], p["count"], p["hgvs"]) for p in ps],
                         [("P0", 3, "p.(=)"), ("P1", 5, "p.(Arg8His)"), ("P2", 1, ps[2]["hgvs"]), ("P3", 1, "p.(Arg8Ter)"),
                          ("P4", 1, "p.(Gln12Ter)")])
        self.assertEqual(ps[2]["hgvs"], self.r["variants"][0]["hgvs_p"])          # the haplotype's change as the variant's
        self.assertRegex(ps[2]["hgvs"], r"^p\.\(Lys5SerfsTer\d+\)$")
        self.assertEqual(ps[0]["sequence"], PROTEIN)
        self.assertEqual(ps[1]["sequence"], PROTEIN[:7] + "H" + PROTEIN[8:])
        self.assertEqual(ps[3]["sequence"], PROTEIN[:7])
        self.assertEqual(ps[4]["sequence"], PROTEIN[:11])
        self.assertEqual(ps[2]["sequence"], tail_after((27, 1, ""), 5)[0])
        self.assertEqual([p["uniprot"] for p in ps], [True, False, False, False, False])
        self.assertEqual(ps[3]["in_cis"], 1)
        self.assertEqual([p["carriers"] for p in ps], [[1, 6, 10], [0, 2, 3, 7, 8], [4], [9], [5]])
        self.assertEqual([h["allele"] for h in self.r["haplotypes"]], ["P1", "P0", "P1", "P1", "P2", "P4", "P0", "P1", "P1", "P3", "P0"])
        from gl1seq.alphabet import normalize
        from gl1seq.tree import build
        self.assertEqual(ps[0]["id"], "0x" + build(normalize(PROTEIN, "protein")[0], 3).id.hex())
        # coding sequences: the reference's, the synonymous one, R8H, synonymous + R8H, and three others
        self.assertEqual(self.r["coding_sequences"], 7)
        cds = [h["cds_allele"] for h in self.r["haplotypes"]]
        self.assertEqual(cds[1], "C0")
        self.assertEqual(cds[10], "C0")
        self.assertEqual(cds[0], "C1")
        self.assertEqual(len(set(cds)), 7)

    def test_minus_strand_cohort(self):
        gm, tm = minus_gene()
        rm = C.analyse(REF_M, gm, tm, mirrored(cohort()), "chrT", uniprot=PROTEIN)
        drop = ("pos", "del", "ins", "ref", "vcf", "hgvs_g")
        strip = lambda r: [{k: v for k, v in x.items() if k not in drop} for x in r["variants"]]
        self.assertEqual(strip(rm)[::-1], strip(self.r))           # variants in genomic order: reversed
        self.assertEqual(rm["proteins"], self.r["proteins"])
        n = len(rm["variants"])
        hap = lambda h, flip: {k: (sorted(n - 1 - i for i in v) if (k == "variants" and flip) else v) for k, v in h.items() if k != "_ee"}
        self.assertEqual([hap(h, True) for h in rm["haplotypes"]], [hap(h, False) for h in self.r["haplotypes"]])
        self.assertEqual(C.alignment(rm), C.alignment(self.r))

    def test_pieces_equal_whole(self):
        reads = C.needed_reads(self.gene, self.t, [h.edits for h in cohort()], margin=24, length=N)
        self.assertEqual(len(reads), 3)
        pieces = C.Pieces([(a, codes(SEQ[a:b])) for a, b in reads], length=N)
        self.assertEqual(C.to_json(C.analyse(pieces, self.gene, self.t, cohort(), "chrT", uniprot=PROTEIN)), C.to_json(self.r))
        self.assertEqual(pieces.hits, [])

    def test_region_modes(self):
        far = C.Hap("G7", 0, [E(300 - 280, 1, "A" if SEQ[20] != "A" else "C")])    # 80 bases before the transcript
        r = C.analyse(REF_P, self.gene, self.t, [far], "chrT")
        self.assertEqual(r["variants"], [])
        r = C.analyse(REF_P, self.gene, self.t, [far], "chrT", mode="gene")
        self.assertEqual(r["variants"][0]["terms"], ["upstream_gene_variant"])
        self.assertEqual(r["variants"][0]["hgvs_c"][:6], "c.-100")


class Alignment(unittest.TestCase):
    def test_columns(self):
        gene, t = plus_gene()
        haps = [C.Hap("A", 0, [E(g(22), 0, "GGA")]), C.Hap("A", 1, [E(g(24), 3)]), C.Hap("B", 0, [E(g(124), 1, "C")]),
                C.Hap("B", 1, [E(g(122), 1)]), C.Hap("C", 0, [E(g(8), 1)]), C.Hap("C", 1, [])]
        r = C.analyse(REF_P, gene, t, haps, "chrT")
        aln = C.alignment(r)
        cols = aln["columns"]
        rows = {x["label"]: x for x in aln["rows"]}
        lab = {h["allele"]: i for i, h in enumerate(r["haplotypes"])}
        by_hap = {i: rows[h["allele"]] for i, h in enumerate(r["haplotypes"])}
        R = len(PROTEIN)
        self.assertEqual(sum(1 for c in cols if c[0] == "ref"), R)
        ref_cols = [k for k, c in enumerate(cols) if c[0] == "ref"]
        p0 = rows["P0"]["cells"]
        self.assertEqual("".join(p0[k] for k in ref_cols), PROTEIN)
        # the in-frame insertion: one column after Leu7 holding Gly, every reference residue in place
        ins_col = next(k for k, c in enumerate(cols) if c == ["ins", 6, 0])
        ins_row = by_hap[0]["cells"]
        self.assertEqual(ins_row[ins_col], "G")
        self.assertEqual(p0[ins_col], "-")
        self.assertEqual("".join(ins_row[k] for k in ref_cols), PROTEIN)
        self.assertEqual(by_hap[0]["identity"], 1.0)
        # the in-frame deletion: a gap at Asp10 (HGVS's p.(Asp10del)), not Asp9
        del_row = by_hap[1]["cells"]
        self.assertEqual(del_row[ref_cols[9]], "-")
        self.assertEqual(del_row[ref_cols[8]], "D")
        self.assertEqual(by_hap[1]["identity"], C.ratio(40, R))
        # the lost stop: Gln and the extension read from the 3' UTR after the last residue
        ext = "".join(by_hap[2]["cells"][k] for k, c in enumerate(cols) if c[0] == "ins" and c[1] == R - 1)
        self.assertEqual(ext.rstrip("-").replace("", "")[:4], "QAFR")
        self.assertEqual("".join(by_hap[2]["cells"][k] for k in ref_cols), PROTEIN)
        # the frameshift at Lys5: the reference's first four residues, then the new frame in place
        fs = by_hap[4]["cells"]
        prot = tail_after((27, 1, ""), 5)[0]
        self.assertEqual("".join(fs[k] for k in ref_cols[:4]), PROTEIN[:4])
        self.assertEqual("".join(x for x in fs if x not in ("-", "")), prot)
        # after a protein's end, its cells are empty
        self.assertTrue(all(len(x["cells"]) == len(cols) for x in aln["rows"]))
        for x in aln["rows"][1:]:
            last = max(k for k, c in enumerate(x["cells"]) if c not in ("-", ""))
            self.assertTrue(all(c == "" for c in x["cells"][last + 1:]), x["label"])
            self.assertNotIn("", x["cells"][:last + 1])
        self.assertIn("P0", lab)

    def test_place(self):
        # a substitution in place, a deletion as a gap, an insertion after its residue, a tail beyond the end
        self.assertEqual(C.place([0, 1, 2], 3), ([0, 1, 2], {}, 2))
        self.assertEqual(C.place([0, 2], 3), ([0, None, 1], {}, 2))
        self.assertEqual(C.place([0, None, 1, 2], 3), ([0, 2, 3], {0: [1]}, 2))
        self.assertEqual(C.place([0, 1, 2, None, None], 3), ([0, 1, 2], {2: [3, 4]}, 2))
        self.assertEqual(C.place([0, None, None], 3), ([0, 1, 2], {}, 2))


class Exports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        gene, t = plus_gene()
        cls.r = C.analyse(REF_P, gene, t, cohort(), "chrT", uniprot=PROTEIN)

    def test_vcf(self):
        text = C.vcf(self.r, assembly="designed", contig_len=N)
        lines = text.rstrip("\n").split("\n")
        self.assertEqual(lines[0], "##fileformat=VCFv4.3")
        head = [x for x in lines if x.startswith("#CHROM")][0].split("\t")
        self.assertEqual(head[9:], ["G1", "G2", "G3", "G4", "G5", "G6"])
        body = [x.split("\t") for x in lines if not x.startswith("#")]
        self.assertEqual(len(body), 7)
        self.assertEqual([int(x[1]) for x in body], sorted(int(x[1]) for x in body))
        for x in body:
            self.assertEqual(len(x), 15)
            pos, ref = int(x[1]), x[3]
            self.assertEqual(SEQ[pos - 1:pos - 1 + len(ref)], ref)
            info = dict(kv.split("=", 1) for kv in x[7].split(";"))
            self.assertEqual(set(info), {"AC", "AN", "AF", "CSQ"})
            csq = info["CSQ"].split("|")
            self.assertEqual(len(csq), len(C.CSQ_FIELDS.split("|")))
            self.assertNotRegex(info["CSQ"], r"[;= ,\t]")
        mis = [x for x in body if x[1] == "143"][0]
        self.assertEqual(mis[9:], ["1|0", "1|1", "0|0", "0|1", "1", "0|0"])
        syn = [x for x in body if x[1] == "141"][0]
        self.assertIn("p.(Leu7%3D)", syn[7])
        self.assertIn("PX1:p.(Leu7%3D)", syn[7])

    def test_tsv_fasta_clustal(self):
        tsv = C.tsv(self.r).rstrip("\n").split("\n")
        self.assertEqual(len(tsv), 8)
        self.assertTrue(all(len(x.split("\t")) == 27 for x in tsv))
        fa = C.fasta(self.r)
        self.assertEqual(fa.count(">"), 5)
        self.assertIn(">P0 GP TX1 n=3/11 p.(=)", fa)
        self.assertIn("carriers=G1.0,G2.0,G2.1,G4.1,G5.0", fa)
        cl = C.clustal(self.r).split("\n")
        self.assertTrue(cl[0].startswith("CLUSTAL"))
        blocks = [x for x in cl[3:] if x and not x.startswith(" ")]
        names = {x.split()[0] for x in blocks}
        self.assertEqual(names, {"P0", "P1", "P2", "P3", "P4"})
        afa = C.aligned_fasta(self.r)
        seqs = re.findall(r">(\S+)\n([^>]*)", afa)
        lens = {len(s.replace("\n", "")) for _, s in seqs}
        self.assertEqual(len(lens), 1)
        js = C.to_json(self.r)
        self.assertNotIn('"_', js)

    def test_conservation(self):
        self.assertEqual(C.conservation(["A", "A"]), "*")
        self.assertEqual(C.conservation(["S", "T"]), ":")
        self.assertEqual(C.conservation(["C", "S"]), ".")
        self.assertEqual(C.conservation(["W", "D"]), " ")
        self.assertEqual(C.conservation(["A", "-"]), " ")


if __name__ == "__main__":
    unittest.main()
