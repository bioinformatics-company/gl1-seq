"""Synthetic genes for the genes layer tests: a reference whose genes have known proteins, annotations
of them in three dialects (Ensembl/GENCODE GTF with stop codons apart, a UCSC-style GTF without them,
Ensembl-style GFF3), descriptions (HGNC table) and proteins (UniProt FASTA), and a VCF whose genome G
carries one designed variant per gene, each of a known consequence."""
import os
import random

STOPS = {"TAA", "TAG", "TGA"}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
CODE1 = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def rc(s: str) -> str:
    return "".join(COMP[c] for c in reversed(s))


def tr(cds: str, code: dict = CODE1) -> str:
    return "".join(code[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3))


def synthetic_genes(d: str, seed: int = 7) -> dict:
    R = random.Random(seed)
    sense = [c for c in CODE1 if c not in STOPS]
    rnd = lambda n: "".join(R.choice("ACGT") for _ in range(n))

    def cds(n, fixed=None, stop="TAA", mito=False):
        pool = [c for c in sense if not (mito and c in ("AGA", "AGG"))]
        cods = ["ATG"] + [R.choice(pool) for _ in range(n - 1)]
        for k, c in (fixed or {}).items():
            cods[k] = c
        return cods, "".join(cods) + stop

    genes = []          # name, strand, chrom, block start, exons (abs), cds (abs), mrna parts...

    def build(name, strand, n_codons, n_exons, fixed=None, stop="TAA", coding=True, chrom="chrG", sec=None, biotype=None, avoid=()):
        cods, c = cds(n_codons, fixed, stop, chrom == "chrM") if coding else ([], rnd(3 * n_codons))
        u5, u3 = rnd(R.randint(30, 60)), rnd(R.randint(30, 60))
        mrna = u5 + c + u3
        # exon boundaries inside the CDS, never inside or right after a codon a variant is designed for
        bad = {len(u5) + 3 * k + j for k in avoid for j in range(0, 5)}
        cuts = sorted(R.sample([x for x in range(len(u5) + 12, len(u5) + len(c) - 12) if x not in bad], n_exons - 1)) if n_exons > 1 else []
        pieces, prev = [], 0
        for k in cuts + [len(mrna)]:
            pieces.append(mrna[prev:k])
            prev = k
        introns = ["GT" + rnd(R.randint(80, 200)) + "AG" for _ in pieces[1:]]
        tx = pieces[0] + "".join(i + p for i, p in zip(introns, pieces[1:]))
        # exons and CDS in transcript-oriented coordinates of the block
        ex, pos = [], 0
        for k, p in enumerate(pieces):
            ex.append((pos, pos + len(p)))
            pos += len(p) + (len(introns[k]) if k < len(introns) else 0)

        def tx_pos(m):                       # mRNA offset -> block offset (transcript orientation)
            acc = 0
            for (s, e) in ex:
                if m < acc + (e - s):
                    return s + (m - acc)
                acc += e - s
            raise ValueError(m)
        cs, ce = (tx_pos(len(u5)), tx_pos(len(u5) + len(c) - 1) + 1) if coding else (None, None)
        g = {"name": name, "strand": strand, "chrom": chrom, "tx": tx, "ex": ex, "cds": (cs, ce), "codons": cods,
             "cds_seq": c, "protein": tr(c, CODE2 if chrom == "chrM" else CODE1) if coding else "", "coding": coding,
             "sec": sec, "biotype": biotype or ("protein_coding" if coding else "lncRNA")}
        genes.append(g)
        return g

    CODE2 = dict(CODE1, AGA="*", AGG="*", ATA="M", TGA="W")
    build("GMIS", "+", 40, 3, fixed={5: "CGT"}, avoid=[5])                       # missense at codon 6 (1-based)
    build("GSTOP", "-", 35, 2, fixed={6: "TGG", 19: "CAG"}, avoid=[6])           # TGG -> TAG: stop gained (h2: CAG -> TAG)
    build("GFS", "+", 45, 3, avoid=[8])                                          # a 1-base deletion: frameshift
    build("GDEL", "-", 50, 3, fixed={7: "AAA", 8: "GAT"}, avoid=[6, 7, 8])      # codon 8 deleted in frame
    build("GDUP", "+", 30, 2, fixed={4: "TGG", 5: "CAT"}, avoid=[4, 5])         # codon 5 duplicated
    build("GSYN", "+", 25, 2, fixed={3: "CTG"}, avoid=[3])                       # CTG -> CTA: synonymous
    build("GSPL", "+", 30, 3)                                                    # the base after exon 1: splice site
    build("GNC", "-", 40, 2, coding=False)                                       # a non-coding RNA
    build("GSTART", "-", 30, 2, avoid=[0])                                       # ATG -> ATA: start lost
    build("GSTOPL", "+", 20, 2, stop="TAA", avoid=[19, 20])                      # TAA -> CAA: stop lost
    build("GSEC", "+", 40, 2, fixed={12: "TGA"}, sec=12, avoid=[12])            # selenocysteine at codon 13
    build("MTGENE", "+", 60, 1, fixed={10: "TGA", 20: "ATA"}, stop="AGA", chrom="chrM")   # vertebrate mitochondrial code

    # the chromosomes: filler, then each gene's block (reverse complemented on the minus strand)
    seqs = {"chrG": [rnd(1500)], "chrM": [rnd(300)]}
    pos = {"chrG": 1500, "chrM": 300}
    for g in genes:
        block = g["tx"] if g["strand"] == "+" else rc(g["tx"])
        L = len(block)
        start = pos[g["chrom"]]
        mirror = (lambda s, e: (start + s, start + e)) if g["strand"] == "+" else (lambda s, e: (start + L - e, start + L - s))
        g["exons"] = sorted(mirror(s, e) for s, e in g["ex"])
        if g["coding"]:
            cs, ce = mirror(*g["cds"])
            g["cds_abs"] = (cs, ce)                                   # stop codon included
        g["start"], g["end"] = start, start + L
        seqs[g["chrom"]].append(block)
        filler = rnd(R.randint(400, 900))
        seqs[g["chrom"]].append(filler)
        pos[g["chrom"]] += L + len(filler)
    refs = {k: "".join(v) for k, v in seqs.items()}
    with open(os.path.join(d, "genes.fa"), "w") as f:
        for k, v in refs.items():
            f.write(">%s synthetic genes\n" % k)
            for i in range(0, len(v), 60):
                f.write(v[i:i + 60] + "\n")

    def cds_ivs(g, with_stop=True):
        cs, ce = g["cds_abs"]
        if not with_stop:
            cs, ce = (cs, ce - 3) if g["strand"] == "+" else (cs + 3, ce)
        return [(max(s, cs), min(e, ce)) for s, e in g["exons"] if min(e, ce) > max(s, cs)]

    def attrs(g, tx=True, gff=False):
        a = [("gene_id", "ENSG%011d" % (genes.index(g) + 1)), ("gene_name", g["name"]), ("gene_type", g["biotype"])]
        if tx:
            a += [("transcript_id", "ENST%011d.1" % (genes.index(g) + 1)), ("transcript_name", g["name"] + "-201"),
                  ("transcript_type", g["biotype"]), ("tag", "basic"), ("tag", "MANE_Select"), ("tag", "Ensembl_canonical")]
            if g["coding"]:
                a.append(("protein_id", "ENSP%011d" % (genes.index(g) + 1)))
        return "; ".join('%s "%s"' % kv for kv in a) + ";"

    def gtf(path, ucsc=False):
        """Ensembl/GENCODE: gene lines, CDS without the stop codon, stop_codon lines. UCSC conversions
        (as some pipelines write them): no gene lines, no stop_codon lines, CDS without the stop."""
        with open(path, "w") as f:
            f.write("#!synthetic\n")
            for g in genes:
                st = g["strand"]
                if not ucsc:
                    f.write("%s\tsyn\tgene\t%d\t%d\t.\t%s\t.\t%s\n" % (g["chrom"], g["start"] + 1, g["end"], st, attrs(g, tx=False)))
                f.write("%s\tsyn\ttranscript\t%d\t%d\t.\t%s\t.\t%s\n" % (g["chrom"], g["start"] + 1, g["end"], st, attrs(g)))
                for s, e in g["exons"]:
                    f.write("%s\tsyn\texon\t%d\t%d\t.\t%s\t.\t%s\n" % (g["chrom"], s + 1, e, st, attrs(g)))
                if g["coding"]:
                    ivs = cds_ivs(g, with_stop=False)
                    order = ivs if st == "+" else list(reversed(ivs))
                    done = 0
                    for s, e in order:
                        frame = (3 - done % 3) % 3
                        f.write("%s\tsyn\tCDS\t%d\t%d\t.\t%s\t%d\t%s\n" % (g["chrom"], s + 1, e, st, frame, attrs(g)))
                        done += e - s
                    if not ucsc:
                        cs, ce = g["cds_abs"]
                        s3 = (ce - 3, ce) if st == "+" else (cs, cs + 3)
                        f.write("%s\tsyn\tstop_codon\t%d\t%d\t.\t%s\t0\t%s\n" % (g["chrom"], s3[0] + 1, s3[1], st, attrs(g)))
                    if g["sec"] is not None:
                        ivs2 = cds_ivs(g)
                        off = 3 * g["sec"]
                        o = ivs2 if st == "+" else list(reversed(ivs2))
                        acc = 0
                        for s, e in o:
                            if off < acc + (e - s):
                                p = s + (off - acc) if st == "+" else e - 1 - (off - acc)
                                lo = p if st == "+" else p - 2
                                f.write("%s\tsyn\tSelenocysteine\t%d\t%d\t.\t%s\t.\t%s\n" % (g["chrom"], lo + 1, lo + 3, st, attrs(g)))
                                break
                            acc += e - s

    gtf(os.path.join(d, "genes.gtf"))
    gtf(os.path.join(d, "genes.ucsc.gtf"), ucsc=True)
    with open(os.path.join(d, "genes.gff3"), "w") as f:
        f.write("##gff-version 3\n")
        for i, g in enumerate(genes):
            st, gid, tid = g["strand"], "ENSG%011d" % (i + 1), "ENST%011d" % (i + 1)
            f.write("%s\tsyn\t%s\t%d\t%d\t.\t%s\t.\tID=gene:%s;Name=%s;biotype=%s;description=%s gene%%2C designed [Source:HGNC Symbol%%3BAcc:HGNC:%d];gene_id=%s\n"
                    % (g["chrom"], "gene" if g["coding"] else "ncRNA_gene", g["start"] + 1, g["end"], st, gid, g["name"], g["biotype"],
                       g["name"], 1000 + i, gid))
            f.write("%s\tsyn\t%s\t%d\t%d\t.\t%s\t.\tID=transcript:%s;Parent=gene:%s;Name=%s-201;biotype=%s;tag=basic,Ensembl_canonical,MANE_Select;transcript_id=%s.1\n"
                    % (g["chrom"], "mRNA" if g["coding"] else "lnc_RNA", g["start"] + 1, g["end"], st, tid, gid, g["name"], g["biotype"], tid))
            for s, e in g["exons"]:
                f.write("%s\tsyn\texon\t%d\t%d\t.\t%s\t.\tParent=transcript:%s\n" % (g["chrom"], s + 1, e, st, tid))
            if g["coding"]:
                ivs = cds_ivs(g)
                order = ivs if st == "+" else list(reversed(ivs))
                done = 0
                for s, e in order:
                    f.write("%s\tsyn\tCDS\t%d\t%d\t.\t%s\t%d\tParent=transcript:%s;protein_id=ENSP%011d\n"
                            % (g["chrom"], s + 1, e, st, (3 - done % 3) % 3, tid, i + 1))
                    done += e - s
    with open(os.path.join(d, "hgnc.txt"), "w") as f:
        f.write("hgnc_id\tsymbol\tname\tlocus_group\tensembl_gene_id\tuniprot_ids\n")
        for i, g in enumerate(genes):
            if g["name"] != "GSYN":                       # one gene left to UniProt for its description
                f.write("HGNC:%d\t%s\t%s gene, designed\tprotein-coding gene\tENSG%011d\t\n" % (1000 + i, g["name"], g["name"].lower(), i + 1))
    with open(os.path.join(d, "uniprot.fa"), "w") as f:
        for i, g in enumerate(genes):
            if not g["coding"]:
                continue
            p = g["protein"].rstrip("*")
            if g["sec"] is not None:
                p = p[:g["sec"]] + "U" + p[g["sec"] + 1:]
            if g["name"] == "GSTOP":                      # UniProt's sequence differs from the reference's at one residue
                p = p[:3] + ("W" if p[3] != "W" else "Y") + p[4:]
            f.write(">sp|Q%05d|%s_SYNTH %s protein OS=Homo sapiens OX=9606 GN=%s PE=1 SV=1\n" % (i + 1, g["name"], g["name"].capitalize(), g["name"]))
            for k in range(0, len(p), 60):
                f.write(p[k:k + 60] + "\n")
    # the designed variants, all on genome G's first haplotype
    rows = []

    def codon_pos(g, k, j=0):
        """Genomic position (0-based, forward strand) of base j of codon k (0-based) in transcript order."""
        ivs = cds_ivs(g)
        o = ivs if g["strand"] == "+" else list(reversed(ivs))
        off, acc = 3 * k + j, 0
        for s, e in o:
            if off < acc + (e - s):
                return s + (off - acc) if g["strand"] == "+" else e - 1 - (off - acc)
            acc += e - s
        raise ValueError(off)
    ref = refs
    by = {g["name"]: g for g in genes}

    def snv(gname, k, j, alt_tx):                        # alt given in transcript orientation
        g = by[gname]
        p = codon_pos(g, k, j)
        alt = alt_tx if g["strand"] == "+" else COMP[alt_tx]
        rows.append((g["chrom"], p + 1, ref[g["chrom"]][p], alt))
    expect = {}
    snv("GMIS", 5, 0, "A" if by["GMIS"]["codons"][5][0] != "A" else "G")
    expect["GMIS"] = "missense"
    snv("GSTOP", 6, 1, "A")                              # TGG -> TAG
    expect["GSTOP"] = "stop_gained"
    g = by["GFS"]
    p = codon_pos(g, 8, 1)                               # delete one base inside codon 9
    rows.append((g["chrom"], p, ref[g["chrom"]][p - 1:p + 1], ref[g["chrom"]][p - 1]))
    expect["GFS"] = "frameshift"
    g = by["GDEL"]                                       # minus strand: codon 8 is the three bases ending at codon_pos(7, 0)
    hi = codon_pos(g, 7, 0)
    lo = hi - 2
    rows.append((g["chrom"], lo, ref[g["chrom"]][lo - 1:hi + 1], ref[g["chrom"]][lo - 1]))
    expect["GDEL"] = "inframe_deletion"
    g = by["GDUP"]                                       # insert a copy of codon 5 after it (+ strand)
    p = codon_pos(g, 4, 2)
    rows.append((g["chrom"], p + 1, ref[g["chrom"]][p], ref[g["chrom"]][p] + g["codons"][4]))
    expect["GDUP"] = "inframe_insertion"
    snv("GSYN", 3, 2, "A")                               # CTG -> CTA
    expect["GSYN"] = "synonymous"
    g = by["GSPL"]
    s0, e0 = g["exons"][0]
    rows.append((g["chrom"], e0 + 1, ref[g["chrom"]][e0], "A" if ref[g["chrom"]][e0] != "A" else "C"))   # first intronic base
    expect["GSPL"] = "splice"
    g = by["GNC"]
    s0, e0 = g["exons"][0]
    rows.append((g["chrom"], s0 + 11, ref[g["chrom"]][s0 + 10], "A" if ref[g["chrom"]][s0 + 10] != "A" else "C"))
    expect["GNC"] = "non_coding_exon"
    snv("GSTART", 0, 2, "A")                             # ATG -> ATA
    expect["GSTART"] = "start_lost"
    g = by["GSTOPL"]
    n_cod = len(g["codons"])
    snv("GSTOPL", n_cod, 0, "C")                         # TAA -> CAA
    expect["GSTOPL"] = "stop_lost"
    # haplotype 2 of G: several changes in one gene, each to be named on its own (protein_events)
    rows1, rows = rows, []
    expect2 = {}

    def cds_str(g):
        return g["cds_seq"]

    def inside(g, k0, k1):
        """Codons k0..k1 lie inside one coding interval, away from its edges."""
        a, b = codon_pos(g, k0, 0), codon_pos(g, k1, 2)
        lo, hi = min(a, b), max(a, b)
        return any(s + 2 <= lo and hi < e - 2 for s, e in cds_ivs(g))

    def missense_alt(g, k, j=0):
        c = g["codons"][k]
        for b in "ACGT":
            n = c[:j] + b + c[j + 1:]
            if b != c[j] and CODE1[n] != CODE1[c] and CODE1[n] != "*":
                return b
        raise ValueError("no missense change at codon %d" % k)
    # GMIS: two missense changes far apart: p.[(X10Y);(Z31W)]
    snv("GMIS", 9, 0, missense_alt(by["GMIS"], 9))
    snv("GMIS", 30, 0, missense_alt(by["GMIS"], 30))
    expect2["GMIS"] = ("missense", 2)
    # GSTOP: a missense change, then a stop gained at Gln20 (CAG -> TAG): the worst names the class
    snv("GSTOP", 2, 0, missense_alt(by["GSTOP"], 2))
    snv("GSTOP", 19, 0, "T")
    expect2["GSTOP"] = ("stop_gained", 2)
    # GFS: a 1-base deletion and a 1-base insertion one codon later: one change, the frame restored
    g = by["GFS"]
    x = cds_str(g)
    for k in range(18, len(g["codons"]) - 3):
        if not inside(g, k, k + 1):
            continue
        c0 = x[3 * k] + x[3 * k + 2] + x[3 * k + 3]
        for nb in "ACGT":
            c1 = nb + x[3 * k + 4:3 * k + 6]
            if CODE1[c0] != "*" and CODE1[c1] != "*" and (CODE1[c0], CODE1[c1]) != (CODE1[x[3 * k:3 * k + 3]], CODE1[x[3 * k + 3:3 * k + 6]]):
                break
        else:
            continue
        break
    p = codon_pos(g, k, 1)
    rows.append((g["chrom"], p, ref[g["chrom"]][p - 1:p + 1], ref[g["chrom"]][p - 1]))
    q = codon_pos(g, k + 1, 1)
    rows.append((g["chrom"], q, ref[g["chrom"]][q - 1], ref[g["chrom"]][q - 1] + nb))
    expect2["GFS"] = ("missense", 1)
    # GDUP: a missense change, then a frameshift (a 1-base deletion) that ends the protein
    snv("GDUP", 2, 0, missense_alt(by["GDUP"], 2))
    g = by["GDUP"]
    k = next(k for k in range(14, len(g["codons"]) - 2) if inside(g, k, k))
    p = codon_pos(g, k, 1)
    rows.append((g["chrom"], p, ref[g["chrom"]][p - 1:p + 1], ref[g["chrom"]][p - 1]))
    expect2["GDUP"] = ("frameshift", 2)
    # GSYN: a synonymous change (left out) and a missense change: one change named
    g = by["GSYN"]
    ks = next((k, b) for k in range(6, 12) for b in "ACGT"
              if b != g["codons"][k][2] and CODE1[g["codons"][k][:2] + b] == CODE1[g["codons"][k]])
    snv("GSYN", ks[0], 2, ks[1])
    snv("GSYN", 18, 0, missense_alt(g, 18))
    expect2["GSYN"] = ("missense", 1)
    # GSEC: codon 5 deleted before the selenocysteine (still read as U, moved), and two changes in one
    # codon (bases 1 and 3 of codon 30): one missense change
    g = by["GSEC"]
    k = next(k for k in range(3, 11) if inside(g, k, k))
    p = codon_pos(g, k, 0)
    rows.append((g["chrom"], p, ref[g["chrom"]][p - 1:p + 3], ref[g["chrom"]][p - 1]))
    c = g["codons"][29]
    pair = next((a, b) for a in "ACGT" for b in "ACGT" if a != c[0] and b != c[2] and CODE1[a + c[1] + b] not in ("*", CODE1[c]))
    snv("GSEC", 29, 0, pair[0])
    snv("GSEC", 29, 2, pair[1])
    expect2["GSEC"] = ("inframe_deletion", 2)
    rows2 = rows
    allrows = [(r, "1|0") for r in rows1] + [(r, "0|1") for r in rows2]
    allrows.sort(key=lambda x: (x[0][0], x[0][1]))
    with open(os.path.join(d, "genes.vcf"), "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tG\n")
        for (c, p, r, a), gt in allrows:
            f.write("%s\t%d\t.\t%s\t%s\t50\tPASS\t.\tGT\t%s\n" % (c, p, r, a, gt))
    return {"refs": refs, "genes": genes, "expect": expect, "expect2": expect2, "rows": rows1, "rows2": rows2}
