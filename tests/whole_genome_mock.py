"""5.11.19: mock downloads and stand-ins for the end-to-end run of genome/pilot_chr21.sh and
genome/whole_genome.sh (tests/test_whole_genome_script.py). All synthetic: a small 'analysis set'
(chr1-chr22, chrX, chrY, chrM, an unplaced scaffold, chrEBV), GENCODE-style genes on chr21 and chrM,
UniProt and HGNC files, a pedigree file of 16 samples (four trios and four others), the panel's files
one a sequence under their real names (chrX also as a .v2), an Apache-style listing and MD5 lists;
`curl` serves them from a folder by URL, `bcftools view -s LIST -a -c 1 -Oz` subsets a file. Test use
only: nothing here is real data, and nothing reaches a network."""
import gzip
import hashlib
import os
import random

from genome_genes_data import synthetic_genes

CURL = r'''#!/usr/bin/env python3
"""curl for the test: the files of $GSQ_MOCK by URL; the panel directory's listing for a URL that ends in /."""
import os, sys, urllib.parse
MOCK = os.environ["GSQ_MOCK"]
args, out, hdr, url, i = sys.argv[1:], None, None, None, 0
while i < len(args):
    a = args[i]
    if a in ("-o", "-D", "--retry", "--retry-delay", "-C"):
        if a == "-o":
            out = args[i + 1]
        elif a == "-D":
            hdr = args[i + 1]
        i += 2
        continue
    if a.startswith("http"):
        url = a
    i += 1
u = urllib.parse.urlparse(url)
if u.path.endswith("/"):
    name = "panel_index.html"
elif "rest.uniprot.org" in u.netloc:
    name = "uniprot_human_reviewed.fasta.gz"
elif "/20220422_3202_phased_SNV_INDEL_SV/" in u.path:
    name = os.path.join("panel", os.path.basename(u.path))
else:
    name = os.path.basename(u.path)
with open(os.path.join(MOCK, "requests.log"), "a") as f:
    f.write(url + "\n")
src = os.path.join(MOCK, name)
if not os.path.exists(src):
    sys.stderr.write("curl: (22) The requested URL returned error: 404\n")
    sys.exit(22)
data = open(src, "rb").read()
if hdr:
    open(hdr, "w").write("HTTP/2 200\r\nx-uniprot-release: 2099_01\r\nx-uniprot-release-date: 01-January-2099\r\n\r\n")
if out:
    open(out, "wb").write(data)
else:
    sys.stdout.buffer.write(data)
'''

BCFTOOLS = r'''#!/usr/bin/env python3
"""bcftools for the test: `view [--threads N] -s LIST -a -c 1 -Oz -o OUT IN` only."""
import gzip, sys
a, opt, i = sys.argv[1:], {}, 1
assert a[0] == "view", a
while i < len(a):
    if a[i] in ("--threads", "-s", "-c", "-o"):
        opt[a[i]] = a[i + 1]
        i += 2
    elif a[i] in ("-a", "-Oz"):
        opt[a[i]] = True
        i += 1
    else:
        opt["in"] = a[i]
        i += 1
assert opt.get("-a") and opt.get("-c") == "1" and opt.get("-Oz"), opt
keep = opt["-s"].split(",")
with gzip.open(opt["in"], "rt") as f, gzip.open(opt["-o"], "wt") as g:
    for line in f:
        if line.startswith("##"):
            g.write(line)
            continue
        p = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            cols = {n: k for k, n in enumerate(p)}
            if any(s not in cols for s in keep):
                sys.exit("subset: samples not in the file")
            g.write("\t".join(p[:9] + keep) + "\n")
            continue
        gts = [p[cols[s]] for s in keep]
        used = sorted({int(x) for gt in gts for x in gt.replace("|", "/").split("/") if x not in (".", "0")})
        if not used:
            continue                                       # -c 1
        new = {0: 0}
        for k, u in enumerate(used):
            new[u] = k + 1
        remap = lambda gt: ("|" if "|" in gt else "/").join(x if x == "." else str(new[int(x)]) for x in gt.replace("|", "/").split("/"))
        p[4] = ",".join(p[4].split(",")[u - 1] for u in used)   # -a: the alleles the subset carries
        g.write("\t".join(p[:9] + [remap(x) for x in gts]) + "\n")
'''

TRIOS = [("S01", "S02", "S03", "2"), ("S04", "S05", "S06", "1"), ("S07", "S08", "S09", "2"), ("S10", "S11", "S12", "1")]
OTHERS = ["X1", "X2", "X3", "X4"]
SAMPLES12 = [s for t in TRIOS for s in t[:3]]
PANEL = "1kGP_high_coverage_Illumina.%s.filtered.SNV_INDEL_SV_phased_panel"


def tools(bin_dir: str) -> None:
    os.makedirs(bin_dir, exist_ok=True)
    for name, src in (("curl", CURL), ("bcftools", BCFTOOLS)):
        p = os.path.join(bin_dir, name)
        with open(p, "w") as f:
            f.write(src)
        os.chmod(p, 0o755)


def make(mock: str, seed: int = 29) -> dict:
    R = random.Random(seed)
    os.makedirs(os.path.join(mock, "panel"), exist_ok=True)
    gdir = os.path.join(mock, "_genes")
    os.makedirs(gdir, exist_ok=True)
    gd = synthetic_genes(gdir)
    rnd = lambda n: "".join(R.choice("ACGT") for _ in range(n))
    refs = {}
    for i in range(1, 23):
        refs["chr%d" % i] = rnd(20_000 + 1_000 * i) if i != 21 else gd["refs"]["chrG"] + rnd(40_000)
    refs.update({"chrX": rnd(30_000), "chrY": rnd(15_000), "chrM": gd["refs"]["chrM"], "chrUn_KI270302v1": rnd(2_000),
                 "chrEBV": rnd(5_000)})
    for k in ("chr1", "chr21", "chrX"):
        s = refs[k]
        refs[k] = s[:15_000] + "N" * 400 + s[15_400:17_000] + s[17_000:19_000].lower() + s[19_000:]
    with gzip.open(os.path.join(mock, "hg38.analysisSet.fa.gz"), "wt") as f:
        for k, v in refs.items():
            f.write(">%s\n" % k)
            for i in range(0, len(v), 60):
                f.write(v[i:i + 60] + "\n")
    with open(os.path.join(gdir, "genes.gtf")) as f, gzip.open(os.path.join(mock, "gencode.v50.annotation.gtf.gz"), "wt") as g:
        for line in f:
            g.write(line.replace("chrG\t", "chr21\t", 1) if line.startswith("chrG\t") else line)
    with open(os.path.join(gdir, "uniprot.fa")) as f, gzip.open(os.path.join(mock, "uniprot_human_reviewed.fasta.gz"), "wt") as g:
        g.write(f.read())
    with open(os.path.join(gdir, "hgnc.txt")) as f, open(os.path.join(mock, "hgnc_complete_set.txt"), "w") as g:
        g.write(f.read())
    sex, ped = {}, ["FamilyID SampleID FatherID MotherID Sex Population Superpopulation"]
    for k, (c, fa, mo, cs) in enumerate(TRIOS):
        for smp, f_, m_, sx in ((c, fa, mo, cs), (fa, "0", "0", "1"), (mo, "0", "0", "2")):
            ped.append("FAM%d %s %s %s %s POP%d SUP" % (k + 1, smp, f_, m_, sx, k % 2 + 1))
            sex[smp] = sx
    for k, smp in enumerate(OTHERS):
        ped.append("FAMX%d %s 0 0 %d POP3 SUP" % (k, smp, 1 + k % 2))
        sex[smp] = str(1 + k % 2)
    with open(os.path.join(mock, "20130606_g1k_3202_samples_ped_population.txt"), "w") as f:
        f.write("\n".join(ped) + "\n")
    samples = SAMPLES12 + OTHERS

    def panel(ch, sites, seed_, path):
        Q = random.Random(seed_)
        ref, rows = refs[ch], []
        for p in sorted(Q.sample(range(200, len(ref) - 200), sites)):
            r = ref[p - 1].upper()
            if r == "N":
                continue
            k = Q.random()
            if k < 0.7:
                rr, alts = r, [Q.choice([x for x in "ACGT" if x != r])]
            elif k < 0.8:                                      # a second allele only the others carry
                rr, alts = r, Q.sample([x for x in "ACGT" if x != r], 2)
            elif k < 0.9:
                rr, alts = r, [r + rnd(Q.randint(1, 5))]
            else:
                rr, alts = ref[p - 1:p + Q.randint(1, 4)].upper(), [r]
                if "N" in rr:
                    continue
            only_others = Q.random() < 0.1                     # a site the subset drops
            gts = []
            for smp in samples:
                carrier = smp in OTHERS or not only_others

                def al():
                    if not carrier:
                        return 0
                    if len(alts) == 2:
                        return Q.choice([0, 1, 2]) if smp in OTHERS else Q.choice([0, 1])
                    return Q.choice([0, 0, 1])
                if ch == "chrX" and sex[smp] == "1":           # a man's chrX as diploid genotypes, some heterozygous
                    x = al()
                    gts.append("%d|%d" % (x, x if Q.random() < 0.8 else al()))
                else:
                    gts.append("%d|%d" % (al(), al()))
            rows.append((p, rr, ",".join(alts), gts))
        with gzip.open(path, "wt") as f:
            f.write("##fileformat=VCFv4.2\n##contig=<ID=%s,length=%d>\n" % (ch, len(ref)))
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
            for p, rr, alt, gts in rows:
                f.write("%s\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t%s\n" % (ch, p, rr, alt, "\t".join(gts)))

    names = []
    for i, ch in enumerate(["chr%d" % i for i in range(1, 23)] + ["chrX"]):
        files = [PANEL % ch + ".vcf.gz"] + ([PANEL % ch + ".v2.vcf.gz"] if ch == "chrX" else [])
        for j, name in enumerate(files):
            panel(ch, 40 if j == 0 else 60, 100 + 7 * i + j, os.path.join(mock, "panel", name))
            with open(os.path.join(mock, "panel", name + ".tbi"), "wb") as f:
                f.write(b"TBI\x01" + bytes(20))
            names += [name, name + ".tbi"]
    rows = ['<tr><td valign="top"><img src="/icons/unknown.gif" alt="[   ]"></td><td><a href="%s">%s</a></td>'
            '<td align="right">2022-04-22 13:42  </td><td align="right">%.1fK</td><td>&nbsp;</td></tr>'
            % (n, n, os.path.getsize(os.path.join(mock, "panel", n)) / 1e3) for n in sorted(names)]
    with open(os.path.join(mock, "panel_index.html"), "w") as f:
        f.write("<html><body><table>\n" + "\n".join(rows) + "\n</table></body></html>\n")
    def md5(p):
        with open(p, "rb") as f:
            return hashlib.md5(f.read()).hexdigest()
    with open(os.path.join(mock, "md5sum.txt"), "w") as f:
        f.write("%s  hg38.analysisSet.fa.gz\n" % md5(os.path.join(mock, "hg38.analysisSet.fa.gz")))
    with open(os.path.join(mock, "MD5SUMS"), "w") as f:
        f.write("%s  gencode.v50.annotation.gtf.gz\n" % md5(os.path.join(mock, "gencode.v50.annotation.gtf.gz")))
    return {"refs": refs, "sex": sex}
