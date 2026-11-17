"""Pinned inputs of the benchmarks: where every file comes from and its SHA-256.

External reproduction needs the exact inputs. Every benchmark input is a public file in a pinned
GitHub commit (nf-core/test-datasets branches, the CrossMap repository); this script records the
source, the file's size and SHA-256 for the files found through the environment variables the
benchmarks read, and writes results/data_manifest.json. Downloads are untrusted data: fetch each
into its own directory and check it against the manifest before use.

Run: B19/B20/B21 environment, python3 -I data_manifest.py
"""
import hashlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, GNOMAD21, save  # noqa: E402

TD = "https://github.com/nf-core/test-datasets"
SOURCES = {
    "hs38DH.chr21.fa.gz": (TD, "modules", "data/delete_me/glimpse/hs38DH.chr21.fa.gz",
                           "GRCh38 chr21, analysis set with decoys (bwakit hs38DH)"),
    "hg38.chr22.fasta": (TD, "modules", "data/genomics/homo_sapiens/genome/chr22/sequence/hg38.chr22.fasta",
                         "GRCh38 chr22 (UCSC hg38)"),
    "GRCh37_chr22.fasta.gz": (TD, "modules", "data/genomics/homo_sapiens/genome/GRCh37_chr22.fasta.gz", "GRCh37 chr22"),
    "gnomAD.r2.1.1.vcf.gz": (TD, "modules", "data/genomics/homo_sapiens/genome/chr21/germlineresources/gnomAD.r2.1.1.vcf.gz",
                             "gnomAD r2.1.1 variants of chr21 (allele frequencies for simulated haplotypes)"),
    "hg19_chr21.fa": (TD, "covid19", "reference/hg19_chr21.fa", "GRCh37 chr21 (UCSC hg19)"),
    "chm13v2.0.chr21.fa.gz": (TD, "nascent", "reference/chm13v2.0.chr21.fa.gz", "T2T-CHM13 v2.0 chr21"),
    "chr22.gtf.gz": (TD, "hicar", "data/genomics/homo_sapiens/annotation/chr22.gtf.gz",
                     "Ensembl 75 (GRCh37) chr22 annotation, rtracklayer GTF"),
    "Homo_sapiens.GRCh38.111_chr19_22.pc.gtf.gz": (
        TD, "modules", "data/genomics/homo_sapiens/riboseq_expression/price/Homo_sapiens.GRCh38.111_chr19_22.pc.gtf.gz",
        "Ensembl 111 (GRCh38.p14) chr19-22 protein-coding annotation"),
    "GRCh38_chr21.gtf": (TD, "references", "references/GRCh38_chr21/GRCh38_chr21.gtf", "RefSeq GRCh38 chr21 annotation"),
    "chr21_gencode.gtf": (TD, "modules", "data/genomics/homo_sapiens/genome/chr21/sequence/chr21_gencode.gtf",
                          "GENCODE GRCh38 chr21 annotation"),
    "HG002_GRCh38_1_22_v4.2_benchmark_chr21.vcf.gz": (
        TD, "variantbenchmarking", "testdata/hg38/truth/germline/HG002_GRCh38_1_22_v4.2_benchmark_chr21.vcf.gz",
        "GIAB HG002 v4.2 small-variant benchmark, chr21"),
    "HG002_GRCh38_1_22_v4.2_benchmark_chr21.bed": (
        TD, "variantbenchmarking", "testdata/hg38/truth/germline/HG002_GRCh38_1_22_v4.2_benchmark_chr21.bed",
        "GIAB HG002 v4.2 benchmark regions, chr21"),
    "HG002_GRCh38_CMRG_smallvar_v1.00_chr21.vcf.gz": (
        TD, "variantbenchmarking", "testdata/hg38/truth/germline/HG002_GRCh38_CMRG_smallvar_v1.00_chr21.vcf.gz",
        "GIAB challenging medically relevant genes (CMRG) v1.00 small variants, chr21"),
    "HG002_GRCh38_CMRG_smallvar_v1.00_chr21.bed": (
        TD, "variantbenchmarking", "testdata/hg38/truth/germline/HG002_GRCh38_CMRG_smallvar_v1.00_chr21.bed",
        "CMRG v1.00 benchmark regions, chr21"),
    "NA12878.chr21_22.bam": (TD, "modules", "data/genomics/homo_sapiens/illumina/bam/NA12878.chr21_22.bam",
                             "NA12878 (1000 Genomes, NYGC 2 x 150), reads on chr21:16-17 Mb and chr22 (B24, B25)"),
    "NA19401.chr21_22.bam": (TD, "modules", "data/genomics/homo_sapiens/illumina/bam/NA19401.chr21_22.bam",
                             "NA19401 (1000 Genomes, NYGC 2 x 150), reads on chr21:16-17 Mb and chr22 (B24, B25)"),
    "GRCh38_chr20_1_2000000.fasta.gz": (TD, "modules", "data/genomics/homo_sapiens/genome/chr20/sequence/GRCh38_chr20_1_2000000.fasta.gz",
                                        "GRCh38 chr20:1-2,000,000 (B27)"),
    **{"%s.chr20_1400000-1500000.bam" % s: (TD, "modules", "data/genomics/homo_sapiens/illumina/bam/%s.chr20_1400000-1500000.bam" % s,
                                            "%s (1000 Genomes FIN, low coverage, 2 x 101), chr20:1.40-1.50 Mb (B27)" % s)
       for s in ("HG00349", "HG00350", "HG00351", "HG00358")},
    **{"%s.fastq.gz" % f: (TD, "modules", "data/genomics/homo_sapiens/illumina/fastq/%s.fastq.gz" % f,
                           "nf-core test pairs, %s sample, read %s (a simulator other than wgsim; B27)"
                           % ("normal" if f.startswith("test_") else "tumor", f[-1]))
       for f in ("test_1", "test_2", "test2_1", "test2_2")},
    "GRCh37_to_GRCh38.chain.gz": ("https://github.com/liguowang/CrossMap", "master", "chain_files/human/GRCh37_to_GRCh38.chain.gz",
                                  "Ensembl assembly-mapping chain (ftp.ensembl.org/pub/assembly_mapping)"),
    "GRCh38_to_GRCh37.chain.gz": ("https://github.com/liguowang/CrossMap", "master", "chain_files/human/GRCh38_to_GRCh37.chain.gz",
                                  "Ensembl assembly-mapping chain (ftp.ensembl.org/pub/assembly_mapping)"),
}
ENV = ["B16_GRCH37", "B18_ENSEMBL_GTF", "B19_ENS75_GTF", "B19_REFSEQ21_GTF", "B19_HG002_38",
       "B19_CHAIN_37_38", "B19_CHAIN_38_37", "B15_GTF", "B20_BED38", "B20_CMRG", "B20_CMRG_BED", "B21_GRCH37_21",
       "B21_CHM13_21"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def commit_of(path):
    d = os.path.dirname(path)
    for name in os.listdir(d):
        if name.startswith("COMMIT_"):
            with open(os.path.join(d, name)) as f:
                return f.read().strip()
    return None


def main():
    paths = {"CHR21": CHR21, "CHR22": CHR22, "GNOMAD21": GNOMAD21}
    paths.update({k: os.environ[k] for k in ENV if os.environ.get(k)})
    if os.environ.get("B24_REAL"):
        for sample in ("NA12878", "NA19401"):
            paths["B24_REAL/" + sample] = os.path.join(os.environ["B24_REAL"], sample + ".chr21_22.bam")
    if os.environ.get("B27_CHR20"):
        paths["B27_CHR20"] = os.environ["B27_CHR20"]
    for k, bam in enumerate(x for x in os.environ.get("B27_1KG", "").split(":") if x):
        paths["B27_1KG/%d" % k] = bam
    for var in ("B27_SYN_NORMAL", "B27_SYN_TUMOR"):
        for k, fq in enumerate(x for x in os.environ.get(var, "").split(":") if x):
            paths["%s/%d" % (var, k + 1)] = fq
    rows = []
    for var, path in paths.items():
        if not os.path.exists(path):
            continue
        base = os.path.basename(path)
        repo, branch, src, what = SOURCES.get(base, (None, None, None, None))
        rows.append({"variable": var, "file": base, "description": what, "repository": repo, "branch": branch,
                     "path": src, "commit": commit_of(path), "bytes": os.path.getsize(path), "sha256": sha256(path)})
        print(var, base, rows[-1]["sha256"][:16], flush=True)
    save("data_manifest", {"files": rows})


if __name__ == "__main__":
    main()
