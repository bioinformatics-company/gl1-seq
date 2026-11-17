#!/usr/bin/env bash
# gl1-seq chr21 pilot: GRCh38 chr21 with its soft-mask and overview layers, the GENCODE genes and
# UniProt proteins of chr21, and 12 open-access genomes (four 1000 Genomes trios), written to
# GenomeStore and GenomeRegistry on GenesisL1. Run the stages in order; each can be run again.
#
#   export W=~/gsq/pilot21                    # work folder (inputs/, work/, pack/, contracts.json)
#   export FROM=0xYOUR_ADDRESS KEY=~/.gsq/owner.key   # the deploying account; it owns the registry
#   genome/pilot_chr21.sh newkey     # optional: make a new owner key (prints its address only)
#   genome/pilot_chr21.sh fetch      # download the public inputs, check their checksums
#   genome/pilot_chr21.sh prepare    # build the pack and plan, check every id offline, show the cost
#   genome/pilot_chr21.sh rehearse   # optional: the whole write on a local test chain (needs pyrevm)
#   genome/pilot_chr21.sh deploy     # GenomeStore + GenomeRegistry on GenesisL1 (once; asks yes)
#   genome/pilot_chr21.sh push       # write everything (asks yes; run again to go on after a stop)
#   genome/pilot_chr21.sh check      # read the chain back and compare it with the pack
#
# Settings: W (required), FROM and KEY (deploy, push), RPC (default https://rpc.genesisl1.org),
# GWEI (gas price, default 50), JOBS (default: half the CPUs), SAMPLES (default: the 12 below),
# MAXTX (push: call data per transaction at most, default 384000; lowered by itself whenever the
# endpoint refuses a transaction, as rpc.genesisl1.org refused the first of 5.11.13 with HTTP 413).
# Signing with KEY needs `pip install eth-account`; the key file holds the hex private key
# (chmod 600) and is never printed. Only open-access genomes are written: chain state is permanent.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GSQ="$(dirname "$HERE")"
: "${W:?set W to the pilot work folder}"
RPC="${RPC:-https://rpc.genesisl1.org}"
GWEI="${GWEI:-50}"
JOBS="${JOBS:-$(( $(nproc 2>/dev/null || echo 2) / 2 > 0 ? $(nproc 2>/dev/null || echo 2) / 2 : 1 ))}"
# four parent-child trios of the 1000 Genomes 30x panel: child, father, mother (from the IGSR pedigree file)
SAMPLES="${SAMPLES:-NA12878 NA12891 NA12892 NA19240 NA19239 NA19238 HG00514 HG00512 HG00513 HG00733 HG00731 HG00732}"
NAME="GRCh38 chr21 (pilot)"

IN="$W/inputs"; WK="$W/work"; PACK="$W/pack"
REF_URL=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/hg38.analysisSet.fa.gz
REF_MD5_URL=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/md5sum.txt
GTF_URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz
GTF_MD5_URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/MD5SUMS
PROT_URL='https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29'
HGNC_URL=https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
KG=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
VCF_URL=$KG/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr21.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
PED_URL=$KG/20130606_g1k_3202_samples_ped_population.txt

REF="$IN/hg38.analysisSet.fa.gz"; GTF="$IN/gencode.v50.annotation.gtf.gz"; PROT="$IN/uniprot_human_reviewed.fasta.gz"
HGNC="$IN/hgnc_complete_set.txt"; VCF="$IN/$(basename "$VCF_URL")"; PED="$IN/$(basename "$PED_URL")"

say() { printf '\n== %s\n' "$*"; }
need() { command -v "$1" >/dev/null || { echo "needs $1" >&2; exit 1; }; }
get() {  # url file: download (resumes), into the inputs folder only
    [ -s "$2" ] && [ ! -e "$2.part" ] && { echo "have $(basename "$2")"; return; }
    : > "$2.part"; curl -fL --retry 3 -C - -o "$2" "$1"; rm -f "$2.part"
}
check_md5() {  # sums-file name: the publisher's MD5 where it publishes one (a mismatch stops the run)
    if [ -s "$1" ] && grep -q " \*\?$2\$" "$1"; then
        ( cd "$IN" && grep " \*\?$2\$" "$1" | sed 's/ \*/  /' | md5sum -c - )
    else
        echo "$2: no published MD5 found; its SHA-256 is recorded in SHA256SUMS and the metadata"
    fi
}
contracts() {
    [ -s "$W/contracts.json" ] || { echo "no $W/contracts.json: run the deploy stage first" >&2; exit 1; }
    STORE=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["store"])' "$W/contracts.json")
    REGISTRY=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["registry"])' "$W/contracts.json")
}
show_balance() {
    python3 -I - "$GSQ" "$RPC" "$FROM" <<'EOF2'
import sys
sys.path.insert(0, sys.argv[1])
from gl1seq.chain import Rpc
rpc = Rpc(sys.argv[2])
bal = int(rpc("eth_getBalance", sys.argv[3], "latest"), 16)
base = int((rpc("eth_getBlockByNumber", "latest", False) or {}).get("baseFeePerGas", "0x0"), 16)
print("%s holds %.4f L1; base fee now %.4g gwei" % (sys.argv[3], bal / 1e18, base / 1e9))
EOF2
}
signer() {
    : "${FROM:?set FROM to the deploying address}" "${KEY:?set KEY to its key file}"
    [ -r "$KEY" ] || { echo "cannot read $KEY" >&2; exit 1; }
    python3 -I -c 'import eth_account' 2>/dev/null || { echo "signing needs: pip install eth-account" >&2; exit 1; }
}

stage_newkey() {
    : "${KEY:?set KEY to where the new key file goes}"
    [ -e "$KEY" ] && { echo "$KEY exists already; not overwritten" >&2; exit 1; }
    python3 -I -c 'import eth_account' 2>/dev/null || { echo "needs: pip install eth-account" >&2; exit 1; }
    mkdir -p "$(dirname "$KEY")"
    ( umask 077; python3 -I - "$KEY" <<'EOF'
import sys
from eth_account import Account
a = Account.create()
with open(sys.argv[1], "w") as f:
    f.write(a.key.hex() + "\n")
print(a.address)
EOF
    )
    echo "key written to $KEY (mode 600). Back it up: this account owns the registry. Fund it, then: export FROM=<the address above>"
}

stage_fetch() {
    need curl; mkdir -p "$IN"
    say "downloads (about 1.5 GB) into $IN"
    get "$REF_URL" "$REF"; get "$GTF_URL" "$GTF"
    get "$HGNC_URL" "$HGNC"; get "$PED_URL" "$PED"
    get "$VCF_URL" "$VCF"; get "$VCF_URL.tbi" "$VCF.tbi"
    if [ ! -s "$PROT" ]; then   # UniProt: a query, so the release comes from the response headers
        curl -fL --retry 3 -D "$IN/uniprot.headers" -o "$PROT.tmp" "$PROT_URL" && mv "$PROT.tmp" "$PROT"
    fi
    say "checksums"
    curl -fsSL -o "$IN/ucsc_analysisSet_md5sum.txt" "$REF_MD5_URL" || true
    curl -fsSL -o "$IN/gencode_v50_MD5SUMS" "$GTF_MD5_URL" || true
    check_md5 "$IN/ucsc_analysisSet_md5sum.txt" hg38.analysisSet.fa.gz
    check_md5 "$IN/gencode_v50_MD5SUMS" gencode.v50.annotation.gtf.gz
    for f in "$REF" "$GTF" "$VCF" "$PROT"; do gzip -t "$f" || { echo "$f is not a whole gzip file: delete it and fetch again" >&2; exit 1; }; done
    echo "the gzip files are whole"
    ( cd "$IN" && sha256sum hg38.analysisSet.fa.gz gencode.v50.annotation.gtf.gz uniprot_human_reviewed.fasta.gz \
        hgnc_complete_set.txt "$(basename "$VCF")" "$(basename "$PED")" > SHA256SUMS && cat SHA256SUMS )
}

stage_prepare() {
    for f in "$REF" "$GTF" "$PROT" "$HGNC" "$VCF" "$PED"; do [ -s "$f" ] || { echo "missing $f: run fetch" >&2; exit 1; }; done
    : "${FROM:?set FROM to the deploying address, which the plan records}"
    mkdir -p "$WK"
    local vcf="$VCF"
    if command -v bcftools >/dev/null; then
        say "the 12 samples' columns of the panel (bcftools)"
        bcftools view --threads "$JOBS" -s "$(echo $SAMPLES | tr ' ' ',')" -a -c 1 -Oz -o "$WK/chr21.pilot.vcf.gz" "$VCF"
        vcf="$WK/chr21.pilot.vcf.gz"
    else
        echo "bcftools not found: prepare reads the whole 3,202-sample file (slower)"
    fi
    say "metadata (populations and families from the IGSR pedigree file)"
    python3 -I - "$PED" "$vcf" "$WK" "$IN/SHA256SUMS" "$IN/uniprot.headers" "$VCF_URL" "$REF_URL" "$GTF_URL" $SAMPLES <<'EOF'
import json, os, sys
ped, vcf, wk, sums, uph, vcf_url, ref_url, gtf_url = sys.argv[1:9]
samples = sys.argv[9:]
rows = [l.split() for l in open(ped) if l.strip()]
head = rows[0]
need = ["FamilyID", "SampleID", "FatherID", "MotherID", "Population", "Superpopulation"]
if any(h not in head for h in need):
    raise SystemExit("the pedigree file's header is %r, not the IGSR columns %r" % (head, need))
col = {h: head.index(h) for h in need}
by = {r[col["SampleID"]]: r for r in rows[1:]}
missing = [s for s in samples if s not in by]
if missing:
    raise SystemExit("not in the IGSR pedigree file: %s" % ", ".join(missing))
sha = {}
if os.path.exists(sums):
    for l in open(sums):
        h, f = l.split()
        sha[f] = h
release = {}
if os.path.exists(uph):
    for l in open(uph, errors="replace"):
        k, _, v = l.partition(":")
        if k.strip().lower() in ("x-uniprot-release", "x-uniprot-release-date"):
            release[k.strip().lower()] = v.strip()
genomes = []
for s in samples:
    r = by[s]
    meta = {"dataset": "1000 Genomes Project (IGSR), 30x high-coverage, phased SNV/INDEL/SV panel 20220422",
            "consent": "open access (IGSR data reuse policy)", "source": vcf_url,
            "source_sha256": sha.get(os.path.basename(vcf_url), ""),
            "population": r[col["Population"]], "superpopulation": r[col["Superpopulation"]],
            "family": r[col["FamilyID"]], "father": r[col["FatherID"]], "mother": r[col["MotherID"]],
            "pilot": "chr21 only"}
    genomes.append({"name": s, "sample": s, "vcf": [os.path.abspath(vcf)], "meta": meta})
json.dump({"genomes": genomes}, open(os.path.join(wk, "genomes.json"), "w"), indent=1)
json.dump({"assembly": "GRCh38 (GCA_000001405.15), no-alt analysis set, UCSC sequence names", "pilot": "chr21 only",
           "source": ref_url, "source_sha256": sha.get("hg38.analysisSet.fa.gz", "")},
          open(os.path.join(wk, "assembly-meta.json"), "w"), indent=1)
json.dump({"annotation": "GENCODE release 50, comprehensive, reference chromosomes", "annotation_source": gtf_url,
           "annotation_sha256": sha.get("gencode.v50.annotation.gtf.gz", ""),
           "proteins": "UniProtKB/Swiss-Prot reviewed human entries", "proteins_licence": "CC BY 4.0",
           "uniprot_release": release.get("x-uniprot-release", ""), "uniprot_release_date": release.get("x-uniprot-release-date", ""),
           "gene_names": "HGNC complete set", "gene_names_licence": "CC0"},
          open(os.path.join(wk, "genes-meta.json"), "w"), indent=1)
for g in genomes:
    m = g["meta"]
    print("%-8s %s %s family %s" % (g["name"], m["population"], m["superpopulation"], m["family"]))
EOF
    say "prepare (nothing is sent)"
    rm -rf "${W:?}/pack"
    python3 -I "$GSQ/genome/prepare.py" --reference "$REF" --name "$NAME" --chromosomes chr21 \
        --assembly-meta "$WK/assembly-meta.json" --genes "$GTF" --gene-names "$HGNC" --proteins "$PROT" \
        --genes-meta "$WK/genes-meta.json" --genomes "$WK/genomes.json" --deployer "$FROM" --out "$PACK" --jobs "$JOBS"
    say "every haplotype rebuilt offline, every id checked"
    python3 -I "$GSQ/genome/verify.py" verify "$PACK/genome.gsqpack"
    say "cost at $GWEI gwei"
    python3 -I - "$PACK/plan.jsonl" "$GWEI" <<'EOF'
import json, sys
plan = [json.loads(l) for l in open(sys.argv[1])]
gwei = float(sys.argv[2])
by = {}
for c in plan:
    by[c["fn"]] = by.get(c["fn"], 0) + c["gas"]
deploy = 3_408_253
total = sum(by.values()) + deploy
for fn, g in sorted(by.items(), key=lambda x: -x[1]):
    print("  %-18s %8.3f billion gas  %9.2f L1" % (fn, g / 1e9, g * gwei / 1e9))
print("  %-18s %8.3f billion gas  %9.2f L1" % ("contracts", deploy / 1e9, deploy * gwei / 1e9))
print("  %d calls in the plan (push sends them in transactions of at most 384 kB of call data); total about %.2f billion gas = %.1f L1 at %g gwei"
      % (len(plan), total / 1e9, total * gwei / 1e9, gwei))
print("  fund the account with that plus about 50 L1 (each transaction reserves its gas limit until it is mined)")
EOF
    echo "browse the pack before writing it: open $GSQ/genome/ui/dist/gl1seq-genome.html and choose $PACK/genome.gsqpack"
}

stage_rehearse() {
    [ -s "$PACK/plan.jsonl" ] || { echo "run prepare first" >&2; exit 1; }
    python3 -I -c 'import pyrevm' 2>/dev/null || { echo "the rehearsal needs: pip install pyrevm" >&2; exit 1; }
    say "the whole write on a local test chain (revm), nothing leaves this machine"
    python3 -I - "$GSQ" "$PACK" "$GWEI" <<'EOF'
import importlib.util, io, json, os, sys
from contextlib import redirect_stdout
gsq, pack, gwei = sys.argv[1], sys.argv[2], sys.argv[3]
sys.path[:0] = [gsq, os.path.join(gsq, "tests")]
from genome_rpc import Node, serve
spec = importlib.util.spec_from_file_location("gsq_genome_deploy", os.path.join(gsq, "genome", "deploy.py"))
D = importlib.util.module_from_spec(spec); spec.loader.exec_module(D)
ME = "0x" + "10" + "00" * 18 + "01"
node = Node([ME]); node.base_fee = int(float(gwei) * 1e9)
node.max_body = 512 * 1024   # an endpoint that refuses requests over 512 KiB (HTTP 413), as GenesisL1's refused
                             # 5.11.13's first transaction: the push splits transactions and lowers its limit here too
srv, url = serve(node)
def run(argv):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = D.main(argv)
    return code, buf.getvalue()
code, out = run(["deploy", "--rpc", url, "--from", ME, "--yes", "--gas-price-gwei", gwei])
addr = json.loads(out[out.index("{"):])
log = os.path.join(pack, "push.log")
keep = open(log).read() if os.path.exists(log) else None
code, out = run(["push", "--rpc", url, "--from", ME, "--yes", "--gas-price-gwei", gwei, "--out", pack,
                 "--store", addr["store"], "--registry", addr["registry"]])
print(out.strip().splitlines()[-2])
code, vout = run(["verify", "--rpc", url, "--out", pack, "--store", addr["store"], "--registry", addr["registry"], "--codes", "all"])
print(vout.strip().splitlines()[-1])
if keep is None:
    os.remove(log)
else:
    open(log, "w").write(keep)
srv.shutdown()
sys.exit(code)
EOF
}

stage_deploy() {
    signer
    if [ -s "$W/contracts.json" ]; then echo "already deployed: $(cat "$W/contracts.json")"; return; fi
    show_balance
    say "GenomeStore and GenomeRegistry on $RPC at $GWEI gwei (asks yes)"
    python3 -I "$GSQ/genome/deploy.py" deploy --rpc "$RPC" --from "$FROM" --key-file "$KEY" --gas-price-gwei "$GWEI" | tee "$W/deploy.out"
    python3 -I -c 'import json,sys; t=open(sys.argv[1]).read(); json.dump(json.loads(t[t.index("{"):]), open(sys.argv[2],"w"), indent=1)' \
        "$W/deploy.out" "$W/contracts.json"
    echo "addresses saved in $W/contracts.json"
}

stage_push() {
    signer; contracts; show_balance
    say "writing the pilot to GenomeStore $STORE and GenomeRegistry $REGISTRY (asks yes; resumable)"
    python3 -I "$GSQ/genome/deploy.py" push --rpc "$RPC" --from "$FROM" --key-file "$KEY" --gas-price-gwei "$GWEI" \
        --out "$PACK" --store "$STORE" --registry "$REGISTRY" ${MAXTX:+--max-tx-bytes "$MAXTX"}
}

stage_check() {
    contracts
    say "the chain read back against the pack"
    python3 -I "$GSQ/genome/deploy.py" verify --rpc "$RPC" --out "$PACK" --store "$STORE" --registry "$REGISTRY" --codes all
    echo "browse the chain: $GSQ/genome/ui/dist/gl1seq-genome.html?rpc=$RPC&registry=$REGISTRY"
}

case "${1:-}" in
    newkey|fetch|prepare|rehearse|deploy|push|check) "stage_$1" ;;
    *) sed -n '2,21p' "$0"; exit 2 ;;
esac
