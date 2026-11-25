#!/usr/bin/env bash
# gl1-seq whole genome on top of the chr21 pilot: GRCh38 in full (every sequence of the no-alt analysis
# set but chrEBV) with its soft-mask and overview layers, every GENCODE 50 gene and the UniProt proteins
# of the coding genes, and the same 12 open-access genomes (four 1000 Genomes trios) over chr1-chr22 and
# chrX, written to the pilot's GenomeStore and GenomeRegistry with the pilot's key. chr21's objects are
# on chain already and are not sent again. The new assembly and genome entries are new registry
# entries beside the pilot's, which stay (mark them superseded at the end if they should be hidden).
# Run the stages in order; each can be run again. genome/WHOLE_GENOME.md explains each one.
#
#   export W=~/gsq/grch38                     # this run's folder (inputs/, work/, pack/)
#   export PILOT=~/gsq/pilot21                # the pilot's folder: its inputs and contracts.json are reused
#   export FROM=0x4dd43a38be45670a3FbDF57da1F00f05c9534F6B KEY=~/.gsq/owner.key   # the pilot's account and key
#   genome/whole_genome.sh fetch       # the pilot's inputs, the panel's other 22 files (sizes shown first), checksums
#   genome/whole_genome.sh prepare     # the 12 samples' columns, the pack and plan, every haplotype rebuilt,
#                                      # chr21 compared with the chain's, the cost (hours; nothing is sent)
#   genome/whole_genome.sh rehearse    # optional: pilot then whole genome on a local test chain (pyrevm; a large machine)
#   genome/whole_genome.sh push        # write it (asks yes; run again to go on after a stop)
#   genome/whole_genome.sh check       # read the chain back and compare it with the pack
#   genome/whole_genome.sh supersede   # optional: mark the 13 pilot entries superseded (asks yes)
#   genome/whole_genome.sh atlas       # how to hand the pack to the atlas server
#
# Settings: W (required), PILOT (the pilot's folder: inputs and contracts), FROM and KEY (prepare's plan
# and push, supersede), RPC (default https://rpc.genesisl1.org), GWEI (default 50), JOBS (default: half
# the CPUs), VCF_JOBS (panel files subset at once, default 4), INFLIGHT (push: gas of the transactions
# in flight, default 400000000: two or three a block; 0 sends one at a time), MAXTX (call data per
# transaction, default 380000), STORE and REGISTRY (default: the pilot's contracts.json, or GenesisL1's),
# SAMPLES (default the pilot's 12), SPACE_OK=1 (go on with less free space than asked), OFFLINE=1
# (prepare without reading the pilot from the chain: nothing superseded named, chr21 not compared),
# SEX_OK=1 (go on although a man's chrX has as many heterozygous genotypes as two copies give),
# EXCLUDE (sequences left out where the reference file holds them, default chrEBV).
# Signing with KEY needs `pip install eth-account`; the key file holds the hex private key (chmod 600)
# and is never printed. Only open-access genomes are written: chain state is permanent.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GSQ="$(dirname "$HERE")"
: "${W:?set W to the folder of this run}"
RPC="${RPC:-https://rpc.genesisl1.org}"
GWEI="${GWEI:-50}"
JOBS="${JOBS:-$(( $(nproc 2>/dev/null || echo 2) / 2 > 0 ? $(nproc 2>/dev/null || echo 2) / 2 : 1 ))}"
VCF_JOBS="${VCF_JOBS:-4}"
INFLIGHT="${INFLIGHT:-400000000}"
MAXTX="${MAXTX:-380000}"
# the pilot's four parent-child trios of the 1000 Genomes 30x panel: child, father, mother (IGSR pedigree file)
SAMPLES="${SAMPLES:-NA12878 NA12891 NA12892 NA19240 NA19239 NA19238 HG00514 HG00512 HG00513 HG00733 HG00731 HG00732}"
NAME="GRCh38"
EXCLUDE="${EXCLUDE-chrEBV}"         # sequences of the reference file left out (comma-separated), where it has them
# GenesisL1's genome contracts (the pilot's), used when no contracts.json is found
MAIN_STORE=0x955ee39cCa0E281cb74B672ADe7dbc3ced1E5374
MAIN_REGISTRY=0x7380e7787566eb1a2f069aeefb9664abbebae020

IN="$W/inputs"; WK="$W/work"; PACK="$W/pack"; VD="$WK/vcf"
REF_URL=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/hg38.analysisSet.fa.gz
REF_MD5_URL=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/md5sum.txt
GTF_URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz
GTF_MD5_URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/MD5SUMS
PROT_URL='https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29'
HGNC_URL=https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
KG=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
PANEL_DIR=$KG/working/20220422_3202_phased_SNV_INDEL_SV
PED_URL=$KG/20130606_g1k_3202_samples_ped_population.txt

REF="$IN/hg38.analysisSet.fa.gz"; GTF="$IN/gencode.v50.annotation.gtf.gz"; PROT="$IN/uniprot_human_reviewed.fasta.gz"
HGNC="$IN/hgnc_complete_set.txt"; PED="$IN/$(basename "$PED_URL")"
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"

say() { printf '\n== %s\n' "$*"; }
need() { command -v "$1" >/dev/null || { echo "needs $1 (on Ubuntu: sudo apt install $2)" >&2; exit 1; }; }
get() {  # url file: download (resumes), into the inputs folder only; fails when the download does
    [ -s "$2" ] && [ ! -e "$2.part" ] && { echo "have $(basename "$2")"; return 0; }
    : > "$2.part"
    curl -fL --retry 5 --retry-delay 10 -C - -o "$2" "$1" || return 1
    rm -f "$2.part"
}
check_md5() {  # sums-file name: the publisher's MD5 where it publishes one (a mismatch stops the run)
    if [ -s "$1" ] && grep -q " \*\?$2\$" "$1"; then
        ( cd "$IN" && grep " \*\?$2\$" "$1" | sed 's/ \*/  /' | md5sum -c - )
    else
        echo "$2: no published MD5 found; its SHA-256 is recorded in SHA256SUMS and the metadata"
    fi
}
contracts() {
    if [ -n "${STORE:-}" ] && [ -n "${REGISTRY:-}" ]; then return; fi
    local cj="${PILOT:+$PILOT/contracts.json}"
    if [ -n "$cj" ] && [ -s "$cj" ]; then
        STORE=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["store"])' "$cj")
        REGISTRY=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["registry"])' "$cj")
    else
        STORE=$MAIN_STORE; REGISTRY=$MAIN_REGISTRY
    fi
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
    : "${FROM:?set FROM to the address of the pilot account}" "${KEY:?set KEY to its key file}"
    [ -r "$KEY" ] || { echo "cannot read $KEY" >&2; exit 1; }
    python3 -I -c 'import eth_account' 2>/dev/null || { echo "signing needs: pip install eth-account" >&2; exit 1; }
}
python_ok() {
    python3 -I - "$GSQ" <<'EOF2'
import sys
sys.path.insert(0, sys.argv[1])
import gl1seq
from gl1seq.hashing import KECCAK_BACKEND
if KECCAK_BACKEND != "pycryptodome":
    raise SystemExit("Keccak is pure Python here: a whole genome would take days. Install it: pip install pycryptodome")
print("gl1seq %s, Keccak by %s" % (gl1seq.__version__, KECCAK_BACKEND))
EOF2
}
pilot_input() {  # name: the pilot's copy of an input, linked (or copied) into this run's inputs, its SHA-256 checked
    local src="$PILOT/inputs/$1"
    [ -n "${PILOT:-}" ] && [ -s "$src" ] || return 1
    if [ ! -s "$IN/$1" ]; then
        ln "$src" "$IN/$1" 2>/dev/null || cp -p --reflink=auto "$src" "$IN/$1" || { rm -f "$IN/$1"; return 1; }
    fi
    echo "from the pilot: $1"
}

subset_one() {  # sequence file: the 12 samples' columns of a panel file, sites where one of them differs
    local out="$VD/$1.12.vcf.gz"
    if [ -s "$out" ] && [ "$out" -nt "$IN/$2" ]; then echo "have $1"; return 0; fi
    bcftools view --threads 2 -s "$LIST" -a -c 1 -Oz -o "$out.tmp" "$IN/$2" && mv "$out.tmp" "$out" && echo "subset $1"
}

stage_fetch() {
    need curl curl; mkdir -p "$IN" "$VD"
    say "the pilot's inputs (the same files, so that chr21 comes out as the pilot wrote it)"
    if [ -n "${PILOT:-}" ]; then
        [ -d "$PILOT/inputs" ] || { echo "PILOT=$PILOT has no inputs/ folder" >&2; exit 1; }
        for f in hg38.analysisSet.fa.gz gencode.v50.annotation.gtf.gz uniprot_human_reviewed.fasta.gz uniprot.headers \
                 hgnc_complete_set.txt "$(basename "$PED_URL")" ucsc_analysisSet_md5sum.txt gencode_v50_MD5SUMS; do
            pilot_input "$f" || echo "not taken from the pilot's inputs: $f (downloaded below)"
        done
        for f in "$PILOT"/inputs/1kGP_high_coverage_Illumina.chr21.*; do [ -e "$f" ] && pilot_input "$(basename "$f")"; done
        if [ -s "$PILOT/inputs/SHA256SUMS" ]; then
            ( cd "$IN" && awk '{print $2}' "$PILOT/inputs/SHA256SUMS" | while read -r f; do [ -e "$f" ] || continue
                grep "  $f\$" "$PILOT/inputs/SHA256SUMS"; done | sha256sum -c - ) || { echo "an input differs from the pilot's SHA256SUMS" >&2; exit 1; }
        fi
    else
        echo "PILOT not set: every input is downloaded. UniProt's current release may differ from the pilot's, which only"
        echo "changes descriptions and proteins (new layer objects); the genomes' chr21 must still come out as the pilot's."
    fi
    say "the reference, genes, names and pedigree (what the pilot's folder lacks)"
    get "$REF_URL" "$REF"; get "$GTF_URL" "$GTF"; get "$HGNC_URL" "$HGNC"; get "$PED_URL" "$PED"
    if [ ! -s "$PROT" ]; then
        curl -fL --retry 3 -D "$IN/uniprot.headers" -o "$PROT.tmp" "$PROT_URL" && mv "$PROT.tmp" "$PROT"
    fi
    [ -s "$IN/ucsc_analysisSet_md5sum.txt" ] || curl -fsSL -o "$IN/ucsc_analysisSet_md5sum.txt" "$REF_MD5_URL" || true
    [ -s "$IN/gencode_v50_MD5SUMS" ] || curl -fsSL -o "$IN/gencode_v50_MD5SUMS" "$GTF_MD5_URL" || true
    check_md5 "$IN/ucsc_analysisSet_md5sum.txt" hg38.analysisSet.fa.gz
    check_md5 "$IN/gencode_v50_MD5SUMS" gencode.v50.annotation.gtf.gz
    say "the panel's files, one a sequence (chr1-chr22, chrX): resumable"
    curl -fsSL "$PANEL_DIR/" -o "$IN/panel_index.html" || { echo "cannot list $PANEL_DIR/" >&2; exit 1; }
    # each sequence's file as the directory lists it, its latest version where there are several (.v2, ...);
    # their sizes as the listing gives them, against the free space (SPACE_OK=1 downloads anyway)
    python3 -I - "$IN/panel_index.html" "$VD/panel_files.txt" "$IN" "${SPACE_OK:-}" $CHROMS <<'EOF2'
import os, re, shutil, sys
html, out, ind, space_ok, chroms = open(sys.argv[1], errors="replace").read(), sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]
names = set(re.findall(r'href="(?:[^"]*/)?(1kGP_high_coverage_Illumina\.[^"/]+\.vcf\.gz)"', html))
UNIT = {"": 1, "K": 1e3, "M": 1e6, "G": 1e9, "T": 1e12}
def size(name):
    """The size the listing gives beside a file (2.6G, 512M or a count of bytes), or None."""
    m = re.search(r'href="(?:[^"]*/)?%s"' % re.escape(name), html)
    if m is None:
        return None
    row = html[m.start():m.start() + 800].split("<a ", 1)[0]      # this file's row, up to the next link
    row = re.sub(r"<[^>]*>", " ", row.split("</a>", 1)[-1])        # after the file's name, as text
    m = re.search(r"(?<![-:.\w])(\d+(?:\.\d+)?)([KMGT]?)(?![-:\w])", row)
    return float(m.group(1)) * UNIT[m.group(2)] if m else None
rows, total, left, unknown = [], 0.0, 0.0, 0
for ch in chroms:
    pat = re.compile(r"1kGP_high_coverage_Illumina\.%s\.filtered\.SNV_INDEL_SV_phased_panel(?:\.v(\d+))?\.vcf\.gz$" % re.escape(ch))
    got = sorted((int(m.group(1) or 1), n) for n in names for m in [pat.match(n)] if m)
    if not got:
        raise SystemExit("no panel file for %s in the directory's listing" % ch)
    name = got[-1][1]
    rows.append("%s %s" % (ch, name))
    sz = size(name)
    if sz is None:
        unknown += 1
        continue
    have = os.path.getsize(os.path.join(ind, name)) if os.path.exists(os.path.join(ind, name)) else 0
    total += sz
    left += max(0.0, sz - have)
open(out, "w").write("\n".join(rows) + "\n")
print("\n".join(rows))
free = shutil.disk_usage(ind).free
print("the panel's %d files: about %.1f GB as listed%s; %.1f GB of it still to download; %.1f GB free here"
      % (len(rows), total / 1e9, " (%d without a size in the listing)" % unknown if unknown else "", left / 1e9, free / 1e9))
need = left + 30e9                      # and about 25 GB for prepare's subsets, work files and pack
if left > 0 and free < need and not space_ok:
    raise SystemExit("not enough space: the downloads and the prepare stage need about %.0f GB, %.0f GB are free. Free some "
                     "(or set W to a larger disk), or run with SPACE_OK=1 to download anyway" % (need / 1e9, free / 1e9))
EOF2
    while read -r _ f; do
        get "$PANEL_DIR/$f" "$IN/$f"
        get "$PANEL_DIR/$f.tbi" "$IN/$f.tbi" || { rm -f "$IN/$f.tbi" "$IN/$f.tbi.part"; echo "no index for $f (not needed)"; }
    done < "$VD/panel_files.txt"
    say "checksums"
    for f in "$REF" "$GTF" "$PROT"; do gzip -t "$f" || { echo "$f is not a whole gzip file: delete it and fetch again" >&2; exit 1; }; done
    while read -r _ f; do
        gzip -t "$IN/$f" || { echo "$IN/$f is not a whole gzip file: delete it and fetch again" >&2; exit 1; }
    done < "$VD/panel_files.txt"
    echo "the gzip files are whole"
    local panel_names; mapfile -t panel_names < <(awk '{print $2}' "$VD/panel_files.txt")
    ( cd "$IN" && sha256sum hg38.analysisSet.fa.gz gencode.v50.annotation.gtf.gz uniprot_human_reviewed.fasta.gz \
        hgnc_complete_set.txt "$(basename "$PED_URL")" "${panel_names[@]}" > SHA256SUMS && cat SHA256SUMS )
    if [ -n "${PILOT:-}" ] && [ -s "$PILOT/inputs/SHA256SUMS" ]; then
        python3 -I - "$PILOT/inputs/SHA256SUMS" "$IN/SHA256SUMS" <<'EOF2'
import sys
old = dict(reversed(l.split()) for l in open(sys.argv[1]) if l.strip())
new = dict(reversed(l.split()) for l in open(sys.argv[2]) if l.strip())
diff = [f for f in old if f in new and old[f] != new[f]]
if diff:
    raise SystemExit("not the pilot's files: %s" % ", ".join(diff))
print("the files the pilot used are the same: %s" % ", ".join(sorted(f for f in old if f in new)))
EOF2
    fi
}

stage_prepare() {
    : "${FROM:?set FROM to the address of the pilot account: the plan computes the contract addresses from it}"
    for f in "$REF" "$GTF" "$PROT" "$HGNC" "$PED" "$VD/panel_files.txt"; do [ -s "$f" ] || { echo "missing $f: run fetch" >&2; exit 1; }; done
    need bcftools bcftools
    python_ok
    contracts
    mkdir -p "$WK" "$VD"
    # this run's checks only: push needs prepared.ok, written once every check below has passed
    rm -f "$WK/prepared.ok" "$WK/verify.log" "$WK/sexcheck.log" "$WK/compare.log" "$WK/cost.txt"
    local free; free=$(df -Pk "$W" | awk 'NR==2 {print int($4/1048576)}')
    [ "$free" -ge 25 ] || [ -n "${SPACE_OK:-}" ] || { echo "only $free GB free in $W: the pack, its work files and the subsets need about 25 GB (SPACE_OK=1 goes on anyway)" >&2; exit 1; }
    say "the 12 samples' columns of each panel file (bcftools, $VCF_JOBS files at once; as the pilot made chr21's)"
    if [ -n "${PILOT:-}" ] && [ -s "$PILOT/work/chr21.pilot.vcf.gz" ] && [ ! -s "$VD/chr21.12.vcf.gz" ]; then
        # chr21: the pilot's own subset, the very file its deltas were made from
        ln "$PILOT/work/chr21.pilot.vcf.gz" "$VD/chr21.12.vcf.gz" 2>/dev/null || cp -p "$PILOT/work/chr21.pilot.vcf.gz" "$VD/chr21.12.vcf.gz"
        echo "chr21: the pilot's own subset ($PILOT/work/chr21.pilot.vcf.gz)"
    fi
    LIST=$(echo $SAMPLES | tr ' ' ','); export LIST VD IN
    export -f subset_one
    xargs -P "$VCF_JOBS" -n 2 bash -c 'subset_one "$@"' _ < "$VD/panel_files.txt"
    say "the pilot's entries on chain (what the new ones supersede; chr21 is compared with them)"
    if [ -z "${OFFLINE:-}" ]; then
        python3 -I "$GSQ/genome/whole_genome.py" pilot --rpc "$RPC" --registry "$REGISTRY" --out "$WK/pilot.json"
    else
        echo "OFFLINE: the pilot is not read; the entries will not name what they supersede and chr21 is not compared"
        rm -f "$WK/pilot.json"
    fi
    say "the reference file's sequences, and which of EXCLUDE ($EXCLUDE) it holds"
    if [ ! -s "$WK/reference_names.txt" ] || [ "$REF" -nt "$WK/reference_names.txt" ]; then
        zcat "$REF" | grep '^>' | cut -c2- | awk '{print $1}' > "$WK/reference_names.txt.tmp"
        mv "$WK/reference_names.txt.tmp" "$WK/reference_names.txt"
    fi
    local drop="" x
    for x in ${EXCLUDE//,/ }; do
        if grep -qxF "$x" "$WK/reference_names.txt"; then drop="${drop:+$drop,}$x"; fi
    done
    echo "$(wc -l < "$WK/reference_names.txt") sequences; left out: ${drop:-none}"
    local ex=(); [ -n "$drop" ] && ex=(--exclude "$drop")
    say "metadata (sex, populations and families from the IGSR pedigree file)"
    local pilot_arg=(); [ -s "$WK/pilot.json" ] && pilot_arg=(--pilot "$WK/pilot.json")
    python3 -I "$GSQ/genome/whole_genome.py" inputs --work "$WK" --ped "$PED" --vcf-dir "$VD" --samples "$SAMPLES" \
        --sums "$IN/SHA256SUMS" --panel-url "$PANEL_DIR/" --ref-url "$REF_URL" --gtf-url "$GTF_URL" \
        --uniprot-headers "$IN/uniprot.headers" --exclude "$drop" ${pilot_arg[@]+"${pilot_arg[@]}"}
    say "prepare (nothing is sent; hours: every haplotype is built to record its id)"
    rm -rf "${W:?}/pack"
    python3 -I "$GSQ/genome/prepare.py" --reference "$REF" --name "$NAME" ${ex[@]+"${ex[@]}"} \
        --assembly-meta "$WK/assembly-meta.json" --genes "$GTF" --gene-names "$HGNC" --proteins "$PROT" \
        --genes-meta "$WK/genes-meta.json" --genomes "$WK/genomes.json" --deployer "$FROM" --out "$PACK" --jobs "$JOBS" \
        --plan-by-entry --max-call-objects 4096 --max-tx-bytes "$MAXTX" --max-tx-gas 300000000 2>&1 | tee "$WK/prepare.log"
    python3 -I - "$PACK/state.json" "$STORE" "$REGISTRY" <<'EOF2'
import json, sys
st = json.load(open(sys.argv[1]))
if (st["store"].lower(), st["registry"].lower()) != (sys.argv[2].lower(), sys.argv[3].lower()):
    raise SystemExit("the plan's contracts are %s and %s, not %s and %s: set FROM to the account that deployed them"
                     % (st["store"], st["registry"], sys.argv[2], sys.argv[3]))
print("the plan's contracts are the pilot's: %s and %s" % (st["store"], st["registry"]))
EOF2
    say "every haplotype rebuilt from the pack, every reference sequence too, every id checked ($JOBS at a time)"
    python3 -I "$GSQ/genome/verify.py" verify "$PACK/genome.gsqpack" --jobs "$JOBS" --reference > "$WK/verify.log" 2>&1 \
        || { tail -20 "$WK/verify.log"; echo "the pack does not rebuild: see $WK/verify.log" >&2; exit 1; }
    tail -1 "$WK/verify.log"
    say "each man's chrX against his own genotypes (one copy: few heterozygous ones outside the PARs)"
    if ! python3 -I "$GSQ/genome/whole_genome.py" sexcheck --out "$PACK" --genomes "$WK/genomes.json" | tee "$WK/sexcheck.log"; then
        [ -n "${SEX_OK:-}" ] || { echo "a man's chrX does not look like one copy (see $WK/sexcheck.log): stopped here; SEX_OK=1 goes on" >&2; exit 1; }
        echo "SEX_OK=1: going on"
    fi
    if [ -s "$WK/pilot.json" ]; then
        say "chr21 against the pilot's on chain"
        python3 -I "$GSQ/genome/whole_genome.py" compare --pack "$PACK/genome.gsqpack" --pilot "$WK/pilot.json" | tee "$WK/compare.log"
    fi
    say "cost at $GWEI gwei"
    python3 -I "$GSQ/genome/whole_genome.py" cost --out "$PACK" --gwei "$GWEI" --rpc "$RPC" --from "$FROM" | tee "$WK/cost.txt"
    date -u +%Y-%m-%dT%H:%M:%SZ > "$WK/prepared.ok"
    echo "browse the pack before writing it: open $GSQ/genome/ui/dist/gl1seq-genome.html and choose $PACK/genome.gsqpack"
}

stage_rehearse() {
    [ -s "$PACK/plan.jsonl" ] || { echo "run prepare first" >&2; exit 1; }
    python3 -I -c 'import pyrevm' 2>/dev/null || { echo "the rehearsal needs: pip install pyrevm" >&2; exit 1; }
    say "the pilot, then the whole genome, on a local test chain (revm); nothing leaves this machine (hours, and much memory: the test chain holds every object)"
    python3 -I - "$GSQ" "$PACK" "$GWEI" "${PILOT:+$PILOT/pack}" <<'EOF'
import importlib.util, io, json, os, sys
from contextlib import redirect_stdout
gsq, pack, gwei, pilot = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
sys.path[:0] = [gsq, os.path.join(gsq, "tests")]
from genome_rpc import Node, serve
spec = importlib.util.spec_from_file_location("gsq_genome_deploy", os.path.join(gsq, "genome", "deploy.py"))
D = importlib.util.module_from_spec(spec); spec.loader.exec_module(D)
ME = "0x" + "10" + "00" * 18 + "01"
node = Node([ME]); node.base_fee = int(float(gwei) * 1e9)
srv, url = serve(node)
def run(argv):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = D.main(argv)
    return code, buf.getvalue()
code, out = run(["deploy", "--rpc", url, "--from", ME, "--yes", "--gas-price-gwei", gwei])
addr = json.loads(out[out.index("{"):])
for folder in ([pilot] if pilot and os.path.exists(os.path.join(pilot, "plan.jsonl")) else []) + [pack]:
    log = os.path.join(folder, "push.log")
    keep = open(log).read() if os.path.exists(log) else None
    code, out = run(["push", "--rpc", url, "--from", ME, "--yes", "--gas-price-gwei", gwei, "--out", folder,
                     "--store", addr["store"], "--registry", addr["registry"]])
    print(folder, out.strip().splitlines()[-2])
    if keep is None:
        os.remove(log)
    else:
        open(log, "w").write(keep)
code, vout = run(["verify", "--rpc", url, "--out", pack, "--store", addr["store"], "--registry", addr["registry"], "--codes", "2000"])
print(vout.strip().splitlines()[-1])
srv.shutdown()
sys.exit(code)
EOF
}

stage_push() {
    signer; contracts; show_balance
    [ -s "$PACK/plan.jsonl" ] || { echo "run prepare first" >&2; exit 1; }
    [ -s "$WK/prepared.ok" ] || { echo "prepare did not finish with every check passed (see $WK/): run prepare: not pushed" >&2; exit 1; }
    if [ -s "$WK/compare.log" ] && grep -q '^DIFF' "$WK/compare.log"; then
        echo "prepare found chr21 differing from the pilot's (see $WK/compare.log): not pushed" >&2; exit 1
    fi
    if [ ! -s "$WK/sexcheck.log" ] || { grep -q '^SUSPECT' "$WK/sexcheck.log" && [ -z "${SEX_OK:-}" ]; }; then
        echo "prepare's check of the men's chrX did not pass (see $WK/sexcheck.log; run prepare; SEX_OK=1 goes on): not pushed" >&2; exit 1
    fi
    say "writing the whole genome to GenomeStore $STORE and GenomeRegistry $REGISTRY (asks yes; resumable)"
    echo "entry by entry: the reference and its assembly first, then each genome; what is on chain already is left out"
    python3 -I "$GSQ/genome/deploy.py" push --rpc "$RPC" --from "$FROM" --key-file "$KEY" --gas-price-gwei "$GWEI" \
        --out "$PACK" --store "$STORE" --registry "$REGISTRY" --max-tx-bytes "$MAXTX" --inflight-gas "$INFLIGHT" --base-fee-wait 60 \
        2>&1 | tee -a "$WK/push.out"
}

stage_check() {
    contracts
    say "the chain read back against the pack (every object's word, 2000 data contracts' code, sequences, entries)"
    python3 -I "$GSQ/genome/deploy.py" verify --rpc "$RPC" --out "$PACK" --store "$STORE" --registry "$REGISTRY" --codes 2000 --jobs 8
    echo "browse the chain: $GSQ/genome/ui/dist/gl1seq-genome.html?rpc=$RPC&registry=$REGISTRY"
}

stage_supersede() {
    signer; contracts
    [ -s "$WK/pilot.json" ] || { echo "no $WK/pilot.json: run prepare (online) first" >&2; exit 1; }
    say "the registry checked first: the pilot is marked superseded only once every new entry is there, as in the pack"
    python3 -I "$GSQ/genome/whole_genome.py" entries --rpc "$RPC" --registry "$REGISTRY" --pack "$PACK/genome.gsqpack" \
        || { echo "the registry does not hold every new entry yet: run push (and check) first" >&2; exit 1; }
    local ids; ids=$(python3 -I -c 'import json,sys; p=json.load(open(sys.argv[1])); print(",".join([p["assembly"]["id"]]+[g["id"] for g in p["genomes"]]))' "$WK/pilot.json")
    say "the pilot's 13 entries (its assembly and 12 genomes) set to superseded (asks yes; the data stays)"
    python3 -I "$GSQ/genome/deploy.py" status --rpc "$RPC" --from "$FROM" --key-file "$KEY" --gas-price-gwei "$GWEI" \
        --registry "$REGISTRY" --status superseded --ids "$ids"
}

stage_atlas() {
    [ -s "$PACK/genome.gsqpack" ] || { echo "run prepare first" >&2; exit 1; }
    cat <<EOF2
The atlas (app.gl1-seq.com) reads the pilot's registry, so it finds the new entries by itself and
fetches their objects from the chain: hours for a whole genome. Given the pack first (before, during
or after the push), it takes the pack's objects, each checked against its id, and reads from the
chain only what the pack lacks. Copy the pack to the server:

  scp $PACK/genome.gsqpack SERVER:

then on the server, in the folder that holds genome.gsqpack and gl1seq-atlas-1.2.2 (unpacked):

  sudo PACK="\$PWD/genome.gsqpack" gl1seq-atlas-1.2.2/install.sh

An upgrade keeps the atlas's data and settings. The web3 edition (web3.gl1-seq.com) reads the chain
in each reader's browser: nothing to do.
EOF2
}

case "${1:-}" in
    fetch|prepare|rehearse|push|check|supersede|atlas) "stage_$1" ;;
    *) awk 'NR > 1 && /^#/ { print; next } NR > 1 { exit }' "$0"; exit 2 ;;
esac
