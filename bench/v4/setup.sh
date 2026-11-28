#!/usr/bin/env bash
# gl1-seq campaign setup (v62, gl1-seq 5.11.18; bench/v4/GO.md). Safe to run again: each part is skipped when it is
# already done. go.sh runs it.
#
#   bash bench/v4/setup.sh HOME_DIR DATA_DIR [CONFIG]   e.g. bash bench/v4/setup.sh ~/gsq /data/gsq
#
# 1. Python: HOME_DIR/venv (numpy, pycryptodome), made if missing; the engine-export tests.
# 2. Rust (rustup, user-local) if cargo is missing; the engine built for this CPU, its unit tests,
#    its inflate and minimizer conformance checks.
# 3. micromamba (one static binary, downloaded into its own new directory) and one environment with
#    the competitors: LevioSAM2, CrossMap, rtg-tools (bioconda / conda-forge).
# 4. samtools, bcftools, minimap2 (stock, ht3, ht4 and ht5: the reporting builds) and wgsim: builds in
#    HOME_DIR/tools are reused, missing ones built by bench/home/tools.py (5.11: also bcftools with
#    the BCFtools/liftover plugin, a competitor; left out with a note when it does not build).
# 5. The data of v60, v61 and v62: the published references (GIAB's masked GRCh38, first and second release, with
#    their lists; T2T-CHM13v2.0 and its maskedY analysis set) and the truth sets (HG001, HG002 with
#    the medically relevant genes, HG005), each fetched once (bench/home/fetch.py: its own new folder,
#    SHA-256 in the lock, kept when present); then the updates (bench/home/make_updates.py: those
#    already in HOME_DIR/ref/updates.json are kept).
# 6. The campaign configuration (default HOME_DIR/v62.json; campaign.py init), unless it exists.
set -euo pipefail
HOME_DIR="$(mkdir -p "${1:?usage: setup.sh HOME_DIR DATA_DIR}" && cd "$1" && pwd)"
DATA_DIR="$(mkdir -p "${2:?usage: setup.sh HOME_DIR DATA_DIR}" && cd "$2" && pwd)"
CFG="${3:-$HOME_DIR/v62.json}"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
log() { printf '%s %s\n' "$(date +%H:%M:%S)" "$*"; }

# ---------------------------------------------------------------------------- 1. Python
PY="$HOME_DIR/venv/bin/python3"
if [ ! -x "$PY" ]; then
  log "creating $HOME_DIR/venv (numpy, pycryptodome)"
  python3 -m venv "$HOME_DIR/venv"
  "$PY" -m pip install --quiet "numpy>=1.24" pycryptodome
fi
"$PY" -c "import numpy, Crypto" 2>/dev/null || "$PY" -m pip install --quiet "numpy>=1.24" pycryptodome
log "engine-export tests"
( cd "$ROOT" && "$PY" -m unittest tests.test_engine_export 2>&1 | tail -2 )

# ---------------------------------------------------------------------------- 2. Rust and the engine
if ! command -v cargo >/dev/null 2>&1 && [ ! -x "$HOME/.cargo/bin/cargo" ]; then
  log "installing Rust (rustup, into ~/.cargo; no root needed)"
  D="$HOME_DIR/downloads/rustup-$(date +%s)"
  mkdir -p "$D"
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs -o "$D/rustup-init.sh"
  sh "$D/rustup-init.sh" -y --profile minimal --default-toolchain stable
fi
export PATH="$HOME/.cargo/bin:$PATH"
if command -v rustup >/dev/null 2>&1 && ! cargo --version >/dev/null 2>&1; then
  log "rustup has no default toolchain: installing the stable one"
  rustup default stable
fi
log "building the engine ($(cargo --version))"
( cd "$ROOT/engine" && RUSTFLAGS="-C target-cpu=native" cargo build --release --quiet && \
  RUSTFLAGS="-C target-cpu=native" cargo test --release --quiet 2>&1 | tail -2 )
ENG="$ROOT/engine/target/release/gl1seq"
"$ENG" version
CHK="$HOME_DIR/v4checks"
mkdir -p "$CHK"
log "inflate conformance (zlib's checks on corrupt and valid streams)"
"$PY" -I "$ROOT/engine/tests/inflate_check.py" "$ENG" "$CHK/inflate" | tail -1

# ---------------------------------------------------------------------------- 3. competitors
ENV="$HOME_DIR/v4env"
MM="$HOME_DIR/micromamba/bin/micromamba"
case "$(uname -m)" in
  x86_64|amd64) MMARCH=linux-64 ;;
  aarch64|arm64) MMARCH=linux-aarch64 ;;
  *) MMARCH="" ;;
esac
if [ ! -x "$ENV/bin/leviosam2" ] || [ ! -x "$ENV/bin/CrossMap" ] || [ ! -x "$ENV/bin/rtg" ]; then
  if [ ! -x "$MM" ] && [ -n "$MMARCH" ]; then
    log "downloading micromamba ($MMARCH)"
    D="$HOME_DIR/downloads/micromamba-$(date +%s)"
    mkdir -p "$D" "$HOME_DIR/micromamba"
    curl -fsSL "https://micro.mamba.pm/api/micromamba/$MMARCH/latest" -o "$D/micromamba.tar.bz2"
    tar -xjf "$D/micromamba.tar.bz2" -C "$HOME_DIR/micromamba" bin/micromamba
  fi
  if [ -x "$MM" ]; then
    # one environment, all three in one solve; where that fails (a package missing for this CPU),
    # each on its own, and a competitor that cannot be installed is left out of the campaign (its
    # arm is skipped and the check says so)
    log "creating the competitor environment (LevioSAM2, CrossMap, rtg-tools)"
    if ! MAMBA_ROOT_PREFIX="$HOME_DIR/micromamba" "$MM" create -y -p "$ENV" -c conda-forge -c bioconda \
         "leviosam2>=0.4" "crossmap>=0.7" "rtg-tools>=3.12" >/dev/null 2>"$HOME_DIR/v4env.log"; then
      log "one solve failed (see $HOME_DIR/v4env.log): installing the competitors one by one"
      [ -d "$ENV/conda-meta" ] || MAMBA_ROOT_PREFIX="$HOME_DIR/micromamba" "$MM" create -y -p "$ENV" >/dev/null 2>>"$HOME_DIR/v4env.log" || true
      for pkg in "crossmap>=0.7" "rtg-tools>=3.12" "leviosam2>=0.4"; do
        MAMBA_ROOT_PREFIX="$HOME_DIR/micromamba" "$MM" install -y -p "$ENV" -c conda-forge -c bioconda "$pkg" >/dev/null 2>>"$HOME_DIR/v4env.log" \
          || log "WARNING: $pkg is not available here: its arm is left out (see $HOME_DIR/v4env.log)"
      done
    fi
  else
    log "WARNING: no micromamba for $(uname -m): LevioSAM2, CrossMap and rtg-tools are left out"
  fi
fi
if [ -x "$MM" ]; then
  MAMBA_ROOT_PREFIX="$HOME_DIR/micromamba" "$MM" list -p "$ENV" 2>/dev/null | grep -Ei "^ *(leviosam2|crossmap|rtg-tools|openjdk|pysam) " || true
fi

# ---------------------------------------------------------------------------- 3b. AirLift (5.11.7)
# AirLift's programs in an environment of their own, with the versions AirLift's own environment
# pins (github.com/CMU-SAFARI/AirLift, commit 038a558: bwa 0.7.18, fastremap-bio 1.0.0, seqtk 1.4).
# Its region steps are written again in bench/v4/airlift.py; its read mapper is the campaign's minimap2.
AENV="$HOME_DIR/v4airlift"
if [ ! -x "$AENV/bin/FastRemap" ] || [ ! -x "$AENV/bin/bwa" ] || [ ! -x "$AENV/bin/seqtk" ]; then
  if [ ! -x "$MM" ] && [ -n "$MMARCH" ]; then
    log "downloading micromamba ($MMARCH)"
    D="$HOME_DIR/downloads/micromamba-$(date +%s)"
    mkdir -p "$D" "$HOME_DIR/micromamba"
    curl -fsSL "https://micro.mamba.pm/api/micromamba/$MMARCH/latest" -o "$D/micromamba.tar.bz2"
    tar -xjf "$D/micromamba.tar.bz2" -C "$HOME_DIR/micromamba" bin/micromamba
  fi
  if [ -x "$MM" ]; then
    log "creating AirLift's environment (bwa 0.7.18, fastremap-bio 1.0.0, seqtk 1.4)"
    MAMBA_ROOT_PREFIX="$HOME_DIR/micromamba" "$MM" create -y -p "$AENV" -c conda-forge -c bioconda \
        "bwa=0.7.18" "fastremap-bio=1.0.0" "seqtk=1.4" >/dev/null 2>"$HOME_DIR/v4airlift.log" \
      || log "WARNING: AirLift's environment could not be made (see $HOME_DIR/v4airlift.log): its arm is left out"
  else
    log "WARNING: no micromamba for $(uname -m): AirLift is left out"
  fi
fi
if [ -x "$MM" ] && [ -d "$AENV/conda-meta" ]; then
  MAMBA_ROOT_PREFIX="$HOME_DIR/micromamba" "$MM" list -p "$AENV" 2>/dev/null | grep -Ei "^ *(bwa|fastremap-bio|seqtk) " || true
fi

# ---------------------------------------------------------------------------- 4. tools
HAVE_HT5=no
if [ -f "$HOME_DIR/tools/tools.json" ] && "$PY" -I -c 'import json,sys; t=json.load(open(sys.argv[1])); v=t["versions"]; sys.exit(0 if v.get("minimap2_ht","").endswith("gsq-ht4") and v.get("minimap2_ht5","").endswith("gsq-ht5") and "gsq-b1" in v.get("bcftools_gsq","") and "bcftools_liftover" in t["programs"] else 1)' "$HOME_DIR/tools/tools.json"; then
  HAVE_HT5=yes
fi
if [ "$HAVE_HT5" != yes ]; then
  # 4.1: the original analysis needs minimap2 with the ht4 report (footprints); 4.2: the batched
  # calls need bcftools-gsq-b1; 5.1: the ht5 report (tie positions); tools already built are kept
  # (tools.py builds what is missing)
  log "building samtools, bcftools (stock and gsq-b1), minimap2 (stock, ht3, ht4 and ht5) and wgsim"
  "$PY" -I "$ROOT/bench/home/tools.py" "$HOME_DIR/tools" --jobs "$(nproc)"
fi
"$PY" -I - "$HOME_DIR/tools/tools.json" <<'EOF'
import json, sys
t = json.load(open(sys.argv[1]))
print("tools:", json.dumps(t["versions"]))
EOF
SK="$HOME_DIR/tools/sketch_check/sk"
MM2SRC="$("$PY" -I -c 'import json,sys,os; t=json.load(open(sys.argv[1])); p=t["programs"].get("minimap2",""); print(os.path.dirname(os.path.realpath(p)) if p else "")' "$HOME_DIR/tools/tools.json")"
if [ ! -x "$SK" ] && [ -f "$MM2SRC/sketch.c" ]; then
  log "minimizer superset check against minimap2's own sketch.c"
  mkdir -p "$(dirname "$SK")"
  gcc -O2 -fsigned-char -o "$SK" "$ROOT/engine/tests/sketch_harness.c" "$MM2SRC/sketch.c" "$MM2SRC/kalloc.c" -I"$MM2SRC" -lz -lm
fi
if [ -x "$SK" ]; then
  "$PY" -I "$ROOT/engine/tests/sketch_check.py" "$ENG" "$SK" | tail -1
fi

# ---------------------------------------------------------------------------- 5. the data (v60, v61 and v62)
if [ -f "$DATA_DIR/data/sources.lock.json" ] || [ -f "$HOME_DIR/ref/updates.json" ]; then
  mkdir -p "$DATA_DIR/data"
  # 5.11.5: and GENCODE's gene annotation (about 50 MB), which names the genes of the partner loci in the report
  log "downloads (each kept when present): the published references, their lists, the truth sets, the gene annotation (about 4 GB)"
  "$PY" -I "$ROOT/bench/home/fetch.py" "$DATA_DIR/data" reference fixitfelix reference_grc_v2 reference_grc_v1 grc_exclusions \
      grc_exclusions_v1 chm13 chm13_maskedY chm13_notes truth_NA12878 truth_HG002 truth_HG002_CMRG truth_HG005
  "$PY" -I "$ROOT/bench/home/fetch.py" "$DATA_DIR/data" annotation \
      || log "the gene annotation could not be fetched: the report names the partner loci by position only"
  log "updates (each kept when present): the documented ones first; certificates are verified as they are written"
  "$PY" -I "$ROOT/bench/home/make_updates.py" "$DATA_DIR/data" "$HOME_DIR/ref" grc-v2 grc-v1 grc-v1+grc-v2 rearrange \
      rearrange+rearrange2 major-snv major chm13-maskedY
  if [ "${GSQ_PREFETCH:-yes}" = yes ]; then
    # the cohort's read sets that come as FASTQ files (HG002, HG005: about 105 GB), so that the
    # campaign does not depend on the network days later (GSQ_PREFETCH=no leaves them to stage e3)
    log "the cohort's FASTQ downloads (HG002, HG005; kept when present; GSQ_PREFETCH=no skips this)"
    "$PY" -I "$ROOT/bench/home/fetch.py" "$DATA_DIR/data" reads:HG002 reads:HG005 \
      || log "WARNING: a read set did not download; stage e3 tries again when it reaches that genome"
  fi
else
  log "no downloads in $DATA_DIR/data and no $HOME_DIR/ref/updates.json: run bench/v4/fresh_start.sh on a new machine"
  exit 1
fi

# ---------------------------------------------------------------------------- 6. configuration
if [ ! -f "$CFG" ]; then
  "$PY" -I "$HERE/campaign.py" init --home "$HOME_DIR" --data "$DATA_DIR" --config "$CFG"
fi
log "setup done; the campaign: bash $HERE/go.sh"
