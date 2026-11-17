#!/usr/bin/env bash
# Everything a gl1-seq pilot runs with, on the institution's machine (pilot/README.md, step 1). Safe
# to run again: each part is skipped when it is done.
#
#   bash pilot/setup.sh PILOT_HOME          e.g. bash pilot/setup.sh /data/gsq-pilot
#
# 1. Python: PILOT_HOME/venv (numpy, pycryptodome: gl1-seq's only dependencies).
# 2. Rust (rustup, user-local, no root) if cargo is missing; the engine built for this CPU and its
#    unit tests run.
# 3. samtools and bcftools 1.21, bcftools 1.21-gsq-b1 (the batched caller), minimap2 2.28 stock and
#    gsq-ht5 (the tie-reporting build of the original analysis), built from their published sources
#    by bench/home/tools.py into PILOT_HOME/tools (each download checked against its recorded
#    SHA-256), and the reporting build's harnesses.
#
# Needs (Ubuntu package names): build-essential zlib1g-dev libbz2-dev liblzma-dev
# libcurl4-openssl-dev libncurses-dev python3-venv curl; libdeflate-dev is optional (faster BAM).
# Network: crates.io and static.rust-lang.org (Rust), github.com (four source archives). Without
# network, bring PILOT_HOME/tools from a machine that ran this script (same OS and CPU family).
set -euo pipefail
PH="$(mkdir -p "${1:?usage: setup.sh PILOT_HOME}" && cd "$1" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
log() { printf '%s %s\n' "$(date +%H:%M:%S)" "$*"; }

# ---------------------------------------------------------------------------- 1. Python
PY="$PH/venv/bin/python3"
if [ ! -x "$PY" ]; then
  log "creating $PH/venv (numpy, pycryptodome)"
  python3 -m venv "$PH/venv"
fi
"$PY" -c "import numpy, Crypto" 2>/dev/null || "$PY" -m pip install --quiet "numpy>=1.24" pycryptodome

# ---------------------------------------------------------------------------- 2. Rust and the engine
if ! command -v cargo >/dev/null 2>&1 && [ ! -x "$HOME/.cargo/bin/cargo" ]; then
  log "installing Rust (rustup, into ~/.cargo; no root needed)"
  D="$PH/downloads/rustup-$(date +%s)"
  mkdir -p "$D"
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs -o "$D/rustup-init.sh"
  sh "$D/rustup-init.sh" -y --profile minimal --default-toolchain stable
fi
export PATH="$HOME/.cargo/bin:$PATH"
if command -v rustup >/dev/null 2>&1 && ! cargo --version >/dev/null 2>&1; then
  rustup default stable
fi
ENG="$ROOT/engine/target/release/gl1seq"
log "building the engine ($(cargo --version))"
( cd "$ROOT/engine" && RUSTFLAGS="-C target-cpu=native" cargo build --release --quiet && \
  RUSTFLAGS="-C target-cpu=native" cargo test --release --quiet 2>&1 | tail -2 )
"$ENG" version

# ---------------------------------------------------------------------------- 3. tools
TJ="$PH/tools/tools.json"
if [ -f "$TJ" ] && "$PY" -I -c 'import json,sys; v=json.load(open(sys.argv[1]))["versions"]; sys.exit(0 if v.get("minimap2_ht5","").endswith("gsq-ht5") and "gsq-b1" in v.get("bcftools_gsq","") else 1)' "$TJ"; then
  log "tools: $TJ is complete"
else
  log "building samtools, bcftools (stock and gsq-b1) and minimap2 (stock and the reporting builds)"
  "$PY" -I "$ROOT/bench/home/tools.py" "$PH/tools" --jobs "$(nproc)"
fi
"$PY" -I - "$TJ" <<'EOF'
import json, sys
t = json.load(open(sys.argv[1]))
for k in ("samtools", "bcftools", "bcftools_gsq", "minimap2", "minimap2_ht5"):
    print("  %-13s %s" % (k, t["versions"].get(k, "?")))
EOF

cat <<EOF
$(date +%H:%M:%S) setup done. Next (pilot/README.md):
  make an update:   $PY -I $ROOT/pilot/make_update.py --reference REF.fa --out $PH/updates --name NAME --mask BED
  configure:        $PY -I $ROOT/pilot/pilot.py init --config $PH/pilot.json --work $PH/work \\
                        --tools $TJ --updates $PH/updates/updates.json --sample CODE=FILE.cram
  run:              $PY -I $ROOT/pilot/pilot.py run --config $PH/pilot.json
EOF
