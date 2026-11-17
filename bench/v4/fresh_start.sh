#!/usr/bin/env bash
# fresh_start.sh (5.11): a new Ubuntu machine, from nothing to the paper's campaign running
# (bench/v4/GO.md J). Run it from the unpacked release, as the user who will own the campaign (not
# root). Run it again after any stop: every step that is done is skipped.
#
#   bash bench/v4/fresh_start.sh                         # download everything (about 260 GB)
#   bash bench/v4/fresh_start.sh --copy-from pc@HOST     # first copy the downloads and the reads from
#                                                        # a machine that has them (its /data/gsq/data
#                                                        # and /data/gsq/reads), then build the rest here
#   options: --memtest   memtester over 24 GB, twice, before anything else (1-2 h; GO.md J1)
#            --downloads DIR   keep the downloads (about 260 GB) in DIR, on another disk than
#                        /data/gsq: /data/gsq/data becomes a link to it (two 1 TB disks: DIR on the
#                        system disk, /data on the second)
#            --no-swap   leave swap as it is (default: a 16 GB swap file when there is less swap)
#            --energy    let the campaign read the CPU's energy counter (until the next reboot)
#            --force-space   go on below the free-space estimate
#
# In order (each part skipped when done):
#  1. here, with sudo: system packages; /data/gsq owned by you; no sleep or suspend; a 16 GB swap
#     file as a safety net when there is less swap, with vm.swappiness 10 (the page cache gives way
#     first; the campaign's largest steps hold 21-27 GB, so swap is for the unexpected, not the plan)
#  2. in tmux session gsqboot (this script attaches to it; leave with Ctrl-b d, come back with
#     tmux attach -t gsqboot): the Python environment; the data stage (bench/home/campaign.py: the
#     tools, the downloads, each into its own new folder with its SHA-256 recorded in a lock file and
#     checked on every later run, NA12878's reads from its CRAM, the updates); then go.sh: setup (Rust,
#     the engine built for this CPU with its tests and conformance checks, the competitors, the tool
#     builds, the downloads and updates), the configuration ~/gsq/v62.json (threads and memory
#     budgets from this machine), the machine check, and the campaign itself in tmux session gsq62
#     (about 5 days on 32 threads).
#
# Environment: GSQ_HOME (default ~/gsq), GSQ_DATA (default /data/gsq).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
H="${GSQ_HOME:-$HOME/gsq}"
D="${GSQ_DATA:-/data/gsq}"
SESSION=gsqboot
COPY=""
MEMTEST=no
SWAP=yes
ENERGY=no
DOWNLOADS=""
FORCE_SPACE=no
PHASE=1
while [ $# -gt 0 ]; do
  case "$1" in
    --copy-from) COPY="${2:?--copy-from needs USER@HOST}"; shift ;;
    --memtest) MEMTEST=yes ;;
    --downloads) DOWNLOADS="${2:?--downloads needs a folder}"; shift ;;
    --force-space) FORCE_SPACE=yes ;;
    --no-swap) SWAP=no ;;
    --energy) ENERGY=yes ;;
    --phase2) PHASE=2 ;;
    *) echo "usage: bash $0 [--copy-from USER@HOST] [--memtest] [--downloads DIR] [--no-swap] [--energy] [--force-space]"; exit 2 ;;
  esac
  shift
done
log() { printf '%s %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
PY="$H/venv/bin/python3"

if [ "$PHASE" = 1 ]; then
  [ "$(id -u)" != 0 ] || { echo "run this as your own user, not root (it asks for sudo where needed)"; exit 1; }
  # ------------------------------------------------------------------ the machine, before anything
  . /etc/os-release 2>/dev/null || true
  log "machine: ${PRETTY_NAME:-unknown system}, $(uname -m), $(nproc) threads, $(awk '/MemTotal/ {printf "%.1f GB", $2/1048576}' /proc/meminfo) of memory"
  case "${VERSION_ID:-}" in 22.04|24.04) ;; *) log "NOTE: tested on Ubuntu 22.04 and 24.04; this is ${PRETTY_NAME:-unknown}" ;; esac
  [ "$(uname -m)" = x86_64 ] || log "NOTE: not x86-64: competitors bioconda does not build for this CPU are left out"
  mem_kb=$(awk '/MemTotal/ {print $2}' /proc/meminfo)
  if [ "$mem_kb" -lt 29000000 ]; then
    log "WARNING: $(awk '/MemTotal/ {printf "%.1f", $2/1048576}' /proc/meminfo) GB of memory is visible. The campaign's largest steps hold 21-27 GB;"
    log "  with an integrated GPU, set its memory (UMA frame buffer) to the minimum in the BIOS so that about 31 GB is free."
  fi
  # ------------------------------------------------------------------ 1. system (sudo)
  log "1. system packages, $D, no sleep (sudo asks for your password)"
  sudo -v
  sudo apt-get update -qq
  sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq build-essential zlib1g-dev libbz2-dev liblzma-dev \
      libcurl4-openssl-dev libncurses-dev libdeflate-dev python3-venv tmux curl git rsync memtester ca-certificates >/dev/null
  sudo mkdir -p "$D"
  sudo chown "$(id -un)": "$D"
  sudo systemctl mask sleep.target suspend.target hibernate.target hybrid-sleep.target >/dev/null 2>&1 || true
  mkdir -p "$H"
  if [ -n "$DOWNLOADS" ]; then
    mkdir -p "$DOWNLOADS"
    DL="$(cd "$DOWNLOADS" && pwd)"
    if [ ! -e "$D/data" ] && [ ! -L "$D/data" ]; then
      ln -s "$DL" "$D/data"
      log "the downloads go to $DL ($D/data links to it)"
    elif [ "$(readlink -f "$D/data")" != "$DL" ]; then
      log "STOPPED: $D/data exists and is not $DL; move its contents there and remove it, or leave out --downloads"
      exit 1
    fi
  fi
  # ------------------------------------------------------------------ space: the campaign's peak
  # downloads about 260 GB (the 1000 Genomes panel's annotated sites 23 GB, the references, the
  # CRAMs: NA12878's until its reads are written, two cohort samples'; HG002's and HG005's FASTQ
  # files, 105 GB), the reads 60 GB (and a cohort sample's 60 GB while it runs), ~/gsq about 230 GB
  # (tools, references, indexes, sort scratch), the runs about 450 GB at their peak
  free_gb() { df -P -B1G "$1" | awk 'NR == 2 {print $4}'; }
  dev() { df -P "$1" | awk 'NR == 2 {print $1}'; }
  mkdir -p "$D/data"
  declare -A need=() free=()
  for x in "$H:230" "$D:570" "$(readlink -f "$D/data"):260"; do
    p=${x%:*}; gb=${x##*:}; k=$(dev "$p")
    need[$k]=$(( ${need[$k]:-0} + gb )); free[$k]=$(free_gb "$p")
  done
  short=no
  for k in "${!need[@]}"; do
    log "space on $k: ${free[$k]} GB free, the campaign's peak about ${need[$k]} GB"
    [ "${free[$k]}" -lt "${need[$k]}" ] && short=yes
  done
  if [ "$short" = yes ] && [ "$FORCE_SPACE" != yes ]; then
    log "STOPPED: less free space than the campaign's peak (GO.md J0: with two disks, mount the second at /data and pass"
    log "  --downloads DIR on the first; or free space; --force-space goes on anyway)"
    exit 1
  fi
  if [ "$SWAP" = yes ]; then
    have=$(awk '/SwapTotal/ {print $2}' /proc/meminfo)
    if [ "$have" -lt 15000000 ] && [ ! -f /swapfile.gsq ]; then
      log "a 16 GB swap file (/swapfile.gsq) as a safety net (there is $((have / 1024 / 1024)) GB of swap)"
      sudo fallocate -l 16G /swapfile.gsq || sudo dd if=/dev/zero of=/swapfile.gsq bs=1M count=16384 status=none
      sudo chmod 600 /swapfile.gsq
      sudo mkswap /swapfile.gsq >/dev/null
      sudo swapon /swapfile.gsq
      grep -q '^/swapfile.gsq ' /etc/fstab || echo '/swapfile.gsq none swap sw 0 0' | sudo tee -a /etc/fstab >/dev/null
    fi
    if [ "$(cat /proc/sys/vm/swappiness)" != 10 ]; then
      echo 'vm.swappiness = 10' | sudo tee /etc/sysctl.d/99-gsq.conf >/dev/null
      sudo sysctl -q -p /etc/sysctl.d/99-gsq.conf
    fi
  fi
  if [ "$ENERGY" = yes ]; then
    for f in /sys/class/powercap/*/energy_uj; do [ -e "$f" ] && sudo chmod a+r "$f"; done
    log "the energy counter is readable until the next reboot (run with --energy again after one)"
  fi
  if [ "$MEMTEST" = yes ] && [ ! -f "$H/memtester.ok" ]; then
    log "memtester over 24 GB, two passes (1-2 h, nothing else running)"
    sudo memtester 24G 2 2>&1 | tee "$H/memtester.log"
    if grep -qi "fail" "$H/memtester.log"; then
      log "STOPPED: memtester found an error ($H/memtester.log): this machine's memory is not fit for days of exact runs"
      exit 1
    fi
    sudo journalctl -k 2>/dev/null | grep -i -E "mce|machine check|hardware error|edac" | tail -5 || true
    touch "$H/memtester.ok"
  fi
  # ------------------------------------------------------------------ 2. the rest, in tmux
  if tmux has-session -t "=$SESSION" 2>/dev/null; then
    log "tmux session $SESSION is already there: attaching (leave with Ctrl-b d)"
  else
    args=()
    [ -n "$COPY" ] && args+=(--copy-from "$COPY")
    tmux new-session -d -s "$SESSION" "GSQ_HOME='$H' GSQ_DATA='$D' bash '$HERE/fresh_start.sh' --phase2 ${args[*]:-} 2>&1 | tee -a '$H/fresh_start.log'; exec bash"
    log "the downloads, the setup and the campaign's start run in tmux session $SESSION (log: $H/fresh_start.log)"
  fi
  if [ -t 1 ]; then
    exec tmux attach -t "$SESSION"
  fi
  echo "follow it: tmux attach -t $SESSION    or    tail -f $H/fresh_start.log"
  exit 0
fi

# ---------------------------------------------------------------------- phase 2 (in tmux)
cd "$ROOT"
log "gl1-seq $(sed -n 's/^version = "\(.*\)"/\1/p' pyproject.toml) in $ROOT; home $H, data $D"
if [ ! -x "$PY" ]; then
  log "the Python environment ($H/venv: numpy, pycryptodome)"
  python3 -m venv "$H/venv"
fi
"$PY" -c "import numpy, Crypto" 2>/dev/null || "$PY" -m pip install --quiet "numpy>=1.24" pycryptodome
if [ -n "$COPY" ]; then
  # the downloads keep their lock (sources.lock.json: absolute paths under /data/gsq, SHA-256 each),
  # so fetch finds them; the reads keep their markers, so they are not made again
  log "copying the downloads and the reads from $COPY (rsync; nothing timed may run there meanwhile)"
  mkdir -p "$D/data" "$D/reads"
  rsync -a --partial --info=progress2 "$COPY:$D/data/" "$D/data/"
  rsync -a --partial --info=progress2 "$COPY:$D/reads/" "$D/reads/"
fi
if [ ! -f "$H/campaign.json" ]; then
  "$PY" -I bench/home/campaign.py init --home "$H" --data "$D"
fi
log "the data stage: tools, downloads, reads, updates (hours to a day, with the connection; less with --copy-from)"
if ! "$PY" -I bench/home/campaign.py --config "$H/campaign.json" tools fetch fastq updates 2>&1 | tee -a "$H/data.log"; then
  log "STOPPED in the data stage ($H/data.log). After fixing the cause (often a download that moved or broke off), run again:"
  log "  bash $HERE/fresh_start.sh"
  exit 1
fi
log "setup, the machine check and the campaign (go.sh): setup takes 30-60 min"
export PATH="$HOME/.cargo/bin:$PATH"
bash "$HERE/go.sh"
log "done: the campaign runs in tmux session gsq62 (bash $HERE/go.sh --status; tail -f $D/v62/campaign.log)"
