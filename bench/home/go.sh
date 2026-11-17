#!/bin/bash
# go.sh: the whole-genome campaign on the mini PC from a fresh unpack of the kit, in one command.
# GO.md explains each step; this does them in order and starts the campaign in tmux session gsq.
#
#   bash ~/gsq/gl1seq/gl1-seq-v3.3a6/bench/home/go.sh                 # set up, test, check, start
#   bash ~/gsq/gl1seq/gl1-seq-v3.3a6/bench/home/go.sh --setup-only    # stop after the checks
#   bash ~/gsq/gl1seq/gl1-seq-v3.3a6/bench/home/go.sh --resume        # start the campaign again (after a
#                                                                     # stop, a fix or a power cut)
#
# Environment: GSQ_HOME (default ~/gsq: tools, references, sort scratch, venv, campaign.json),
# GSQ_DATA (default /data/gsq: downloads, reads, runs), GSQ_SKIP_SYSTEM=1 (skip the sudo step on a
# machine already set up), GSQ_SKIP_TESTS=1 (skip gl1-seq's tests).
set -euo pipefail
G=$(cd "$(dirname "$0")/../.." && pwd)                 # the release folder (gl1-seq-v3.3a6)
H=${GSQ_HOME:-$HOME/gsq}
D=${GSQ_DATA:-/data/gsq}
PY=$H/venv/bin/python3
CFG=$H/campaign.json
MODE=${1:-}
case "$MODE" in
    ""|--resume|--setup-only) ;;
    *) echo "usage: bash $0 [--resume | --setup-only]"; exit 2 ;;
esac

running() {   # does run_campaign.sh, or a campaign.py (lock_work), hold its lock?
    local w
    if [ -f "$H/run_campaign.lock" ] && ! flock -n "$H/run_campaign.lock" true; then
        return 0
    fi
    w=$("$PY" -I -c 'import json, sys; print(json.load(open(sys.argv[1]))["work"])' "$CFG")
    [ -f "$w/campaign.lock" ] || return 1
    ! flock -n "$w/campaign.lock" true
}

start() {
    command -v tmux >/dev/null || { echo "tmux is missing: sudo apt install -y tmux"; exit 1; }
    if tmux has-session -t =gsq 2>/dev/null; then
        if running; then
            echo "The campaign is running in tmux session gsq: tmux attach -t gsq"
            exit 0
        fi
        # the window of an earlier run that has ended (its output is in $H/campaign.log)
        tmux kill-session -t =gsq
    elif running; then
        echo "A campaign.py is already running on this work folder outside tmux session gsq;"
        echo "wait for it, or stop it by its PID (campaign.py status names it)."
        exit 1
    fi
    # Ctrl-c does nothing in this window (intr undefined), so a stray key cannot stop days of work;
    # tmux kill-session -t gsq stops it on purpose
    tmux new-session -d -s gsq "stty intr undef; PY='$PY' bash '$G/bench/home/run_campaign.sh' '$CFG'; stty intr '^C'; exec bash"
    echo "The campaign runs in tmux session gsq (day 0 first: tools, downloads, reads, updates, smoke run;"
    echo "then, if the smoke run found no difference, the full runs, which take days)."
    echo "  watch it:      tail -f $H/campaign.log      (Ctrl-c stops only the watching)"
    echo "  or in tmux:    tmux attach -t gsq      (leave with Ctrl-b d; Ctrl-c does nothing there)"
    echo "  stop it:       tmux kill-session -t gsq      (resume later with --resume)"
    echo "  status:        $PY -I $G/bench/home/campaign.py --config $CFG status"
    echo "  log:           $H/campaign.log"
    echo "  after a stop:  bash $0 --resume"
    echo "  with Claude:   cd $G && claude      (reads ../CLAUDE.md)"
}

if [ "$MODE" = "--resume" ]; then
    [ -f "$CFG" ] || { echo "no $CFG yet: run go.sh without --resume first"; exit 1; }
    start
    exit 0
fi
if [ -f "$CFG" ] && [ -x "$PY" ] && running; then
    echo "The campaign is running (campaign.py status says where): nothing to set up while it runs."
    exit 0
fi

if [ "${GSQ_SKIP_SYSTEM:-0}" != "1" ]; then
    echo "== 1. system packages, the data folder, no sleep (sudo asks for your password)"
    sudo apt-get update
    sudo apt-get install -y build-essential zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
        libncurses-dev libdeflate-dev python3-venv tmux curl
    sudo mkdir -p "$D"
    sudo chown "$(id -un)": "$D"
    sudo systemctl mask sleep.target suspend.target hibernate.target hybrid-sleep.target
fi

echo "== 2. Python environment ($H/venv: numpy, pycryptodome)"
mkdir -p "$H"
"$PY" -m pip --version >/dev/null 2>&1 || python3 -m venv --clear "$H/venv"   # new, or half made
"$PY" -m pip install --quiet --upgrade pip
"$PY" -m pip install --quiet "numpy>=1.24" pycryptodome

if [ "${GSQ_SKIP_TESTS:-0}" != "1" ]; then
    echo "== 3. gl1-seq's tests (3-5 minutes; a few skips for optional tools)"
    if (cd "$G" && "$PY" -m unittest discover -s tests > "$H/tests.log" 2>&1); then
        tail -3 "$H/tests.log"
    else
        grep -E "^(FAIL|ERROR):" "$H/tests.log" | head -20 || true
        tail -5 "$H/tests.log"
        echo "gl1-seq's tests failed: the whole output is in $H/tests.log"
        exit 1
    fi
fi

echo "== 4. settings and checks"
if [ -f "$CFG" ]; then
    echo "keeping $CFG (delete it to write a new one)"
else
    "$PY" -I "$G/bench/home/campaign.py" init --home "$H" --data "$D" --config "$CFG"
fi
"$PY" -I "$G/bench/home/campaign.py" --config "$CFG" check

if [ "$MODE" = "--setup-only" ]; then
    echo "Set up. Start the campaign with: bash $0 --resume"
    exit 0
fi
echo "== 5. the campaign"
start
