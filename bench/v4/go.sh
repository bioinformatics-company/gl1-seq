#!/usr/bin/env bash
# go.sh: the gl1-seq campaign (v62, gl1-seq 5.11.18) in one command (bench/v4/GO.md explains each step).
#
#   bash bench/v4/go.sh                # set up (once), then start every stage in tmux session gsq62; at
#                                      the end FINAL_REPORT.md with the verdict, and ~/Downloads
#   bash bench/v4/go.sh --check-e12    # 5.11.12: before v61, E12 alone on the real data (about 3 1/2 h)
#                                      in a campaign of its own (v62check, tmux gsq62check; not needed for v62: E12's scripts are v61check's); ~/Downloads
#   bash bench/v4/go.sh --setup-only   # set up and check, start nothing
#   bash bench/v4/go.sh --resume       # start again after a stop, a fix or a power cut
#   bash bench/v4/go.sh --status       # what is done, what runs, and the verdict so far
#   bash bench/v4/go.sh --stages "e1 report"   # only these stages (in tmux too)
#   bash bench/v4/go.sh --final        # 5.11.7: for a campaign begun with 5.11.0 (v60): the pass that
#                                      finishes its results; a campaign begun with 5.11.12 needs none
#   GSQ_CAMPAIGN=v60 bash bench/v4/go.sh --rerun-e12   # 5.11.12, v60 only: E12 again after the sort
#                                      fault fixed in 5.11.11; the earlier results stay in the record
#
# Environment: GSQ_HOME (default ~/gsq: tools, references, sort scratch, venv, v62.json), GSQ_DATA
# (default /data/gsq: downloads, reads, the campaign's work folder /data/gsq/v62), GSQ_CAMPAIGN
# (default v62, or v62check with --check-e12; v61 or v60 to look at the 5.11 campaign: ~/gsq/v60.json,
# /data/gsq/v60, tmux gsq60). Other campaigns' configurations and work folders are left as they are;
# the downloads, the reads and the tool builds they made are used again.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
H="${GSQ_HOME:-$HOME/gsq}"
D="${GSQ_DATA:-/data/gsq}"
MODE="${1:-}"
DEFAULT_NAME=v62                                # 5.11.18: the paper's campaign, run once from the start
[ "$MODE" = "--check-e12" ] && DEFAULT_NAME=v62check
NAME="${GSQ_CAMPAIGN:-$DEFAULT_NAME}"
CFG="${GSQ_CONFIG:-$H/$NAME.json}"
SESSION="gsq$(basename "$CFG" .json | tr -cd '[:alnum:]' | sed 's/^v//')"
STAGES=""
case "$MODE" in
  ""|--resume|--setup-only|--status) ;;
  --stages) STAGES="${2:?--stages needs a list, e.g. --stages \"e1 report\"}" ;;
  --final) STAGES="--final"; export GSQ_PREFETCH=no ;;
  --rerun-e12)
    if [ "$NAME" != v60 ]; then
      echo "--rerun-e12 is for campaign v60 (its E12 after the sort fault fixed in 5.11.11): GSQ_CAMPAIGN=v60 bash $0 --rerun-e12"
      exit 2
    fi
    STAGES="--final"; export GSQ_PREFETCH=no; export GSQ_FINAL_STAGES="e12" ;;
  --check-e12)
    # E12 on the real data in a campaign of its own: the machine check, the smoke cases, the
    # references, then E12 (the plans of its two updates are made by the stage itself)
    STAGES="check smoke references e12"; export GSQ_PREFETCH=no; export GSQ_TO_DOWNLOADS=yes ;;
  *) echo "usage: bash $0 [--check-e12 | --resume | --setup-only | --status | --stages \"STAGE ...\" | --final | --rerun-e12]"; exit 2 ;;
esac
PY="$H/venv/bin/python3"
[ -x "$PY" ] || PY="$(command -v python3)"

running() {   # does a campaign.py hold the work folder's lock?
  local w
  [ -f "$CFG" ] || return 1
  w="$("$PY" -I -c 'import json,os,sys; print(os.path.expanduser(json.load(open(sys.argv[1]))["work"]))' "$CFG")"
  [ -f "$w/campaign.lock" ] || return 1
  ! flock -n "$w/campaign.lock" true
}

status() {
  [ -f "$CFG" ] || { echo "no $CFG yet: run go.sh first"; return 0; }
  "$PY" -I "$HERE/campaign.py" --config "$CFG" status || true
  if running; then echo "watch it: tmux attach -t $SESSION"; fi
}

start() {
  command -v tmux >/dev/null || { echo "tmux is missing: sudo apt install -y tmux"; exit 1; }
  if tmux has-session -t "=$SESSION" 2>/dev/null; then
    if running; then echo "The campaign is running in tmux session $SESSION: tmux attach -t $SESSION"; exit 0; fi
    tmux kill-session -t "=$SESSION"
  elif running; then
    echo "A campaign.py already runs on this work folder outside tmux session $SESSION: wait for it, or stop it by its PID."
    exit 1
  fi
  # Ctrl-c does nothing in that window, so a stray key cannot stop days of work. Killing the last
  # session ends the tmux server, and a new session asked for while it shuts down can fail with
  # "server exited unexpectedly": try again for a few seconds, and check the session is there.
  local i envs
  # a tmux server that is already running gives a new session its own environment, not this shell's:
  # the run's settings are passed on the command line
  envs="GSQ_FINAL_STAGES='${GSQ_FINAL_STAGES:-}' GSQ_DOWNLOADS='${GSQ_DOWNLOADS:-}' GSQ_TO_DOWNLOADS='${GSQ_TO_DOWNLOADS:-no}' "
  for i in 1 2 3 4 5 6; do
    if tmux new-session -d -s "$SESSION" "stty intr undef; ${envs}bash '$HERE/run.sh' '$CFG' $STAGES; stty intr '^C'; exec bash" 2>/dev/null \
       && sleep 1 && tmux has-session -t "=$SESSION" 2>/dev/null; then
      break
    fi
    [ "$i" = 6 ] && { echo "tmux could not start session $SESSION (tmux ls; then bash $0 --resume)"; exit 1; }
    sleep 2
  done
  local w
  w="$("$PY" -I -c 'import json,os,sys; print(os.path.expanduser(json.load(open(sys.argv[1]))["work"]))' "$CFG")"
  echo "The campaign runs in tmux session $SESSION."
  echo "  watch:   tail -f $w/campaign.log        (Ctrl-c stops only the watching)"
  echo "  attach:  tmux attach -t $SESSION            (leave with Ctrl-b d)"
  echo "  status:  GSQ_CAMPAIGN=$NAME bash $0 --status"
  echo "  stop:    tmux kill-session -t $SESSION     (then: GSQ_CAMPAIGN=$NAME bash $0 --resume)"
  echo "  results: $w/gl1seq-$(basename "$w")-results-*.tar.gz  (written at the end; bash $HERE/pack_results.sh $CFG any time)"
  if [ -z "$STAGES" ] || [ "$STAGES" = "--final" ] || [ "${GSQ_TO_DOWNLOADS:-no}" = yes ]; then
    echo "  final:   ${GSQ_DOWNLOADS:-$HOME/Downloads}/gl1seq-$(basename "$w")-final-*/  (the archive and the reports; the verdict ends the log)"
  fi
}

case "$MODE" in
  --status) status; exit 0 ;;
  --resume) [ -f "$CFG" ] || { echo "no $CFG yet: run go.sh without --resume first"; exit 1; }; start; exit 0 ;;
esac
if running; then
  case "$MODE" in
    --final) echo "The campaign is still running: start the final pass when it has ended (bash $0 --status)."; exit 1 ;;
    --rerun-e12|--check-e12) echo "The campaign is still running: start $MODE when it has ended (bash $0 --status)."; exit 1 ;;
  esac
  echo "The campaign is running: nothing to set up while it runs (bash $0 --status)."; exit 0
fi
bash "$HERE/setup.sh" "$H" "$D" "$CFG"
if [ "$MODE" = "--check-e12" ]; then
  # E12 alone needs far less room than the whole campaign (its two steps' BAM files on a 17%
  # subsample: under 100 GB at the peak): the check asks for 150 GB and 30 GB, not 350 and 70
  "$PY" -I -c 'import json,os,sys
p = sys.argv[1]
c = json.load(open(p))
c["min_free_gb_work"] = min(150, float(c.get("min_free_gb_work", 350)))
c["min_free_gb_sort_tmp"] = min(30, float(c.get("min_free_gb_sort_tmp", 70)))
with open(p + ".tmp", "w") as f:
    json.dump(c, f, indent=1)
os.replace(p + ".tmp", p)' "$CFG"
fi
"$PY" -I "$HERE/campaign.py" --config "$CFG" check
[ "$MODE" = "--setup-only" ] && { echo "set up; start with: bash $0"; exit 0; }
if [ "$MODE" = "--rerun-e12" ]; then
  "$PY" -I "$HERE/campaign.py" --config "$CFG" request-rerun e12
fi
start
