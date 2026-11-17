#!/usr/bin/env bash
# The campaign itself, as go.sh starts it inside tmux: every stage of bench/v4/campaign.py (each
# resumes from its markers), then the report and the results archive, whatever happened.
#   bash bench/v4/run.sh ~/gsq/v62.json                (the whole campaign)
#   bash bench/v4/run.sh ~/gsq/v62.json STAGE ...      (some stages)
#   bash bench/v4/run.sh ~/gsq/v60.json --final        (5.11.7: the pass after the campaign, go.sh --final)
#
# 5.11.12: the whole campaign ends as the final pass did: the report, the final report
# (final_report.py: FINAL_REPORT.md, with the verdict over every record), the results archive, and a
# folder in ~/Downloads (GSQ_DOWNLOADS) with the archive, both reports and the figures. Every run
# ends with the verdict over the stages it ran (PERFECT, or what is not); GSQ_TO_DOWNLOADS=yes also
# puts a run of some stages in ~/Downloads (go.sh --check-e12 asks for it).
#
# --final: the stages that finish the paper's results (FINAL_STAGES: the pilot first, so that every
# arm added since the campaign started runs on its 1% subsample before the whole genomes; then E1,
# E12 and E3, where arms failed or were added), then the same ending.
set -uo pipefail
CFG="${1:?usage: run.sh CONFIG [--final | STAGE ...]}"
shift || true
HERE="$(cd "$(dirname "$0")" && pwd)"
FINAL=no
PASS=""
if [ "${1:-}" = "--final" ]; then
  FINAL=yes
  PASS=" (final pass)"
  shift
  # shellcheck disable=SC2086
  set -- ${GSQ_FINAL_STAGES:-pilot e1 e12 e3}
elif [ $# -eq 0 ]; then
  FINAL=yes                                   # 5.11.12: the whole campaign
fi
PY="$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["tools"]["python"])' "$CFG")"
WORK="$(python3 -I -c 'import json,os,sys; print(os.path.expanduser(json.load(open(sys.argv[1]))["work"]))' "$CFG")"
mkdir -p "$WORK"
export PATH="$HOME/.cargo/bin:$PATH"
LOG="$WORK/campaign.log"
echo "=== run.sh $(date '+%Y-%m-%d %H:%M:%S') stages: ${*:-all}${PASS}; gl1-seq $("$PY" -I -c 'import sys; sys.path.insert(0, sys.argv[1]); import gl1seq; print(gl1seq.__version__)' "$HERE/../.." 2>/dev/null || echo '?')" | tee -a "$LOG"
"$PY" -I "$HERE/campaign.py" --config "$CFG" "${@:-all}" 2>&1 | tee -a "$LOG"
st=${PIPESTATUS[0]}
"$PY" -I "$HERE/campaign.py" --config "$CFG" report 2>&1 | tee -a "$LOG"
if [ "$FINAL" = yes ]; then
  "$PY" -I "$HERE/final_report.py" "$CFG" 2>&1 | tee -a "$LOG"
fi
bash "$HERE/pack_results.sh" "$CFG" 2>&1 | tee -a "$LOG"
if [ "$FINAL" = yes ] || [ "${GSQ_TO_DOWNLOADS:-no}" = yes ]; then
  DL="${GSQ_DOWNLOADS:-$HOME/Downloads}"
  ARCH="$(ls -t "$WORK"/gl1seq-*-results-*.tar.gz 2>/dev/null | head -1)"
  DEST="$DL/gl1seq-$(basename "$WORK")-final-$(date +%Y%m%d-%H%M)"
  mkdir -p "$DEST"
  [ -n "$ARCH" ] && cp "$ARCH" "$DEST/"
  for f in FINAL_REPORT.md V4_RESULTS.md v4_campaign.json; do
    [ -f "$WORK/results/$f" ] && cp "$WORK/results/$f" "$DEST/"
  done
  [ -d "$WORK/results/figures" ] && cp -r "$WORK/results/figures" "$DEST/"
  echo "=== results in $DEST (send the .tar.gz)" | tee -a "$LOG"
fi
echo "=== verdict over the stages of this run:" | tee -a "$LOG"
"$PY" -I "$HERE/final_report.py" "$CFG" --verdict --stages "${*:-all}" 2>&1 | tee -a "$LOG"
echo "=== run.sh finished $(date '+%Y-%m-%d %H:%M:%S') with status $st" | tee -a "$LOG"
exit "$st"
