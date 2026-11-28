#!/bin/bash
# run_campaign.sh CAMPAIGN.json: day 0 (tools, fetch, fastq, updates, smoke), then, only if those
# finished and the smoke run found no difference from full recomputation, everything else (`all`).
# Output is appended to campaign.log beside CAMPAIGN.json. Run it again after any stop: finished
# stages and steps are skipped. go.sh starts it in tmux session gsq.
set -o pipefail
G=$(cd "$(dirname "$0")/../.." && pwd)
CFG=$(cd "$(dirname "${1:?usage: run_campaign.sh CAMPAIGN.json}")" && pwd)/$(basename "$1")
DIR=$(dirname "$CFG")
PY=${PY:-$DIR/venv/bin/python3}
LOG=$DIR/campaign.log
C=("$PY" -I "$G/bench/home/campaign.py" --config "$CFG")
# held until this script and everything it started have ended (go.sh --resume reads it)
exec 9>>"$DIR/run_campaign.lock"
flock -n 9 || { echo "run_campaign.sh is already running for $CFG"; exit 1; }

echo "== $(date '+%F %T') day 0: tools fetch fastq updates smoke" | tee -a "$LOG"
if ! "${C[@]}" tools fetch fastq updates smoke 2>&1 | tee -a "$LOG"; then
    echo "== $(date '+%F %T') stopped before the full runs: read the lines above (and $LOG), fix the cause" | tee -a "$LOG"
    echo "   and run this again; finished stages are skipped" | tee -a "$LOG"
    exit 1
fi
echo "== $(date '+%F %T') the smoke run passed: everything else (days)" | tee -a "$LOG"
"${C[@]}" all 2>&1 | tee -a "$LOG"
rc=$?
echo "== $(date '+%F %T') campaign ended with status $rc: $("${C[@]}" status | grep -c '^done') stages done" | tee -a "$LOG"
"${C[@]}" status | tee -a "$LOG"
exit $rc
