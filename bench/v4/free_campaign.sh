#!/usr/bin/env bash
# Free the disk space an earlier campaign's runs take, keeping what it found: its results (the
# report, the result JSON files, the archives), its logs, its step markers and every small file stay;
# its large files (BAM files and their indexes, FASTQ subsamples, VCFs, minimap2 inputs, prep sets:
# every file of 100 MB or more under its work folder, except under results/) and its sort scratch go.
# The campaign cannot be resumed afterwards (its finished steps would run again): use it for a
# campaign a newer one replaces, such as v50 before the paper's v59.
#
#   bash bench/v4/free_campaign.sh ~/gsq/v50.json            # shows what would go, asks before removing
#
# Nothing is removed while a campaign holds the work folder's lock, nothing outside the campaign's
# work folder and sort scratch, and nothing under the work folder's results/.
set -euo pipefail
CFG="${1:?usage: free_campaign.sh CONFIG (e.g. ~/gsq/v50.json)}"
[ -f "$CFG" ] || { echo "no $CFG"; exit 1; }
PY="${GSQ_HOME:-$HOME/gsq}/venv/bin/python3"
[ -x "$PY" ] || PY="$(command -v python3)"
read -r WORK TMP < <("$PY" -I -c 'import json,os,sys; c=json.load(open(sys.argv[1])); print(os.path.expanduser(c["work"]), os.path.expanduser(c.get("sort_tmp","")))' "$CFG")
[ -n "$WORK" ] && [ -d "$WORK" ] || { echo "no work folder $WORK"; exit 1; }
WORK="$(cd "$WORK" && pwd)"
case "$WORK" in /|/home|/home/*/|/data|/data/) echo "refusing work folder $WORK"; exit 1 ;; esac
if [ -f "$WORK/campaign.lock" ] && ! flock -n "$WORK/campaign.lock" true; then
  echo "a campaign holds $WORK/campaign.lock: stop it first (python3 -I bench/v4/stop_campaign.py $CFG)"; exit 1
fi
LIST="$(mktemp)"
trap 'rm -f "$LIST"' EXIT
find "$WORK" -path "$WORK/results" -prune -o -type f -size +100M -print0 > "$LIST"
total=0
echo "would remove, under $WORK (files of 100 MB or more, results/ kept):"
while IFS= read -r -d '' f; do
  sz=$(stat -c %s -- "$f")
  total=$((total + sz))
done < "$LIST"
n=$(tr -cd '\0' < "$LIST" | wc -c)
du -ch --files0-from="$LIST" 2>/dev/null | sort -h | tail -12 || true
echo "  $n files, $(awk -v b="$total" 'BEGIN { printf "%.1f", b / 1e9 }') GB"
TMPN=0
if [ -n "$TMP" ] && [ -d "$TMP" ]; then
  TMP="$(cd "$TMP" && pwd)"
  case "$TMP" in /|/home|/tmp) echo "refusing sort scratch $TMP"; exit 1 ;; esac
  TMPN=$(find "$TMP" -mindepth 1 -maxdepth 1 | wc -l)
  echo "and the sort scratch $TMP ($(du -sh "$TMP" 2>/dev/null | cut -f1), $TMPN entries)"
fi
[ "$n" -gt 0 ] || [ "$TMPN" -gt 0 ] || { echo "nothing to remove"; exit 0; }
echo "kept: $WORK/results, every log, marker and file under 100 MB"
read -r -p "remove these? type YES: " ans
[ "$ans" = "YES" ] || { echo "nothing removed"; exit 0; }
while IFS= read -r -d '' f; do
  case "$f" in
    "$WORK"/results/*) echo "skipping $f" ;;
    "$WORK"/*) rm -f -- "$f" ;;
    *) echo "skipping unexpected path $f" ;;
  esac
done < "$LIST"
if [ "$TMPN" -gt 0 ]; then
  find "${TMP:?}" -mindepth 1 -maxdepth 1 -exec rm -rf -- {} +
fi
df -h "$WORK" | sed -n '1,2p'
