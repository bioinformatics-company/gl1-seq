#!/usr/bin/env bash
# Free the disk space the 3.3 campaign's runs took, before the gl1-seq 4 campaign: its work folder
# (alignments, calls, re-mapped reads, markers of the old runs) and the old sort scratch. Kept: the
# downloads (DATA/data, with sources.lock.json), the reads (DATA/reads), the references and updates
# (HOME/ref), the tools (HOME/tools), the Python environment (HOME/venv), the old campaign.json and
# log, and everything of the 4.x campaigns (DATA/v4, DATA/v41, DATA/v42, DATA/v50, HOME/sorttmp/v4* and v5*, HOME/v4*.json and v5*.json).
#
#   bash bench/v4/clean_old.sh ~/gsq /data/gsq            # shows what would go, asks before removing
#
# Nothing is removed while a campaign holds its lock, and nothing outside the two folders named.
set -euo pipefail
HOME_DIR="$(cd "${1:?usage: clean_old.sh HOME_DIR DATA_DIR}" && pwd)"
DATA_DIR="$(cd "${2:?usage: clean_old.sh HOME_DIR DATA_DIR}" && pwd)"
OLD_WORK="${DATA_DIR:?}/work"
OLD_TMP="${HOME_DIR:?}/sorttmp"
for lockf in "$OLD_WORK/campaign.lock" "$DATA_DIR"/v4*/campaign.lock "$DATA_DIR"/v5*/campaign.lock; do
  if [ -f "$lockf" ] && ! flock -n "$lockf" true; then
    echo "a campaign holds $lockf: stop it first (tmux kill-session -t gsq, or kill its PID)"; exit 1
  fi
done
echo "would remove:"
targets=()
if [ -d "$OLD_WORK" ]; then
  du -sh "$OLD_WORK" 2>/dev/null || true
  targets+=("$OLD_WORK")
fi
if [ -d "$OLD_TMP" ]; then
  while IFS= read -r -d '' e; do
    case "$(basename "$e")" in v4*|v5*) continue ;; esac     # the 4.x and 5.0 campaigns' scratch
    du -sh "$e" 2>/dev/null || true
    targets+=("$e")
  done < <(find "$OLD_TMP" -mindepth 1 -maxdepth 1 -print0)
fi
if [ "${#targets[@]}" -eq 0 ]; then echo "  nothing"; exit 0; fi
echo "kept: $DATA_DIR/data $DATA_DIR/reads $HOME_DIR/ref $HOME_DIR/tools $HOME_DIR/venv (and everything of v4, v41, v42 and v50)"
read -r -p "remove these? type YES: " ans
[ "$ans" = "YES" ] || { echo "nothing removed"; exit 0; }
for t in "${targets[@]}"; do
  case "$t" in
    "$OLD_WORK"|"$OLD_TMP"/*) rm -rf -- "${t:?}" ;;
    *) echo "skipping unexpected path $t" ;;
  esac
done
df -h "$DATA_DIR" "$HOME_DIR" | sed -n '1,3p'
