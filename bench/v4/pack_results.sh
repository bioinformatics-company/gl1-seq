#!/usr/bin/env bash
# Pack the campaign's results for the paper into one .tar.gz: the result records and the report
# (results/), the step markers with every measurement (state/), the campaign log, the small JSON
# reports each step wrote beside its outputs (classify, tag, merge, call plans, comparisons,
# digests, adversarial and targeted cases, the reach files), rtg summaries, the commands and stderr of every step (logs/), and the
# configuration without its audit key. Measurements only: no reads, alignments or calls.
#   bash bench/v4/pack_results.sh ~/gsq/v50.json      (or ~/gsq/v41.json, ~/gsq/v4.json: the 4.1 and 4.0 campaigns')
set -euo pipefail
CFG="${1:?usage: pack_results.sh CONFIG}"
PY="$(command -v python3)"
WORK="$("$PY" -I -c 'import json,os,sys; print(os.path.expanduser(json.load(open(sys.argv[1]))["work"]))' "$CFG")"
STAMP="$(date +%Y%m%d-%H%M)"
OUT="$WORK/gl1seq-$(basename "$WORK")-results-$STAMP.tar.gz"     # gl1seq-v50-results-... (gl1seq-v41-... for 4.1)
cd "$WORK"
LIST="$(mktemp)"
trap 'rm -f "$LIST"' EXIT
"$PY" -I - "$CFG" > config.public.json <<'EOF'
import json, sys
c = json.load(open(sys.argv[1]))
c.pop("audit_key", None)
json.dump(c, sys.stdout, indent=1)
EOF
echo config.public.json >> "$LIST"
[ -f campaign.log ] && echo campaign.log >> "$LIST"
for d in results state; do
  [ -d "$d" ] && find "$d" -type f >> "$LIST"
done
find . \( -path ./results -o -path ./state -o -path ./logs \) -prune -o -type f \
  \( -name "*.json" -o -name "summary.txt" -o -name "*.regions.bed" -o -name "*.callplan.tsv" -o -name "*.reach" \) -size -20M -print >> "$LIST"
[ -d logs ] && find logs -type f \( -name "*.cmd" -o -name "*.err" \) -size -2M >> "$LIST"
# 5.11.7: AirLift's choices for each update (its exact chain, regions, the placements of their sequence)
[ -d updates ] && find updates -path "*/airlift/*" -type f \( -name "*.chain" -o -name "*.bed" -o -name "*.tsv" \
  -o -name "*.regions" -o -name "aligned_gaps.sam" \) -size -20M >> "$LIST"
grep -v -E '\.(bam|bai|vcf|fq|fastq|gz|gord|names|ties|bits|ord)$' "$LIST" | sort -u > "$LIST.f"
mv "$LIST.f" "$LIST"
tar -czf "$OUT" -T "$LIST"
echo "results: $OUT ($(du -h "$OUT" | cut -f1), $(wc -l < "$LIST") files)"
