#!/usr/bin/env bash
# loop.sh START.kmb FIRST LAST BOUND WORKROOT : repeat iterate.sh, keeping the best estimated floor each round
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); prev=$(readlink -f "$1")
for r in $(seq "$2" "$3"); do
  d=$5/r$r; mkdir -p "$d"; cd "$d"; cp "$prev" parent.kmb
  "$H/iterate.sh" "$4" "1.0 0.85 0.7 0.55" > log.txt 2>&1
  best=$(grep ' est ' log.txt | sort -k9 -g | head -1); echo "round $r: $best"
  prev=$d/out_$(echo "$best" | cut -d' ' -f1).kmb
done
echo "final $prev"
