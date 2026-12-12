#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p replay
for f in adaptive_tail36 linked1_36 linked2_36; do
  for salt in '' notebook; do
    file="replay/${f}_${salt:-default}.json"
    if [[ ${RESUME:-0} = 1 ]] && grep -qs '"status": "PASS"' "$file"; then continue; fi
    python base/verify_submission_invsqrt.py "$f.kmb" --salt "$salt" --shots-per-x 1 --batch-size 5329 --max-workers 4 > "$file" || { cat "$file"; exit 1; }
    grep 'status' "$file"
  done
done
