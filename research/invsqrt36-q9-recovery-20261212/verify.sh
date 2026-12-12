#!/usr/bin/env bash
set -euo pipefail
mkdir -p "${1:-replay}"
for salt in '' notebook; do
    python base/verify_submission_invsqrt.py q9_36.kmb --salt "$salt" --shots-per-x 64 --batch-size 5376 --max-workers "${WORKERS:-8}" | tee "${1:-replay}/${salt:-default}64.json"
done
