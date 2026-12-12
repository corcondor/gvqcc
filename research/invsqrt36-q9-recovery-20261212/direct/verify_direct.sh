#!/usr/bin/env bash
set -euo pipefail
base=../base
if [ ! -f "$base/verify_submission_invsqrt.py" ]; then base=../../result/base; fi
mkdir -p "${1:-replay}"
for salt in '' notebook; do
    python "$base/verify_submission_invsqrt.py" direct36.kmb --salt "$salt" --shots-per-x 64 --batch-size 5376 --max-workers "${WORKERS:-7}" | tee "${1:-replay}/direct_${salt:-default}64.json"
done
