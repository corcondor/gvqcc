#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p replay
for salt in '' notebook; do
    python base/verify_submission_invsqrt.py adaptive/pair_test.kmb --salt "$salt" --shots-per-x 64 --batch-size 5376 --max-workers "${WORKERS:-4}" | tee "replay/adaptive_${salt:-default}64.json"
done
