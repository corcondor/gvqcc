#!/usr/bin/env bash
# Reproduce the six new full verification receipts without overwriting the recorded originals.
set -euo pipefail
mkdir -p replay
for name in base/csa_double36 signals/dynamic36 compact/compact36; do
 for salt in '' notebook;do
   python base/verify_submission_invsqrt.py "$name.kmb" --salt "$salt" --shots-per-x 64 --batch-size 5376 --max-workers "${WORKERS:-7}" | tee "replay/${name##*/}_${salt:-default}64.json"
 done
done
