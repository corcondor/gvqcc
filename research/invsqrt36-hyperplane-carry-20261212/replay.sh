#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c SHA256SUMS
python -c 'assert __debug__'
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python build.py > "$work/costs.json"
python search.py > "$work/search.json"
python identities.py > "$work/identities.json"
python discover.py > "$work/discovery.json"
python certify_joint.py > "$work/mid_proof.json"
python certify_double.py > "$work/late_proof.json"
for item in costs search identities discovery mid_proof late_proof; do
    cmp "$work/$item.json" "$item.json"
done
python noswap.py
if [[ "${1:-}" == full ]]; then
    for salt in '' notebook; do
        python verify_submission_invsqrt.py combined36.kmb --shots-per-x 64 --batch-size 5376 --salt "$salt" --max-workers "${WORKERS:-7}" > "$work/run.json"
        cmp "$work/run.json" "combined_${salt:-default}64.json"
    done
    python verify_submission_invsqrt.py no_cswap36.kmb --shots-per-x 1 --batch-size 2044 --max-workers "${WORKERS:-7}" > "$work/test.json"
    cmp "$work/test.json" no_cswap1.json
fi
sha256sum -c SHA256SUMS
