#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -c 'assert __debug__'
sha256sum -c SHA256SUMS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python build.py
for row in 'solve search' 'certify proof' 'obstruction obstruction' 'loan loan' 'four four' 'cproof cproof' 'quartic quartic' 'carry_subspaces carry_subspaces'; do
    read -r script output <<< "$row"
    python "$script.py" > "$tmp/$output.json"
    cmp "$tmp/$output.json" "$output.json"
done
if [[ "${1:-}" == full ]]; then
    for salt in '' notebook; do
        python verify_submission_invsqrt.py joint14.kmb --shots-per-x 64 --batch-size 5376 --salt "$salt" --max-workers "${WORKERS:-7}" > "$tmp/test.json"
        cmp "$tmp/test.json" "joint14_${salt:-default}64.json"
    done
fi
sha256sum -c SHA256SUMS
