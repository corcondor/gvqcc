#!/usr/bin/env bash
# In an environment with native KickMix and the official FeMoCo verifier.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
audit=$(realpath "${2:-$here/../chemistry-cost-128q-20261230/verify}")
mkdir "${1:?a new directory}"
cd "$1"
for key in A3 B2; do
    python -m zipfile -e "$here/Chemistry_C44_${key}_128Q.zip" "$key"
    if [ "$key" = A3 ]; then method=triples; else method=compiler; fi
    python "$here/circuit/$method.py" "$key/submission.npz" "$key.json"
    cmp "$key.json" "$here/circuit/$key.json"
    python "$here/circuit/emit.py" "$key/submission.npz" "$key.json" "rebuild_$key"
    diff -qr "$key" "rebuild_$key"
    bash "$audit/review.sh" "$key" "$key"
    for label in exact domains default notebook summary; do
        cmp "${key}_$label.json" "$here/records/${key}_$label.json"
    done
done
