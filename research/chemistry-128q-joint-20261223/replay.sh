#!/usr/bin/env bash
# Supply a directory containing the original 3105 submission or our unpacked release.
# The 5 changed banks are generated exclusively from the certificates.
set -euo pipefail
if [[ $# -lt 2 || $# -gt 3 ]]; then echo "usage: bash replay.sh INPUT NEW_OUTPUT [--regrow]" >&2; exit 2; fi
root=$(cd "$(dirname "$0")" && pwd)
export ANGLE_PARENT="$(realpath "$1")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
out=$(realpath -m "$2")
mkdir "$out"
if [[ $# == 3 ]]; then
    [[ $3 == --regrow ]]
    make -C "$root/products" cover
fi
cp "$ANGLE_PARENT/submission.npz" "$out/"
for k in {0..14}; do
    name=angle_k_$k
    case $k in
        0) python -B "$root/bank0/cond.py" 0 "$root/bank0/$name.json" "$out/$name.kmb" "${@:3}";;
        1|5|7|11) python -B "$root/high/emit89.py" "$k" "$root/high/h89b$k.1/$name.json" "$out/$name.kmb" "${@:3}";;
        *) cp "$ANGLE_PARENT/$name.kmb" "$out/";;
    esac
done
(cd "$out"; sha256sum -c "$root/results/circuits.sha256")
