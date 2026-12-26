#!/usr/bin/env bash
# The input holds submission.npz and the ten ANGLE banks left unchanged before pruning.
# A copy of the final release works too. The pruning pass is idempotent.
set -euo pipefail
if [[ $# != 2 ]]; then echo "usage: bash replay.sh INPUT_DIR NEW_OUTPUT_DIR" >&2;exit 2;fi
root=$(cd "$(dirname "$0")" && pwd)
export ANGLE_PARENT=$(realpath "$1")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
out=$(realpath -m "$2")
mkdir "$out"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cp "$ANGLE_PARENT/submission.npz" "$out/"
for k in {0..14}; do
    name=angle_k_$k
    case "$k" in
        0) python -B "$root/bank0/new.py" 0 "$root/bank0/b1.json" "$scratch/$name.kmb"
           python -B "$root/bank0/branches.py" "$scratch/$name.kmb";;
        1|5|7|11) python -B "$root/emitter/emit.py" "$k" "$root/cert/$name.json" "$scratch/$name.kmb";;
        *) cp "$ANGLE_PARENT/$name.kmb" "$scratch/$name.kmb";;
    esac
    python -B "$root/prune.py" "$scratch/$name.kmb" "$out/$name.kmb"
done
(cd "$out";sha256sum -c "$root/results/circuits.sha256")
