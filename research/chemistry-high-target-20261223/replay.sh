#!/bin/bash
# Use either the previous 3091.4375 submission or this release. The output directory must be fresh.
set -euo pipefail
if [ "$#" != 2 ];then echo "bash replay.sh parent_dir fresh_result_dir" >&2;exit 2;fi
root=$(cd "$(dirname "$0")" && pwd)
export ANGLE_PARENT=$(realpath "$1") OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
out=$(realpath -m "$2")
mkdir "$out"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$ANGLE_PARENT/submission.npz" "$out/"
for k in {0..14};do
    name=angle_k_$k
    case "$k" in
      0) python -B "$root/bank0/emit.py" "$root/bank0/$name.json" "$tmp/$name.kmb";;
      1|5|7|11) python -B "$root/cube/em/emit.py" "$k" "$root/cube/certs/$name.json" "$tmp/$name.kmb";;
      *) cp "$ANGLE_PARENT/$name.kmb" "$out/"; continue;;
    esac
    python -B "$root/prune.py" "$tmp/$name.kmb" "$out/$name.kmb"
done
(cd "$out"; sha256sum -c "$root/results/circuits.sha256")
