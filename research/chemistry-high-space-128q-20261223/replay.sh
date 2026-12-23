#!/bin/bash
# Use the H133 parent (5490928f) or the released archive and an empty output path.
set -euo pipefail
if [ "$#" != 2 ];then echo "bash replay.sh parent_dir fresh_result_dir" >&2;exit 2;fi
root=$(cd "$(dirname "$0")" && pwd)
export ANGLE_PARENT=$(realpath "$1") OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
out=$(realpath -m "$2")
mkdir "$out"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python -B "$root/physics/apply.py" "$ANGLE_PARENT/submission.npz" "$out/submission.npz"
for k in {0..14};do
    name=angle_k_$k
    case "$k" in
      0) python -B "$root/bank0S/emit.py" "$root/bank0S/$name.json" "$tmp/$name.kmb" "$tmp/test.json"
         python -B "$root/bank0S/prune.py" "$tmp/$name.kmb" "$out/$name.kmb"
         cmp "$tmp/test.json" "$root/bank0S/cut.json"
         python -B "$root/bank0S/verify.py" "$out/$name.kmb";;
      *) cp "$ANGLE_PARENT/$name.kmb" "$out/";;
    esac
done
(cd "$out"; sha256sum -c "$root/results/circuits.sha256")
