#!/bin/bash
# Run from any directory with the official verifier and KickMix already on PYTHONPATH.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
parent=$(realpath "${1:?expected R34 submission directory}")
output=$(realpath -m "${2:?expected fresh .npz output path}")
test ! -e "$output"
echo "43dc4a6eb2503a3f59837743920e3c02e344066e80f109b2604d2dab65c9558c  $parent/submission.npz" | sha256sum -c -
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$here"/*.py "$tmp/"
cd "$tmp"
ln -s "$parent" parent
python cache.py
python spectral.py
python solver.py 1000 0.8 300
cp fit300.npz "$output"
