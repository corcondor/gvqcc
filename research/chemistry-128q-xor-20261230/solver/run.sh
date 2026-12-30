#!/bin/bash
# Requires the official dfthcsos and KickMix 1.0.0 on an absolute PYTHONPATH.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
parent=$(realpath "${1:?expected extracted PR 708 submission directory}")
output=$(realpath -m "${2:?expected fresh .npz path}")
test ! -e "$output"
echo "d21e15b3d4ee11b0f40f8534a8037cf2887e57be07b177f383bbc22175e51c7e  $parent/submission.npz" | sha256sum -c -
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$here"/*.py "$tmp/"
cd "$tmp"
ln -s "$parent" parent
python cache.py
python spectral.py
python test_inverse.py
python trust.py
echo '7f3e89cdded1718cfb9bfcb8967e85546c37649980121de15d0f8f4689a5c23d  result.npz' | sha256sum -c -
cp result.npz "$output"
