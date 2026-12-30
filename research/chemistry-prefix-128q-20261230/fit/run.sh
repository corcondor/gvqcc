#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
src=$(realpath "${1:?extracted A9G2}")
here=$(cd "$(dirname "$0")" && pwd)
mkdir "${2:?new working directory}"
cd "$2"
cp "$here"/*.py .
ln -s "$src" parent
python cache.py
python solve.py
echo "5479a015b4cdc9b73b1a3d6072e66ea1d7f12b940b562941c08a0164394b7b07  iter20.npz" | sha256sum -c -
python bound.py > spectral.json
python advance.py
echo "745d7c8c13214e555dc09b6e2d8ac39fdb7c206d60e4132498a1be1e24001d98  advanced.npz" | sha256sum -c -
python polish.py advanced.npz final.npz
echo "3401c622efc3d89b142a34ce91ee1b6a10d11785265d30f25edbd3f9825ef9f7  final.npz" | sha256sum -c -
python graph.py parent/submission.npz final.npz > graph.json
python report.py final.npz > assignment.json
