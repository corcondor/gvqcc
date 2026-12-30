#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
src=$(realpath "${1:?extracted A9G2 folder}")
here=$(cd "$(dirname "$0")" && pwd)
mkdir "${2:?new work directory}"
cd "$2"
ln -s "$src" parent
cp "$here"/*.py "$here/orders.json" .
echo "a9e1ca840547d79556c9a898ea4543927df0590fa2eb6de597a75d68be174247  parent/submission.npz" | sha256sum -c -
python matrix.py
python rank.py 44 45 43 42 127
python continue44.py
python validation.py > trials.json
python dual.py
python certificate.py
python check.py "$here"
