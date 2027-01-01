#!/usr/bin/env bash
# First argument points at the completed output directory of the A9G2 rank study.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
src=$(realpath "${1:?rank work directory}")
here=$(cd "$(dirname "$0")" && pwd)
mkdir "${2:?new directory}"
cd "$2"
for f in matrix.npz refined44.npz dual.npz; do test -s "$src/$f"; ln -s "$src/$f" "$f"; done
cp "$here"/*.py "$here"/*.cpp .
for f in cycles tour; do g++ -O3 -std=c++17 -fPIC -march=native -shared "$f.cpp" -o "$f.so"; done
python cache.py
python scan.py
python cert.py
python cycles.py
python audit.py
python refit.py 72 95
python refitcycles.py 10
python tour.py
python check_tour.py
python affine.py
python polish.py refit 650
python polish.py refitcycles 650
python summary.py "$here/summary.json"
