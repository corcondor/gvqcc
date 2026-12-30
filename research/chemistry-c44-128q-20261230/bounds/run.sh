#!/usr/bin/env bash
# The first argument is the completed working directory of PR 710's rank/run.sh.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
src=$(realpath "${1:?rank work directory}")
mkdir "${2:?new work directory}"
cd "$2"
for name in rank.py matrix.npz best127.npz best42.npz best43.npz best45.npz refined44.npz; do
    test -s "$src/$name"
    ln -s "$src/$name" "$name"
done
cp "$here"/*.py .
python relax.py 41 44
python orders.py tr44.npz
python restart.py
python verify_results.py "$here"

