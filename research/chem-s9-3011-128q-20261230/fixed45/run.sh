#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
src=$(realpath "${1:?expected S9 input directory}")
echo "0894ab2e52dc8f64943ca6eb8bf19799c8ab003572eecb4429d70f07c76071db  $src/submission.npz" | sha256sum -c -
mkdir "${2:?expected a fresh working directory}"
cd "$2"
ln -s "$src" parent
cp "$here"/*.py .
python -B cache.py
python -B fit.py
python -B rotate.py C45/submission.npz rotation.npz
python -B pack.py C45 rotation.npz R45
echo 'ab5d96f7d257d1ab91df6bbfeb07b19dec985ff354e9d9156062e06796aa5f5e  R45/submission.npz' | sha256sum -c -
