#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
src=$(realpath "${1:?extracted A9R2}")
here=$(cd "$(dirname "$0")" && pwd)
mkdir "${2:?new working directory}"
cd "$2"
ln -s "$src" parent
cp "$here"/*.py .
python cache.py
python solve.py
echo "29e92dc9834720423748477c073a608f2cf2a6fb927a9d373a6f6650208e7177  checkpoint.npz" | sha256sum -c -
echo "8f9c0119f1479c0fe47ed2bb05e95f49ee2a77522cd37a378d004337121c8d86  result.npz" | sha256sum -c -
python polish.py result.npz intermediate.npz
echo "b9ee287580e866d14157a65fef80fe9c4d41314d71115a45762e65a36d818b06  intermediate.npz" | sha256sum -c -
python expand.py 6
echo "0c087887d762c3d825df2fcaf6b03e5d10509d337c5ad6ad6d652e211bd48189b  boost6.npz" | sha256sum -c -
python refine.py 3
echo "ca937de7b246105d9c6d683011c9ad669e12a1eb65989c3707dde6b1f88d8ebd  refined3.npz" | sha256sum -c -
python polish.py refined3.npz final.npz
echo "8f26af1807ff0a76387cfc301e9f57e04c1401a4f9fb6ed54f70918d4cf08919  final.npz" | sha256sum -c -
python graph.py parent/submission.npz final.npz > graph.json
python report.py final.npz > assignment.json
