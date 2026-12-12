#!/usr/bin/env bash
set -euo pipefail
f=$(realpath "$1")
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
g++ -std=c++17 -O3 rank.cpp -o "$d/rank"
python rows.py "$f" "$d/rank"| tee "$d/output"
cmp out.txt "$d/output"
