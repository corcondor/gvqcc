#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python patch.py
python audit.py
python screen.py prepare
if [[ "${1:-}" == "full" ]]; then
    scratch=$(mktemp -d)
    trap 'rm -rf "$scratch"' EXIT
    for name in find f2 f3; do
        g++ -std=c++17 -march=native -O3 "$name.cpp" -o "$scratch/$name"
    done
    "$scratch/find" < vectors > "$scratch/pairs"
    test "$(wc -l < "$scratch/pairs")" = 430080
    for k in 2 3; do
        cat vectors "$scratch/pairs" | "$scratch/f$k" > "$scratch/pair$k"
        cmp "pair$k" "$scratch/pair$k"
    done
fi
python screen.py
