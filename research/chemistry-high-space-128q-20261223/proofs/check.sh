#!/usr/bin/env bash
set -euo pipefail
export ANGLE_PARENT=$(realpath "$1") OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cd "$(dirname "$0")/.."
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
(cd "$ANGLE_PARENT"; sha256sum --quiet -c "$OLDPWD/results/circuits.sha256")
g++ -std=c++17 -O3 proofs/pads.cpp -o "$work/pads"
python -B proofs/bound.py "$work/pads" >"$work/bound.json"
python -B proofs/last.py >"$work/last.json"
python -B proofs/audit.py "$ANGLE_PARENT" >"$work/audit.json"
python -B proofs/rectangles.py "$ANGLE_PARENT" >"$work/rectangles.json"
python -B final0/inspect_order.py >"$work/order.txt"
for f in bound.json last.json audit.json rectangles.json order.txt; do cmp "$work/$f" "proofs/$f";done
python -B high/audit.py >"$work/high.json"
cmp "$work/high.json" high/audit.json
cp -R selector "$work/selector"
cd "$work/selector"
g++ -std=c++17 -O3 -march=native enum.cpp -o enum
g++ -std=c++17 -O3 -march=native first.cc -o first
python -B options.py
python -B safe.py > check.json
cmp check.json obstruction.json
echo "Verified branch probabilities, terminal bounds, rectangles, partial high-space certificates and selector obstruction."
