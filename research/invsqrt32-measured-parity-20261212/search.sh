#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p cache
work=$(mktemp -d "$PWD/cache/search.XXXXXXXX")
cp -r upstream *.py grow.cpp original_angles.json invsqrt.kmb search.json.gz "$work/"
mkdir -p "$work/runs"
cp runs/plan.json "$work/runs/"
cd "$work"
echo "Search working directory $work"
python recover.py parent.kmb
python upstream/capture.py parent.kmb
g++ -O3 -std=c++17 -fPIC -shared grow.cpp -o libgrow.so
python replay_best.py
if [ "${1:-}" = "--all" ]; then
  python trees.py
  python highmargin.py
  python regions.py
  python sparse.py
  python polish.py
  python contest.py
  python pick.py
  python summary.py --collect
fi
