#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for f in sim gens lift; do
  g++ -std=c++17 -O3 -march=native "$f.cpp" -o "$f"
done
python -c 'from hidden import Hi; d=Hi(13);d.initial()'
if [ "${RESHAPE:-0}" = 1 ]; then
  ./sim 32 55 <common13.in >common13.out
fi
python screen.py 13 common13.out trial.pkl
python lift.py 53
python lift54.py 54
python lift55.py 55
python continu.py
python continu55.py
python receipt.py
python verify_local.py
