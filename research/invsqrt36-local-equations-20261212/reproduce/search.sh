#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
bash replay.sh full
for d in result certificate certificate2; do bash "proofs/$d/run.sh" "$PWD/start.kmb";done
python forest.py
g++ -std=c++17 -O3 -march=native optimize.cpp -o optimize
python convert.py | ./optimize | tee fresh_fit.log
python - <<'PY'
import json
s,i,*q=map(int,open('fresh_fit.log').read().splitlines()[-1].split())
f,x,K=json.load(open('candidates.json'))[i]
print('best',s,'matches saved candidate',json.load(open('solution.json'))==[f,q])
PY
