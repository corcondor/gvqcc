#!/usr/bin/env bash
# A full arithmetic replay. Preserves the KMB and all official reports.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
mkdir -p results cache
g++ -O3 -std=c++17 -march=native -ffp-contract=off fit.cpp -o fit
g++ -O3 -std=c++17 -march=native -ffp-contract=off exact.cpp -o exact
python sweep.py
python followup.py
python controls.py orders67
for dataset in orders orders67 cuts; do
    python exact.py "$dataset"
done
python controls.py compare
