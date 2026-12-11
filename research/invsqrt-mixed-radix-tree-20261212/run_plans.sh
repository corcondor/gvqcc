#!/usr/bin/env bash
# Re-run the 74 reserve estimates. Recompute the base circuits first.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
mkdir -p cache results
g++ -O3 -std=c++17 -march=native -ffp-contract=off fit.cpp -o fit
run_plan () {
    local key=$1 radices=$2 skips=$3 mode=$4
    shift 4
    python build.py "cache/$key" "$radices" "$skips" 233 3 "$mode"
    python plan.py "$key" "$@"
}
run_plan group 222333333333 LKJIHFECBAAA 0 0 4.0 4.2 4.4 4.6 4.8 5.0 5.2 5.4 5.6 5.8 6.0 6.2 6.4 6.6 6.8 7.0 8.0 9.0 10.0 11.0 12.0 13.0 14.0
run_plan order 223323333333 LKJIGFECBAAA 0 0 3 4 4.4 4.6 4.8 5 5.2 5.4 5.6 5.8 6 6.1 6.2 6.3 6.4 6.5 6.6 6.8 7 7.2 7.4 7.6 7.8 8
run_plan bi 2222223333333 LKJIHGFECAAAA 1 0 4 5 6 7
run_plan best 223323333333 LKJJGFECBAAA 1 0 3 4 5 6 7
run_plan per 233323332333 LKJHGFDCAAAA 0 0 2 3 4 5 6 7
run_plan tri 33333333333 LKIHFEBAAAA 1 0 2 3 4 5 6 7
