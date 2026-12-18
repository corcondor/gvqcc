#!/usr/bin/env bash
set -eu
P=$(realpath "$1")
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B audit.py "$P"
g++ -std=c++17 -O3 qrom_search.cpp -o qrom_search
./qrom_search 5 v
./qrom_search 6 v >out2
tail -8 out2
g++ -std=c++17 -O3 qfast.cpp -o qfast
./qfast 10 v >ofast
tail -12 ofast
g++ -std=c++17 -O3 qfive.cpp -o qfive
./qfive 10 v >ofive
tail -12 ofive
python -B profiles.py "$P"
python -B all_masks.py "$P"
python -B costs.py "$P"
g++ -std=c++17 -O3 retain.cpp -o retain
./retain
