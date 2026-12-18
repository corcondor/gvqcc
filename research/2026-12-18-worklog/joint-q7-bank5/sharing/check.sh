#!/bin/bash
set -euo pipefail
g++ -std=c++17 -O3 -march=native span.cpp -o span
g++ -std=c++17 -O3 -march=native exterior.cpp -o exterior
python -B -u shared.py "$@"
./exterior < winning.txt
python -B -u physical.py "$1"
