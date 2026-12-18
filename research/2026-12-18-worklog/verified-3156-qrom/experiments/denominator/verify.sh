#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 verify_sol.py >verify_sol.log
python3 exrank.py >exrank.log
python3 altx.py >altx.log
g++ -O3 -march=native -std=c++17 planes.cpp -o planes
python3 allp.py 2>planes.log
python3 backall.py >backall.log
python3 prewalk.py >prewalk.log
cat verify_sol.log exrank.log backall.log
