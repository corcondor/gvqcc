#!/bin/sh
set -eu
for i in gamma wfree2 multipt perturb twelve overlap;do
 "${CXX:-g++}" -std=c++17 -O3 -march=native "$i.cpp" -o "$i"
done
"${CXX:-g++}" -std=c++17 -O3 -march=native newmulti.cpp -o multi
python search_replay.py
