#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 cuts.py
python3 aff.py
python3 symmetric.py
python3 prep.py
python3 generator.py
python3 generate.py > data.h
python3 full.py > full.h
for unit in full late shortlist process wild_a wild_b
do
    g++ -O3 -march=native -std=c++17 "$unit.cpp" -o "$unit"
done
./full orig
./full >full.ans 2>full.log
./late >late.ans 2>late.log
./shortlist >list.out 2>list.log
./process <list.out >extra.ans 2>extra.log
./wild_a >wild_a.ans 2>wild_a.log
./wild_b >wild_b.ans 2>wild_b.log
sh verify.sh
for f in full late list extra wild_a wild_b
do
    tail -n 1 "$f.log"
done
wc -l *.ans
