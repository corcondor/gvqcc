#!/bin/bash
set -eu -o pipefail
python -B circle.py "$1"
g++ -std=c++17 -O3 -march=native threshold_rank.cpp -o threshold_rank
for table in allowed_before.dat allowed_after.dat;do
  echo "$table"
  ./threshold_rank < "$table"
done
g++ -std=c++17 -O3 -march=native threshold_and.cpp -o threshold_and
./threshold_and <allowed_after.dat
