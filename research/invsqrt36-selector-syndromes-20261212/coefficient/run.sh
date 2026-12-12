#!/usr/bin/env bash
set -eu -o pipefail
export LC_ALL=C
cd "$(dirname "$0")"
export PYTHONPATH=..:${PYTHONPATH:-}
if [ -n "${1:-}" ]; then
 python extract.py "$1" | cmp idx.txt -
fi
g++ -std=c++17 -O3 -march=native cuttest.cpp -o cuttest
./cuttest <idx.txt
g++ -std=c++17 -O3 -march=native cuts.cpp -o cuts
g++ -std=c++17 -O3 -march=native combine.cpp -o combine
g++ -std=c++17 -O2 exact.cpp -o exact
if [ "${REBUILD:-0}" = 1 ]; then
 ./cuts 0 127 <idx.txt | sort -n | cmp cuts.log -
fi
./combine <cuts.log | tee combine.log | grep '^full ' | cut -d' ' -f2- | sort -u >pairs.txt
test "$(wc -l <pairs.txt)" = 13260
python positive.py
./exact <pairs.txt >survivors.txt
test ! -s survivors.txt
