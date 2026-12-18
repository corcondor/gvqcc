#!/bin/bash
set -eu -o pipefail
python -B proof.py "$1"
g++ -std=c++17 -O3 -march=native second.cpp -o second
./second <spaces.txt >survivors.txt
test ! -s survivors.txt
if [ "${2:-}" = "--phases" ]; then
  python -c 'import kickmix as k,sys;print(k.Circuit.from_file(sys.argv[1]),end="")' "$1" > d.kmx
  g++ -std=c++17 -O3 -march=native sweep.cpp -o sweep
  python merged.py 24576 | ./sweep paid > merged.new
  cmp merged.new merged.log
  grep -c ' 0$' merged.new
  g++ -std=c++17 -O3 -march=native pair.cpp -o pair
  python pair.py 10240 | ./pair > pair.new
  cmp pair.new pair.log
  grep -c " 0$" pair.new
fi
