#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
root="$PWD"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cp -r early36.kmb base proofs compression row14 d14*.py b534.json "$tmp/"
cd "$tmp"
(
 cd proofs
 g++ -O3 -std=c++17 -shared -fPIC fast.cpp -o fast.so
 g++ -O3 -std=c++17 -shared -fPIC rare.cpp -o rare.so
 python quiet.py > quiet.json
 cmp quiet.json "$root/receipts/quiet.json"
 echo 'PASS quiet linear kernels'
 g++ -O3 -std=c++17 -shared -fPIC -fopenmp colors.cpp -o colors.so
 OMP_NUM_THREADS="${WORKERS:-4}" python colors.py > colors.json
 cmp colors.json "$root/receipts/colors.json"
 echo "PASS 21-dimensional nonlinear encoding bound"
)
(
 cd row14
 python rewrite.py .. > receipt.json
 cmp row14_mix36.kmb "$root/row14/row14_mix36.kmb"
 cmp receipt.json "$root/row14/receipt.json"
 g++ -std=c++17 -O3 pebbles.cpp -o pebbles
 ./pebbles 3
 ./pebbles 4
)
python d14_interleave.py early36.kmb > interleave.json
python d14_orders.py > orders.json
cmp interleave.json "$root/receipts/interleave.json"
cmp orders.json "$root/receipts/orders.json"
(
 cd compression
 python passive.py ../early36.kmb ../base > passive.json
 cmp passive.json "$root/compression/passive.json"
 if grep -qw bmi2 /proc/cpuinfo && grep -qw popcnt /proc/cpuinfo; then
  g++ -std=c++17 -O3 -mbmi2 -mpopcnt supports.cpp -o supports
  python small.py ../early36.kmb ../base > small.json
  cmp small.json "$root/compression/small.json"
 else
  echo 'Skipped x86 BMI2 subset scan on this CPU.'
 fi
)
echo 'PASS additional experiments'
