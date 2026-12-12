#!/usr/bin/env bash
set -euo pipefail
P=$(realpath "${1:-../rank36.kmb}")
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
python build.py "$P" "$temp/plus.kmb"
cmp plus.kmb "$temp/plus.kmb"
python cert.py "$P" "$temp/plus.kmb" | tee "$temp/cert.log"
cmp cert.log "$temp/cert.log"
g++ -std=c++17 -O3 factor.cpp -o "$temp/factor"
python search.py "$P" "$temp/factor" | tee "$temp/search.log"
cmp search.log "$temp/search.log"
