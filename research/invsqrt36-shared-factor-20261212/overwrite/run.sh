#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -march=native -std=c++17 search.cpp -o "$tmp/scan"
"$tmp/scan" | tee "$tmp/result"
cmp "$tmp/result" reference.txt
python3 low.py
