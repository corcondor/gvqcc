#!/usr/bin/env bash
set -euo pipefail
KMB="$(realpath "$1")"
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python equations.py "$KMB" >"$work/rows"
g++ -std=c++17 -O3 -march=native exact.cpp -o "$work/exact"
"$work/exact" <"$work/rows" | tee "$work/log"
cmp "$work/log" trace.txt
