#!/usr/bin/env bash
set -euo pipefail
sourcefile=$(realpath "$1")
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -std=c++17 -O3 -march=native subspace.cpp -o "$work/subspace"
{
  python3 columns.py "$sourcefile" --all
  for mode in 1 2 3; do "$work/subspace" "$mode" 2>&1;done
} | tee "$work/receipt"
cmp "$work/receipt" counts.txt
