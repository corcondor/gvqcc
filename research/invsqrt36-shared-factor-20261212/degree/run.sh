#!/usr/bin/env bash
set -euo pipefail
d=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -march=native "$d/degree.cpp" -o "$tmp/degree"
python "$d/phase.py" "$1" "$tmp/degree"
