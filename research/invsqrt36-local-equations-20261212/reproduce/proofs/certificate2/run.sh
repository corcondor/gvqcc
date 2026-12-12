#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -march=native -std=c++17 "$here/rec.cpp" -o "$tmp/rec"
python "$here/table.py" "$1" | "$tmp/rec" | python "$here/restrict.py"
