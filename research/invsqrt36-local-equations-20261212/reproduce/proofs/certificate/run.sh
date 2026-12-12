#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++17 "$here/four.cpp" -o "$tmp/four"
python "$here/check.py" "$1" "$tmp/four" "${@:2}"
