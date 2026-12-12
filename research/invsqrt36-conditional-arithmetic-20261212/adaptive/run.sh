#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
parent=$1
if [[ -d "$parent" ]]; then parent=$parent/rank36.kmb; fi
test "$(sha256sum "$parent" | cut -d' ' -f1)" = 777e33487aec0e91d9a4c5e4bc1aeddebe2a255f9c38ffbc0118fab89ae9ddd3
echo 'rank36.kmb: OK'
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++17 "$here/planes.cpp" -o "$tmp/planes"
python "$here/bound.py" "$tmp/planes" "$parent"
