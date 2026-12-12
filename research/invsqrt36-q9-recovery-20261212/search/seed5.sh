#!/usr/bin/env bash
# Optional extended-affine enumeration. Without it the saved witness suffices.
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in fast dedup; do
    g++ -O3 -march=native -std=c++20 "$name.cpp" -o "$tmp/$name"
done
python3 checks.py | "$tmp/fast" 22110 | "$tmp/dedup" | grep -Fx -f d5_source.txt > "$tmp/selected"
cmp d5_source.txt "$tmp/selected"
echo "PASS. The unfiltered derivative basis was recovered."
