#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in fast dedup filter; do
    g++ -O3 -march=native -std=c++20 "$name.cpp" -o "$tmp/$name"
done
path=22101
expected=first.txt
n=9
python3 checks.py | "$tmp/fast" "$path" | "$tmp/dedup" | "$tmp/filter" > "$tmp/passed"
head -n "$n" "$tmp/passed" | cmp "$expected" -
python3 checks.py "$expected" > "$tmp/witnesses"
cmp witnesses.txt "$tmp/witnesses"
echo "PASS. Reproduced the first nine spans and all five ANDs for each."
echo "Rank-filtered spans from the complete $path run $(wc -l < "$tmp/passed")"
