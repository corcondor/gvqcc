#!/bin/sh
# Reproduce the finite proof. An optional new output directory keeps both
# support lists and all construction paths. Default is a temporary directory.
set -eu
if [ "$#" -eq 0 ]; then
    tmp=$(mktemp -d)
    trap 'rm -rf "$tmp"' EXIT
else
    tmp=$1
    mkdir "$tmp"
fi
for prog in support_enum support_disk triple_enum; do
    "${CXX:-c++}" -std=c++17 -O3 "$prog.cpp" -o "$tmp/$prog"
done
"$tmp/support_enum" > "$tmp/cases.txt"
"$tmp/support_disk" < "$tmp/cases.txt" > "$tmp/paths.txt"
"$tmp/triple_enum" "$tmp/cases.txt" > "$tmp/alternate.txt"
for test in proof_disk rotation sharp; do
    python3 -B "$test.py" "$tmp/cases.txt" "$tmp/paths.txt"
done
