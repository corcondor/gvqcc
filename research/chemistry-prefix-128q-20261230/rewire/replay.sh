#!/usr/bin/env bash
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -march=native "$here/repair.cpp" -o "$tmp/repair"
python "$here/prepare.py" "$1" "$tmp/packed" > "$tmp/inputs.json"
cmp "$here/inputs.json" "$tmp/inputs.json"
for mode in cycles blocks repair; do
    if [ "$mode" = repair ]; then
        "$tmp/repair" < "$tmp/packed" > "$tmp/$mode.json"
    else
        "$tmp/repair" "$mode" < "$tmp/packed" > "$tmp/$mode.json"
    fi
    cmp "$here/$mode.json" "$tmp/$mode.json"
    echo "Verified $mode for 15 banks."
done
