#!/usr/bin/env bash
set -euo pipefail
[[ $# == 2 ]] || { echo 'usage: run_target.sh exact30.kmb result.kmb.zst' >&2; exit 2; }
input=$(realpath "$1"); output=$(realpath -m "$2")
cd "$(dirname "$0")"
[[ ! -e "$output" ]] || { echo 'refusing overwrite' >&2; exit 2; }
printf '%s  %s\n' 9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9 "$input" | sha256sum -c >&2
g++ -O3 -std=c++17 compact.cpp -o compact
trap 'rm -f "$output.partial"' EXIT
./compact "$input" --emit | zstd -q -T0 -3 -o "$output.partial"
mv "$output.partial" "$output"
zstd -qdc "$output" | sha256sum
sha256sum "$output"
