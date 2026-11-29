#!/usr/bin/env bash
set -euo pipefail
[[ $# == 2 ]] || { echo 'usage: run_target.sh joint24.kmb result.kmb.zst' >&2; exit 2; }
input=$(realpath "$1"); output=$(realpath -m "$2")
cd "$(dirname "$0")"
[[ ! -e "$output" ]] || { echo 'refusing overwrite' >&2; exit 2; }
printf '%s  %s\n' d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6 "$input" | sha256sum -c >&2
g++ -O3 -std=c++17 compact.cpp -o compact
trap 'rm -f "$output.partial"' EXIT
./compact "$input" --emit | zstd -q -T0 -3 -o "$output.partial"
mv "$output.partial" "$output"
zstd -qdc "$output" | sha256sum
sha256sum "$output"
