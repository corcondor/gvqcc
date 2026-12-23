#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
test "$#" = 1 || { echo 'Pass a directory containing the 16 unpacked files.' >&2;exit 2; }
base=$(cd "$(dirname "$0")" && pwd)
dir=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
(cd "$dir";sha256sum -c --quiet "$base/../results/circuits.sha256")
for script in audit compare700 comparison cuts factors interpolation rectangles;do
    report="$script"
    if test "$script" = compare700; then report=parent_ranks;fi
    python -B "$base/$script.py" "$dir" > "$tmp/$report.json"
    cmp "$tmp/$report.json" "$base/$report.json"
    echo "$script passed"
done
