#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
home=$(cd "$(dirname "$0")" && pwd)
dir=$(realpath "${1:?submission folder}")
prefix=${2:?output prefix}
mkdir -p "$(dirname "$prefix")"
ref=()
if [ -n "${3:-}" ]; then ref=(--reference "$(realpath "$3")"); fi
for suffix in exact domains default notebook summary; do
    if [ -e "${prefix}_$suffix.json" ]; then
        echo "Use a new output prefix, ${prefix}_$suffix.json exists." >&2
        exit 1
    fi
done
python "$home/angle_audit.py" "$dir" "${ref[@]}" > "${prefix}_exact.json" &
p=$!
python "$home/angle_audit.py" "$dir" --all-words > "${prefix}_domains.json" &
q=$!
python -m dfthcsos.verify "$dir" --shots-per-address 64 > "${prefix}_default.json" &
a=$!
python -m dfthcsos.verify "$dir" --shots-per-address 64 --salt notebook-verification > "${prefix}_notebook.json" &
b=$!
failure=0
for job in "$p" "$q" "$a" "$b"; do wait "$job" || failure=1; done
if [ "$failure" -ne 0 ]; then exit 1; fi
python "$home/check.py" "$dir" "$prefix" | tee "${prefix}_summary.json"
