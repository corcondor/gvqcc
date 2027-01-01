#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
home="$(cd "$(dirname "$0")" && pwd)"
src=$(realpath "${1:?parent}")
dir=$(realpath "${2:?candidate}")
prefix="${3:?output prefix}"
mkdir -p "$(dirname "$prefix")"
python "$home"/exact.py "$dir" --reference "$src" > "${prefix}_exact.json" &
p=$!
python "$home"/domains.py "$dir" > "${prefix}_domains.json" 2>"${prefix}_domains.log" &
d=$!
python -m dfthcsos.verify "$dir" --shots-per-address 64 > "${prefix}_default.json" &
a=$!
python -m dfthcsos.verify "$dir" --shots-per-address 64 --salt notebook-verification > "${prefix}_notebook.json" &
b=$!
wait "$p";wait "$d";wait "$a";wait "$b"
python "$home"/check.py "$dir" "$prefix"
