#!/usr/bin/env bash
set -euo pipefail
p=$(realpath "$1")
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python build.py "$p" "$d/pair.kmb"
cmp pair.kmb "$d/pair.kmb"
python cert.py "$p" "$d/pair.kmb" |tee "$d/cert"
cmp cert.log "$d/cert"
python search.py "$p" |tee "$d/search"
cmp search.log "$d/search"
