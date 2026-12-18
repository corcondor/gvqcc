#!/usr/bin/env bash
set -euo pipefail
parent=$(realpath "$1")
cd "$(dirname "$0")"
child=InvSqrt36_QROM_1386_390625.kmb
tmpdir=$(mktemp -d)
trap 'rm -rf -- "$tmpdir"' EXIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B emit.py "$parent" "$tmpdir/rebuilt.kmb"
cmp "$child" "$tmpdir/rebuilt.kmb"
python -B formal.py "$parent" "$child"
python -B panel.py "$parent" "$child"
python -B price.py "$parent" "$child"
