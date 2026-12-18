#!/usr/bin/env bash
set -euo pipefail
parent=$(realpath "$1")
child=$(realpath -m "$2")
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B emit.py "$parent" "$child"
python -B formal.py "$parent" "$child"
python -B panel.py "$parent" "$child"
python -B price.py "$parent" "$child"
