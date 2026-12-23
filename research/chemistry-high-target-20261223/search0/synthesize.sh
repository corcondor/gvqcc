#!/bin/bash
# Start with the stored full/short fiber solution and reconstruct both growth stages.
set -euo pipefail
: "${ANGLE_PARENT:?Set ANGLE_PARENT to the absolute path of an unpacked submission}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
out=$(realpath -m "$1")
mkdir "$out"
cd "$here"
make
make -C ../cube em/s2all
g++ -std=c++17 -O3 -march=native ../bank0/cover.cpp -o ../bank0/cover
python -B ../cube/em/reuse.py run_0/v0/new.json "$out/adapt.json"
python -B begin.py "$out/adapt.json" "$out/prefix.json"
PRE="$out/prefix.json" DEST="$out/ready.json" python -B schedule.py 0
python -B ../bank0/emit.py "$out/ready.json" "$out/raw.kmb"
python -B ../prune.py "$out/raw.kmb" "$out/angle_k_0.kmb"
sha256sum "$out/angle_k_0.kmb"
