#!/usr/bin/env bash
# Rebuild one mixed-94 bank from the chosen dual constraints, without a saved circuit.
set -euo pipefail
if [[ $# != 3 ]]; then echo "usage: bash rebuild219.sh INPUT_DIR BANK FRESH_DIR" >&2;exit 2;fi
k=$2
case "$k" in 1|5|7|11) ;; *) exit 2;; esac
root=$(cd "$(dirname "$0")" && pwd)
export ANGLE_PARENT=$(realpath "$1")
work=$(realpath -m "$3")
mkdir "$work"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 RUN=run_
unset PYTHONOPTIMIZE START N_LINK
cp -r "$root/emitter" "$root/seed513" "$work/"
mkdir "$work/synthesis"
cp "$root"/synthesis/{*.c,*.py,Makefile} "$work/synthesis/"
cd "$work"
python -B seed513/less/scank.py "$k" 1 --replay
python -B seed513/less/check513.py "$k"
make -C synthesis
make -C emitter
python -B synthesis/anchor2.py "$k"
python -B synthesis/keep.py "$k"
python -B synthesis/tail.py "$k"
ready=synthesis/run_$k/ready.json
python -B emitter/emit.py "$k" "$ready" --plan
python -B emitter/faststage.py "$ready" prefix.json
python -B emitter/emit.py "$k" prefix.json "angle_k_$k.kmb"
grep "  angle_k_$k.kmb$" "$root/uncompressed/circuits.sha256" | sha256sum -c -
