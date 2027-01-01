#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
src=$(realpath "${1:?A9G3 submission.npz}")
base=$(realpath "${2:?C44 source folder containing the A3 ZIP and inputs.zip}")
audit=$(realpath "${3:?verification folder containing review.sh}")
export PYTHONPATH="$base/angles${PYTHONPATH:+:$PYTHONPATH}"
mkdir "${4:?new working directory}"
cd "$4"
ln -s "$src" parent.npz
python -m zipfile -e "$base/inputs.zip" inputs
ln -s inputs/candidate.npz prior.npz
python -m zipfile -e "$base/Chemistry_C44_A3_128Q.zip" A3
python "$here/reangle.py" A3/submission.npz 4
python "$base/circuit/triples.py" reangle3.npz plan.json
cmp plan.json "$here/plan.json"
python "$base/circuit/emit.py" reangle3.npz plan.json RE44
bash "$audit/review.sh" RE44 results/reangle
for k in default notebook exact domains summary; do
    cmp "results/reangle_$k.json" "$here/results/reangle_$k.json"
done
