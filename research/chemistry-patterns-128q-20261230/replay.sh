#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
audit=$(realpath "${2:-$here/../chemistry-cost-128q-20261230/verify}")
mkdir "${1:?a new directory}"
cd "$1"
python -m zipfile -e "$here/Chemistry_C44_4020_128Q.zip" input
export CHEM_CERT="$here/circuit/witnesses.json"
unset CHEM_SEEK
python "$here/circuit/emit.py" input/submission.npz rebuilt seek
cmp rebuilt.plan.json "$here/circuit/Main.plan.json"
diff -qr input rebuilt
bash "$audit/review.sh" rebuilt rerun
for tag in domains exact default notebook summary; do
    cmp "rerun_$tag.json" "$here/records/Main_$tag.json"
done
if [[ ${3:-} == all ]]; then
    for mode in bands bridge; do
        name=Same$mode
        python "$here/circuit/emit.py" input/submission.npz "$name" "$mode"
        cmp "$name.plan.json" "$here/circuit/$name.plan.json"
        bash "$audit/review.sh" "$name" "$name"
        for tag in domains exact default notebook summary; do
            cmp "${name}_$tag.json" "$here/records/${name}_$tag.json"
        done
    done
fi
