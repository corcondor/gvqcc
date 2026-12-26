#!/bin/bash
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
: "${ANGLE_PARENT:?set ANGLE_PARENT to a directory containing submission.npz}"
k=$1
: "${RUN:=run_}"
export RUN
D=$RUN$k
mkdir -p "$D"
if ! test -s candidate$k.json; then python -B seed.py "$k";fi
if ! test -e "$D/chain.json"; then python -B anchor2.py "$k"; fi
if ! test -e "$D/pair.json"; then python -B compact.py "$k"; fi
if ! test -e "$D/new.json"; then python -B keep.py "$k"; fi
if ! test -e "$D/boost.json"; then python -B em/reuse.py "$D/new.json" "$D/boost.json";fi
if [[ "$k" == 5 || "$k" == 7 || "$k" == 11 ]]; then
    export AFTER_BOOST=extra.json
    if ! test -s "$D/extra.json"; then python -B em/onefree.py "$D/boost.json" "$D/extra.json";fi
fi
if ! test -e "$D/retail.json";then python -B retail.py "$k";fi
python -B em/emit.py "$k" "$D/retail.json" --plan
if ! test -s "$D/final.json"; then python -B em/smart.py "$D/retail.json" "$D/final.json";fi
python -B em/emit.py "$k" "$D/final.json" "$D/angle_k_$k.kmb"
