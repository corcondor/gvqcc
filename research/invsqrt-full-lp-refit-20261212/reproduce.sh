#!/usr/bin/env bash
# Rebuild every stage from the mixed-radix tree KMB (dcb3cf85...) of this branch.
# Each stage writes ~300 MB of captured phase columns (P.npy) under work/; the LP takes minutes.
# Run from this directory. The committed KMBs are compared, never overwritten.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
H=$(pwd); W=${WORK:-$H/work}; mkdir -p "$W/tree"
cd "$W/tree"; cp "$H/../invsqrt-mixed-radix-tree-20261212/invsqrt.kmb" parent.kmb
python3 -I "$H/capture.py" parent.kmb | tail -2
python3 -I "$H/fitall.py" 785 33554432 delta_785_33554432.json | tail -1
cmp delta_785_33554432.json "$H/stages/delta_785_33554432.json" || echo "note: LP delta differs from the committed one"
python3 -I "$H/build.py" parent.kmb "$H/stages/delta_785_33554432.json" t785.kmb | grep ^ops
python3 -I "$H/build.py" parent.kmb "$H/stages/delta_785_33554432.json" f190000000.kmb 190000000 | grep ^ops
sha256sum t785.kmb f190000000.kmb
mkdir -p "$W/it1"; cd "$W/it1"; cp "$H/stages/2_f190000000.kmb" parent.kmb
"$H/iterate.sh" 33554432 "1.0 0.85 0.7 0.55"
sha256sum out_0.7.kmb
"$H/loop.sh" "$H/stages/3_it1_0.7.kmb" 1 7 33554432 "$W/loop"
sha256sum "$W/loop/r7/out_1.0.kmb" "$H/invsqrt.kmb"
