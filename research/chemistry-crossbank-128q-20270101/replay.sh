#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
mode=${1:-all}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$src/official_verifiers:$src:${PYTHONPATH:-}"
sha256sum -c inputs.sha256
work=$(mktemp -d)
echo "Working in $work"
cd "$work"
mkdir cross
python -m zipfile -e "$src/Chemistry_3006_CB0M_refit_128Q.zip" cbopt
python -m zipfile -e "$src/Chemistry_3006_Crossbank_128Q.zip" saved
if [[ $mode == all || $mode == math ]]; then
 for name in proof outside group swap lift row88; do
  python "$src/$name.py"
 done
 python "$src/validate.py"
 for file in cross/*.json; do cmp "$file" "$src/records/${file##*/}"; done
 if [[ $mode == math ]]; then exit 0; fi
 python "$src/check88.py"
 cmp cross/check88.json "$src/records/check88.json"
fi
g++ -O3 -std=c++17 "$src/linear.cpp" -o linear
python "$src/reorder.py"
cmp cross/orders.json "$src/records/orders.json"
for x in crossout/*.kmb; do cmp "$x" "saved/${x##*/}"; done
echo "15 KMB identical"
if [[ $mode == build ]]; then exit 0; fi
if [[ $mode == refit ]]; then
 cp -r "$src/fit45" .
 mkdir fit45/parent
 cp "${CB0M_NPZ:?Set CB0M_NPZ to the absolute path of the original CB0M submission.npz}" fit45/parent/submission.npz
 cp cbopt/submission.npz fit45/start.npz
 (cd fit45 && python cache.py && python gd.py)
 cp fit45/gd.npz crossout/submission.npz
else
 cp saved/submission.npz crossout/submission.npz
fi
bash "$src/verify.sh" crossout
if [[ $mode != refit ]]; then
 for x in results/*.json; do cmp "$x" "$src/records/${x##*/}"; done
 echo "All reports reproduced, including arbitrary-word counterexamples"
fi
