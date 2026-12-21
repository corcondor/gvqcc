#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
candidate=$(realpath "$1")
out=$(realpath -m "$2")
official=$(realpath "${3:-$here/official_verifiers/dfthcsos/verify.py}")
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
echo "0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d  $official" >"$out/verifier.txt"
sha256sum -c "$out/verifier.txt"
sha256sum "$candidate"/*.kmb "$candidate"/submission.npz >"$out/circuits.txt"
python "$here/exact.py" "$candidate" > "$out/exact.json"
python "$here/fixed.py" "$candidate" > "$out/fixed.json"
for s in default notebook-verification;do
 a=()
 if [ "$s" != default ];then a=(--salt "$s");fi
 python "$official" "$candidate" --shots-per-address 64 "${a[@]}" > "$out/$s.json" 2> "$out/$s.err" || { cat "$out/$s.err" "$out/$s.json"; exit 3; }
done
sha256sum -c "$out/circuits.txt"
python "$here/compare.py" "$candidate" "$out" | tee "$out/summary.json"
