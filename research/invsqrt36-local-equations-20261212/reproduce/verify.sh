#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cmp start.kmb ../start.kmb
python patch.py
cmp win.kmb ../invsqrt.kmb
python audit.py
python screen.py
python repair.py >repair_fresh.json
cmp repair_fresh.json receipts/repair.json
cmp minimal.kmb ../minimal.kmb
python finish.py
cmp compact.kmb ../compact.kmb
cmp small.kmb ../small.kmb
python -c 'from build import noswap,integrate;noswap("small.kmb","small_noswap.kmb");integrate()'
cmp small_noswap.kmb ../small_noswap.kmb
cmp forest.kmb ../forest.kmb
python audit_decoder.py
python check.py >expected_fresh.json
cmp expected_fresh.json receipts/expected.json
if [[ "${1:-}" == "full" ]];then
 for file in invsqrt small minimal; do
  for salt in '' notebook; do
   python verify_submission_invsqrt.py "../$file.kmb" --batch-size 5376 --shots-per-x 64 --salt "$salt" --max-workers "${WORKERS:-8}" > "${file}_${salt:-default}_fresh.json"
   cat "${file}_${salt:-default}_fresh.json"
  done
 done
fi
