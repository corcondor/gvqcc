#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
v=${VERIFY:-./verify_submission_invsqrt.py}
echo "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a  $v" | sha256sum -c -
mkdir -p verification
run_full () {
  python "$v" invsqrt.kmb --shots-per-x 64 --batch-size 2044 --max-workers "${WORKERS:-4}" --salt "$1" > verification/"$2".json
}
run_full "" default & p=$!
run_full notebook notebook & q=$!
wait "$p"
wait "$q"
cat verification/{default,notebook}.json
