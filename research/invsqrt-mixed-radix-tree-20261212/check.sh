#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1
v=${VERIFY:-./verify_submission_invsqrt.py}
echo "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a  $v" | sha256sum -c - >/dev/null
for i in "$@"; do
  python "$v" cache/"$i".kmb --shots-per-x 1 --batch-size 2044 --max-workers ${WORKERS:-2} --salt "" > receipts/"$i".json || grep -q '"status": "FAIL"' receipts/"$i".json
  echo "$i" "$(grep -E 'score|error"' receipts/"$i".json)"
done
