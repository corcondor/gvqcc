#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=reverse
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -r . "$d/work"
cd "$d/work"
sha256sum -c SHA256SUMS
case "${1:-proof}" in
 proof)
  for t in certificate replay solved build; do python "$t.py" |diff - "$t.log";done
  python costs.py |diff - cost.json
  for t in optimum ranked;do python "$t.py" base/witness.json |diff - "$t.log";done
  ;;
 search)
  for t in run reach phase;do python "$t.py" |diff - "$t.log";done
  python frontier.py base/witness.json |diff - frontier.log
  ;;
 extra)
  python xor_second.py |diff - xor_final.log
  python xor_budget.py |diff - xor_budget.log
  python xor_bounds.py base/witness.json |diff - xor_bounds.log
  python lift.py |diff - lift.log
  python degreeproof.py |diff - degreeproof.log
  ;;
 verify)
  for salt in '' notebook;do
    python verify_submission_invsqrt.py flex36.kmb --salt "$salt" --batch-size 5376 --max-workers 8 --shots-per-x 64 |diff - "${salt:-default}64.json"
  done
  ;;
 *) echo 'usage: bash reproduce.sh [proof|search|extra|verify]';exit 2;;
esac
sha256sum -c SHA256SUMS
echo PASS
