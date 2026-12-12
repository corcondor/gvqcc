#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
case "${1:-build}" in
 build)
  sha256sum -c CIRCUITS.sha256
  bash late/reproduce.sh "$PWD/rank36.kmb"
  python combine.py | tee "$d/combine"
  cmp "$d/combine" combine.log
  python policy.py | tee "$d/policy"
  cmp "$d/policy" policy.log
  python check.py
  ;;
 search)
  g++ -std=c++17 -march=native -O3 selector.cpp -o "$d/selector"
  python lower.py "$d/selector" | tee "$d/lower"
  cmp "$d/lower" lower.log
  python suffix.py |tee "$d/suffix"
  cmp "$d/suffix" suffix.log
  g++ -std=c++17 -O3 late/late.cpp -o "$d/late"
  python late/late.py rank36.kmb "$d/late" | tee "$d/late.log"
  cmp "$d/late.log" late/late.log
  python sign/plucker.py rank36.kmb | diff - sign/results.txt
  bash adaptive/run.sh "$PWD/rank36.kmb" | diff - adaptive/result.txt
  ;;
 verify)
  for salt in '' notebook; do
   python verify_submission_invsqrt.py path36.kmb --salt "$salt" --shots-per-x 64 --max-workers "${WORKERS:-8}" --batch-size 5376 |tee "$d/${salt:-default}.json"
   cmp "$d/${salt:-default}.json" "${salt:-default}64.json"
  done
  ;;
 *) exit 2;;
esac
