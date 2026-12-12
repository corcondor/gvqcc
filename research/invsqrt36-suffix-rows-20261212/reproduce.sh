#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export LOW_NPZ="$d/low.npz" CUTS_JSON="$d/cuts.json"
sha256sum -c CIRCUITS.sha256
case "${1:-build}" in
build)
 python extract.py
 bash pair/reproduce.sh "$PWD/path36.kmb"
 python builder.py "$d/bridge.kmb" "$d/joined.kmb" |tee "$d/log"
 cmp builder.log "$d/log"
 for k in bridge joined; do cmp "$d/$k.kmb" "$k.kmb"; done
 python certify.py |tee "$d/cert"
 cmp certify.log "$d/cert"
 python check.py |diff - cost.json
 ;;
search)
 python extract.py
 g++ -std=c++17 -O3 -march=native speed.cpp -o "$d/ccz"
 python schedule.py "$d/ccz" |diff - schedule.log
 python signs.py "$d/ccz" |diff - signs.log
 python prefix.py |diff - prefix.log
 python actual.py |diff - actual.log
 python extra.py |diff - extra.log
 python screen.py |diff - cuts.log
 cmp "$CUTS_JSON" cuts.json
 (cd pair; python triple.py ../path36.kmb |diff - triple.log)
 bash earlier/run.sh "$PWD/path36.kmb"
 (cd earlier; g++ -std=c++17 -O3 rank.cpp -o "$d/rank"; python first_bound.py ../path36.kmb "$d/rank" |diff - first_bound.txt)
 ;;
verify)
 for salt in '' notebook; do
  f="${salt:-default}64.json"
  python verify_submission_invsqrt.py joined.kmb --salt "$salt" --batch-size 5376 --max-workers 8 --shots-per-x 64 |tee "$d/$f"
  cmp "$f" "$d/$f"
 done
 ;;
*) echo "usage: bash reproduce.sh [build|search|verify]"; exit 1;;
esac
echo PASS
