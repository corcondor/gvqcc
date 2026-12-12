#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
case "${1:-build}" in
 build)
   python merge.py
   python winner.py
   python identities.py | tee "$tmp/ids"
   cmp identities.log "$tmp/ids"
   sha256sum -c CIRCUITS.sha256
   python summary.py
   ;;
 search)
   cp selector.json "$tmp/original"
   python solve.py
   cmp selector.json "$tmp/original"
   cp plane.in "$tmp/plane"
   python theorem.py | tee "$tmp/proof"
   cmp theorem.log "$tmp/proof"
   cmp plane.in "$tmp/plane"
   g++ -O3 -march=native -std=c++17 plane.cpp -o "$tmp/plane36"
   "$tmp/plane36" < plane.in > "$tmp/scan"
   cmp candidates.log "$tmp/scan"
   python exact.py > "$tmp/exact"
   cmp exact.log "$tmp/exact"
   g++ -O3 -std=c++17 rank.cpp -o "$tmp/polar"
   python low.py "$tmp/polar" > "$tmp/low"
   cmp low.log "$tmp/low"
   tail -2 "$tmp/scan"
   tail -2 "$tmp/exact"
   ;;
 verify)
   for salt in '' notebook; do
     python verify_submission_invsqrt.py rank36.kmb --shots-per-x 64 --batch-size 5376 --max-workers "${WORKERS:-4}" --salt "$salt" | tee "$tmp/${salt:-default}.json"
     cmp "$tmp/${salt:-default}.json" "${salt:-default}64.json"
   done
   ;;
 *) exit 2;;
esac
