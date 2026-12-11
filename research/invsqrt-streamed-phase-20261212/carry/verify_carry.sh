#!/usr/bin/env bash
# Run from any directory. VERIFIER may point to an already downloaded file.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/..${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
tempdir=$(mktemp -d "${TMPDIR:-/tmp}/verify-carry-XXXXXXXX")
echo "Outputs in $tempdir"
g++ -O3 -std=c++17 carry_fit.cpp -o "$tempdir/fit"
for use4 in 1 0; do
  "$tempdir/fit" 30 18 10 38 40 40 "$use4" > "$tempdir/coeff-$use4.json"
  cmp coefficients.json "$tempdir/coeff-$use4.json"
done
python slim.py 30 18 10 38 40 40 coefficients.json "$tempdir/new.kmb" > "$tempdir/build.json"
echo '40ff8dd7b1d12dd5211896df504679eeebfdd340c52f8f17d49c1da6c7145ba2  invsqrt.kmb' | sha256sum -c -
cmp "$tempdir/new.kmb" invsqrt.kmb
python ../audit.py "$tempdir/new.kmb" | tee "$tempdir/audit.json"
cmp "$tempdir/audit.json" receipts/audit.json
python profile_carry.py | tee "$tempdir/cost.json"
if [[ "${1:-}" == "--check-only" ]]; then exit 0; fi
file="$tempdir/verify_submission_invsqrt.py"
if [[ -n "${VERIFIER:-}" ]]; then
  cp "$VERIFIER" "$file"
else
  curl -fsSL --retry 2 'https://raw.githubusercontent.com/Inzainos/quantum-circuit-compilation/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py' -o "$file"
fi
echo "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a  $file" | sha256sum -c -
for salt in "" notebook; do
  python "$file" "$tempdir/new.kmb" --batch-size 2044 --max-workers "${WORKERS:-4}" --salt "$salt" --shots-per-x 64 | tee "$tempdir/${salt:-default}.json"
done
