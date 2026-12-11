#!/usr/bin/env bash
# Run from any directory. VERIFIER may point to an already downloaded file.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/..${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
tempdir=$(mktemp -d "${TMPDIR:-/tmp}/verify-narrow-XXXXXXXX")
echo "Outputs in $tempdir"
g++ -O3 -std=c++17 p.cpp -o "$tempdir/fit"
SKIP=5421000 "$tempdir/fit" 30 18 10 38 40 40 2 3 3 3 >"$tempdir/table.json"
cmp coefficients.json "$tempdir/table.json"
python narrow.py 30 18 10 38 40 40 "$tempdir/table.json" "$tempdir/new.kmb" >"$tempdir/build.json"
cmp "$tempdir/build.json" receipts/build.json
echo '3cfc8aa775f7d42501d851d8b02b7da5b41073b05ae793623ece5ec8150707da  invsqrt.kmb' | sha256sum -c -
cmp "$tempdir/new.kmb" invsqrt.kmb
python audit34.py "$tempdir/new.kmb" | tee "$tempdir/audit.json"
cmp "$tempdir/audit.json" receipts/audit.json
python profile_narrow.py | tee "$tempdir/cost.json"
cmp "$tempdir/cost.json" receipts/cost.json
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
  python - "$tempdir/${salt:-default}.json" <<'CHECK'
import json, sys
record = json.load(open(sys.argv[1]))
ref = json.load(open('receipts/one.json'))
ref['verified_shots'] *= 64
assert record == ref, (record,ref)
CHECK
done
