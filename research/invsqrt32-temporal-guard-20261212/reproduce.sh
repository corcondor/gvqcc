#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
tempdir="$(mktemp -d)"
trap 'rm -rf -- "$tempdir"' EXIT
cp *.py *.cpp *.json *.bin *.kmb "$tempdir"
cp -R receipts "$tempdir"
cd "$tempdir"
python recover.py parent.kmb
for kind in temporal unfactored folded; do
    python build.py parent.kmb plan.json "$kind.kmb" "$kind"
done
cmp invsqrt.kmb temporal.kmb
python - <<'PY'
import json,hashlib
from pathlib import Path
for s in ('unfactored','folded'):
    assert hashlib.sha256(Path(s+'.kmb').read_bytes()).hexdigest()==json.load(open('receipts/'+s+'.json'))['circuit_sha256']
PY
python certificate.py parent.kmb > w.json
cmp w.json receipts/certificate.json
python product_space.py parent.kmb
python hmr_flags.py parent.kmb > flags.json
cmp flags.json hmr_flags.json
g++ -std=c++17 -O3 and_check.cpp -o and_check
python and_obstruction.py parent.kmb > a.json
cmp a.json and_result.json
python bridge_audit.py parent.kmb plan.json temporal.kmb b.json > /dev/null
cmp b.json receipts/bridge_audit.json
python bridge_audit.py parent.kmb plan.json folded.kmb f.json > /dev/null
cmp f.json receipts/folded_audit.json
python scan.py parent.kmb invsqrt.kmb plan.json > t.json
cmp t.json receipts/time_scan.json
if [[ "${1-}" == --search ]]; then
    g++ -std=c++17 -O3 -march=native product_space.cpp -o products
    python product_space.py parent.kmb ./products
    cmp new_witness.bin product_witness.bin
    python search.py parent.kmb search.json
    python - <<'PY'
import json
sol=json.load(open('search.json'))
for key,file in [('early','receipts/early_plan.json'),('temporal','plan.json')]:
    q=json.load(open(file))
    assert q['blocks']==sol[key]['blocks'] and q['flips']==sol[key]['flips']
    assert abs(q['margin']-sol[key]['margin'])<1e-6
PY
fi
echo 'Reproduction passed'
