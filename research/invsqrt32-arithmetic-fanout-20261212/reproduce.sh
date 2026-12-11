#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d="$(mktemp -d)"
trap 'rm -rf -- "$d"' EXIT
cp -R . "$d/run"
cd "$d/run"
python recover.py parent.kmb
for mode in shared folded separate; do
  python synthesize.py parent.kmb plan.json "$mode.kmb" "$mode"
done
cmp shared.kmb invsqrt.kmb
python - <<'PY'
import hashlib,json
from pathlib import Path
for mode in ('separate','folded'):
    assert hashlib.sha256(Path(mode+'.kmb').read_bytes()).hexdigest()==json.load(open('receipts/'+mode+'.json'))['circuit_sha256']
plan=json.load(open('plan.json'))
plan.pop('sharing')
Path('base.json').write_text(json.dumps(plan,indent=2)+'\n')
PY
python audit.py parent.kmb plan.json shared.kmb shared_check.json >/dev/null
cmp shared_check.json audit.json
python audit.py parent.kmb plan.json separate.kmb separate_check.json >/dev/null
cmp separate_check.json receipts/separate_audit.json
python audit.py parent.kmb base.json folded.kmb folded_check.json >/dev/null
cmp folded_check.json receipts/folded_audit.json
python scan.py parent.kmb invsqrt.kmb plan.json > scan_check.json
python - <<'PY'
import json
def stable(z):
    if isinstance(z,dict):return {k:stable(v) for k,v in z.items() if k!='mean_squared_ratio'}
    if isinstance(z,list):return [stable(v) for v in z]
    return z
assert stable(json.load(open('scan_check.json')))==stable(json.load(open('receipts/scan.json')))
PY
python angle_bound.py parent.kmb
python adaptive_rank.py parent.kmb >rank_check.json
cmp rank_check.json adaptive_rank.json
python dual_b474.py integrated/reference33.kmb > dual_check.txt
cmp dual_check.txt receipts/dual.txt
python extra.py integrated/reference33.kmb extra.kmb
python - <<'PY2'
import hashlib,json
assert hashlib.sha256(open('extra.kmb','rb').read()).hexdigest()==json.load(open('receipts/extra.json'))['circuit_sha256']
PY2
python cert.py integrated/reference33.kmb >sign_check.json
cmp sign_check.json cert.json
python tap_bound.py integrated/reference33.kmb >taps_check.json
cmp taps_check.json receipts/taps.json
(
  cd integrated
  python combine.py ../parent.kmb mid33.kmb new33.kmb
  cmp new33.kmb reference33.kmb
  python combine.py ../invsqrt.kmb mid32.kmb new32.kmb
  cmp new32.kmb invsqrt.kmb
  python audit_selector.py ../invsqrt.kmb mid32.kmb > s.json
  cmp s.json selector.json
  python audit_rare4.py mid32.kmb new32.kmb > p.json
  cmp p.json phases.json
)
if [[ "${1-}" == --search ]]; then
  g++ -std=c++17 -O3 ranked.cpp -o ranked
  python ranked.py parent.kmb . ./ranked seed.json rerun.json 112
  python - <<'PY'
import json
ref=json.load(open('plan.json'))
trial=json.load(open('rerun.json'))
for k in ('blocks','groups','flips','forced','banned'):
    assert ref[k]==trial[k],k
assert abs(trial['margin']-ref['margin'])<1e-6
PY
  python angle_bound.py parent.kmb --lp
fi
echo 'Reproduction passed'
