#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
python -B -c "assert __debug__"
mkdir -p win derived
test -d d914 || python -m zipfile -e input/Chemistry_D914_research.zip d914
test -d parent || python -m zipfile -e input/Chemistry_3058_D914_128Q.zip parent
test -d before || python -m zipfile -e d914/Chemistry_3058_128Q.zip before
python -B - <<'PY'
import numpy as np
p=dict(np.load('parent/submission.npz'));x=np.load('phys/c1-x.npy')
p['W']=x[:,:127];h=x.sum(1);h[abs(h)<1e-8]=0;p['H2_I']=h
np.savez_compressed('win/submission.npz',**p)
PY
mkdir -p layerout cand
seq 1 14 |xargs -P4 -n1 python -B flex/make.py >derived/heavy_light.log
seq 1 14 |xargs -P4 -n1 python -B flex/rectcx.py >derived/newlinear.log
cp cand/angle_k_*.kmb win/
python -B bank0/audit.py >derived/structure0.log
python -B d914/base/solver/bank0.py bank0/replay.json derived/intermediate.kmb >derived/intermediate.log
cmp bank0/angle_k_0.kmb derived/intermediate.kmb
python -B d914/base/solver/bank0.py release1/batch151.json derived/raw0.kmb >derived/parallel.log
python -B flex/release.py derived/raw0.kmb win/angle_k_0.kmb
diff -qr win D919
python -B flex/exact128.py win | cmp - results/win_exact.json
python -B d914/solver/paid.py win | cmp - results/win_paid.json
python -B flex/unique0.py release1/batch151.json |cmp - results/unique0.json
python -B bridge/verify.py |cmp - bridge/check.json
for tail in 38 39; do
 python -B trial220/verify.py trial220/tail$tail.json >derived/tail$tail.log
 cmp derived/tail$tail.log trial220/tail$tail.log
done
python -B flex/width0.py | cmp - results/width0.json
python -B bank7/verify.py |cmp - bank7/check.json
cp aft/stats.json derived/expect7.json
python -B aft/obstruction.py >derived/closure7.log
cmp aft/stats.json derived/expect7.json
echo "3057 intermediate PASS"
python -B bridge_next/verify.py | cmp - bridge_next/check.json
python -B bridge_wide/verify.py | cmp - bridge_wide/check.json
python -B release2/audit.py |cmp - release2/structure.log
python -B release2/emit.py release2/batch85.json derived/bank0_220.kmb >derived/details_220.log
mkdir -p best
cp win/* best/
python -B flex/release.py derived/bank0_220.kmb best/angle_k_0.kmb
diff -qr best accepted128
python -B flex/exact128.py best |cmp - results/best_exact.json
python -B d914/solver/paid.py best |cmp - results/best_paid.json
python -B flex/unique0.py release2/batch85.json |cmp - results/best_unique.json
python -B release2/extended.py release2/batch85.json |cmp - results/best_transfer.json
python -B release2/actual.py
echo "3056 PASS, regenerated 16 files, all histories and both orientations of the Bank 0 difference"

if [[ -n "${OFFICIAL:-}" ]];then
 python -B "$OFFICIAL" best --shots-per-address 64 >derived/default_best.json
 python -B "$OFFICIAL" best --shots-per-address 64 --salt notebook-verification >derived/notebook_best.json
 python -B - <<'PY'
import json
for s in ('default','notebook'):
 t=json.load(open('derived/'+s+'_best.json'));u=json.load(open('results/best_'+s+'.json'))
 assert t['status']=='PASS' and t['submission_sha256']==u['submission_sha256'] and t['verified_shots']==78016 and abs(t['score']-u['score'])<.01
 print(s,t['score'],u['score'])
PY
fi
