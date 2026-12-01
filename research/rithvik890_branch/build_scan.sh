#!/bin/bash
# Rebuild from the public Apache-2.0 source and exact bundled verifier, no account credentials.
set -euo pipefail
ROOT=$(pwd)
mkdir -p work
curl --fail --location --retry 1 --max-time 300 'https://www.kaggle.com/api/v1/datasets/download/rithvikredrouthu/qcc-milestone-generators' -o work/source.zip
python - <<'PY'
from pathlib import Path,PurePosixPath
import zipfile,hashlib,shutil
w=Path('work')
with zipfile.ZipFile(w/'source.zip') as z:
 for n in z.namelist():
  p=PurePosixPath(n)
  assert not p.is_absolute() and '..' not in p.parts
  if p.parts[0]=='dqi':z.extract(n,w)
d=w/'dqi'
v=d/'src/gen/syed/pro1_controller_bundle/1_task/verifiers'
k=d/'src/gen/syed/pro1_controller_bundle/1_task/official/kickmix.so'
h=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
print('public source ZIP SHA256',h(w/'source.zip'))
print('bundled verifier SHA256',h(v/'dqi/verify_submission_dqi.py'))
print('bundled native SHA256',h(k))
assert h(v/'dqi/verify_submission_dqi.py')=='f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'
assert h(k)=='c66b3216c4029e0cdfd09054306aa0feadf53ab2f50c1164e37f752874e5005e'
shutil.copytree(v,w/'verifiers')
shutil.copyfile(k,w/'verifiers/dqi/kickmix.so')
s=d/'src/gen/snap/gapb-simple-middle/syed_complete'
if not s.exists():shutil.copytree(d/'src/gen/syed',s)
kit=d/'src/kit'
with zipfile.ZipFile(d/'src/kit.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in sorted(kit.rglob('*')):
  if p.is_file():z.write(p,p.relative_to(kit).as_posix())
for n in ['src/s06/pp4cache.py','src/s08/pp4cache.py','src/s06/nativecells.py']:
 p=d/n
 print('SOURCE',n,h(p))
 print(p.read_text()[:12000])
PY
free -h; df -h .
python -m venv work/.venv
source work/.venv/bin/activate
python -m pip install -r work/dqi/requirements.txt
export PYTHONPATH="$ROOT/work/verifiers/dqi:$ROOT/work/verifiers"
python - <<'PY'
import hashlib, kickmix
print('loaded runtime',kickmix.__file__)
assert hashlib.file_digest(open(kickmix.__file__,'rb'),'sha256').hexdigest()=='c66b3216c4029e0cdfd09054306aa0feadf53ab2f50c1164e37f752874e5005e'
PY
# Documented upstream build is memory-intensive; KEEP=0 avoids retaining redundant stages.
export PY="$ROOT/work/.venv/bin/python3.13" VERIFIERS="$ROOT/work/verifiers" KEEP=0
mkdir -p work/build
set +e
/usr/bin/time -v timeout 1800 bash work/dqi/build.sh "$ROOT/work/build" 2>&1 | tee work/build.log
result=${PIPESTATUS[0]}
set -e
# Target is independently hash-pinned; stage15 alternate is not the selected target.
donor=work/build/dqi_175a61e31f5a.kmb
if [ ! -f "$donor" ]; then echo "No exact full target recovered; build exit=$result"; exit 1; fi
echo "175a61e31f5ac33e2869c2d945caf194c12e1011a50588855e71546b16042099  $donor" | sha256sum -c -
g++ -O3 -std=c++17 research/rithvik890_branch/branch_product.cpp -o work/branch_product
work/branch_product "$donor" - 16384 16 | tee work/branch16.json
work/branch_product "$donor" - 65536 32 | tee work/branch64.json
python - <<'PY'
import json
from pathlib import Path
rows=[(json.loads(Path(f'work/branch{n}.json').read_text()),n) for n in (16,64)]
r,n=max(rows,key=lambda x:x[0]['saved_static_paid'])
print('best scan',r)
Path('work/best_scan.json').write_text(json.dumps(r))
Path('work/epoch.txt').write_text(str(16384 if n==16 else 65536)+' '+str(16 if n==16 else 32))
PY
if python -c 'import json;raise SystemExit(not json.load(open("work/best_scan.json"))["saved_static_paid"])'; then
 read -r epoch look < <(cat work/epoch.txt; echo)
 work/branch_product "$donor" work/candidate.kmb "$epoch" "$look" | tee work/physical.json
 sha256sum "$donor" work/candidate.kmb | tee work/tape_hashes.txt
 # Matched native diagnostic; do not call it an official fresh-hash score.
 for seed in 202612028911 202612028912; do
  for kind in donor candidate; do
   file="$donor"; if [ "$kind" = candidate ];then file=work/candidate.kmb;fi
   python -B work/verifiers/dqi/verify_submission_dqi.py "$file" --seed "$seed" --num-shots 4096 --batch-size 256 --max-workers 1 > "work/${kind}_${seed}.json"
  done
 done
fi
