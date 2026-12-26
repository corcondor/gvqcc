"""Rebuild the five modified ANGLE banks. Pass an unused directory name."""
import argparse, hashlib, json, os, subprocess, sys, zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
HERE=Path(__file__).resolve().parent
SOLVER=HERE/'solver'
REPORT=HERE/'results'
PR702=HERE.parent/'chemistry-h131-128q-20261224'
ap=argparse.ArgumentParser()
ap.add_argument('output',type=Path)
ap.add_argument('--source',type=Path,default=PR702)
ap.add_argument('--workers',type=int,default=2)
a=ap.parse_args()
if not __debug__:raise RuntimeError('Assertions must be enabled')
dst=a.output.resolve()
dst.mkdir(parents=True,exist_ok=False)
names=[f'angle_k_{i}.kmb' for i in range(15)]+['submission.npz']
with zipfile.ZipFile(a.source/'results/Chemistry_3068p750_128Q_verified.zip') as f:
    for name in names:
        (dst/name).write_bytes(f.read(name))
env=dict(os.environ,ANGLE_PARENT=str(dst),PYTHONPATH=str(SOLVER),OPENBLAS_NUM_THREADS='1')
def run(k):
    cert=a.source/f'solver/certs/angle_k_{k}_replay.json'
    outfile=dst/f'angle_k_{k}.kmb'
    cmd=[SOLVER/'compact_h131.py',str(k)] if k else [SOLVER/'bank0.py']
    subprocess.run([sys.executable,*cmd,cert,outfile],check=True,env=env)
with ThreadPoolExecutor(max_workers=a.workers) as ex:list(ex.map(run,[0,1,5,7,11]))
expected={name:sha for sha,name in (line.split() for line in (REPORT/'circuits.sha256').read_text().splitlines())}
assert sorted(expected)==sorted(names)
for name in names:
    assert hashlib.sha256((dst/name).read_bytes()).hexdigest()==expected[name],name
with zipfile.ZipFile(REPORT/'Chemistry_3068_128Q_verified.zip') as f:
    assert sorted(f.namelist())==sorted(names)
    for name in names:assert f.read(name)==(dst/name).read_bytes(),name
info=json.loads(subprocess.check_output([sys.executable,SOLVER/'exact.py',dst],env=env))
assert info==json.loads((REPORT/'exact.json').read_text())
print('Verified all 16 files and all histories',info['submission_sha256'])
