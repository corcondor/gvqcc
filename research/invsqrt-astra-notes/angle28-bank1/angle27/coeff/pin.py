"""Pin a private copy of the exact symbolic audit to the validated update.
Original files, including the official verifier and parameters, stay untouched.
"""
from pathlib import Path
from shutil import copy2
import json, hashlib, numpy as np,sys
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
before,after,old,output=map(Path,sys.argv[1:5])
report=json.loads((Path(__file__).parent/'coefficient.json').read_text())
assert sha(before)==report['parent_npz_sha256']=='b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0'
assert sha(after)==report['npz_sha256']
a,b=map(lambda p:dict(np.load(p,allow_pickle=False)),(before,after))
assert sorted(a)==sorted(b)
for k in a:
 assert a[k].shape==b[k].shape and a[k].dtype==b[k].dtype and np.isfinite(b[k]).all()
 if k not in ('W','H2_I'):assert a[k].tobytes()==b[k].tobytes()
assert b['angle_words'].astype(np.uint8).tobytes()==(old/'reference.u8').read_bytes()
assert output.resolve()!=old.resolve()
output.mkdir()
for name in ['reference.u8','validate.sh','compare.py']:copy2(old/name,output/name)
src=(old/'exact.py').read_text()
assert src.count(sha(before))==1
(output/'exact.py').write_text(src.replace(sha(before),sha(after)))
print('Pinned',sha(after))
