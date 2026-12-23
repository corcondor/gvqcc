"""Replay the binary64 delta in the parent submission or reverse it."""
import sys,json
from pathlib import Path
from hashlib import sha256
import numpy as np
keys=('W','H2_I')
def digest(p):return sha256(Path(p).read_bytes()).hexdigest()
def record(src='candidate.npz',dst='best.npz'):
    a,b=map(np.load,(src,dst))
    assert a.files==b.files and all(np.array_equal(a[k],b[k]) for k in a if k not in keys)
    assert all(a[k].dtype==b[k].dtype==np.float64 and a[k].shape==b[k].shape for k in keys)
    y={k:np.bitwise_xor(a[k].view(np.uint64),b[k].view(np.uint64))for k in keys}
    np.savez_compressed('delta.npz',**y)
    t=dict(changed_values={k:int(np.sum(a[k]!=b[k]))for k in keys},parent_sha256=digest(src),child_sha256=digest(dst),delta_sha256=digest('delta.npz'))
    Path('coefficients.json').write_text(json.dumps(t,indent=2)+'\n')
def replay(src,dst):
    t=json.loads(Path('coefficients.json').read_text())
    x,y=t['parent_sha256'],t['child_sha256']
    assert digest('delta.npz')==t['delta_sha256']
    a=digest(src)
    assert a in (x,y)
    ar=dict(np.load(src));patch=np.load('delta.npz')
    for k in keys:ar[k]=np.bitwise_xor(ar[k].view(np.uint64),patch[k]).view(np.float64)
    np.savez_compressed(dst,**ar)
    assert digest(dst)==(x if a==y else y)
if __name__=='__main__':
    if sys.argv[1:] == ['record']:record()
    else:replay(*sys.argv[1:])
