"""Package only the original KMBs and a new set of W and H2_I arrays."""
from pathlib import Path
from hashlib import sha256
import numpy as np
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
import sys

def extract(src, target):
    files=['angle_k_%d.kmb'%k for k in range(15)]+['submission.npz']
    with ZipFile(src) as z:
        assert sorted(z.namelist())==sorted(files)
        target.mkdir()
        for f in files:
            (target/f).write_bytes(z.read(f))
    with np.load(target/files[-1],allow_pickle=False) as d:
        print([(f, d[f].shape) for f in d.files])
        for k in ('W','H2_I'):
            print(k,np.quantile(abs(d[k]),[0,.1,.25,.5,.95,1]))
def package(parent,npz,target):
    old=dict(np.load(parent/'submission.npz',allow_pickle=False))
    delta=dict(np.load(npz,allow_pickle=False))
    for k in old.keys()&delta.keys()-{'W','H2_I'}:assert np.array_equal(old[k],delta[k])
    for k in ['W','H2_I']:
        assert old[k].shape==delta[k].shape and np.isfinite(delta[k]).all()
        old[k]=delta[k]
    target.mkdir()
    np.savez(target/'submission.npz',**old)
    for k in range(15):
        f=f'angle_k_{k}.kmb'
        (target/f).write_bytes((parent/f).read_bytes())
    path=target.with_suffix('.zip')
    with ZipFile(path,'x') as z:
        for p in sorted(target.iterdir()):
            z.writestr(ZipInfo(p.name,(2026,12,30,0,0,0)),p.read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=9)
    print(path.name,sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    {'extract':extract,'package':package}[sys.argv[1]](*map(Path,sys.argv[2:]))
