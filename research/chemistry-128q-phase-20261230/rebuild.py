"""Rebuild and check an ANGLE variant in a fresh directory. Requires KickMix 1.0.0.
The input table (1,219 x 75 seven-bit angles) defines the two directions.
A donor may supply cheaper banks, never its numerical coefficients.
"""
import argparse
from contextlib import ExitStack, contextmanager
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile
import kickmix as km
import numpy as np
from guards import optimize as share
from affine import squeeze
import exact
from check import check

FILES=[f'angle_k_{i}.kmb' for i in range(15)]+['submission.npz']

@contextmanager
def family(path):
    if path.is_dir():
        if not all((path/name).is_file() for name in FILES):
            raise ValueError(f'incomplete ANGLE directory {path}')
        yield path
        return
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(path) as z:
        if sorted(z.namelist())!=sorted(FILES):
            raise ValueError('need one flat ZIP with exactly 15 KMBs and submission.npz')
        for name in FILES:
            if z.getinfo(name).file_size>64000000:raise ValueError('unexpected size')
            (Path(tmp)/name).write_bytes(z.read(name))
        yield Path(tmp)

def table(npz):
    with np.load(npz,allow_pickle=False) as z:
        w=z['angle_words']
        if (w.shape!=(1219,75) or w.dtype.kind not in 'iu' or
            w.min()<0 or w.max()>127):
            raise ValueError('invalid angle table')
        return w.astype('uint8').tobytes()

def run(parent,donors,work,refit,official):
    words=table(parent/'submission.npz')
    for p in donors:
        if table(p/'submission.npz')!=words:raise ValueError('incompatible donor table')
    work.mkdir(parents=True,exist_ok=False)
    dst=work/'candidate'
    dst.mkdir()
    src=parent/'submission.npz'
    if refit:
        with np.load(src,allow_pickle=False) as z,np.load(refit,allow_pickle=False) as y:
            if set(z.files)!=set(y.files):raise ValueError('different archive keys')
            for name in z.files:
                if z[name].shape!=y[name].shape:raise ValueError('different shapes')
                if name not in ('W','H2_I') and not np.array_equal(z[name],y[name]):
                    raise ValueError(f'incompatible {name}')
    shutil.copyfile(refit or src,dst/'submission.npz')
    log=[]
    for k,name in enumerate(FILES[:-1]):
        options=[]
        seen=set()
        def score(path,origin):
            sha=exact.sha(path)
            if sha in seen:return
            seen.add(sha)
            row=exact.verify_bank(path,words,k)
            key=(Fraction(row['paid']),row['depth'],row['ops'])
            options.append((key,origin,path,row))
        for i,dirpath in enumerate([parent]+donors):
            score(dirpath/name,'input'+str(i))
        _,origin,best,row=min(options)
        transformed=squeeze(share(km.Circuit.from_file(str(best))))
        tmp=work/'trial.kmb'
        transformed.to_file(str(tmp),format='kmb')
        score(tmp,origin+'+phase')
        key,source,p,row=min(options)
        shutil.copyfile(p,dst/name)
        tmp.unlink()
        log.append(dict(bank=k,choice=source,alternatives={i:d for _,i,_,d in options}))
        print(k,source,row['paid'],row['depth'],row['ops'],flush=True)
    (work/'selection.json').write_text(json.dumps(log,indent=2)+'\n')
    py=[sys.executable]
    def record(label,cmd):
        with (work/f'new_{label}.json').open('w') as f:subprocess.run(cmd,stdout=f,check=True)
    record('exact',py+[str(Path(__file__).with_name('exact.py')),str(dst),'--reference',str(parent)])
    if official:
        cmd=py+['-m','dfthcsos.verify',str(dst),'--shots-per-address','64']
        record('default',cmd)
        record('notebook',cmd+['--salt','notebook-verification'])
        check(dst,work/'new')

if __name__=='__main__':
    if not __debug__:raise SystemExit('run with assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('work',type=Path)
    p.add_argument('--donor',type=Path,action='append',default=[])
    p.add_argument('--refit',type=Path,help='optional replacement NPZ with only W and H2_I changed')
    p.add_argument('--exact-only',action='store_true',help='skip official runs, for development')
    args=p.parse_args()
    with ExitStack() as stack:
        run(stack.enter_context(family(args.parent)),
            [stack.enter_context(family(x)) for x in args.donor],
            args.work,args.refit,not args.exact_only)
