"""Alternate re-fitting on the moment constraint and column rotations, retaining verified inputs."""
from pathlib import Path
from rotate import rotate, charge
from grow import Augment
from joint import solve
from export import write
import numpy as np
import sys, json, zipfile
def bundle(folder,path):
    with zipfile.ZipFile(path,'x') as z:
        for f in sorted(Path(folder).iterdir()):
            z.writestr(zipfile.ZipInfo(f.name,(2026,12,30,0,0,0)),f.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
def main(src,cache,start,out,initial_id=0,rounds=3):
    model = Augment(cache)
    if initial_id==0:
        doc = rotate(np.load(start,allow_pickle=False))
        np.savez('rot1.npz',**doc)
    else:
        doc = dict(np.load(start,allow_pickle=False))
    values=[]
    best=float('inf')
    for j in range(initial_id,rounds):
        tmp=f'rot{2*j+2}.npz'
        solve(model,doc,tmp)
        doc=rotate(np.load(tmp,allow_pickle=False))
        filename=f'rot{2*j+3}.npz'
        np.savez(filename,**doc)
        val=charge(np.concatenate([doc['W'],doc['H2_I'][:,None,:]],axis=1))
        values.append(dict(round=j+1,lambda_change=val-model.base,filename=filename))
        print(values[-1],flush=True)
        if val<best:best=val;winner=filename
    Path('alternation.json').write_text(json.dumps(values,indent=2)+'\n')
    write(src,winner,out)
    bundle(out,'Chemistry_3011_S9R_128Q.zip')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('use Python without -O')
    main(*sys.argv[1:5],initial_id=int(sys.argv[5]) if len(sys.argv)>5 else 0)
