from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
from multigroup import Groups
from scipy import linalg as la

def fit(path,reference,out,sweeps):
    z=dict(np.load(path));ref=np.load(reference);M=Groups(z,ref,z['angle_words']);out.mkdir(exist_ok=True,parents=True)
    rec=[]
    for n in sweeps:
        M.sweep(n);e2=M.dense();rec.append(dict(additional_sweeps=n,error2_mha=e2));print(rec[-1],flush=True)
        M.save(out/'submission.npz')
        (out/'fit.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':
    p=ArgumentParser();p.add_argument('source',type=Path);p.add_argument('ref',type=Path);p.add_argument('out',type=Path);p.add_argument('sweeps',nargs='+',type=int)
    a=p.parse_args();fit(a.source,a.ref,a.out,a.sweeps)
