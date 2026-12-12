"""Rotate every 44-column block towards a supplied low-normalization reference."""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import orthogonal_procrustes

def align(inp,ref,out):
    z=dict(np.load(inp));baseline=np.load(ref)
    old=np.concatenate([z['W'],z['H2_I'][:,None]],axis=1)
    target=np.concatenate([baseline['W'],baseline['H2_I'][:,None]],axis=1)
    result=np.stack([a@orthogonal_procrustes(a,b)[0] for a,b in zip(old,target)])
    np.testing.assert_allclose(result@result.transpose(0,2,1),old@old.transpose(0,2,1),atol=1e-12,rtol=1e-10)
    np.savez_compressed(out,**dict(z,W=result[:,:-1],H2_I=result[:,-1]))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('reference',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();align(a.source,a.reference,a.out)
