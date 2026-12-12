"""Build the contracted reference matrices from the verifier's pinned FeMoCo data."""
import argparse
from pathlib import Path
import numpy as np
from dfthcsos.verify import load_inputs
from dfthcsos.scoreinfra.reference import UPPER_ENERGY
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('seed',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    x=load_inputs(a.seed);i,j=np.tril_indices(76);scale=np.where(i==j,1.,np.sqrt(2.))
    tei=x.ref['tei']
    F=tei[i[:,None],j[:,None],i[None,:],j[None,:]].astype(float)*scale[:,None]*scale[None,:]
    shift=x.S[i,j]*scale;identity=(i==j).astype(float)
    F+=.5*(np.outer(shift,identity)+np.outer(identity,shift))
    M=x.ref['oei']-.5*np.einsum('prrq->pq',tei)-.5*x.ref['electrons']*x.S+x.beta_1*np.eye(76)
    base=UPPER_ENERGY-x.ref['ecore']+x.ref['electrons']*x.beta_1
    np.savez(a.output,F=F,h0=M[i,j]*scale,const=base)
