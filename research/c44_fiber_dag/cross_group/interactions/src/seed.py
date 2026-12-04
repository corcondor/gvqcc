"""Project the incumbent factors to the changed dictionary and preserve offsets."""
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import lstsq
from donor_screen import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
source,target,dest=map(Path,sys.argv[1:4])
a=dict(np.load(source));z=dict(np.load(target));old=a['angle_words'];new=z['angle_words'];W=a['W'].copy()
for group in range(len(W)):
    sl=slice(76+127*group,76+127*(group+1))
    if np.any(old[sl]!=new[sl]):
        A=packed(old[sl],a['tree_edges'])
        B=packed(new[sl],z['tree_edges'])
        W[group]=lstsq(B,A@a['W'][group],lapack_driver='gelsy')[0]
z.update(W=W,H2_I=W.sum(1)+(a['H2_I']-a['W'].sum(1)))
dest.parent.mkdir(parents=True,exist_ok=True)
np.savez_compressed(dest,**z)
