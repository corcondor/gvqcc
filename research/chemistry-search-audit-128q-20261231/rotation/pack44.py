"""Pack the FeMoCo two-body target in the symmetric basis."""
from dfthcsos.scoreinfra import dfthc_math as dm,reference as ref
import hashlib
import numpy as np, sys
from pathlib import Path
def inputs(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=="0f637eba654a5ccf98750bbcce6e7b1badecbb68d08786a60946d668f4bab0aa"
    d=np.load(path)
    f=ref.load_fixed_shifts()
    S=dm.symmetric_from_lower(f['Hsym_lower'],76).astype(float)
    U=dm.reconstruct_u_vectors(d['angle_words']/64.,d['tree_edges'])[76:]
    U=U/np.linalg.norm(U,axis=1)[:,None]
    i,j=np.tril_indices(76)
    s=np.where(i==j,1.,np.sqrt(2.))
    D=(U[:,i]*U[:,j]*s).T
    F0=ref.load_reference(ref.check_fcidump())['tei']
    F=(F0[i[:,None],j[:,None],i,j]+.5*((i==j)[:,None]*S[i,j]+(i==j)*S[i,j][:,None]))*s[:,None]*s
    return D,F,d['W']
