"""Pack the FeMoCo two-body target in the symmetric basis."""
from dfthcsos.scoreinfra import dfthc_math as dm,reference as ref
import hashlib
import numpy as np, sys
from pathlib import Path
def inputs(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='2c2875a85a34faa86163d8ae5ecb4a6ead6704f7e3f9412c416cc71f1e58194b'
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
if __name__=='__main__':
    D,F,w=inputs(sys.argv[1])
    print('shape',D.shape,F.shape,flush=True)
    assert D.shape==(2926,1143) and np.max(abs(F-F.T))<1e-12
    Z=np.column_stack([d@v for d,v in zip(np.split(D,9,axis=1),w)])
    err=np.linalg.norm(F-Z@Z.T)
    assert abs(err-.019999999998500207)<1e-11
    np.savez(sys.argv[2],D=D,F=F,w=w)
