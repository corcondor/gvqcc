"""Rebuild the complete sparse four-part matrix from the stored exact binary factors."""
import scipy.sparse as sp
import numpy as np,json
from pathlib import Path
p=Path(__file__).resolve().parent/'p11'
d=json.loads((p/'adjacency.json').read_text())
n,m,t,_=d['parts']
Z=np.unpackbits(np.frombuffer((p/'wires.bin').read_bytes(),dtype=np.uint8),bitorder='little').reshape(n,t)
u,v=np.triu_indices(n,1)
M=np.concatenate([Z,Z[u]*Z[v]])
a=np.r_[np.arange(n),u]
L=sp.csr_matrix((np.ones(m+len(u)),(np.r_[a,v],np.r_[np.arange(m),np.arange(n,m)])),shape=(n,m))
Y=sp.csr_matrix(Z);B=sp.csr_matrix(M)
f=sp.csr_matrix(np.array([int(d['goal'],16)>>i&1 for i in range(t)])[:,None])
A=sp.bmat([[None,L,Y,None],[L.T,None,B,None],[Y.T,B.T,None,f],[None,None,f.T,None]],format='csr',dtype=np.int8)
assert A.nnz==d['edges']*2
sp.save_npz(p/'adjacency.npz',A)
