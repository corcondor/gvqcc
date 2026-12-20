import json,sys,hashlib
from pathlib import Path
import scipy.sparse as sp
import numpy as np
def check(p):
 d=json.loads((p/'adjacency.json').read_text())
 n,m,t,z=d['parts'];a=n+m;b=a+t
 A=sp.load_npz(p/'adjacency.npz').astype(np.int64)
 assert A.shape==(b+1,b+1) and (A!=A.T).nnz==0 and A.nnz==2*d['edges']
 for i,j in [(0,n),(n,a),(a,b),(b,b+1)]:
  assert not A[i:j,i:j].nnz
 L=A[:n,n:a];Z=A[:n,a:b];M=A[n:a,a:b];f=A[a:b,b].toarray().reshape(-1)
 assert int(np.sum(f*(1<<np.arange(0,len(f),dtype=object))))==int(d['goal'],16)
 tri=(L@M).multiply(Z).sum()
 assert tri==d['triangles'] and tri>0
 assert np.array_equal(np.asarray(M[d['ids']].sum(axis=0)).reshape(-1)%2,f)
 # Recover the same binary products by arithmetic differentiation at three primes.
 U=Z.toarray()
 for h in (2,3,5):
  x,y=np.triu_indices(n,1)
  delta=lambda a:(a-a**h)//h
  C=delta(U[x])+delta(U[y])-delta(U[x]+U[y])
  assert np.array_equal(C,((2**h-2)//h)*M[n:].toarray())
 # Trace the actual local equation, including output multiplicities.
 audit=json.loads((p/'graph.json').read_text())
 print(p.name,*d['parts'],d['edges'],tri,len(d['ids']),audit['pc_idx_block_terms_linear_wires'][0],audit['ops'])
for name in sys.argv[1:]:check(Path(name))
