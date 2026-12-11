"""Evaluate all projected triple survivors for specified ways of selecting 9 cores.
The other columns can all mix freely. One witness per core, and a sum.
"""
from screen import read
from regroup import build
import numpy as np, scipy.linalg as la, json, collections,itertools
from pathlib import Path
P,T,A,h=read("base.npz");R,H,V,E0=build(P,T)
report=json.load(open('chemistry/certificate.json'))
triples=[x[0] for x in report['survivors_3plus'] if len(x[0])==3]
Q,L=la.qr(A,mode='economic')
U=la.solve_triangular(L,np.eye(len(L))).T[:,76:]
U/=la.norm(U,axis=0); beta=Q.T@h;a=U.T@beta
F=H@V; d=2*np.sum(F**2,axis=0)-np.sum(V*F,axis=0)**2
W=np.load('base.npz')['W']
def feature(g):
 Z=la.qr(V[:,g],mode='economic')[0]
 Y=Z.T@H
 B=la.qr(R[:,g],mode='economic')[0]
 Y-=Y@B@B.T
 # N=sym(ZY).  Evaluate the Frobenius inner products as small matrices.
 return Z,Y,la.norm(Y)**2
def gram(x,y):
 Z,Y,_=x;z,w,_=y
 return 0.5*(np.sum((Z.T@z)*(Y@w.T))+np.sum((Y@z)*(w@Z).T))
def family(weights):
 order=np.argsort(-weights.reshape(9,-1),axis=1,kind='stable')+127*np.arange(9)[:,None]
 def assign(t):return tuple(tuple(g[~np.isin(g,t)][:95]) for g in order)
 combos=collections.Counter(assign(t) for t in triples)
 allkeys=list(dict.fromkeys(g for gs in combos for g in gs))
 ids={g:i for i,g in enumerate(allkeys)}
 print('ncombinations, ncores',len(combos),len(allkeys),flush=True)
 features=[feature(list(g)) for g in allkeys]
 K=np.empty((len(allkeys),len(allkeys)))
 for i,x in enumerate(features):
  for j in range(i+1):K[i,j]=K[j,i]=gram(x,features[j])
 def bound(gs):
  ind=[ids[g] for g in gs]
  a=np.array([features[j][2] for j in ind]);b=K[np.ix_(ind,ind)]
  return float(1000*np.sqrt(E0**2+a@np.linalg.solve(b,a)))
 vals={gs:bound(gs) for gs in combos}
 worst=min(vals,key=vals.get)
 # Check the weakest case explicitly with an independent dense witness.
 ind=[ids[g] for g in worst];aa=np.array([features[j][2] for j in ind])
 c=np.linalg.solve(K[np.ix_(ind,ind)],aa)
 B=sum(k*(features[j][0]@features[j][1]) for k,j in zip(c,ind))
 B=(B+B.T)/2;B/=la.norm(B)
 dense=1000*np.hypot(E0,np.sum(B*H))
 assert abs(dense-vals[worst])<1e-6
 tail=np.setdiff1d(np.arange(len(H)),np.ravel(worst))
 tol=max(la.norm(R[:,g].T@B@R[:,g]) for g in [*worst,tail])
 return dict(n_triples=len(triples),unique_partitions=len(combos),n_core_variants=len(allkeys),min_lower_mHa=min(vals.values()),max_lower_mHa=max(vals.values()),dense_min_mHa=dense,weakest_block_residual=tol,tail_count=len(tail),n_over20=sum(combos[z] for z in vals if vals[z]>20),minimum_example=next(t for t in triples if assign(t)==worst))
out={}
for name,p in [('delete_e2',d),('weight_L2',la.norm(W,axis=2).ravel()),('joint',d+a*a),('weight_L1',np.abs(W).sum(axis=2).ravel()),('ordered',-np.arange(len(H)))]:
 z=family(p); print(name,z,flush=True);out[name]=z
 Path('chemistry/core_result.json').write_text(json.dumps(out,indent=1))
