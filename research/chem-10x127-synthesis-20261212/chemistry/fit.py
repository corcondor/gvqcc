"""A fixed-dictionary PSD fit compares the effects of B and C at the same U.
Block coordinate descent. Positive upper bounds only. No score or one-body claim.
"""
import numpy as np, scipy.linalg as la, json,sys,time
from screen import read
from regroup import build
from pathlib import Path
P,T,A,h=read('base.npz');R,H,V,E0=build(P,T);start=time.time()
W=np.load('base.npz')['W']
orig=np.arange(1143).reshape(9,127)
zold=[R[:,g]@w for g,w in zip(orig,W)]
def projection(M,k):
 v,u=la.eigh((M+M.T)*.5)
 return u[:,-k:]*np.sqrt(np.maximum(v[-k:],0))
def fit(key,groups,k,cycles):
 Gs=[]; Zs=[]
 for i,g in enumerate(groups):
  Q,r=la.qr(R[:,g],mode='economic')
  Gs.append(Q)
  if i<9:
   tmp=Q.T@zold[i]
   Zs.append(projection(tmp@tmp.T,k))
  else: Zs.append(np.zeros((len(g),k)))
 Q=np.hstack(Gs); Z=la.block_diag(*Zs)
 G=Q.T@Q; B=Q.T@H@Q
 cuts=np.cumsum([0]+[len(g) for g in groups])
 slices=[slice(x,y) for x,y in zip(cuts,cuts[1:])]
 def loss():
  X=np.hstack([q@z for q,z in zip(Gs,Zs)])
  return float(1000*np.hypot(E0,la.norm(H-X@X.T)))
 hist={'0':loss()}
 # Use the cross Gram blocks. This avoids repeatedly forming full H residuals.
 for t in range(1,cycles+1):
  for i,r in enumerate(slices):
   M=B[r,r].copy()
   for j,c in enumerate(slices):
    if i==j:continue
    x=G[r,c]@Zs[j]
    M-=x@x.T
   Zs[i]=projection(M,k)
  if t in (1,5,20,50,100,200,400,cycles):
   hist[str(t)]=loss()
   print(key,t,hist[str(t)],'elapsed',round(time.time()-start,2),flush=True)
 assert np.all(np.diff(list(hist.values()))<1e-6)
 return hist
g0=json.load(open('chemistry/regroup.json'))
p=np.abs(W).sum(axis=2)
t=[387,469,484]
cores=[];spare=[]
for i,g in enumerate(orig):
 order=g[np.argsort(-p[i])]
 kept=order[~np.isin(order,t)]
 cores.append(kept[:95]);spare.extend(kept[95:])
c12=cores+list(np.reshape(spare,(3,95)))
# Add dictionary vectors with maximal overlap with the dropped eigendirections.
def augment(k):
 gains=[]
 for g,old in zip(orig,zold):
  U,s,Z=la.svd(old,full_matrices=False)
  gains.extend(np.sum(((R[:,g].T@U[:,k:])*(s[k:]**2))**2,axis=1))
 return list(orig)+[np.argsort(gains)[-127:]]
cases=[('control_C45',orig,45),('control_PSD',orig,127),('12x95_PSD',c12,95),('12x95_C34',c12,34),('12x95_C32',c12,32),('10x127_C38',augment(38),38),('9x127_C44',orig,44),('9x127_C43',orig,43)]
if __name__=="__main__":
 out={}
 for key,g,k in cases:
  hist=fit(key,g,k,int(sys.argv[1]));out[key]=hist
  Path('chemistry/fit_result.json').write_text(json.dumps(out,indent=1))
