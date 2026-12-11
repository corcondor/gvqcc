"""Optimize the relaxed one-body lower bound over all sets of six deleted rows."""
import numpy as np, scipy.linalg as la,json
from pathlib import Path
from screen import read
P,T,A,h=read('base.npz')
Q,R=la.qr(A,mode='economic')
U=la.solve_triangular(R,np.eye(len(R))).T[:,76:]
U/=la.norm(U,axis=0); beta=Q.T@h; a=U.T@beta; G=U.T@U
e0=la.norm(h-Q@beta)
out={}
for cut in [.020,.02101]:
 eligible=list(map(int,np.flatnonzero(np.hypot(e0,a)<=cut)))
 opts=[()]; n=[];best=None
 for k in range(1,7):
  new=[];best=(np.inf,None)
  for t in opts:
   for j in eligible:
    if t and j<=t[-1]:continue
    s=t+(j,);v=a[list(s)]
    b=la.norm(la.solve_triangular(la.cholesky(G[np.ix_(s,s)],lower=True),v,lower=True))
    y=np.hypot(e0,b)
    if y<=cut:
     new.append(s)
     if y<best[0]:best=(y,s)
  opts=new;n.append(len(new))
 out[cut]={'counts':n}
 if opts:
  B=np.delete(A,np.array(best[1])+76,axis=1)
  Y=la.qr(B,mode='economic')[0]
  e1=la.norm(h-Y@(Y.T@h))
  Y=la.qr(B[:,76:],mode='economic')[0]
  e2=la.norm(T-Y@(Y.T@T@Y)@Y.T)
  assert abs(e1-best[0])<1.e-10 and e2<e1
  out[cut].update(min_e1_mHa=best[0]*1000,removed=best[1],qr_e1_mHa=e1*1000,qr_e2_mHa=e2*1000)
print(out)
Path('chemistry/six.json').write_text(json.dumps(out,indent=2))
