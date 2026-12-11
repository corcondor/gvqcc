"""Bound all deletion sets, and build a dual certificate for a specified grouping."""
from screen import read
from regroup import build
import numpy as np, scipy.linalg as la, json, itertools, math
from pathlib import Path
P,T,A,h=read("base.npz");R,H,V,E0=build(P,T)
Q,L=la.qr(A,mode='economic')
U=la.solve_triangular(L,np.eye(len(L))).T[:,76:]
U/=la.norm(U,axis=0); beta=Q.T@h; f=la.norm(h-Q@beta)
a=U.T@beta;G=U.T@U
F=H@V;D=V.T@F;G2=V.T@V;K=F.T@F
err1=np.hypot(f,a)
err2=np.sqrt(E0**2+2*np.diag(K)-np.diag(D)**2)
ok=np.flatnonzero((err1<=.020)&(err2<=.020))
print('one',np.sum(err1<=.020),len(ok))
def floors(g):
 s=np.ix_(g,g);t=a[g]
 y=G[s]; X=np.linalg.inv(G2[s]); M=X@D[s]
 return np.sqrt(f*f+t@np.linalg.solve(y,t)),np.sqrt(E0**2+2*np.einsum('ij,ji',X,K[s])-np.einsum('ij,ji',M,M))
def enumerate_sets():
 # Every feasible set must have feasible subsets. Only extend feasible parents.
 q=[()];results={};save=[]
 for k in range(1,len(ok)+1):
  candidates=[];best=(float('inf'),None)
  for z in q:
   for j in ok:
    if z and j<=z[-1]:continue
    g=z+(int(j),)
    x,y=floors(list(g))
    if max(x,y)<best[0]:best=(max(x,y),dict(g=g,e1=x*1000,e2=y*1000))
    if max(x,y)<=.020:
     candidates.append(g)
     if k>=3:save.append([list(g),1000*x,1000*y])
  print('k',k,len(candidates),best)
  results[k]=dict(feasible=len(candidates),best_among_extensions=best[1])
  if not candidates:break
  q=candidates
 return {'eligible':ok.tolist(),'num_one_body':int(np.sum(err1<=.020)),'by_size':results,'survivors_3plus':save}
def separation(groups):
 # Any block product annihilates this witness in the Frobenius inner product.
 B=np.zeros_like(H)
 for g in groups:
  Z=la.qr(V[:,g],mode='economic')[0]
  Y=Z.T@H
  W=la.qr(R[:,g],mode='economic')[0]
  B+=Z@(Y-Y@W@W.T)
 B=(B+B.T)/2;B/=la.norm(B)
 # Remove any residual in diagonal blocks via the full, unnormalised dual.
 L=R.T@B@R; blocks=np.zeros_like(L)
 for g in groups:
  s=np.ix_(g,g); blocks[s]=L[s]
 U=la.solve_triangular(R,np.eye(len(R))).T
 B-=U@blocks@U.T; B/=la.norm(B)
 x=np.sum(B*H)
 residual=max(la.norm(R[:,g].T@B@R[:,g]) for g in groups)
 return dict(lower_mHa=1000*np.hypot(E0,x),block_residual=residual)
report=enumerate_sets()
groups=json.load(open("chemistry/regroup.json"))
report['dual']={}
for name in ('base','weight_12x95','delete_e2_12x95','joint_12x95','ordered_12x95'):
 z=separation(groups[name]['groups']);print(name,z)
 report['dual'][name]=z
Path('chemistry/certificate.json').write_text(json.dumps(report,indent=1))
