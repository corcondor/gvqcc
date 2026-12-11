"""Fixed-dictionary screens, including lower bounds for every unconstrained block refit."""
from screen import read
import numpy as np, scipy.linalg as la, json
from pathlib import Path
def build(P,T):
 Q,R=la.qr(P,mode='economic')
 H=Q.T@T@Q; H=(H+H.T)/2
 E0=la.norm(T-Q@H@Q.T)
 U=la.solve_triangular(R,np.eye(len(R))).T
 U/=la.norm(U,axis=0)
 return R,H,U,E0
def cert(R,H,V,E0,groups,leave=()):
 def orth(a):return la.qr(a,mode='economic')[0]
 # Each column in Z is orthogonal to the load vectors of every other group.
 # For any block-independent coefficient matrices, Z.T @ X @ (I-BB.T) is zero.
 def test(g):
  Z=orth(V[:,g])
  Y=Z.T@H
  B=orth(R[:,g])
  return la.norm(Y-(Y@B)@B.T)
 e=[float(1000*np.hypot(E0,test(g))) for g in groups]
 # Dropped columns: orthogonal projection onto the complement of their dual span.
 if len(leave):
  Z=orth(V[:,leave]);Y=Z.T@H
  omit=np.sqrt(E0**2+2*la.norm(Y)**2-la.norm(Y@Z)**2)
 else: omit=E0
 return dict(group_floor_mHa=e,omitted_floor_mHa=1000*omit,max_lower_mHa=max(1000*omit,max(e)))
def testall():
 P,T,A,h=read('base.npz');R,H,V,E0=build(P,T)
 W=np.load('base.npz')['W']
 F=H@V; d=2*np.sum(F**2,axis=0)-np.sum(V*F,axis=0)**2
 w=la.norm(W,axis=2).ravel()
 Q,J=la.qr(A,mode='economic');U=la.solve_triangular(J,np.eye(len(J))).T[:,76:]
 h1=Q.T@h
 a=(U.T@h1)**2/np.sum(U*U,axis=0)
 f=la.norm(h-Q@h1)
 def hcost(t):
  Z=la.qr(U[:,t],mode='economic')[0]
  return np.hypot(f,la.norm(Z.T@h1))*1000
 out={}
 def emit(key,g,t):
  z=cert(R,H,V,E0,g,t);z.update(omit_h1_mHa=hcost(t),groups=[x.tolist() for x in g],removed=t.tolist())
  print(key,round(z['omit_h1_mHa'],4),round(z['omitted_floor_mHa'],4),round(z['max_lower_mHa'],4),flush=True)
  out[key]=z
 I=np.arange(1143).reshape(9,127)
 emit('base',I,np.array([],int))
 for key,p in [('weight',w),('delete_e2',d),('joint',d+a),('ordered',-np.arange(len(d)))]:
  order=np.argsort(-p.reshape(9,127),axis=1,kind='stable')+127*np.arange(9)[:,None]
  tail=order[:,95:].ravel()
  t=tail[np.argsort(p[tail],kind='stable')[:3]]
  leftovers=tail[~np.isin(tail,t)]
  # Complete each block, then pool three neighboring tails.
  g=np.vstack((order[:,:95],leftovers.reshape(3,95)))
  assert len(np.unique(np.r_[g.ravel(),t]))==1143
  emit(key+'_12x95',g,t)
  emit(key+'_9x111',order[:,:111],order[:,111:].ravel())
  emit(key+'_naive_12x95',np.setdiff1d(I.ravel(),t).reshape(12,95),t)
  # 9 groups keep 95 each. Remaining 288 split 36+36+36+36+36+36+36+36 = 288;
  # use 4 groups of 72 and add 23 duplicated rows from their own 72 to each.
  emit(key+'_13x95_repeat',list(order[:,:95])+list(tail.reshape(4,72)),np.array([],int))
 Path('chemistry/regroup.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__': testall()
