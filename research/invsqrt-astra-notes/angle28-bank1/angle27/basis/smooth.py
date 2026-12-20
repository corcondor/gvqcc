import numpy as np
import emit
from core import *
import os
trace=[]
def array(W):
 return np.unpackbits(np.frombuffer(b''.join(x.to_bytes(20,'little')for x in W),dtype='u1').reshape(len(W),20),axis=1,bitorder='little').astype(np.int16)
def delta(x,p):
 return (x-x**p)//p
def pairmake(W,x,rng):
 n=len(W);Z=array(W);t=array([x])[0].astype(float)
 B=span(W);P=orth(W,160)
 assert len(B)==n==91
 # Candidate factors: live wire plus sparse combinations. Project through the dual of the live space.
 trial=list(range(1,n));rng.shuffle(trial)
 pairs=[1<<i for i in trial]+[sum(1<<j for j in rng.sample(trial,rng.choice((2,3,4))))for _ in range(55)]
 V=[val(a,W)for a in pairs]
 U=array(V);C=U.astype(float)-.5
 # prioritize balanced factors and both conditional directions of the requested bit function
 Q=array(P).astype(float);g=Q.T@(Q@t);g/=np.linalg.norm(g)
 score=np.abs(C.sum(axis=1))-.2*np.abs(C@g)
 order=np.argsort(score,kind='stable')
 best=None;tested=0
 for idx in order:
  a=pairs[idx];u=U[idx]
  # integer derivative, not a modular inverse. Check independently in two other characteristics.
  D=delta(u,2)+delta(Z,2)-delta(Z+u,2)
  S=[int.from_bytes(z,'little')for z in np.packbits(D.astype(np.uint8),axis=1,bitorder='little')]
  p,s=proj(span(W+S),x)
  if p:continue
  b=s>>n;y=s&((1<<n)-1)
  if not b:continue
  tested+=1
  cost=2*(a.bit_count()+b.bit_count())+y.bit_count()
  if best==None or best[0]>cost:
   best=(cost,a,b,y)
   assert all(np.array_equal(delta(u,k)+delta(Z,k)-delta(Z+u,k),D*((2**k-2)//k))for k in [3,5])
  if tested>=12:break
 assert best
 cost,a,b,y=best
 assert x==(val(a,W)&val(b,W))^val(y,W)
 trace.append([len(trace),a,b,y,hex(x),cost,tested])
 return a,b,y
emit.pairmake=pairmake
emit.HOLD=14;emit.K0=32
n=int(sys.argv[1]);emit.test(1,n)
Path('bindings%d.json'%n).write_text(json.dumps(trace,indent=1))
