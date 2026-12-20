"""Search the two low controls with a common max-margin target and a free quadratic readout."""
from angles26 import *
from scipy.optimize import linprog
import csv
from itertools import combinations
def optimized(A,w,err,tol):
 m=A[:-2];u,v=-float(w[-2])*1e-6,-float(w[-1])*1e-6
 D=err*1e-6+u*A[-2]+v*A[-1]
 T=tol*1e-6;edge=83.934524;req=T-edge
 # Find a low-perturbation solution for the retuning via l1 norm.
 J=np.argsort(T-np.maximum(D-u-v,-D))[:4000]
 for _ in range(40):
  M=m[:,J].T.astype(float)
  F0=np.c_[M,-M];J2=np.r_[F0,-F0]
  r=linprog(np.ones(62),A_ub=J2,b_ub=np.r_[req[J]-D[J]+u+v,req[J]+D[J]],bounds=(0,None),method='highs-ds')
  assert r.success
  t=r.x[:31]-r.x[31:]
  G=D+t@m;bad=np.flatnonzero(np.maximum(G-u-v,-G)>req+.0000001)
  if not len(bad):break
  J=np.unique(np.r_[J,bad[:1000]])
 allowed=[np.abs(G-z)<=req+.0000002 for z in [0,v,u,u+v]]
 z=sum(t.astype('uint8')<<i for i,t in enumerate(allowed))
 print('weights',list(map(float,t)),flush=True)
 print('interval counts',np.bincount(z),flush=True)
 assert np.all(z)
 for b in [2,1]:
  mask=3 if b==2 else 5
  J=np.flatnonzero(((z&mask)==0)|((z&(15-mask))==0));y=((z[J]&mask)==0).astype('uint8')
  print('forced LSB',b,'rows',len(J),'changes',np.count_nonzero(A[-b,J]!=y),flush=True)
  yield J,y
def test(J,y,b):
 import kickmix as km
 def col(v):return int.from_bytes(np.packbits(v,bitorder="little"),"little")
 # A subsystem suffices for a negative certificate. Always include the mismatches.
 bad=np.flatnonzero(A[-b,J]!=y)
 I=np.unique(np.r_[bad,np.random.default_rng(2626).choice(len(J),1300,replace=False)])
 J=J[I];y=y[I]
 d=['']+str(km.Circuit.from_file('../archive/dac_final/R22.kmb')).splitlines()
 R=[i for i,line in enumerate(d)if line.startswith('Z_POW')and F(line.split()[2]).denominator>4]
 def gen(I,stop=51944):
  x=(I+1).astype(np.uint32);one=(1<<len(x))-1
  q=[col((x>>i)&1)for i in range(22)]+[0]*14+[one]
  b=[0]*6200;stack=[1]
  for i,line in enumerate(d[1:stop],1):
     op,*a=line.split()
     enabled=stack[-1]
     if 'if' in a:
         enabled=enabled and b[int(a[-1][1:])]
         a=a[:-2]
     if op=='PUSH_CONDITION':stack.append(enabled)
     elif op=='POP_CONDITION':stack.pop()
     elif enabled and op in ['X','CX','CCX','CSWAP','SWAP','HMR','BIT_INVERT']:
         args=[int(v[1:]) for v in a];target=args[-1]
         if op in ('HMR','CCX','CSWAP'):yield i,q.copy()
         if op=='HMR':q[args[0]]=0;b[target]=0
         elif op=='BIT_INVERT':b[target]^=1
         elif op in ('CSWAP','SWAP'):
             j,k=args[-2:];v=q[j]^q[k]
             if op=='CSWAP':v&=q[args[0]]
             q[j]^=v;q[k]^=v
         else:
             v=one
             for j in args[:-1]:v&=q[j]
             q[target]^=v
     elif enabled and i in R:yield i,q.copy()
 # Test all sampled mandatory values including every mismatch.
 # Extend each affine slice by the union of all its same-time quadratic monomials.
 target=col(y);nf=0;na=[];nq=[];best=[];tests=0
 def red(D,v):
  while v and v.bit_length()in D:v^=D[v.bit_length()]
  return v
 seen=set()
 for j,Q in gen(J):
  if j<15500:continue
  if j>19800:break
  D={}
  for t in Q:
   v=red(D,t)
   if v:D[v.bit_length()]=v
  key=tuple(sorted(Q))
  if key in seen:continue
  seen.add(key)
  if not red(D,target):na.append(j)
  # Keep all times even if the same pivot positions happen to reappear.
  for s,t in combinations(Q,2):
   v=red(D,s&t)
   if v:D[v.bit_length()]=v
  r=red(D,target)
  best.append((r.bit_length(),j,len(D)))
  if not r:nq.append(j)
  tests+=1
 print(b,'tests',tests,'affine hits',len(na),'Q hits',len(nq),'best',sorted(best)[:3],flush=True)
if __name__=='__main__':
 A,w,E,tol=load()
 cases=list(optimized(A,w,E,tol))
 for b,(J,y) in zip((2,1),cases):test(J,y,b)
