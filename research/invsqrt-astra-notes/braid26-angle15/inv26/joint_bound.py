"""Join a rational rotation-margin dual to time-dependent binary quadratic spans."""
from angles26 import *
import kickmix as km
from itertools import combinations
def col(v):return int.from_bytes(np.packbits(v,bitorder="little"),"little")
def cuts(I,d):
 x=(I+1).astype(np.uint32);one=(1<<len(x))-1
 q=[col((x>>i)&1)for i in range(22)]+[0]*14+[one]
 b=[0]*6200;stack=[1]
 yield 0,q.copy()
 for i,line in enumerate(d[1:],1):
  op,*a=line.split()
  enabled=stack[-1]
  if 'if' in a:
   enabled=enabled and b[int(a[-1][1:])]
   a=a[:-2]
  if op=='PUSH_CONDITION':stack.append(enabled)
  elif op=='POP_CONDITION':stack.pop()
  elif enabled and op in ['X','CX','CCX','CSWAP','SWAP','HMR','BIT_INVERT']:
   args=[int(v[1:]) for v in a];target=args[-1]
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
   if op in ('CCX','CSWAP'):yield i,q.copy()
def red(D,v):
 while v and v.bit_length() in D:v^=D[v.bit_length()]
 return v
def check(A,w,E,tol,budget,nsamples=2500,remaining=None):
 dual=json.loads(Path('dual26_1.json').read_text())
 cap=verify(A,w,E,tol,1,dual)
 need=83934523
 assert cap<need
 # u (bit 34) and v (bit 35) may change, with both weights unchanged.
 # If the best endpoint after flipping u fails by > budget+1 in either
 # direction, u is fixed. The +/-1 covers both integer roundings.
 U,V=-w[-2],-w[-1]
 assert U>V>0
 u,v=A[-2].astype(np.int64),A[-1].astype(np.int64)
 # Use conservative integer outward rounding, less than 3 units slack.
 lo=E+math.floor(U)*u+math.floor(V)*v-math.ceil(U)*(1-u)-math.ceil(V)
 hi=E+math.ceil(U)*u+math.ceil(V)*v-math.floor(U)*(1-u)
 forced=np.flatnonzero((lo-budget-1>tol-need)|(hi+budget+1< -tol+need))
 print('L1 budget',budget,'forced',len(forced),flush=True)
 rng=np.random.default_rng(2626)
 cert=[x-1 for x,s,t in dual]
 Fidx=np.sort(rng.choice(forced,min(nsamples,len(forced)),replace=False))
 Fidx=np.union1d(Fidx, np.intersect1d(forced,cert))
 J=np.r_[cert,Fidx]
 print('forced witness count',len(Fidx),'dual rows forced directly',len(set(forced)&set(cert)),flush=True)
 orig=col(u[J])
 p=Path('../archive/dac_final/R22.kmb')
 d=['']+str(km.Circuit.from_file(str(p))).splitlines()
 stats=[];T=len(cert);free=[];start=0
 cache={}
 for j,Q in cuts(J,d):
  if remaining is not None and j not in remaining:continue
  D={}
  for t in Q:
   f=red(D,t)
   if f:D[f.bit_length()]=f
  # Rows are degree-one generators in echelon basis. Extend by every quadratic product.
  keys=tuple(D.values())
  for a,b in combinations(keys,2):
   z=red(D,a&b)
   if z:D[z.bit_length()]=z
  r=red(D,orig)
  if r.bit_length()>T:status='inconsistent'
  elif r or min(D)<=T:status='open';free.append(j)
  else:status='fixed'
  stats.append([j,len(D),r.bit_length(),min(D),status])
 from collections import Counter
 print('nonlinear slices',len(stats),Counter(t[-1]for t in stats),'open first',free[:15])
 path=Path('test'+str(budget)+'_'+str(nsamples)+'.json')
 path.write_text(json.dumps({'budget':budget,'rows':(J+1).tolist(),'stats':stats}))
 return stats
if __name__=='__main__':
 A,w,E,tol=load()
 check(A,w,E,tol,150000000,1800,None)
