from costs import *
from itertools import product
GL=[(a,b) for a in range(1,4) for b in range(1,4) if a!=b]
def inv2(u):
 for v in GL:
  if mm(u,v)==(1,2):return v
 raise ValueError(u)
def mm(u,v):return tuple((v[0] if a&1 else 0)^(v[1] if a&2 else 0) for a in u)
def left(u,a):return [[combine(*[a[t][j] for t in range(2) if u[i]>>t&1]) for j in range(2)] for i in range(2)]
def right(a,u):return [[combine(*[a[i][t] for t in range(2) if u[t]>>j&1]) for j in range(2)] for i in range(2)]
def output_map(outs,u,v):return [(i,j) for i in range(2) for j in range(2) if sum((u[i]>>a&1)*(v[b]>>j&1) for a,b in outs)%2]
@lru_cache(None)
def opts_gl(l,r):
 best=min(options(l,r),key=lambda x:x[0]);best_gl=None
 for side in (0,1):
  A,B=matrices(l,r,side)
  for u,v,w in product(GL,repeat=3):
   ai=right(left(u,A),inv2(v));bi=right(left(v,B),inv2(w));terms=strassen_terms(ai,bi)
   count=sum(cost(x,y) for x,y,_ in terms)
   if best_gl is None or count<best_gl[0]:best_gl=(count,'gl-strassen',side,[(x,y,output_map(o,inv2(u),w)) for x,y,o in terms],u,v,w)
 return best,best_gl
@lru_cache(None)
def build_gl(k):
 if k==1:return 0,'leaf'
 return min((build_gl(l)[0]+build_gl(k-l)[0]+min(x[0] for x in opts_gl(l,k-l)),(l,k-l)) for l in range(1,k))
if __name__=='__main__':
 changes=[]
 for k in range(2,28):
  v=[]
  for l in range(1,k):
   a,b=opts_gl(l,k-l)
   if b[0]<a[0]:v.append((l,k-l,a[0],b[0]));changes.extend(v[-1:])
  print(k,build(k),build_gl(k),v,flush=True)
 print('changes',len(changes),flush=True)
