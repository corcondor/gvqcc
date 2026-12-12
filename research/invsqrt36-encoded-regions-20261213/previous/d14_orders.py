"""Exhaustive independent product order test within the d=14 basis and 4 work coordinates."""
from functools import lru_cache
from itertools import product
import contextlib,io,json
with contextlib.redirect_stdout(io.StringIO()):
 import d14_obstruction as D
def span(U):
 r=[0]
 for x in U:r+=[x^v for v in r]
 return r
def red(U,x):
 for u in U:x=min(x,x^u)
 return x
def basis(U):
 b=()
 for x in U:
  x=red(b,x)
  if x:b=tuple(sorted([x]+[min(y,y^x) for y in b],reverse=True))
 return b
def cuts(U):
 if len(U)<4:
  yield U,0
  return
 for i,t in enumerate(U):
  for z in range(1<<i):
   yield tuple(u^(t if z>>j&1 else 0) for j,u in enumerate(U) if j!=i),t
# Formal directions represent products in D's nonlinear basis, with a separate
# product for the selector term p8 and p9=q7*(q35+q7) assigned bit 256.
V=span([D.p1,D.p2,D.p3,D.p4,D.d,D.p6,D.f^D.out,D.out^D.p4^D.p2^D.X(52),D.q9^D.f])
R=[D.r[q] for q in D.A+[7]]
H=[(0,0,1),(0,1,2),(0,2,4),(3,5,8),(7,8,19),(0,5,32),(2,32,64),(16,7,128),(0,0,256)]
goal=2^8^64^128^256
assert V[goal]^D.X(52)==D.q9
def to_raw(x):
 if x&16:x^=3
 return x
@lru_cache(None)
def demand(k):
 return basis(to_raw(to_raw(x)&k) for x in [goal]+[y for j,h in enumerate(H) if k>>j&1==0 for y in h[:2]])
@lru_cache(None)
def paths(k,U):
 if k==511:
  return [()] if not red(U,goal) else []
 N=[]
 for j,(l,r,p) in enumerate(H):
  if k>>j&1 or red(U,l) or red(U,r):continue
  kn=k|1<<j;B=demand(kn)
  if len(B)>4:continue
  for W,t in cuts(U):
   if red(W,l) or red(W,r):continue
   for erase in ([False,True] if t else [False]):
    S=basis(W+(p^(0 if erase else t),))
    if any(red(S,b) for b in B):continue
    for path in paths(kn,S):N.append(((j+1,W,t if erase else 0,S),)+path)
 return N
@lru_cache(None)
def ok(U,e):
 if not e:return True
 b=D.basis(D.Q([V[v] for v in U]+R)+D.L)
 z=V[e]
 while z and z.bit_length() in b:z^=b[z.bit_length()]
 return z==0
@lru_cache(None)
def cleanup(U):
 if len(U)==1:return not red(U,goal)
 for i,t in enumerate(U):
  for z in range(1<<i):
   W=basis(u^(t if z>>j&1 else 0) for j,u in enumerate(U) if j!=i)
   if red(W,goal):continue
   if ok(W,t) and cleanup(W):return True
 return False
def possible(path):
 rows=D.L.copy()
 for j,W,t,S in reversed(path):
  rows+=D.Q([V[v] for v in S]+R)
  if t:
   rows+=D.Q([V[v] for v in W]+R)
   if not D.check(rows,V[t]):return False
 return True
if __name__=='__main__':
 allpaths=paths(0,())
 clean=[p for p in allpaths if cleanup(p[-1][-1])]
 good=[p for p in clean if possible(p)]
 def orders(pp):return sorted(set("".join(str(g[0]) for g in p) for p in pp))
 assert (len(allpaths),len(clean),len(good))==(66,8,0)
 print(json.dumps(dict(paths=len(allpaths),orders=orders(allpaths),terminal_clean=len(clean),terminal_orders=orders(clean),all_debts_clean=len(good),model="Four work coordinates, nine fixed d14 product expressions, arbitrary product order, linear basis changes, overwrite or HMR at a full cut. Phase space uses post-cut live products and projected late masks only."),indent=2))
