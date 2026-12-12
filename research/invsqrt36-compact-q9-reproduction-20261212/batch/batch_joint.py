"""Cross-stage phase-debt sharing with one joint helper."""
import json
from pathlib import Path
from itertools import combinations
from collections import Counter
P=Path('batch_phase.py').read_text()
exec(compile(P[:P.index('out=[]')],"batch_setup","exec"))
from functools import reduce as fold
from operator import xor
def xorall(xs):return fold(xor,xs,0)
def reduce(B,x):
 r=0
 while x:
  k=x.bit_length()
  row=B.get(k)
  if row:x^=row
  else:r^=1<<(k-1);x^=1<<(k-1)
 return r
def in_span(B,x):
 while x:
  row=B.get(x.bit_length())
  if not row:return False
  x^=row
 return True
def adjoin(B,x):
 while x:
  k=x.bit_length()
  if k not in B:B[k]=x;return
  x^=B[k]
res=[]
for st in range(13):
 group=records[max(0,st-1)*3:st*3+3]
 j=records[3*st+2][0]
 cut=next(k for k in G if k>j and all(G[k][w]==0 for w in [9,14,15,30]))
 V=G[cut];saved={x for x in V if x}; W=[k for k in range(36) if V[k]]
 src=[(V[a]&V[b],a,b) for a,b in combinations(W,2) if V[a]&V[b]]
 B={}
 seen=set()
 for k,X in G.items():
  if not cut<=k<=min(11014,cut+250):continue
  C=cols.get(k,()) if k!=cut else [(X[a]&X[b],a,b) for a in range(37) for b in range(a,37) if X[a] and X[b]]
  for val,_,_ in C:
   if val not in seen:adjoin(B,val);seen.add(val)
 R=[reduce(B,F[i]) for i,_,_,_ in group]
 D={}
 for x in R:
  if x:adjoin(D,x)
 # Compress each remainder to a compact coordinate ID using the support union
 # of all projected candidate columns only lazily via the normal-form memo.
 best=[];solo=[];hist=Counter();cache={0:0}
 for p,a,b in src:
  if p in saved: continue
  saved.add(p)
  H={}
  for v in V:
   if not v:continue
   w=p&v
   y=cache.get(w)
   if y is None:y=cache[w]=reduce(B,w)
   adjoin(H,y)
  hits=[t for t,q in enumerate(R) if q and in_span(H,q)]
  hist[len(hits)]+=1
  if len(hits)>=2:best.append(dict(factors=[a,b],ccz=[group[t][0] for t in hits],bits=[group[t][2] for t in hits]))
  if len(hits)==1:solo.append([a,b,group[hits[0]][0]])
 out=dict(stage=st+1,cut=cut,rank=len(B),debt_rank=len(D),protected_zero=[group[j][0] for j,r in enumerate(R) if not r],helper_hit_counts=hist,joint=best,solo=solo)
 print(st+1,cut,len(B),len(D),hist,len(best),solo,flush=True)
 if best:print(best[:4],flush=True)
 res.append(out)
json.dump(dict(samples=N,results=res),open('batch_joint.json','w'),indent=2)
