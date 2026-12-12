"""Search an AND of three affine forms modulo suffix Z/CZ effects."""
from functools import reduce as fold
from operator import xor,and_
from itertools import combinations
from pathlib import Path
import json
# Reuse the sampled rows/basis from the 33-cut replay up to the D3 extension.
p=Path('endgame_parent_33cut.py').read_text()
exec(compile(p[:p.index('for tag,xs in')],"endgame_parent_replay_base","exec"))
from operator import xor
def remainder(a):
 r=0
 while a:
  k=a.bit_length()
  if k in Q:a^=Q[k][0]
  else:r^=1<<(k-1);a^=1<<(k-1)
 return r
X=local[:8]
C={}
for k in combinations(range(8),3):
 a,b,c=k
 C[k]=remainder(X[a]&X[b]&X[c])
trg=remainder(f)
assert trg
def enum_spans(xs):
 ans=[0]
 for v in xs:ans.extend(w^v for w in ans)
 return ans
def bf(arr,a):
 for j in range(8):
  if a>>j&1:yield arr[j]
def lin(V,a):return fold(xor,bf(V,a),0)
def sparse_basis(V):
 R={}
 for j,v in enumerate(V):
  u=1<<j
  while v:
   k=v.bit_length()
   if k not in R:R[k]=v,u;break
   a,b=R[k];v^=a;u^=b
 return R
def fit(R,x):
 a=0
 while x:
  p=R.get(x.bit_length())
  if p is None:return None
  v,b=p;x^=v;a^=b
 return a
w=[]
limit=12
for a in range(1,256):
 col=[[fold(xor,(C[tuple(sorted((i,j,k)))] for i in range(8)
      if (a>>i&1) and len({i,j,k})==3),0) for j in range(8)] for k in range(8)]
 for b in range(a+1,256):
  if (a^b)<b:continue
  rc=fit(sparse_basis([lin(cols,b) for cols in col]),trg)
  if rc is not None:w.append((a,b,rc))
 print_tick=False
print('decomposable_cubic_matches',len(w),w[:limit],flush=True)
out=dict(sample_matches=w,verified=[])
for a,b,c in w:
 v=lin(X,a)&lin(X,b)&lin(X,c)
 e,m=reduce(f^v)
 assert not e
 dec=[p for j,p in enumerate(L) if m>>j&1]
 out['verified'].append(dict(masks=[a,b,c],n_terms=len(dec),rows=dec))
out["n_sample_matches"]=len(w)
out["verified"]=sorted(out["verified"],key=lambda row:(row["n_terms"],row["masks"]))[:12]
Path('endgame_cubic_search.json').write_text(json.dumps(out,indent=2)+'\n')

