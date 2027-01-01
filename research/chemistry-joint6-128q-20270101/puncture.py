"""Allow H to leave the old head via arbitrary changes at 1 or 2 off-grid rows."""
from rectdata import *
from collections import defaultdict,Counter
from itertools import combinations
def scan(k):
 A,D,S,l,g,H,B,U=local(k)
 lo=[c for c in range(16) if all(rect(x)[c]==0 for x in H)]
 grid=sum(1<<(16*h+c) for h in range(76)for c in lo)
 off=list(inds(mask^grid))
 K=[mult(H,t) for t in null([x&grid for x in H])]
 L=K+[x&y for x in K for y in K]
 # A nonzero old residual has to be supported inside the puncture.
 kb=basis(K)
 def changes(V,i):
  b=basis(V);eq=defaultdict(list)
  for a in off:eq[quotient(b,vec(1<<a))].append(a)
  def ambiguous(x):
   if i==len(g):return True
   # Solve the unique candidate in the quotient by K+K^2.
   # Undo the quadratic relaxation before discarding a control pair.
   code=red(b,x)[1]>>len(L)
   if not code:return False
   a0,b0=g[i][2:]
   v=mult(K,code&((1<<len(K))-1));u=mult(K,code>>len(K))
   return not red(kb,x^(a0&v)^(b0&u)^(u&v))[0]
  for a in eq[0]:
   if ambiguous(vec(1<<a)):single[a]|=1<<i
  for group in eq.values():
   for jj in combinations(group,2):
    if ambiguous(vec((1<<jj[0])^(1<<jj[1]))):double[jj]|=1<<i
 single=defaultdict(int);double=defaultdict(int)
 changes(K,len(g))
 pairs={}
 for j,(_,_,a,b) in enumerate(g):
  if len(basis([rect(a&b)[c] for c in lo]))!=2:continue
  R=L+[x&y for x in [a,b] for y in K]
  if len(basis(R))!=len(basis(L))+2*len(K):continue
  changes(R,j);pairs[j]=(a,b)
 memo={}
 def score(bad):
  if bad not in memo:
   memo[bad]=0 if bad>>len(g) else len(basis(H[:17]+[x for j,ab in pairs.items() if not (bad>>j&1) for x in ab]))
  return memo[bad]
 ans={}
 for r in [1,2]:
  ct=Counter();unresolved=[]
  for ss in combinations(off,r):
   bad=double.get(ss,0)
   for h in ss:bad|=single[h]
   rank=score(bad)
   if rank!=len(H) and len(unresolved)<10:unresolved.append(ss)
   ct[rank]+=1
  ans[r]=dict(total=sum(ct.values()),ruled_out=ct[len(H)],by_rank=dict(ct),sample_unresolved=unresolved)
 return dict(bank=k,off=len(off),H=len(H),independent_pairs=len(pairs),tested=ans)
if __name__=='__main__':
 print(json.dumps([scan(k) for k in [8,9,13,14,2,3,4,6,10,12]],indent=2))
