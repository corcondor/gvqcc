"""Last two prep products + backward quadratic closure certificate."""
from sink import *
from itertools import combinations
def check(k,h):
 U,P,O=data(k,h);d=len(U)
 F=[1<<j for j in range(17)]
 R=F+[x for g in O for x in g]
 assert rank(U)==d and rank(R)==d-1
 R=[apply(U,x) for x in R]
 L,steps=close(U[:17],R)
 Q=[x&y for i,x in enumerate(L) for y in L[:i+1]]
 assert rank(Q)+rank(R)-rank(Q+R)==rank(L)<d-3
 cases=[]
 for i,j in combinations(range(17,d),2):
  b=1<<i|1<<j
  if any((s|t)&b for l,(s,t) in enumerate(P,17) if l!=i and l!=j):continue
  N=F+[x for a in (P[i-17],P[j-17])for x in a]+[x for g in O if (g[0]|g[1])&b for x in g]+[1<<i,1<<j]
  r=rank(N)
  assert r in (d-1,d)
  if r==d-1:assert rank(R+[apply(U,x)for x in N])==d-1
  cases.append(dict(last=[i,j],dim=r))
 assert cases
 return dict(bank=k,h=h,dim=d,closure=steps,allowed_pairs=len(cases),full=sum(v['dim']==d for v in cases),tight_case=sum(v['dim']==d-1 for v in cases),width_lower=d+28,cases=cases)
if __name__=='__main__':
 A=[check(k,128 if k==5 else 127)for k in (1,5,7,11)]
 for x in A:print({k:v for k,v in x.items() if k!='cases'})
 Path('results/tight.json').write_text(json.dumps(A,indent=2))

def last11():
 k=11;h=127; U,P,O=data(k,h);d=len(U)
 out=[]
 for i in range(17,d):
  if any((a|b)>>i&1 for a,b in P):continue
  p=1<<i
  N=[1<<j for j in range(17)]+[p]+list(P[i-17])+[x for a,b in O if (a|b)&p for x in (a,b)]
  A=orth(N,d);rec=dict(i=i,necessary=rank(N),closures=[])
  for m in range(1,1<<len(A)):
   t=apply(A,m)
   R=[apply(U,s)for s in null([t>>j&1 for j in range(d)])]
   assert rank(R)==d-1 and rank(R+[apply(U,v) for v in N])==d-1
   L,steps=close(U[:17],R)
   Q=[x&y for j,x in enumerate(L)for y in L[:j+1]]
   assert rank(Q)+rank(R)-rank(Q+R)==rank(L)<rank(N)
   rec['closures'].append(dict(normal=hex(t),steps=steps))
  out.append(rec)
 return out
if __name__=='__main__':
 b=last11();print(b)
 Path('results/last11.json').write_text(json.dumps(b,indent=2))
