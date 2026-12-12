"""Allow one otherwise live spectator line in the two-product window."""
from inplace import *
from functools import lru_cache
@lru_cache(None)
def evaluate(A):
 X=list(A[:7]);Y=list(A[7:]);return solve(X,Y)
def main():
 t=sym.State()
 s=str(kickmix.Circuit.from_file('../base/csa5_merged36.kmb')).splitlines()[23:]
 G=Counter()
 for j in range(14):
  k=s.index('HMR q14 b'+str(2206+12*j),9235)
  u=next(i for i in range(k-20,k)if s[i].startswith('CX q15 q')and s[i+2].startswith('CCX ')and s[i+1].startswith('CX q15 q'))
  t.apply(s[t.clock:u]);X=[col(z) for z in t.q]
  w=[15]+sorted({int(a[1:])for r in s[u:k]for a in r.split()if a.startswith('q')}-{14,15})
  t.apply(s[u:k]);Y=[col(z)for z in t.q]
  masks=[sym.ALL]
  for a in w:masks=[v&b for v in masks for b in [~X[a],X[a]]]
  assert all(masks)
  O=[]
  for v in masks:
   row=[int(bool(Y[h]&v))for h in w[1:]]
   assert all(Y[h]&v in [0,v]for h in w[1:])
   O.append(row)
  result=Counter()
  for i,a in enumerate(X):
   if not a or i in w:continue
   assert X[i]==Y[i]
   Z=[[1]+[j>>b&1 for b in reversed(range(5))]+[l]+O[j]+[l] for j,v in enumerate(masks) for l in [0,1]if (a if l else ~a)&v]
   m=evaluate(tuple(sum(y<<k for k,y in enumerate(z)) for z in zip(*Z)))
   if m[-1]!=0:print('candidate',i,m)
   result[(len(Z),m)]+=1
  print(j,dict(result),flush=True);G.update(result)
 print('all',sum(G.values()),dict(G))
if __name__=='__main__':main()
