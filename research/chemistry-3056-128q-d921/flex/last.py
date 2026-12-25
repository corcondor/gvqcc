from sink import *
from itertools import combinations
from collections import Counter
def run(k,h):
 U,P,O=data(k,h);d=len(U);hist={}
 T={0}
 for n in range(1,8):
  S=set()
  for b in T:
   live=(1<<17)-1
   for j,(r,q) in enumerate(P,17):
    if not b>>j&1:live|=q|r
   for i in ids((1<<d)-1-(b|live)):S.add(b|1<<i)
  C=Counter()
  for b in S:
   N=[1<<j for j in range(17)]+[x for j,g in enumerate(P,17)if b>>j&1 for x in g]+[x for g in O if (g[0]|g[1])&b for x in g]
   # Future inputs must be in the current span + n new products.
   C[rank(N+[1<<j for j in ids(b)])-n+29]+=1
  hist[n]=dict(sorted(C.items()));T=S
 print(k,h,hist)
 return hist
if __name__=='__main__':
 r={k:run(k,128 if k==5 else 127) for k in [1,5,7,11]}
 Path('results/last.json').write_text(json.dumps(r,indent=2))
