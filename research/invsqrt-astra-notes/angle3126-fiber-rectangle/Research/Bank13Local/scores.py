from hidden import *
from second import Second
from itertools import combinations
def masks(d,ix):
 m=sum(1<<i for i in ix);Q=apply(d.P,m);Y=list(ids(d.FULL^m))
 sets={};seen=set();R=[]
 for i in range(4):
  for ext in combinations(Y,i):
   q=sum(1<<j for j in ext);v=apply(d.P,q)
   if v^Q in sets:
    g=m^q^sets[v^Q]
    if g in seen:continue
    seen.add(g);R.append(g)
   sets[v]=q
 return sorted(R,key=lambda x:(x&C).bit_count())
if __name__=='__main__':
 for k in [13,9,10,14]:
  d=Hi(k);b=Second(k)
  for t in [d,b]:
   u=masks(d,t.I)
   print(k,t.x,len(u),[((v&C).bit_count(),len(d.support(v)))for v in u][:10])
