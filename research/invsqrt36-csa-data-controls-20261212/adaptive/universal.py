from solve import *
from collections import Counter
def candidates():
 # allow arbitrary additional control signals at the minimum generation cost
 base=rref([coeff(sum(((10-i)>>j&1)<<i for i in range(11)))for j in range(4)])
 level={base}
 for j in range(6):
  if j>=0:yield j,level
  level={rref(U+(red(U,d),)) for U in level if len(U)<9 for d in span([1<<j for j in range(9)if not any(pos(x)==j for x in U)])[1:]}
if __name__=='__main__':
 for j,L in candidates():
  C=Counter();best=100;w=[]
  for u in L:
   key=j+1+get(u,0)[0]
   if key<best:w=[];best=key
   if key==best:w.append(u)
   C[key]+=1
  print(j,len(L),sorted(C.items())[:8],best,w[:6],get.cache_info(),flush=True)
