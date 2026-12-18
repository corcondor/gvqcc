from cols import *
def seq(tgt):
 poss=[]
 for i in range(32):
  p=[a for a in range(8)if all((((tgt>>j)&1)^((w>>2)&(w>>12)&1)^((w>>2)&a&1)^((w>>12)&(a>>1)&1)^(a>>2))==0 for j,w in enumerate(z)if ((w>>7)&31)==i)]
  poss.append(p)
 for q in itertools.product(*poss):
  a,b,c=[sum((u>>h&1)<<i for i,u in enumerate(q))for h in range(3)]
  yield a,b,c^(a&b)
from collections import Counter
if __name__=='__main__':
 for m in (1,5,9,13):
  print(m,Counter(rank(inputs+list(p))-6 for p in seq(ev(m,D[3:]))))
  print([tuple(hex(x)for x in p)for p in seq(ev(m,D[3:])) if rank(inputs+list(p))<=8])
