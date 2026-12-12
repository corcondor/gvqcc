from cases import *
import sym,kickmix,numpy as np
from collections import Counter
def trace(n=8192,cuts=(19386,19403,19432,19518,19702,19884,19938)):
 s=str(kickmix.Circuit.from_file('flex36.kmb')).splitlines()[23:]
 if n:
  from collections import Counter
  sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
  x=np.arange(1,n+1,dtype='u4');x[-(n//2):]=np.random.default_rng(4057).integers(1,3133453,n//2,dtype='u4')
  u=sym.State();u.q=[sym.scalar(int.from_bytes(np.packbits(x>>i&1,bitorder='little'),'little'))for i in range(22)]+[{} for i in range(14)]
 else:u=sym.State()
 pos=0
 for j in cuts:
  u.apply(s[pos:j]);pos=j
  assert all(not k for q in u.q for k in q)
  yield j,[v.get(frozenset(),0)for v in u.q]+[sym.ALL]
if __name__=='__main__':
 for j,w in trace():
  print(j,len(trim(w)),[(i,t.bit_count())for i,t in enumerate(w) if i in [8,9,13,17,23,24,25,28,29,30,31]])
  print([inds(x)for x in basis(w)[1]])
