from kq668 import *
from kq638 import equations
import numpy as np
import json
def Vsol(O,ff):
   ids=np.arange(1<<len(O),dtype=np.int64); classes=[(ids,0)];out=0
   for Z,C,P in ff:
      other=[]; keys=[C]+[k for a,b,c,d in P for k in (a,b)]
      def coord(k):
         w=np.zeros_like(ids,dtype=np.uint16)
         for j,(ii,p) in enumerate(O):
            if (sum(k>>i&1 for i in ii)&1):w^=((ids>>j)&1).astype(np.uint16)*p
         return w
      L=[coord(x)for x in keys]
      for j in range(1<<len(L)):
         X=[a^(M*((j>>k)&1))for k,a in enumerate(L)]
         y=X[0]^Z^M
         for i,(a,b,c,d) in enumerate(P):y^=((X[2*i+1]^c)&(X[2*i+2]^d))^(c&d)
         for ns,w in classes:
            r=ns[y[ns]==0]
            if len(r):other.append((r,w+(j<<out)))
      classes=other;out+=len(L)
      ids=np.unique(np.concatenate([a for a,b in classes]))
      print('conditions',out,'valid',len(ids),'classes',len(classes),flush=True)
      ids=np.arange(1<<len(O),dtype=np.int64)
   return sorted([(int(x),c)for a,c in classes for x in a])
if __name__=='__main__':
 O=cross();G,ff,_,_,_,eq=equations();s=Vsol(O,ff)
 print('hits',len(s),[(axes(x),hex(z))for x,z in s[:40]])
 Path('kq670.json').write_text(json.dumps(dict(s=s,eq=eq)))
