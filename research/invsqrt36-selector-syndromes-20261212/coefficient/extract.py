import sys
from collections import Counter
import numpy as np
import kickmix
import sym
T=str(kickmix.Circuit.from_file(sys.argv[1])).splitlines()[23:]
s=sym.State()
s.apply(T[:11174])
def vec(i):
    assert set(s.q[i]).issubset({frozenset()})
    x=s.q[i].get(frozenset(),0)
    return np.unpackbits(np.frombuffer(x.to_bytes((sym.N+7)//8,'little'),np.uint8),bitorder='little')[:sym.N]
ids=[16,34,21,18,1,27,9]
X=sum(vec(q)<<j for j,q in enumerate(ids))
s.apply(T[11174:11351])
Y=vec(14)
pts=np.unique(X.astype(np.uint16)*2+Y)
assert len(pts)==len(set(pts//2))==95
assert Counter(t.split()[0] for t in T[11174:11351])['CCX']==6
for p in pts:print(p//2,p%2)
