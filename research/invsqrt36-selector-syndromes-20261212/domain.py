"""Pin the parent boundaries, selector classes and a common exterior assignment."""
from core import *
import fixdata.layout as lt
import numpy as np, sym, kickmix
from hashlib import sha256
assert sha256(Path('flex36.kmb').read_bytes()).hexdigest()=='d47103f4fd86466759482723143242fc347696cb55ed0bc8663edf47d8bc84c8'
s=str(kickmix.Circuit.from_file('flex36.kmb')).splitlines()[23:]
t=sym.State()
def to(i):t.apply(s[t.clock:i]);assert all(not k for q in t.q for k in q)
def val(j):return t.q[j].get(frozenset(),0)
def bits(q):return np.unpackbits(np.frombuffer(val(q).to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N]
def word(qs):return sum(bits(q).astype(np.uint32)<<j for j,q in enumerate(qs))
to(18961)
assert not any(val(q)for q in lt.SPARE)
X0=word(lt.INPUT[1:]);ext=sorted(set(range(36))-set(lt.PHYS));E0=word(ext)
to(19386)
assert not any(val(q)for q in lt.SPARE)
assert (E0==word(ext)).all()
Yout=word(lt.INPUT[1:])
assert set(np.unique(X0*2048+Yout).tolist())=={r[1]*2048+r[2]for r in data}
assert len(np.unique(X0[E0==256]))==768
print('PASS 768 input-output pairs and exterior slice',ext,256)
x=np.arange(1,sym.N+1,dtype=np.uint32)
cl=np.searchsorted(4**np.arange(1,11),x,side='right')
sel=word([13,17,28,29])
assert len(np.unique(sel))==len(np.unique(16*cl+sel))==11
print('initial selector by class',sel[np.searchsorted(x,4**np.arange(11))].tolist())
to(19884)
for j,q in enumerate([24,9,30,31,25,29,8,28,17,13]):
 assert (bits(q)==(x<4**(j+1))).all()
print('PASS ten threshold flags on all',sym.N,'inputs')
