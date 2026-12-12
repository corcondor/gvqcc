"""A donor can be restricted to the support of the intended late control."""
import json,kickmix,sym
from functools import reduce
r=str(kickmix.Circuit.from_file('combined36.kmb')).splitlines()[23:]
s=sym.State();s.apply(r[:15629]);P=s.q[7]
a,b=s.fork(),s.fork()
a.apply(r[15629:16046],True);b.apply(['SWAP q7 q14']+r[15631:16046],True)
q=a.q;D=sym.add(q[9],b.q[9])
care=reduce(sym.mul,[sym.add(sym.ONE,q[10]),sym.add(sym.ONE,q[24]),q[26]])
f=sym.mul(P,care);g=sym.mul(D,care);m=sym.add(f,g)
def size(p):
    assert not any(p)
    return p.get(frozenset(),0).bit_count()
print(json.dumps(dict(inputs=sym.N,care_size=size(care),repair_size=size(f),shadow_repair_size=size(g),shadow_mismatches=size(m),repair_debt_supports=[dict(coins=sorted(map(str,t)),support=bits.bit_count()) for t,bits in sym.add(a.sign,b.sign).items()]),indent=2))
