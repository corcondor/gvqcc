"""Derive the four-row target directly from early36 by Syed Asad Ali.

Run beside build.py, from its directory.
"""
from build import sym,s
from samplelev import rref
import numpy as np

def bits(q):
    assert len(q)<=1 and set(q).issubset([frozenset()])
    raw=q.get(frozenset(),0).to_bytes((sym.N+7)//8,'little')
    return np.unpackbits(np.frombuffer(raw,'u1'),bitorder='little')[:sym.N]
def packed(st):
    return sum(bits(st.q[q])<<j for j,q in enumerate((0,22,3,32)))

st=sym.State()
st.apply(s[:19784])
x=packed(st)
assert not st.q[15]
st.apply(s[19784:19834])
assert not st.q[15]
y=packed(st)
for i in range(11):
    lo,hi=4**i-1,min(4**(i+1)-1,sym.N)
    a=x[lo:hi]
    values=set(map(int,np.unique(a)))
    rank=len(rref([16+t for t in values]))-1
    if i==0:assert values=={1,4,5}
    else:assert rank==4
    coeff=[p>>i&1 for p in (1462,876,877,1754)]
    def apply(u,v):
        return (u*coeff[0]^v*coeff[1])|((u*coeff[2]^v*coeff[3])<<1)
    pred=apply(a&1,a>>1&1)|(apply(a>>2&1,a>>3&1)<<2)
    assert np.array_equal(pred,y[lo:hi])
    print(i,hi-lo,rank,coeff)
