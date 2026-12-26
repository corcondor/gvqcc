"""Bracket the unrestricted minimax first variation in the supplied slice.
All table entries have denominator 10^14. No numerical solver is used.
"""
from local28 import B,Q,HERE,mat,dot,norm1,SCALE,main
import json


def decode(row,n):
    assert len(row)==n and all(type(x) is int for x in row)
    return [B.exact(Q(x,10**14)) for x in row]


def check(Y,gradients):
    data=json.loads((HERE/'facets.json').read_text())
    assert len(data)==56
    # A uniform mixture is exactly balanced by the Weyl symmetry.
    lowers=[];uppers=[]
    for m,d in enumerate(data):
        j=m//2;sign=(-1)**m
        pi=decode(d['pi'],81)
        assert min(p.a for p in pi)>=0 and (sum(pi)-1).mag()==0
        assert norm1([dot(y,pi) for y in Y])<Q('1e-12')
        g=mat([pi],gradients)[0]
        val=g.pop(j)*sign
        # Account for the positive floor, exact rebalancing and inverse defect.
        lower=Q(val.a,SCALE)-norm1(g)-Q('4e-11')
        x=decode(d['delta'],28); beta=decode(d['beta'],8)
        assert max(a.mag() for a in x)<=SCALE and (x[j]-sign).mag()==0
        upper=Q(max((dot(g,x)-dot(beta,b)).b for g,b in zip(gradients,zip(*Y),strict=True)),SCALE)+Q('1e-18')
        assert lower<=upper and upper-lower<Q('1e-10')
        lowers.append(lower);uppers.append(upper)
    print('Bounds on all 56 facet minima, width below 1e-10.')
    print('Smallest floor and ceiling in units of 1e-11:',int(min(lowers)*10**11),int(min(uppers)*10**11)+1)
    print('Upper witness: coordinate and sign (zero-based)',uppers.index(min(uppers))//2,(-1)**uppers.index(min(uppers)))

if __name__=='__main__':check(*main())
