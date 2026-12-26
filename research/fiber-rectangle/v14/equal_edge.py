"""Exhaust all 27 paths of the equal-edge sampler on a real trine, d=2,m=3.
The field is Q(sqrt(3)); (a,b) means a+b*sqrt(3). No floating point or
external packages. A trine already has an exact unrestricted four-row
isometry; the purpose here is to test the general sampling identities.
"""
from fractions import Fraction as F
from typing import NamedTuple
import json


class Q(NamedTuple):
    a: F
    b: F=F(0)

    def __add__(self,y):
        return Q(self.a+y.a,self.b+y.b)

    def __sub__(self,y):
        return Q(self.a-y.a,self.b-y.b)

    def __mul__(self,y):
        return Q(self.a*y.a+3*self.b*y.b,self.a*y.b+self.b*y.a)

    def __truediv__(self,y):
        d=y.a*y.a-3*y.b*y.b
        assert d
        z=self*Q(y.a,-y.b)
        return Q(z.a/d,z.b/d)

    def positive(self):
        if self.b<0:
            return self.a>0 and self.a*self.a>3*self.b*self.b
        return self.a>0 or (self.b>0 and (self.a>=0 or 3*self.b*self.b>self.a*self.a))

    def show(self):
        return [str(self.a),str(self.b)]


zero,one,two=Q(F(0)),Q(F(1)),Q(F(2))
rho=Q(F(3),F(1))
trine=[(Q(F(2,3)),zero,zero)]+[(Q(F(1,6)),Q(F(0),F(s,6)),Q(F(1,2))) for s in [-1,1]]


def evaluate(T,h):
    # T=(a,b,c) stands for [[a,b],[b,c]]. (1-D)^l P(rho) for P a
    # monic quadratic equals P(rho)-l*P'(rho)+l*(l-1).
    a,b,c=T
    l=Q(F(h-1))
    q=(rho-a)*(rho-c)-b*b-l*(two*rho-a-c)+l*(l-one)
    assert q.positive()
    ps=[((rho-c-l)*x+two*b*y+(rho-a-l)*z)/q for x,y,z in trine]
    assert sum(ps,zero)==one and all(p.positive() for p in ps)
    return ps


def walk(T,h,weight,prob,path,leaves):
    if h==0:
        a,b,c=T
        assert (rho-a)*(rho-c)==b*b and (two*rho-a-c).positive()
        assert (rho-a).positive() or rho==a
        assert (rho-c).positive() or rho==c
        leaves.append((path,prob,weight));return
    for i,p in enumerate(evaluate(T,h)):
        w=weight.copy();w[i]=w[i]+one/p
        walk(tuple(x+y/p for x,y in zip(T,trine[i])),h-1,w,prob*p,path+str(i),leaves)


def main():
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    leaves=[]
    walk((zero,)*3,3,[zero]*3,one,'',leaves)
    assert len(leaves)==27 and sum((p for _,p,w in leaves),zero)==one
    mean=[sum((p*w[i]/rho for _,p,w in leaves),zero) for i in range(3)]
    assert mean==[Q(F(3,2),F(-1,2))]*3
    print(json.dumps(dict(field='a+b*sqrt(3)',rho=rho.show(),leaves=len(leaves),
                          mean=[q.show() for q in mean],
                          paths={s:p.show() for s,p,w in leaves}),indent=2))


if __name__=='__main__':
    main()
