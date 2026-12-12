"""Exact lower bound via product closure of all admissible first-gate subspaces."""
from collections import Counter
import json

def norm(x,base):
    for v in base:
        x=min(x,x^v)
    return x
def lin(rows):
    b=[]
    for x in rows:
        if y:=norm(x,b):
            b.append(y)
    return b
def span(rows):
    s=[0]
    for x in rows: s+=[x^y for y in s]
    return s
ONE=(1<<32)-1
a,b,c,d,e=[sum(1<<i for i in range(32) if i>>k&1) for k in range(5)]
L=lin([ONE,a,b,c,d,e])
F=[a&b&d,a&b&e,a&c&d,a&c&e]
def bound():
    affine=span(L[1:])
    qs={norm(x&y,L) for x in affine for y in affine}-{0}
    result=Counter()
    for q in sorted(qs):
        V=lin(L+[q]+F)
        S=lin(L+[q])
        while True:
            size=len(S)
            w=span(S[1:])
            for i,x in enumerate(w):
                for y in w[:i]:
                    z=x&y
                    if t:=norm(z,S):
                        if not norm(t,V):
                            S.append(t)
            if len(S)==size:break
        result[len(S)]+=1
    assert len(lin(L+F))==10 and len(qs)==155
    assert result=={7:104,8:45,9:6}
    print(json.dumps(dict(affine_dimension=len(L),target_dimension=len(lin(L+F)),
                         first_gate_cosets=len(qs),closure_dimensions=result,
                         minimum_paid_lower_bound=6),indent=2))
if __name__=='__main__':bound()
