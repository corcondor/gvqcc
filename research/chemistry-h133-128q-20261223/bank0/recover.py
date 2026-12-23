"""Recover the four high products for the terminal of PR #700.

Run with the output path for recovered coefficients. The C++ solver
is bounded. The replay in emit.py checks each stored pair directly.
"""
import json
import sys
from pathlib import Path

from factor import factor
from inner import add, apply, bs, null, red, rank
from terminal7 import decompose

source=Path(__file__).resolve().parent
L,W,P,x,y,z=json.loads((source/'cut.json').read_text())
Y,_,start,_,flags=decompose(L,P,x,y,z)
assert start==91 and flags==[1,2,3]
F=[apply(L,m) for m in Y[:start]]
R=[apply(L,m) for m in Y[start:]]
Q=bs([a&b for j,a in enumerate(F)for b in F[:j+1]])
cert=json.loads((source/'angle_k_0.json').read_text())
fibers=[sum(1<<a for a in row.values()) for row in cert['rows']]
assert len(fibers)==211 and sum(fibers)==F[0]

def remainder(basis,value):
    # Reduce all pivots, including those below the highest nonpivot.
    for i in sorted(basis,reverse=True):
        if value>>i&1:
            value^=basis[i][0]
    return value

BF=bs(F)
select=[j for j,g in enumerate(fibers)if g&x]
X=[fibers[j]&x for j in select]
assert len(select)==208
U=[];lifts=[];taken={}
for hi in null([remainder(BF,g)for g in fibers]):
    full=apply(fibers,hi)
    r,coeff=red(BF,full)
    assert not r
    reduced=sum(((hi>>j)&1)<<i for i,j in enumerate(select))
    if add(taken,reduced)[0]:
        U.append(reduced)
        lifts.append(coeff)
assert len(U)==87 and rank(U)==87
# Represent each residual by x times a high vector, modulo all free phases.
B={j:(v,0)for j,(v,_)in Q.items()}
for j,g in enumerate(X):add(B,g,1<<j)
assert (len(Q),len(B))==(561,682)
assert rank([r for r,_ in Q.values()]+R)==len(Q)+3
print('Q rank',len(Q),'augmented rank',len(B),'high space',len(U),'active fibers',len(X))

def wire(u):
    rem,coeff=red(bs(U),u)
    assert not rem
    return apply(lifts,coeff)

hits={}
for key in range(4,8):
    target=apply(R,key)
    rem,v=red(B,target)
    assert not rem and not red(Q,target^apply(X,v))[0]
    assert red(bs(U),v)[0]
    a,b=factor(U,U+[v],U,790310+key,nr=len(X))
    h,k=wire(a),wire(b)
    assert not red(Q,target^(x&apply(F,h)&apply(F,k)))[0]
    hits[key]=[h,k]
    print(key,'support:',v.bit_count(),(a&b).bit_count())
Path(sys.argv[1]).write_text(json.dumps(hits))
