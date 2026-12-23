"""Recover all seven high products when P has been removed.

Run with the output path for recovered coefficients. The C++ solver
is bounded. The replay in emit.py checks each stored pair directly.
"""
import json
import sys
from pathlib import Path

from factor import factor
from inner import add,apply,bs,null,red,rank
dest=Path(sys.argv.pop(1))
from verify import src, Fp as F, R, Q, D as cert, x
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
assert len(U)==86 and rank(U)==86
# Represent each residual by x times a high vector, modulo all free phases.
B={j:(v,0)for j,(v,_)in Q.items()}
for j,g in enumerate(X):add(B,g,1<<j)
assert (len(Q),len(B))==(560,682)
assert rank([r for r,_ in Q.values()]+R)==len(Q)+3
print('Q rank',len(Q),'augmented rank',len(B),'high space',len(U),'active fibers',len(X))

def wire(u):
    rem,coeff=red(bs(U),u)
    assert not rem
    return apply(lifts,coeff)

hits={}
for key in range(1,8):
    target=apply(R,key)
    rem,v=red(B,target)
    assert not rem and not red(Q,target^apply(X,v))[0]
    assert red(bs(U),v)[0]
    a,b=factor(U,U+[v],U,790310+key,nr=len(X))
    h,k=wire(a),wire(b)
    assert not red(Q,target^(x&apply(F,h)&apply(F,k)))[0]
    hits[key]=[apply(F,h),apply(F,k)]
    print(key,'support:',v.bit_count(),(a&b).bit_count())
dest.write_text(json.dumps(hits))
