"""Recreate the revised 38-pair tail starting from the PR 700 order."""
from collections import Counter
from pathlib import Path
import json
import random
import sys

from inner import addresses, ids, bs, red, add, rank, apply, null
from terminal import decompose

src = Path(__file__).resolve().parent
D = json.loads((src / 'angle_k_0.json').read_text())
prior = json.loads((src / 'original_order.json').read_text())
assert sorted(prior) == list(range(94))

def lift(w):
    return sum(1<<a for r,row in enumerate(D['rows']) if w>>r&1 for a in row.values())
def low(z):
    return sum(1<<a for row in D['rows']for j,a in row.items() if z*2>>int(j)&1)

x,y,z = addresses[4:7]
P = lift(D['p1_199'])
hi = list(map(lift, D['fix14_199']))
fixed = hi[:9] + [x,y,z] + hi[9:]
pairs = [(lift(u)^low(t),lift(v)^low(w)) for u,v,(t,w,_) in zip(D['hu_199'],D['hv_199'],D['gates'])]
def controls(seq):
    return [v for i in seq for v in pairs[prior[i]]]
def products(V):
    return [a&b for j,a in enumerate(V) for b in V[:j+1]]
def close_once(L,V):
    """Extend V by all quadratic relations that lie in L."""
    B=bs(L)
    C=bs(V)
    out=V[:]
    for p in products(V):
        r,m=add(B,p)
        if not r and m:
            w=apply(L,m)
            if add(C,w)[0]:
                out.append(w)
    return out
def close(L):
    v=fixed[:12]
    while True:
        out=close_once(L,v)
        if len(out)==len(v):return v
        v=out

def search():
    old=fixed+controls(range(56,94))
    V=close(old)
    assert len(V)==22
    # All 122 mixed controls still to be used are independent modulo the fixed 17.
    full=fixed+controls(range(33,94))
    B=bs(full)
    assert len(B)==len(full)==139
    oldB=bs(old)
    anchors={56+(j-17)//2 for v in V for j in ids(red(oldB,v)[1]) if j>=17}
    free=sorted(set(range(33,94))-anchors)
    assert len(anchors)==30
    C=close_once(full,V)
    assert len(C)==60
    support=[red(B,w)[1]>>17 for w in C[len(V):]]
    initial=list(map(lift,D['U81_199']))+[P,lift(D['p2_199']),lift(D['p3_199'])]
    initial+= [lift(a&b) for a,b in D['stage3']]
    initial+= [low(1<<i) for i in range(7)]
    assert rank(initial)==96
    print('anchors',len(anchors),'new independent candidates',len(support))
    rng=random.Random(101)
    tried=set()
    counts=Counter()
    for trial in range(50000):
        pad=tuple(sorted(rng.sample(free,8)))
        if pad in tried:continue
        tried.add(pad)
        remain=sorted(set(free)-set(pad))
        mask=sum(3<<(2*(i-33)) for i in remain)
        if not null([p & mask for p in support]):continue
        counts['nonzero kernel']+=1
        if rank(initial+controls(remain))!=142:continue
        counts['prefix spans all']+=1
        last=sorted(anchors)+list(pad)
        L=fixed+controls(last)
        if len(close(L))<39:continue
        try:
            _,_,n,needs,_=decompose(L,P,x,y,z)
        except AssertionError:
            continue
        if n==90 and len(needs)<=2:
            print('sample',trial,'distinct',len(tried),'pad',pad,dict(counts))
            return prior[:33]+[prior[i] for i in remain+last]
    raise RuntimeError('selection did not complete')

if __name__=='__main__':
    order=search()
    assert order==D['ord_full']
    if len(sys.argv)>1:
        D['ord_full']=order
        del D['stream']
        Path(sys.argv[1]).write_text(json.dumps(D))
