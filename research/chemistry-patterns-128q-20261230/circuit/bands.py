"""Factor high/low/output tensors in independent three-column bands."""
from compiler import add, bits, planes
from functools import reduce
from operator import xor
import random
import numpy as np
import sys
import json
from pathlib import Path


def ker(cols):
    table, deps = {}, []
    for i, v in enumerate(cols):
        dep = add(table, v, 1 << i)
        if dep is not None:
            deps.append(dep)
    return deps


def sample(gen, vectors):
    return reduce(xor, (vectors[i] for i in bits(gen.getrandbits(len(vectors)))), 0)


def subspaces(K):
    st = []
    for n in range(1, 8):
        p, q, _ = [i for i in range(1, 8) if (i & n).bit_count()%2 == 0]
        eq = [reduce(xor, ((m >> (30*t)) & ((1 << 30)-1) for t in bits(u)), 0)
              for u in (p,q) for m in K]
        D = ker([sum(((s >> d) & 1) << j for j,s in enumerate(eq)) for d in range(30)])
        st.append((p, q, D))
    return st


def lift(d, p):
    return sum(d << (30*j) for j in bits(p))


def greedy(st, gen, target):
    selected, piv = [], {}
    for i in range(180):
        p,q,V = gen.choice(st)
        d = sample(gen,V)
        tab = piv.copy()
        s = 2*len(selected)
        if add(tab,lift(d,p),1 << s) is None and add(tab,lift(d,q),2 << s) is None:
            piv = tab
            selected.append((p,q,d))
            if len(piv)==target:
                return piv,selected
    return piv,selected


def solve(pl, idx, gen):
    active = [j for j in range(35) if j%7!=6]
    cols = [pl[i][d] for i in idx for d in active]
    for i in idx:
        for j in range(5):
            assert pl[i][7*j+5] == pl[i][7*j+6]
    kernel = ker(cols)
    assert len(kernel) >= 14
    for attempt in range(130):
        dim = 12 if attempt<110 else 10
        piv, K = {}, []
        while len(K)<dim:
            x = sample(gen, kernel)
            if add(piv,x) is None:
                K.append(x)
        st = subspaces(K)
        for _ in range(4):
            tree,chosen = greedy(st,gen,90-dim)
            if len(tree)==90-dim:
                break
        else:
            continue
        break
    else:
        raise ValueError('pair cover failed')
    coeff = [0]*len(tree)
    for y in range(76):
        row = sum(((col >> y)&1) << j for j,col in enumerate(cols))
        sel = add(tree,row)
        assert sel is not None
        for j in bits(sel):
            coeff[j] |= 1 << y
    out = []
    test = [0]*90
    for j,(p,q,d) in enumerate(chosen):
        left = []
        for u,z in [(p,coeff[2*j]),(q,coeff[2*j+1])]:
            for i in bits(lift(d,u)):
                test[i] ^= z
            if z:
                left.append((z, sum(1 << idx[t] for t in bits(u))))
        if left:
            target = sum((3 if t%6==5 else 1) << active[t] for t in bits(d))
            out.append((left, target))
    assert test == cols
    return out, dict(band=idx,rank=90-len(kernel),extended=90-dim,
                     attempts=attempt+1,paid=len(out),dimensions=[len(v) for p,q,v in st])


def plan(w, k):
    pl,_,_=planes(w,k)
    gen = random.Random(20261230+k)
    terms, record = [], []
    for i in range(0,15,3):
        a,b=solve(pl,list(range(i,i+3)),gen)
        terms+=a
        record.append(b)
    return terms,dict(k=k,bands=record,paid=80+len(terms))


if __name__=='__main__':
    w=np.load(sys.argv[1])['angle_words']
    for k in range(15):
        try:
            _,row=plan(w,k)
            print(k,row['paid'],[i['attempts'] for i in row['bands']],flush=True)
        except ValueError:
            print(k,'fail')
