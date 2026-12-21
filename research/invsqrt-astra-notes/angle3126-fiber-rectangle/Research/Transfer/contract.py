"""Binary local compatibility tensors for the Bank 3 multiplication sequence.
Parent 3127, original circuits by Syed Asad Ali. Requires the 3127 parent.
"""
from two import prep2
from entry import (apply, express, bs, bitver, dot, XX, ids, rx, mx, C, high, mixmask, rank)
from pathlib import Path
from collections import Counter
from math import prod
import json, sys
here = Path(__file__).resolve().parent

def evaluate():
    p, _, _ = prep2(3)
    cert = json.loads((here/'../../Build/Bank3/solution3.json').read_text())
    selected = dict(cert['linear'])
    H = p.HH
    assert len(H) == 52 and len(p.n) == 25
    states = [set() for _ in range(76)]
    for part, subset in enumerate(p.parts):
        for line in (here/f'd3_{part}.out').read_text().splitlines():
            i, a = map(int,line.split())
            assert 0 <= a < 2**25 and 0 <= i < len(subset)
            t = apply(p.n,a)
            assert t not in states[subset[i]]
            states[subset[i]].add(t)
    def loss(y,t):
        row = bitver(p.g,y) ^ (t << 15)
        err = p.loss[y] ^ XX(p.S[j-17] for j in ids(t << 15))
        for j in [*range(50,74), *p.U]:
            u,v = p.M[j][4:]
            z = dot(row,u) & dot(row,v)
            if j<74:
                row ^= (z ^ (row>>(j+17)&1))<<(j+17)
            if z != ((apply(p.g,u)&apply(p.g,v))>>y&1):
                err ^= p.S[j]
        return err
    bits = [{t:loss(y,t) for t in q} for y,q in enumerate(states)]
    assert all(r in (0,4,0x80002,0x80006) for d in bits for r in d.values())
    chosen = [selected.get(y,0) for y in range(76)]
    m = sum(((bits[y][t]>>2)&1)<<y for y,t in enumerate(chosen))
    mask = mixmask(p.b,m)
    lifted = [high(h)^mixmask(p.b,sum(((t>>i)&1)<<y for y,t in enumerate(chosen))) for i,h in enumerate(H)]
    B = bs(lifted+[mx[p.b],mask])
    assert len(B)==54
    basis = [high(h) for h in H[:20]]
    gates = []
    def add(u,v):
        assert rank([*basis,mx[p.b],u,v])==len(basis)+1
        gates.append(tuple(express(B,f) for f in (u,v,u&v)))
        basis.append(u&v)
    for i,(u,v,w) in enumerate(cert['high']):
        add(apply(basis,u), apply(basis,v) ^ (mx[p.b] if i==11 else 0))
        assert rx(basis[-1],0)==w
    def decode(a):
        z = a&((1<<77)-1)
        return high(z)^mixmask(p.b,(z&C)^(a>>77))
    for u,v in cert['bond']:
        add(decode(u),decode(v))
    assert len(gates)==33 and len(basis)==rank(basis)==53
    assert rank(basis+lifted+[mask])==53
    # At each column the same label must pass all gate relations.
    # The diagonal entries of each transfer are 0 or 1.
    def ev(y,t):
        return (bitver(H,y)^t) | (1<<52) | (((bits[y][t]>>2)&1)<<53)
    cuts=[]
    for i in range(len(gates)+1):
        counts=list(map(len,states))
        assert all(t in q for q,t in zip(states,chosen))
        cuts.append(dict(dim=20+i,states=sum(counts),choices=prod(counts),multiple=[y for y,c in enumerate(counts)if c>1]))
        if i==len(gates):break
        a,b,c=gates[i]
        for y,q in enumerate(states):
            states[y]={t for t in q if (lambda v:dot(a,v)*dot(b,v)==dot(c,v))(ev(y,t))}
    # Confirm every surviving state is the exact physical evaluation.
    assert all(q=={t} for q,t in zip(states,chosen))
    return dict(bank=3,exception=p.b,outputs=sorted(set(e for q in bits for e in q.values())),
        mandatory=p.I,additional=sorted(set(selected)-set(p.I)),labels=len(selected),label_rank=rank(chosen),
        common_kernel=52-rank(chosen),mask_weight=m.bit_count(),cuts=cuts,verified=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    print(json.dumps(evaluate(),indent=2))
