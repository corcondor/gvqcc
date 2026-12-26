"""Width and phase lower bound for fixed-order cuts, with a matching witness.
The suffix tables here use the SAME coordinates as check_bridge.phase.
The older check_dual.P uses another coordinate system. Do not combine unconverted tables.
Uses only the other public Python certificates in this directory.
"""
from collections import Counter
from functools import lru_cache
from check_bridge import (controls, ALL, charts, inputs, TEMPLATE, output, solve, chart,
                          val, T, rank, span, basis, reduce_mod, phase, linear, products, ONES)
import json

P=[0,0x8090440c00004,0x1100012004500006,0x18a0042454021082,
   0x8009010000900800,0x12846c0680008110,0xc98c0b14c0c10004,0xc984021080010000]
def selector(t):
    return sum(((t&a).bit_count()&1)<<k for k,a in enumerate([608,656,912]))
Z=[linear(phase,t) for t in range(1024)]
Qout=products([ONES]+output)
K=span([Z[t] for t in range(1024) if selector(t)==0])
def check_phases():
    from check_dual import P as prior
    pi=[linear([47,40,29,27,11,54],x) for x in range(64)]
    assert len(set(pi))==64
    assert P==[sum(((v>>j)&1)<<i for i,j in enumerate(pi)) for v in prior]
    B=basis(Qout+K)
    assert (rank(Qout),len(B))==(30,35)
    # One step changes the old history by t, and the selector by selector(t).
    assert all(not reduce_mod(Z[t]^P[h]^P[h^selector(t)],B)
               for h in range(8) for t in range(1024))
def kernel(columns):
    rows={};result=[]
    for i,x in enumerate(columns):
        path=1<<i
        while x:
            k=x.bit_length()
            if k not in rows:
                rows[k]=x,path
                break
            y,mask=rows[k]
            x^=y;path^=mask
        if not x:result.append(path)
    return result

def bound(C,width=14):
    perm=[linear(C,i) for i in range(64)]
    values=[sum(((v>>x)&1)<<i for i,x in enumerate(perm)) for v in inputs+TEMPLATE]+[ONES]
    rows=basis(values)
    assert len(rows)==23
    B=[solve(rows,f)&ALL for f in output]
    @lru_cache(None)
    def cuts(mask):
        late=[v for j,ab in enumerate(controls) if not(mask>>(j+6))&1 for v in ab]
        out=[]
        for j,(a,b) in enumerate(controls):
            z=1<<(j+6)
            if not mask&z or any(x&z for i,p in enumerate(controls) if mask>>(i+6)&1 for x in p):
                continue
            H=basis([x&mask for x in B+late]+[a,b])
            if len(H)<=width:out.append((mask^z,H))
        return out
    def attainable(L):
        @lru_cache(None)
        def rec(mask):
            return mask==63 or any(len(H)+rank([reduce_mod(w&mask,H) for w in L])<=width
                                   and rec(m) for m,H in cuts(mask))
        return rec(ALL)
    stats=Counter()
    visited=set()
    def go(L):
        W=basis(B+list(L))
        D=span([reduce_mod(1<<i,W) for i in range(22)])
        key=tuple(reduce_mod(1<<i,W) for i in range(22))
        if key in visited:return
        visited.add(key)
        if not attainable(L):
            stats['width_pruned']+=1
            return
        stats['live'+str(len(L))]+=1
        # A most recent product must still have both controls immediately after it.
        if any(not (reduce_mod(a,W) or reduce_mod(b,W)) for a,b in controls):
            stats['possible_product']+=1
            return
        if len(W)==width:return
        F=basis(products([ONES]+output+[linear(values,w) for w in L])+K)
        G=kernel([reduce_mod(linear(values,d),F) for d in D])
        for i in range(1,1<<len(G)):
            w=linear(D,linear(G,i))
            go(L+(w,))
    go(())
    return stats

def witness():
    import check_bridge as b
    old=b.columns,b.tail
    b.columns=[1,4,8,16,32,64,2,260,148,564]
    b.tail=[2149,9284,4108,321,16941,17]
    try: rows,events=b.audit()
    finally:b.columns,b.tail=old
    cols=[e[2] for e in events]
    assert [selector(t) for t in cols]==[0,0,0,6,1,1,0,4,0,0]
    assert events[5][4]==64 and events[7][4]==47
    # The common offset is available before the last unknown selector bit.
    # For its other value, a single CCZ and free quadratic correction suffice.
    Y=list(map(val,T+[16941,17]))
    A=basis(products([ONES]+Y))
    targets=[reduce_mod(P[h]^P[h+4],A) for h in range(4)]
    assert len(A)==47 and all(targets)
    answers={}
    wave=[linear(Y,i) for i in range(1<<len(Y))]
    for i,x in enumerate(wave):
        for j in range(1,i):
            pair=x&wave[j]
            G=basis([reduce_mod(pair&y,A) for y in Y])
            for h,v in enumerate(targets):
                if h in answers:continue
                r=solve(G,v)
                if r is not None:
                    assert rank([i,j,r])==3
                    assert reduce_mod(pair&wave[r],A)==v
                    answers[h]=[i,j,r]
            if len(answers)==4:return answers
    raise AssertionError("missing cubic witness")
if __name__=='__main__':
    assert __debug__
    check_phases()
    counts=Counter()
    for c in charts():counts.update(bound(c))
    assert counts['live0']==42 and counts['possible_product']==0
    print(json.dumps(dict(counts=counts,selected=bound(chart),triples=witness()),sort_keys=True))
