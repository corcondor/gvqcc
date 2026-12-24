"""Necessary reverse-direction phase test for the fixed 34/22/38 cut in Bank 0."""
import contextlib, io, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'solver'))
from inner import bs, rank, red, orth, add, apply
from terminal7 import decompose
with contextlib.redirect_stdout(io.StringIO()):
    from audit_bank0 import L, G, C, lift, d, future, addresses, mid, tail

def planes(d):
    for y in range(1,1<<d):
        for x in range(1,1<<(y.bit_length()-1)):
            if not y & (1<<(x.bit_length()-1)):
                yield x,y

def audit():
    Y,_,n,_,flags=decompose(L,lift(d['p1_199']),*addresses[4:7])
    assert n==89 and flags==[1,2,3]
    F=[apply(L,y) for y in Y[:n]]
    R=[apply(L,y) for y in Y[n:]]
    H=list(map(lift,d['H_199']))
    lows=[sum(1<<a for row in d['rows'] for bit,a in row.items() if int(bit)==j)
          for j in range(1,8)]
    E=bs(H+lows)
    assert len(E)==138
    def encode(w):
        r,c=red(E,w)
        assert not r
        return c
    def low(w):
        return encode(w)>>131
    future_basis=list(map(encode,future))
    assert rank(future_basis)==135
    # All high functions still in the span of future controls and fixed wires.
    pure=orth(orth([1<<i for i in range(131)],138)+orth(future_basis,138),138)
    assert len(pure)==128
    B=bs(F+R)
    extra=[]
    for u in pure:
        h=apply(H,u)
        if add(B,h)[0]:
            extra.append(h)
    assert len(extra)==43
    D={}
    W=[v for v in F if add(D,low(v))[0]]
    assert len(W)==4
    reachable=bs(F+extra)
    gates=sorted(i for i in mid+tail if all(not red(reachable,z)[0] for z in C[i]))
    assert gates==[58,88,89]
    # Even independent access to each unwritten product on the reverse pass is allowed.
    pending=[C[i][0]&C[i][1] for i in gates]
    fixed=F+pending
    Q=bs(a&b for i,a in enumerate(fixed) for b in fixed[:i+1])
    assert all(not red(Q,lift(1<<i))[0] for i in range(227))
    pivots=sorted(Q,reverse=True)
    def project(w):
        for i in pivots:
            if w>>i&1:
                w^=Q[i][0]
        return w
    targets=[project(w) for w in R]
    assert rank(targets)==3
    # Only (high)*(non-high) terms can survive. Rank <=2 means two
    # independent high directions, each times one element of span(W+pending).
    columns=[[project(a&v) for a in extra] for v in W+pending]
    flat=sum(columns,[])
    assert rank(flat+targets)==rank(flat)
    maps=[[apply(row,i) for row in zip(*columns)] for i in range(1<<len(columns))]
    def works(base):
        return any(not red(base,apply(targets,k))[0] for k in range(1,8))
    rank1=sum(works(bs(row)) for row in maps[1:])
    pairs=list(planes(len(columns)))
    rank2=sum(works(bs(maps[i]+maps[j])) for i,j in pairs)
    assert len(maps)==128 and len(pairs)==2667 and rank1==rank2==0
    # Width needed if one insists on carrying a missing low direction.
    early=list(map(lift,d['U81_199']+[d['p2_199'],d['p3_199']]))
    early+=sum(C[:34],[])+lows
    assert rank(early)==97
    def peaks(protected):
        live=early[:]
        counts=[]
        for j in range(34,56):
            need=L+sum([C[i] for i in d['ord_full'][j:56]],[])+protected
            live+=C[d['ord_full'][j]]
            counts.append(rank(live)+rank(need)-rank(live+need)-3)
        return counts
    low7=[lift(d['p2_199']),lift(d['p3_199']),lows[5]^lows[6]]
    assert rank(future+low7)==138
    counts=peaks([])
    trial=[peaks([apply(low7,t)]) for t in range(1,8)]
    assert max(counts)==94 and all(max(c)==95 for c in trial)
    return dict(cut=[34,22,38],future=rank(future),terminal=rank(L),closure=n,
                extra_directions=len(extra),pending=gates,quadratic_rank=len(Q),
                unlimited_extra_rank=rank(flat),rank1_tests=len(maps)-1,rank1_hits=rank1,
                rank2_tests=len(pairs),rank2_hits=rank2,
                required_before_mixed=counts,protected_peak=[max(c) for c in trial])

if __name__=='__main__':
    if not __debug__: raise ValueError('Assertions required')
    print(json.dumps(audit(),indent=2))
