"""Test carry erasure with no physical seed, using the retained outgoing q8."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
import sys
import kickmix
import numpy as np
import sym

A=(20,26,35,16,34,21,18,1,27)
D=(8,9,24,25,31,22,32,0,3,4)
SEED=23
SCRATCH=(7,14,15,30,23)

def add(basis, v, rep=0):
    while v:
        j=v.bit_length()
        previous=basis.get(j)
        if previous is None:
            basis[j]=(v,rep)
            return True
        prior,w=previous
        v^=prior
        rep^=w
    return False

def solve(basis,v):
    r=0
    while v:
        old=basis.get(v.bit_length())
        if old is None:
            return None
        f,b=old
        v^=f
        r^=b
    return r

def panel_state(rows,position,inputs=None):
    empty=frozenset()
    if inputs is None:
        s=sym.State()
    else:
        s=object.__new__(sym.State)
        s.q=[sym.scalar(int.from_bytes(np.packbits(inputs>>i&1,bitorder="little"),"little"))
             for i in range(22)]+[{} for _ in range(14)]
        s.bits,s.stack,s.sign,s.rot,s.hmr,s.clock={},[sym.ONE],{},[],[],0
    s.apply(rows[:position])
    assert all(v.keys()<={empty} for v in s.q)
    return {q:v.get(empty,0) for q,v in enumerate(s.q)}

def coordinates(rows,inputs=None):
    y=panel_state(rows,17110,inputs)
    carry=[]
    p=y[23]
    ds=[]
    for a,d in zip(A,D):
        arg=y[d]^p
        ds.append(arg)
        p=p^((y[a]^p)&arg)
        carry.append(p)
    ds.append(y[D[-1]]^p)
    w=y.copy()
    w[8]^=y[20]^y[23]
    for q in SCRATCH:
        w.pop(q)
    return carry,ds,w

def raw_state(n,w,ds,carry,held):
    base=w.copy()
    for j in range(1,min(n+1,10)):
        base[D[j]]=ds[j]
    if n==10:
        base[19]^=carry[8]^((sym.ALL^carry[8])&ds[9])
    base.update({f"carry{i}":carry[i] for i in held})
    return base

def phase(w):
    cols=[((),sym.ALL)]+[((q,),v) for q,v in w.items() if v]
    keys=[q for q,v in w.items() if v]
    cols += [((i,j),w[i]&w[j]) for i,j in combinations(keys,2)]
    B={}
    terms=[]
    for wires,v in cols:
        if v and add(B,v,1<<len(terms)):
            terms.append(wires)
    return B,terms

def schedule(c,ds,w,parameter):
    hits=[]
    explored=0
    tables={}
    @lru_cache(None)
    def free(n,other,i):
        key=(n,other)
        if key not in tables:
            tables[key]=phase(raw_state(n,w,ds,c,other))
        B,ts=tables[key]
        s=solve(B,c[i])
        if s is None:
            return False
        hits.append((n,other,i,tuple(t for j,t in enumerate(ts) if (s>>j)&1)))
        return True
    @lru_cache(None)
    def run(n,held):
        nonlocal explored
        explored+=1
        if n==10 and not held:
            return (0,())
        options=[]
        if n<9 and len(held)<5 and (n==0 or n-1 in held):
            b,h=run(n+1,tuple(sorted((*held,n))))
            options.append((b,(("make",n),)+h))
        if n==9 and 8 in held:
            b,h=run(10,held)
            options.append((b,(("end",9),)+h))
        for i in held:
            if n<10 and i==n-1:
                continue
            other=tuple(t for t in held if t!=i)
            if i-1 in held:
                spec,paid="prev",0
            elif i>=2 and i-2 in held:
                spec,paid="prevprev",1
            elif i==0:
                spec,paid="zero_cubic",1
            elif i==1:
                spec,paid="one_seed_recompute",2
            else:
                spec,paid="none",10000
            if paid and free(n,other,i):
                spec,paid="basis",0
            if paid>parameter:
                continue
            b,h=run(n,other)
            options.append((b+paid,(("erase",i,spec),)+h))
        return min(options,default=(10000,()))
    out=run(0,())
    return out,hits,explored

def main():
    src,report=map(Path,sys.argv[1:3])
    rows=str(kickmix.Circuit.from_file(str(src))).splitlines()[23:]
    rng=np.random.default_rng(17093)
    full_n=sym.N
    xs=np.r_[np.arange(1,257,dtype=np.uint32),
             np.sort(rng.choice(np.arange(257,full_n+1,dtype=np.uint32),3584,replace=False))]
    old=sym.N,sym.ALL,sym.ONE
    sym.N=len(xs);sym.ALL=(1<<len(xs))-1;sym.ONE={frozenset():sym.ALL}
    try:
        c,d,w=coordinates(rows,xs)
        result,hits,states=schedule(c,d,w,2)
    finally:
        sym.N,sym.ALL,sym.ONE=old
    c,d,w=coordinates(rows)
    tested=[]
    for n,other,i,terms in hits:
        t=0
        signals=raw_state(n,w,d,c,other)
        for row in terms:
            v=sym.ALL
            for q in row:
                v&=signals[q]
            t^=v
        tested.append({"n":n,"live":other,"erase":i,"terms":terms,"errors":(t^c[i]).bit_count()})
    r={"half_paid_phase":result[0],"schedule":result[1],"states":states,"panel":len(xs),"basis_hits":tested}
    report.write_text(json.dumps(r,indent=2)+"\n",encoding="utf-8")
    print("result",result,"states",states,"basis candidates",len(hits),"all-domain",sum(h["errors"]==0 for h in tested),flush=True)

if __name__=="__main__":
    main()
