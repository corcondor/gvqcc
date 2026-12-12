"""Width-four scheduler for two parallel residual products, Python 3 standard library.
stdin: d P1...P5 a b c e 0, decimal. stdout: candidate triples for hold.cpp.
Optional --plans FILE writes one schedule per terminal space as JSON lines.
A truth table maps 6-bit input x to bit x. Full gate masks use bits 0..5 for
inputs, 6..12 for P1..P7, 13 for the constant, 14 for P8, 15 for selector.
Live-space masks use bits 0..7 only, indicating P1..P8 respectively.
"""
import argparse
import json
import sys
from functools import lru_cache
from itertools import combinations_with_replacement

F = 0x5fa07e85e85e0785e1e1e1871c719ccc
ONE = (1<<64)-1
X = tuple(sum(((i>>j)&1)<<i for i in range(64)) for j in range(6))

def span(V):
    z=[0]
    for x in V:
        z += [x^y for y in z]
    return z

def red(V,x):
    for v in V:
        x=min(x,x^v)
    return x

def basis(values):
    b=[]
    for x in values:
        x=red(b,x)
        if x:
            b=sorted([min(y,y^x) for y in b]+[x],reverse=True)
    return tuple(b)

def quadratic(V):
    return basis(x&y for x,y in combinations_with_replacement((ONE,)+X+tuple(V),2))

def solve(B,t):
    """Return a particular solution and a basis of the kernel."""
    rows={}
    dep=[]
    for i,v in enumerate(B):
        z=1<<i
        while v and (k:=v.bit_length()) in rows:
            w,r=rows[k]
            v^=w
            z^=r
        if v:rows[v.bit_length()]=v,z
        else:dep.append(z)
    y=0
    while t:
        if t.bit_length() not in rows:return None,dep
        x,r=rows[t.bit_length()]
        y^=r
        t^=x
    return y,dep

def recover(G):
    """Decode one AND presentation of each normalized prefix coordinate."""
    V=span(X+G)
    for i,p in enumerate(G):
        B=X+G[:i]
        for a in range(1,32<<i):
            z,_=solve(B+(ONE,)+tuple(V[a]&x for x in B),p)
            if z is not None:
                b=z>>(7+i)
                m,_=solve(X+G+(ONE,),V[a]&V[b])
                yield a,b,(m&2047)|((m>>11)<<13)
                break
        else:raise ValueError('prefix is not triangular')

def cuts(U):
    if len(U)<4:
        yield U,0
        return
    for i,t in enumerate(U):
        for z in range(1<<i):
            yield tuple(u^(t if z>>j&1 else 0) for j,u in enumerate(U) if j!=i),t

def schedules(line):
    d,*g,a,b,c,e,kind=map(int,line.split())
    assert 0<d<128 and len(g)==5 and kind==0
    G=tuple(g)
    V=span(X+G)
    P=G+(V[a]&V[b],V[c]&V[e])
    T=span(P)
    H=list(recover(G))+[(a,b,2048),(c,e,4096)]
    k=d.bit_length()-1
    A=D=0
    for j in range(64):
        x=j+((j>>k)<<k)
        A|=((F>>x)&1)<<j
        D|=(((F>>x)^(F>>(x^d)))&1)<<j
    Y=X+P
    dm,_=solve(Y+(ONE,),D)
    r,ker=solve(Y+(ONE,)+tuple(v&D for v in Y),A)
    assert dm is not None and r is not None
    @lru_cache(None)
    def free(W,t):
        return t<128 and not red(quadratic(T[u] for u in W if u<128),T[t])
    seen=set()
    opts=[]
    for z in span(ker):
        shift=(r^z)>>14
        out=((r^z)&16383)|16384
        opts.append((basis(((dm>>6)&127,shift>>6)),out,shift))
    for _,out,shift in sorted(opts):
        om=((out>>6)&127)|128
        gates=H+[(dm,32768|shift,16384)]
        # K is the span of all generated directions. U is the live subspace.
        S={((),()):[]}
        for step in range(8):
            new={}
            for (K,U),path in S.items():
                for W,t in cuts(U):
                    for gate in gates:
                        l,h,p=gate
                        q=((p>>6)&127)|((p>>7)&128)
                        if not red(K,q):continue
                        if red(W,(l>>6)&127) or red(W,(h>>6)&127):continue
                        for erase in ([False,True] if t and free(W,t) else [False]):
                            N=basis(W+(q^(0 if erase else t),))
                            if step==7 and red(N,om):continue
                            key=(basis(K+(q,)),N)
                            new.setdefault(key,path+[(gate,W,t,erase,N)])
            S=new
        for (_,U),path in S.items():
            W=U[1:]
            if W in seen:continue
            seen.add(W)
            yield dict(P=P,steps=path,final=(W,om),delta=dm,shift=shift,output=out)

def jobs(line,plans=None):
    d=int(line.split()[0])
    for witness in schedules(line):
        if plans:plans.write(json.dumps(witness)+'\n')
        W=witness['final'][0]
        U=tuple(span(witness['P'])[i] for i in W)
        T=span(U)
        # Keep the last direction a live until c and b have both been paid.
        # Changing b by a or c by a,b is free while they remain available.
        for i in range(1,8):
            for j in range(1,8):
                if j==i or j^i<j:continue
                k=next(k for k in range(1,8) if k not in (i,j,i^j))
                free=int(not red(quadratic([T[i],T[j]]),T[k]))
                print(T[i],T[j],T[k],free,i,j,k,'T',d,*U,*W,line.strip())

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plans')
    args=parser.parse_args()
    fp=open(args.plans,'w') if args.plans else None
    try:
        for line in sys.stdin:
            if line.strip():jobs(line,fp)
    finally:
        if fp:fp.close()
