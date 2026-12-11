"""Packed reverse-Pade CPU experiment. No oracle calls for input-dependent control.
The Python program records the size of the mathematical state after every
step, not Python peak memory and not a width for a reversible circuit.
"""
from collections import Counter
from pathlib import Path
from random import Random
from statistics import mean
import hashlib,json,sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'dqi'),str(ROOT/'next/root'),str(ROOT/'inputs/runtime_native'),str(ROOT/'inputs/official_verifiers/dqi')]
import audit as a
from audit import m,inverse,moments,prod,trim,value,divide
from bezout_pair import divrem
from simple import bm

def reciprocal(t,j,counts):
    # The constant coefficient at position j is implicit 1. It is physically
    # occupied by a nonzero, untouched scale word. Over characteristic two,
    # factor the series into (1+c_i z^i), then integrate inverse factors.
    n=len(t)-1-j
    counts['reciprocal_square']+=n//2
    counts['reciprocal_mul']+=2*(n//2)*(n-n//2-1)
    for i in range(1,n//2+1):
        c=t[j+i]
        for k in range(j+2*i+1,len(t)):
            t[k]^=m(c,t[k-i])
    for i in range(n//2,0,-1):
        c=t[j+i]
        for k in range(j+2*i,len(t)):
            t[k]^=m(c,t[k-i])

def forward(s,raw=False):
    assert len(s)==70
    t=s[::-1]
    n=0
    counts=Counter({'normalization_mul':0,'reciprocal_mul':0,'lift_mul':0,'final_mul':0,'reciprocal_square':0,'inverses':0,'steps':0})
    while any(t[2*n:]):
        base=2*n
        j=next(j for j in range(base,70) if t[j])
        d=j-base+1
        assert n+d<=35
        a0=t[j]
        ai=inverse(a0)
        for k in range(j+1,70):t[k]=m(t[k],ai)
        counts['normalization_mul']+=69-j
        counts['inverses']+=1
        reciprocal(t,j,counts)
        # The next record is [0^(d-1), a0, reverse(h_low)].
        # Multiply the normalized row by [[h,1/g],[g,0]].
        P=t[:n]
        E=t[n:base]
        prev=next((i for i in range(n-1,-1,-1) if E[i]),None)
        assert (prev is None)==(n==0)
        if n:
            g=m(a0,inverse(E[prev]))
            counts['inverses']+=1
            counts['lift_mul']+=1+prev
            E[:prev]=[m(g,x) for x in E[:prev]]
            E[prev]=a0
        else:g=a0
        # Assemble the lower part of h*P + g*E in n+d words.
        D=E+t[j+1:j+1+d][::-1]
        for k in range(d):
            c=D[n+k]
            for i in range(n):D[i+k]^=m(c,P[i])
        for i in range(n):D[i+d]^=P[i]
        ig=inverse(g)
        counts['inverses']+=1
        counts['lift_mul']+=n*d+n
        B=[m(ig,x) for x in P]+[ig]+[0]*(d-1)
        n+=d
        t[:2*n]=D+B
        counts['steps']+=1
        assert len(t)==70
    if raw:return t[:n]+[1],t[n:2*n]
    if n:
        P=t[:n]+[1];E=t[n:2*n]+[0];z=P[0];zi=inverse(z)
        D=[m(zi,x) for x in P[:0:-1]]
        B=[E[0]]+[m(z,E[i])^m(E[0],P[i]) for i in range(n-1,0,-1)]
        counts['inverses']+=1
        counts['final_mul']+=3*(n-1)
        t=[0]*(35-n)+D+[0]*(35-n)+B
    assert len(t)==70
    counts['total_mul']=sum(v for k,v in counts.items() if k.endswith('_mul'))
    return t,dict(counts)

def backward(words):
    # All step lengths and scales are recomputed from the encoded state.
    t=words[:]
    h=next((i for i in range(35) if t[i]),35)
    n=35-h
    if not n:
        assert not any(t)
        return t
    z=inverse(t[h]);E0=t[35+h]
    P=[z]+[m(z,x) for x in t[h+1:35][::-1]]
    E=[E0]+[m(t[h],t[70-i])^m(E0,t[35-i]) for i in range(1,n)]
    t=P+E+[0]*(70-2*n)
    # Descend the last quotient first. Rebuild its active series immediately.
    while n:
        D=t[:n];B=t[n:2*n]
        k=max(i for i,x in enumerate(B) if x)
        d=n-k
        g=inverse(B[k]);P=[m(g,x) for x in B[:k]]
        for i in range(k):D[i+d]^=P[i]
        for j in range(d-1,-1,-1):
            c=D[k+j]
            for i in range(k):D[i+j]^=m(c,P[i])
        a0=next((c for c in D[:k][::-1] if c),g)
        E=[m(x,B[k]) for x in D[:k]]
        t[:2*n]=P+E+[0]*(d-1)+[a0]+D[k:][::-1]
        j=2*k+d-1
        reciprocal(t,j,Counter())
        for i in range(j+1,70):t[i]=m(t[i],a0)
        n=k
        assert len(t)==70
    return t[::-1]

def projective(s,xs,es):
    P,E=forward(s,raw=True)
    w=len(P)-1
    assert w==len(xs)
    z=P[0];zi=inverse(z)
    p=[1]+[m(zi,x) for x in P[1:]]
    b=[m(z,x) for x in E]
    # 840 bits, implicit 1 in p, no width assessment for any circuit.
    packed=p[1:]+[0]*(35-w)+b+[0]*(35-w)
    assert len(packed)==70
    pp=trim([1]+packed[:35]);bb=trim(packed[35:])
    assert pp==p and [m(x,inverse(pp[-1])) for x in pp]==P
    assert trim([m(x,pp[-1]) for x in bb])==trim(E)
    for x,e in zip(xs,es):
        y=inverse(x)
        assert value(pp,y)==0
        assert m(m(value(bb,y),value(divide(pp,y),y)),e)==a.EX[(70*a.LG[y])%4095]

def check(s,expected=None):
    t,cost=forward(s)
    assert backward(t)==s
    D,C,_=bm(s)
    assert t[:35]+[1]==D and trim(t[35:])==C
    h=next(i for i,t0 in enumerate(D) if t0)
    if expected is not None:
        roots,es=expected
        projective(s,roots,es)
        assert D==[0]*h+prod(roots)
        for x,e in zip(roots,es):
            assert m(e,m(m(x,x),m(value(divide(D,x),x),value(C,x))))==1
    # Optional canonical projection, used only for digest comparison.
    c=divrem(C,D[h:])[1]
    canonical=t[:35]+c+[0]*(35-len(c))
    return t,cost,canonical

def summarize(records):
    return {k:dict(mean=mean(x[k] for x in records),min=min(x[k] for x in records),max=max(x[k] for x in records)) for k in records[0]}

def wire(t):
    return sum(x<<(12*i) for i,x in enumerate(t)).to_bytes(105,'little')

def run(standalone):
    # Every possible input valuation at every allowed weight is forced.
    rng=Random(20261213);stats=[];count=Counter()
    for w in range(36):
        for v in range(max(1,w)):
            roots=rng.sample(range(1,4096),w)
            # The reversed series has numerator X^(w-1-v).
            roots_inv=list(map(inverse,roots))
            p=prod(roots_inv)
            es=[m(a.EX[(a.LG[y]*(w-1-v))%4095],inverse(m(a.EX[(71*a.LG[x])%4095],m(y,value(divide(p,y),y))))) for x,y in zip(roots,roots_inv)]
            s=moments(roots,es)
            assert not w or (s[-v-1]!=0 and not any(s[70-v:]))
            t,c,c0=check(s,(roots,es));stats.append(c)
            count.update(tests=1,restored=1,matching_bm=1,roots=len(roots),differs_from_reduced=int(t!=c0))
    out=dict(scope='CPU, no KMB or score. GF multiplication slots per forward pass, including data-dependent 0 and 1. Inverses, linear squares, inverse path, tests and controls separate.',payload_bits=840,
          structured=dict(seed=20261213,counts=count,forward=summarize(stats),projective_identity_all_roots=True))
    if standalone:return out
    import numpy as np
    from official_panel import km,vd,sha
    from mask_kmb import powers_eval,EXA
    spec=vd.ProblemSpecDQI.benchmark_instance()
    tables=vd.FieldTables(km.GF2Field(12));assert tables.antilog.tolist()==a.EX[:4095]
    rng=np.random.default_rng(20261212)
    stats=[];count=Counter();reduced=hashlib.sha256();raw=hashlib.sha256()
    for block in range(4):
        S,M,Y=vd.sample_shots(spec,tables,rng,256)
        for si,mask,target in zip(S,M,Y):
            s=si.tolist()
            t,cost,c0=check(s)
            stats.append(cost);reduced.update(wire(c0));raw.update(wire(t))
            D=t[:35]+[1]; C=t[35:]
            xs=EXA[:4095][powers_eval(D,EXA[:4095])==0].tolist()
            es=[inverse(m(m(x,x),m(value(divide(D,x),x),value(C,x)))) for x in xs]
            projective(s,xs,es)
            ph=a.phase([int(mask[a.LG[x]]) for x in xs],es)
            assert moments(xs,es)==s and ph==target
            count.update(shots=1,restored=1,matching_bm=1,phase_errors=int(ph!=target),roots=len(xs),differs_from_reduced=int(t!=c0))
    out['panel']=dict(seed=20261212,batch=256,counts=count,forward=summarize(stats),projective_identity_all_roots=True,
        padded_sha256=raw.hexdigest(),canonical_sha256=reduced.hexdigest(),verifier_sha256=sha(vd))
    return out
if __name__=='__main__':print(json.dumps(run('--standalone' in sys.argv),indent=2))
