"""GF(4096) DQI CPU audit. Python 3.10+, no dependencies for main run.
Run from this folder with python audit.py > audit.json.
Optional --repo checks the pinned source files described in README.md (NumPy).
All polynomials are in ascending coefficient order.
"""
from collections import Counter
from functools import lru_cache
from pathlib import Path
from random import Random
from statistics import mean
import json, sys
EX,LG=[],[-1]*4096
x=1
for k in range(4095):
    assert LG[x]==-1
    EX.append(x)
    LG[x]=k
    x=x*2 ^ (0x1053 if x&2048 else 0)
assert x==1
EX*=2
def m(a,b):
    return EX[LG[a]+LG[b]] if a and b else 0
def inverse(a):
    assert a
    return EX[4095-LG[a]]
def trim(a):
    while a and a[-1]==0: a.pop()
    return a
def add(a,b):
    if len(a)<len(b): a,b=b,a
    z=a[:]
    for i,c in enumerate(b): z[i]^=c
    return trim(z)
def value(f,x):
    y=0
    for a in reversed(f): y=m(y,x)^a
    return y
def lin(f,t): # (X+t) f
    return add([0]+f,[m(t,c) for c in f])
def prod(roots):
    f=[1]
    for x in roots: f=lin(f,x)
    return f
def divide(f,x): # synthetic quotient, ignore remainder
    g=[0]*(len(f)-1)
    y=0
    for i in range(len(g)-1,-1,-1):
        y=g[i]=m(x,y)^f[i+1]
    return g
def moments(xs,es):
    s=[0]*70
    for x,e in zip(xs,es):
        for k in range(70):
            e=m(e,x)
            s[k]^=e
    return s
def transform(s,u): # polynomial part of u * sum S[k] X^(-k-1)
    y=[0]*(len(u)-1)
    for j in range(1,len(u)):
        for i in range(j): y[i]^=m(u[j],s[j-1-i])
    return trim(y)
def direct_n(xs,es,P,U):
    N=[]
    for x,e in zip(xs,es):
        c=m(m(x,e),value(U,x))
        N=add(N,[m(c,v) for v in divide(P,x)])
    return N
def amplitudes(P,N,U,xs): # oracle-side check, knows roots for validation only
    out=[]
    for x in xs:
        z=m(m(value(divide(P,x),x),value(U,x)),x)
        out.append(m(value(N,x),inverse(z)) if z else 0)
    return out
def phase(mask,es):
    return sum((a&b).bit_count() for a,b in zip(mask,es))%2

# Measured forward arithmetic. Constants/linear transformations use m.
# Ignore accidental numerical 0/1 operands optimistically, even in data paths.
C=Counter()
def variable(a,b,where):
    if a>1 and b>1: C[where]+=1
    return m(a,b)
@lru_cache(None)
def lagrange(n):
    p=prod(range(n))
    result=[]
    for i in range(n):
        q=divide(p,i)
        t=inverse(value(q,i))
        result.append([m(c,t) for c in q])
    return result
def convolution(a,b):
    if not a or not b: return []
    n=len(a)+len(b)-1
    z=[0]*n
    for x,l in enumerate(lagrange(n)):
        c=variable(value(a,x),value(b,x),'compose')
        for i,t in enumerate(l): z[i]^=m(c,t)
    return trim(z)
def rowdot(row,t,v):
    return variable(value(row[0],t),v[0],'residual') ^ variable(value(row[1],t),v[1],'residual')
def solve(nodes,shift,leaf,final):
    # Return a shifted Gröbner basis by binary splitting.
    if len(nodes)<=leaf:
        T=[[[1],[]],[[],[1]]]
        for x,v in nodes:
            r=[rowdot(row,x,v) for row in T]
            p=0 if (r[0] and (not r[1] or shift[0]<shift[1])) else 1
            assert r[p]
            q=p^1
            if r[q]:
                C['inv']+=int(r[p]!=1)
                c=variable(r[q],inverse(r[p]),'quotient')
                for i in range(2):
                    T[q][i]=add(T[q][i],[variable(c,b,'leaf_axpy') for b in T[p][i]])
            T[p]=[lin(a,x) for a in T[p]]
            shift[p]+=1
        return T
    h=len(nodes)//2
    A=solve(nodes[:h],shift,leaf,False)
    rem=[(x,[rowdot(row,x,v) for row in A]) for x,v in nodes[h:]]
    B=solve(rem,shift,leaf,final)
    # Only first row is needed in the last composition.
    return [[add(convolution(row[0],A[0][i]),convolution(row[1],A[1][i]))
             for i in range(2)] for row in (B[:1] if final else B)]
U=prod(range(70))
def decode(s,leaf):
    C.clear()
    f=transform(s,U)
    nodes=[(x,[value(f,x),1]) for x in range(70)]
    d=[0,1]
    D,N=solve(nodes,d,leaf,True)[0]
    assert d[0]<d[1] and D[-1]==1 and d[0]==len(D)-1
    return D,N,dict(C,products=sum(C.values())-C['inv'])

def fixtures():
    # Same sampling and mask order as #682 weighted888.py L124-145.
    rng=Random(202612110909)
    for i in range(128):
        xs=rng.sample(EX[:4095],i%36)
        if i==0: xs=[EX[117*j] for j in range(35)]
        es=[rng.randrange(1,4096) for _ in xs]
        masks=[rng.randrange(4096) for _ in range(4095)]
        yield 'broad',xs,es,[masks[LG[x]] for x in xs]
    rng=Random(671665)
    for i in range(128):
        xs=rng.sample(EX[:4095],35)
        es=[rng.randrange(1,4096) for _ in xs]
        yield 'w35',xs,es,[rng.randrange(4096) for _ in xs]

def main():
    out={'scope':'Classical GF(4096) experiments only. No KMB or verifier, no gate count.'}
    xs=[1]+list(range(70,104))
    a,b=[1]*35,[2]+[1]*34
    ma=[1]+[0]*34
    sa,sb=moments(xs,a),moments(xs,b)
    da,na,_=decode(sa,8)
    db,nb,_=decode(sb,8)
    assert da==db==prod(xs) and na==nb and na==direct_n(xs,a,da,U)
    assert all(x^y==3 for x,y in zip(sa,sb))
    assert transform(sa,da)!=transform(sb,db)
    assert phase(ma,a)!=phase(ma,b)
    out['counterexample']={'roots':xs,'e1':a,'e2':b,'mask_at_roots':ma,'S_xor':[x^y for x,y in zip(sa,sb)],
                            'same_D':da,'same_NU':na,'true_phase':[phase(ma,a),phase(ma,b)],
                            'all_35_anchors_min_extra_bits':(4095**35-1).bit_length()}
    if '--repo' in sys.argv:
        from inputs import balanced_pade_reference as bp, splice
        rows=splice.mask_rows()
        assert [i for i in range(4095) if not any(rows[12*i:12*i+12])]==[i for i in range(4095) if EX[i]<70]
        out['repo']={'mask_rows':len(rows),'empty_rows':sum(not row for row in rows),
                     'empty_first_word':not any(rows[:12]),'pade_pass':0}
    tests={'broad':Counter(),'w35':Counter()}
    counts={leaf:[] for leaf in (1,2,4,8,16,32,70)}
    for label,xs,es,mask in fixtures():
        t=tests[label]
        s=moments(xs,es)
        p=prod(xs)
        nu=direct_n(xs,es,p,U)
        d,n,c=decode(s,8)
        assert (d,n)==(p,nu)
        xn=transform(s,d)
        assert xn==direct_n(xs,es,p,[1])
        repaired=amplitudes(d,xn,[1],xs)
        assert repaired==es
        naive=amplitudes(d,n,U,xs)
        assert naive==[e if x>=70 else 0 for x,e in zip(xs,es)]
        if '--repo' in sys.argv:
            assert bp.moments(xs,es)==s
            bn,bd,_=bp.extract(s)
            assert bd[::-1]==d and ([0]*(len(xs)-len(bn))+bn[::-1])==xn
            out['repo']['pade_pass']+=1
        t.update(n=1,DN_match=1,anchor_hit=int(any(x<70 for x in xs)),
                 NU_phase_errors=int(phase(mask,naive)!=phase(mask,es)),
                 NU_amplitude_errors=int(naive!=es),
                 retained_S_recovery_errors=int(repaired!=es))
        if label=='w35':
            for leaf in counts:
                d2,n2,c2=decode(s,leaf) if leaf!=8 else (d,n,c)
                assert (d2,n2)==(p,nu)
                counts[leaf].append(c2)
    out['panels']=tests
    out['w35_forward_measured_by_leaf']={
        k:{'min':min(x['products'] for x in v),'max':max(x['products'] for x in v),
           'means':{metric:mean(x.get(metric,0) for x in v) for metric in
                    ['products','inv','quotient','residual','leaf_axpy','compose']}}
        for k,v in counts.items()}
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    main()
