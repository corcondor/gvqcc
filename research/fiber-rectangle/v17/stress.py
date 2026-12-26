"""Reproducible cross-checks of the integer reduction and cubic rate formula."""
from random import Random
from fractions import Fraction as F
from itertools import product
from math import comb
from hrit import analyze,dot,transpose,mm,smith


def systems():
    rng=Random(1701)
    count=0
    for _ in range(90):
        n=rng.randrange(1,5);l=rng.randrange(4);t=rng.randrange(4);m=rng.randrange(2,6)
        B=[[rng.randrange(-4,5) for i in range(n)]for j in range(l)]
        if n>1 and rng.randrange(2):
            for row in B:row[-1]=sum(row[:-1])
        db,_,V,_=smith(B,n);k=n-len(db)
        D=mm([r[n-k:] for r in V],[[rng.randrange(-3,4) for i in range(t)] for j in range(k)]) if k else [[0]*t for _ in range(n)]
        d=analyze(B,D,m);groups={};calib=set()
        gauge={tuple(dot(a,c)%m for c in transpose(B)) if l else (0,)*n for a in product(range(m),repeat=l)}
        for f in product(range(m),repeat=n):
            b=tuple(dot(f,c)%m for c in transpose(D));groups[b]=groups.get(b,0)+1
            extra=tuple(dot(f,c)%m for c in d['extra_balanced'])
            residue=tuple(dot(f,r['column'])%r['read_mod'] for r in d['residues'])
            calib.add((b,extra,residue))
        assert len(gauge)*len(calib)==m**n
        for b in product(range(m),repeat=t):
            v=analyze(B,D,m,b);count+=1
            assert v['feasible']==(b in groups)
            if b in groups:assert groups[b]==len(gauge)*d['classes_per_feasible_reading']
    print('Random integer systems: 90; readings checked against exhaustive data:',count)


def series(p,N):
    q=F(1,p);c=int(p==2); ans=[]
    for e in range(N+1):
        # Coefficients of G(t) = E[1_{min=0} t^(c+sum v_i)].
        def G(j):
            i=j-c
            if i<0:return 0
            return (comb(i+2,2)-(comb(i-1,2) if i>=3 else 0))*q**i*(1-q)**3
        a=q**3*(ans[-1] if e else 1)+q**(2*e)*(1-q**3-(1-q)*sum(G(j)*sum(q**s for s in range(e-j)) for j in range(e)))
        prob=[(1-q)*q**v for v in range(e)]+[q**e]
        # Independently sum finite, capped valuation strata using all minors.
        expected=0
        for x,y,z in product(range(e+1),repeat=3):
            m=min(x,y,z);u=c+x+y+z-2*m
            expected+=prob[x]*prob[y]*prob[z]*q**(2*(e-m)+max(0,e-u))
        assert a==expected
        ans.append(a)
    if p==2:assert ans[:4]==[F(1),F(11,32),F(3,32),F(23,1024)]
    print('p =',p,'generating series vs capped valuation sums through e =',N,': OK')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    systems()
    for p in (2,3,5):series(p,12)
