"""Frobenius inverse-trace erasure using a classical 6-bit exponent.
Derived from Syed Asad Ali's scalar_inverse_phase.py (Apache-2.0) and
research/889q-live-inverse-frame-20261210 shared.py. Research only.
All logarithms are of measured classical mask coefficients, not quantum values.
"""
from functools import lru_cache

GATES=((27,28),(32,50),(89,127),(228,273),(146,293),(26,843))
OUTPUT=3100
MOD=0x43

def bits(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b

def xor(xs):
    z=0
    for x in xs:z^=x
    return z

def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        a<<=1;b>>=1
        if a&64:a^=MOD
    return z

def pw(a,e):
    z=1
    while e:
        if e&1:z=mul(z,a)
        a=mul(a,a);e>>=1
    return z

def tr(a):
    z=0
    for _ in range(6):z^=a;a=mul(a,a)
    assert z in (0,1);return z

def truth(a):
    z=a
    for j,(l,r) in enumerate(GATES):z|=(((l&z).bit_count()&1)*((r&z).bit_count()&1))<<(j+6)
    return (z&OUTPUT).bit_count()&1

def rows(columns):return [sum(((x>>j)&1)<<i for i,x in enumerate(columns)) for j in range(6)]

def linear(rows):
    r=list(rows);gs=[]
    for j in range(6):
        i=next(i for i in range(j,6) if r[i]>>j&1)
        if i!=j:r[i],r[j]=r[j],r[i];gs.append((34,i,j))
        for i in range(6):
            if i!=j and r[i]>>j&1:r[i]^=r[j];gs.append((33,j,i))
    assert r==[1<<i for i in range(6)]
    return gs[::-1]

@lru_cache(None)
def build(f):
    # 197 is a root of t^6+t+1 in the GF4096 polynomial basis 0x1053.
    powf=getattr(f,'powf',None) or f.power
    root=197;assert xor(powf(root,i) for i in bits(MOD))==0
    basis=[powf(root,i) for i in range(6)]
    coords={xor(basis[i] for i in bits(v)):v for v in range(64)}
    cols=[coords[x] for x in f.B64];mu_basis=[next(m for m in range(64) if all(tr(mul(m,x))==(j==i) for j,x in enumerate(cols))) for i in range(6)]
    g=next(x for x in range(2,64) if len({pw(x,j) for j in range(63)})==63)
    logs={pw(g,j):j for j in range(63)}
    exponents=[logs[xor(mu_basis[i] for i in bits(m))] if m else 0 for m in range(64)]
    for a in range(64):
        assert truth(a)==tr(pw(a,62))
        x=xor(basis[i] for i in bits(a));v=f.C64[powf(x,62)]
        for m in range(64):
            actual=truth(mul(a,pw(g,-exponents[m]%63))) if m else 0
            assert actual==((v&m).bit_count()&1)
    anf=exponents[:]
    for j in range(6):
        for m in range(64):
            if m>>j&1:anf[m]^=anf[m^(1<<j)]
    assert anf[0]==0
    maps=[linear(rows([mul(1<<i,pw(g,-(1<<j)%63)) for i in range(6)])) for j in range(6)]
    return linear(rows(cols)),anf,maps

def erase_inverse_trace(c,n64,coins,J,f):
    """Repay HMR of J=inv0(n64) in 4 static paid; J has just been reset.
    Norm n64 remains live. No added quantum lines: use four cleared J bits
    as AND workspace and two existing tmp lines for affine forms.
    """
    base,anf,maps=build(f)
    def alloc():
        b=c.c;c.c+=1;return b
    def scope(k):c.emit(129,k=k)
    def end():c.emit(1)
    def lc(gs,rev=False):
        for t,i,j in (reversed(gs) if rev else gs):c.emit(t,n64[i],n64[j])
    # Compute classical monomials in the six measurement coins and log(mu)
    # using the ANF. These operations do not spend CCX or CCZ.
    mon={1<<i:coin for i,coin in enumerate(coins)}
    for mask in range(1,64):
        if mask in mon:continue
        p=mask&-mask;b=alloc();mon[mask]=b
        c.emit(64,m=b);scope(mon[mask^p]);c.emit(193,m=b,k=mon[p]);end()
    log=[alloc() for _ in range(6)]
    for b in log:c.emit(64,m=b)
    for mask in range(1,64):
        for j in bits(anf[mask]):c.emit(194,m=log[j],k=mon[mask])
    active=alloc();c.emit(64,m=active)
    for b in coins:c.emit(193,m=active,k=b)
    # The six constant multipliers are Frobenius powers of g^-1.
    lc(base)
    for b,gs in zip(log,maps):scope(b);lc(gs);end()
    scope(active)
    t0,t1,_=c.tmp;sig=list(n64);debt=[]
    def form(mask,t):c.form(xor(1<<sig[i] for i in bits(mask)),t)
    for j,(l,r) in enumerate(GATES[:4]):
        form(l,t0);form(r,t1);c.ccx(t0,t1,J[j]);form(r,t1);form(l,t0);debt.append((l,r,J[j]));sig.append(J[j])
    assert OUTPUT>>10==3
    for l,r in GATES[4:]:
        form(l,t0);form(r,t1);c.emit(32,t0,t1);form(r,t1);form(l,t0)
    for i in bits(OUTPUT&1023):c.emit(16,sig[i])
    for l,r,t in reversed(debt):
        m=c.hmr(t);form(l,t0);form(r,t1);c.cz(t0,t1,m);form(r,t1);form(l,t0)
    end()
    for b,gs in reversed(list(zip(log,maps))):scope(b);lc(gs,True);end()
    lc(base,True)
