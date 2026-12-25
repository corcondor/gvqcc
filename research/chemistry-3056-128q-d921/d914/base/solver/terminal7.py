"""Triangular erasure for ANGLE Bank 0, supporting 1D (0.500p), 2D (0.750p), and 3D (0.875p) phase correction."""
def bits(t):
    while t:
        w = t & -t
        yield w.bit_length()-1
        t ^= w

def combine(L,m):
    v=0
    for j in bits(m):v ^= L[j]
    return v

def add(B,x,m=0,install=True):
    while x:
        j=x.bit_length()-1
        if j not in B:
            if install:B[j]=x,m
            break
        y,z=B[j]; x ^= y; m ^= z
    return x,m

def decompose(L,P,x,y,z):
    n=len(L)
    B={};C={}
    for i,v in enumerate(L):assert add(B,v,1<<i)[0]
    full=L[0]
    assert full==(1<<1219)-1
    Y=[1<<j for j in range(12)]
    A=L[:12]
    for m in Y:add(C,m)
    prod=[];recipe=[]
    lo=(1<<n)-1
    def put(m,extra,term=None):
        if add(C,m&lo)[0]:
            use=[prod[j] for j in bits(m>>n)]
            if term:use.append(term)
            val=combine(L,m&lo)
            check=extra
            for i,j in use:check ^= A[i]&A[j]
            assert val==check
            A.append(val);Y.append(m&lo);recipe.append(use)
            return True
    j=1
    while j<len(A) and len(A)<n:
        for i in range(j):
            w=1<<(n+len(prod))
            r,m=add(B,A[i]&A[j],w)
            if r:prod.append((i,j))
            else:put(m^w,0,(i,j))
        j+=1
    start=len(A)
    assert n-start<=3, ('insufficient quadratic closure',start,n)
    cert={}
    for i,v in enumerate(A):add(cert,v,1<<i)
    r,pmask=add(cert,P,0,False)
    assert not r, 'p1 must be available after the last measurements'
    flags=[]
    for flag,t in enumerate((P&x&y,P&x&z,(full^P)&x&y&z),1):
        r,m=add(B,t,0,False)
        if not r and put(m,t):flags.append(flag)
    assert len(A)==n,('residual correction not in target',len(A),n)
    return Y,recipe,start,pmask,flags

