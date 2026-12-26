"""Triangular erasure for ANGLE Bank 0, with a three-dimensional correction.

The first 12 vectors are constant 1 and the 11 address bits. All operations
are written in KickMix syntax. The correction uses b1,b2,b3 as fresh bits and
overwrites b0. It never allocates a qubit.
"""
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
    assert not r, 'p1 must be available after the last three measurements'
    flags=[]
    for flag,t in enumerate((P&x&y,P&x&z,(full^P)&x&y&z),1):
        r,m=add(B,t,0,False)
        if not r and put(m,t):flags.append(flag)
    assert len(A)==n,('residual correction not in target',len(A),n)
    return Y,recipe,start,pmask,flags

def generate(L_cur,W,P,x,y,z):
    n=len(L_cur)
    W=W[:n]
    assert len(set(W))==len(W)==n and W[0] is None
    assert all(0<=j<128 for j in W[1:])
    Y,recipe,start,pmask,flags=decompose(L_cur,P,x,y,z)
    out=[]
    def q(i):return 'q'+str(W[i])
    def cx(i,j):return f'CX {q(i)} {q(j)}' if i else f'X {q(j)}'
    def change(R):
        ops=[]
        def row(i,j):
            R[j]^=R[i];ops.append(cx(i,j))
        for i in range(12,n):
            if not R[i]>>i&1:
                row(next(j for j in range(i+1,n)if R[j]>>i&1),i)
            for j in range(12,n):
                if i!=j and R[j]>>i&1:row(i,j)
        for i in range(12,n):
            out.extend(cx(j,i) for j in bits(R[i]^(1<<i)))
        out.extend(reversed(ops))
    change(Y[:])
    def erase(j,flag):
        out.append(f'HMR {q(j)} b{flag}')
        for i,k in recipe[j-12]:
            assert i<k<j
            out.append((f'CZ {q(i)} {q(k)}' if i else f'Z {q(k)}')+f' if b{flag}')
    assert flags==[1,2,3]
    # C and B are measured before A.  Keep A for the c=1 branch.
    erase(n-1,3)
    erase(n-2,2)
    X,T,Z=[q(L_cur[:12].index(v)) for v in (x,y,z)]
    p=next(t for t in bits(pmask) if t>=12)
    pp=q(p);w=q(n-1)
    seq=[cx(t,p) for t in bits(pmask^(1<<p))]
    out.append('PUSH_CONDITION if b3')
    # w=xy. The remaining wire A equals Pxy plus a known quadratic.
    # Fit C=(1+P)xyz as a quadratic over the stable wires together with A,w.
    out.append(f'CCX {X} {T} {w}')
    avail=list(range(start+1))+[n-1]
    values=[combine(L_cur,m) for m in Y]
    values[-1]=x&y
    B={};pairs=[]
    for j in avail:
        for i in avail:
            if i>=j:break
            if add(B,values[i]&values[j],1<<len(pairs))[0]:
                pairs.append((i,j))
    r,m=add(B,(P^L_cur[0])&x&y&z,0,False)
    assert not r, 'joint closure needs an xy pivot'
    for idx in bits(m):
        i,j=pairs[idx];out.append(f'CZ {q(i)} {q(j)}' if i else f'Z {q(j)}')
    out.append('POP_CONDITION')
    erase(start,1)
    out.extend(seq)
    out.extend(['PUSH_CONDITION if b3',
        f'CZ {pp} {w} if b1',
        f'HMR {w} b0',f'CZ {X} {T} if b0',
        f'CCZ {pp} {X} {Z} if b2','POP_CONDITION'])
    # c=0 leaves one factored cubic phase Px(ay+bz).
    out.extend(['BIT_INVERT b3','PUSH_CONDITION if b3',
        'PUSH_CONDITION if b2',f'CX {T} {Z} if b1',f'CCZ {pp} {X} {Z}',f'CX {T} {Z} if b1','POP_CONDITION',
        'BIT_INVERT b2','PUSH_CONDITION if b2',f'CCZ {pp} {X} {T} if b1','POP_CONDITION',
        'BIT_INVERT b2','POP_CONDITION','BIT_INVERT b3'])
    out.extend(reversed(seq))
    for j in range(start-1,11,-1):erase(j,0)
    return out
