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
    assert flags in ([1,2,3], [2,3], [1,3], [3]), f"unsupported flags={flags}"
    import json
    from pathlib import Path
    for j in range(n-1,start-1,-1):
        erase(j,flags[j-start])
    F=[combine(L_cur,m) for m in Y[:start]]
    Q={};pairs=[]
    for j,v in enumerate(F):
        for i,u in enumerate(F[:j]):
            if add(Q,u&v,1<<len(pairs))[0]:
                pairs.append((i,j))
    forms=json.loads(Path(__file__).with_name('hits.json').read_text())
    X=F.index(x)
    def ccz(h,k):
        assert not (h|k)&(1<<X)
        r=next(i for i in bits(h)if i)
        seq=[cx(i,r) for i in bits(h^(1<<r))]
        if (k>>r)&1:k^=h^(1<<r)
        s=next(i for i in bits(k)if i and i!=r)
        seq.extend(cx(i,s)for i in bits(k^(1<<s)))
        out.extend(seq);out.append(f'CCZ {q(X)} {q(r)} {q(s)}');out.extend(reversed(seq))
    def emit_q(phase, h, k):
        phase ^= x & combine(F, h) & combine(F, k)
        r, u = add(Q, phase, 0, False)
        assert r == 0
        for idx in bits(u):
            i, j = pairs[idx]
            out.append(f'CZ {q(i)} {q(j)}' if i else f'Z {q(j)}')
        ccz(h, k)

    if flags == [3]:
        h, k = forms['1']
        out.append('PUSH_CONDITION if b3')
        emit_q((P ^ F[0]) & x & y & z, h, k)
        out.append('POP_CONDITION')
    elif flags in ([2, 3], [1, 3]):
        other_flag = flags[0]
        other_vec = (P & x & z) if other_flag == 2 else (P & x & y)
        other_q = q(F.index(z if other_flag == 2 else y))
        out.append('PUSH_CONDITION if b3')
        for mask in range(2):
            h, k = forms[str(2 | mask)]
            phase = ((P ^ F[0]) & x & y & z) ^ (other_vec if mask else 0)
            if not mask: out.append(f'BIT_INVERT b{other_flag}')
            out.append(f'PUSH_CONDITION if b{other_flag}')
            emit_q(phase, h, k)
            out.append('POP_CONDITION')
            if not mask: out.append(f'BIT_INVERT b{other_flag}')
        out.append('POP_CONDITION')
        out.append('BIT_INVERT b3')
        out.append('PUSH_CONDITION if b3')
        p = next((t for t in bits(pmask) if t >= 12), next(bits(pmask)))
        seq = [cx(t, p) for t in bits(pmask ^ (1 << p))]
        out.extend(seq)
        out.extend([f'PUSH_CONDITION if b{other_flag}', f'CCZ {q(p)} {q(X)} {other_q}', 'POP_CONDITION'])
        out.extend(reversed(seq))
        out.extend(['POP_CONDITION', 'BIT_INVERT b3'])
    else:  # flags == [1, 2, 3]
        out.append('PUSH_CONDITION if b3')
        for mask in range(4):
            h, k = forms[str(4 | mask)]
            phase = (P ^ F[0]) & x & y & z
            if mask & 1: phase ^= P & x & y
            if mask & 2: phase ^= P & x & z
            flips = [f'BIT_INVERT b{i+1}' for i in range(2) if not mask >> i & 1]
            out.extend(flips)
            out.extend(['PUSH_CONDITION if b1', 'PUSH_CONDITION if b2'])
            emit_q(phase, h, k)
            out.extend(['POP_CONDITION', 'POP_CONDITION'])
            out.extend(reversed(flips))
        out.append('POP_CONDITION')
        out.append('BIT_INVERT b3')
        out.append('PUSH_CONDITION if b3')
        p = next((t for t in bits(pmask) if t >= 12), next(bits(pmask)))
        seq = [cx(t, p) for t in bits(pmask ^ (1 << p))]
        out.extend(seq)
        Xq, Tq, Zq = [q(F.index(v)) for v in (x, y, z)]
        pp = q(p)
        out.extend(['PUSH_CONDITION if b2', f'CX {Tq} {Zq} if b1', f'CCZ {pp} {Xq} {Zq}', f'CX {Tq} {Zq} if b1', 'POP_CONDITION',
            'BIT_INVERT b2', 'PUSH_CONDITION if b2', f'CCZ {pp} {Xq} {Tq} if b1', 'POP_CONDITION',
            'BIT_INVERT b2'])
        out.extend(reversed(seq))
        out.extend(['POP_CONDITION', 'BIT_INVERT b3'])
    for j in range(start-1, 11, -1): erase(j, 0)
    return out
