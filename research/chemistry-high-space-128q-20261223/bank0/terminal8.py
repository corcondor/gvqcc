"""Erase the 93-dimensional terminal. Use q127 for conditional P after
all mixed gates. Measure low and high directions in independent batches.
The special low triple is given in the fixed coordinates of the old cut.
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
    defects=[]
    j=1
    while len(A)<90:
        while j<len(A):
            for i in range(j):
                w=1<<(n+len(prod))
                r,m=add(B,A[i]&A[j],w)
                if r:prod.append((i,j))
                else:put(m^w,0,(i,j))
            j+=1
        if len(A)>=90:break
        D=B.copy()
        extra=[]
        for i,v in enumerate(A):
            w=1<<(n+len(prod)+len(extra))
            r,m=add(D,v&P,w)
            if r:extra.append((i,-1))
            elif add(C,m&lo,0,False)[0]:
                defects.append(len(A))
                use=[(i,-1)]+[(prod+extra)[h] for h in bits((m^w)>>n)]
                assert add(C,m&lo)[0]
                value=combine(L,m&lo)
                check=0
                for p,q in use:check^=A[p]&(P if q==-1 else A[q])
                assert value==check
                A.append(value);Y.append(m&lo);recipe.append(use)
                break
        else:raise AssertionError("stuck")
    start=len(A)
    print('defects',defects,'start',start)
    assert len(defects)<=6 and start==90
    return Y,recipe,start,defects,[]

def generate(L_cur,W,P,x,y,z):
    n=len(L_cur)
    W=W[:n]
    assert len(set(W))==len(W)==n and W[0] is None
    assert all(0<=j<128 for j in W[1:])
    Y,recipe,start,defects,flags=decompose(L_cur,P,x,y,z)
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
    import json
    from pathlib import Path
    F=[combine(L_cur,m) for m in Y[:start]]
    forms=json.loads(Path(__file__).with_name('sol8.json').read_text())
    baseline=json.loads(Path(__file__).with_name('cut.json').read_text())
    from terminal7 import decompose as orig
    LY=baseline[0]
    YY,_,nn,_,_=orig(LY,P,x,y,z)
    extra=[combine(LY,v)for v in YY[nn:]]
    FB={};LB={}
    for j,v in enumerate(F):add(FB,v,1<<j)
    for j,v in enumerate(L_cur):add(LB,v,1<<j)
    for val in extra:
        r,m=add(LB,val,0,False);assert not r
        Y.append(m)
    assert len(Y)==n
    change(Y[:])
    for h in range(3):out.append(f'HMR {q(start+h)} b{h+1}')
    Q={};pairs=[]
    for j,v in enumerate(F):
        for i,u in enumerate(F[:j]):
            if add(Q,u&v,1<<len(pairs))[0]:
                pairs.append((i,j))
    X=F.index(x)
    # Implement a CCZ on x and two independent forms in F. All row operations are reversed.
    def ccz(h,k):
        assert not (h|k)&(1<<X)
        r=next(i for i in bits(h)if i)
        seq=[cx(i,r) for i in bits(h^(1<<r))]
        if (k>>r)&1:k^=h^(1<<r)
        s=next(i for i in bits(k)if i and i!=r)
        seq.extend(cx(i,s)for i in bits(k^(1<<s)))
        out.extend(seq);out.append(f'CCZ {q(X)} {q(r)} {q(s)}');out.extend(reversed(seq))
    for key in range(1,8):
        a,b=forms[str(key)]
        phase=combine(extra,key)^(x&a&b)
        r,u=add(Q,phase,0,False);assert r==0
        flips=[f'BIT_INVERT b{i+1}' for i in range(3) if not key>>i&1]
        out.extend(flips)
        out.extend(['PUSH_CONDITION if b1','PUSH_CONDITION if b2','PUSH_CONDITION if b3'])
        for idx in bits(u):
            i,j=pairs[idx]
            out.append(f'CZ {q(i)} {q(j)}' if i else f'Z {q(j)}')
        h,k=[add(FB,t,0,False)[1]for t in (a,b)]
        assert combine(F,h)==a and combine(F,k)==b
        ccz(h,k)
        out.extend(['POP_CONDITION']*3)
        out.extend(reversed(flips))
    assert 127 not in W
    tgt='q127'
    idx=F.index(F[1]&F[2])
    assert P==F[8]&(F[0]^F[idx])
    def first(i,seq):
        for t in range(1,i):
            out.extend([f'BIT_INVERT b{t}',f'PUSH_CONDITION if b{t}'])
        out.append(f'PUSH_CONDITION if b{i}')
        out.extend(seq)
        out.append('POP_CONDITION')
        for t in reversed(range(1,i)):
            out.extend(['POP_CONDITION',f'BIT_INVERT b{t}'])
    d=0
    for j in range(start-1,11,-1):
        if j in defects:d+=1;flag=d
        else:flag=0
        out.append(f'HMR {q(j)} b{flag}')
        if flag:
            first(flag,[f'X {q(idx)}',f'CCX {q(idx)} {q(8)} {tgt}',f'X {q(idx)}'])
        for i,k in recipe[j-12]:
            assert i<j and k<j
            right=q(k) if k!=-1 else tgt
            out.append((f'CZ {q(i)} {right}' if i else f'Z {right}')+f' if b{flag}')
        if j==defects[0]:
            assert j>idx
            out.append(f'HMR {tgt} b0')
            for i in range(1,d+1):
                first(i,[f'CZ {q(idx)} {q(8)} if b0',f'Z {q(8)} if b0'])
    return out
