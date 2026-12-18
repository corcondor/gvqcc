"""Envelope of the top two ANF degrees, evaluated on reachable states of D1560."""
import hashlib
import sys
from pathlib import Path
from itertools import combinations, permutations

import kickmix
import numpy as np



def states():
    path = Path(sys.argv[1])
    assert hashlib.sha256(path.read_bytes()).hexdigest() in (
        '5b16f31a32f9e3d1272e9c76d3a7c321c5cc90ca4b5549471baf299c9d480efa',
    )
    lines = str(kickmix.Circuit.from_file(str(path))).splitlines()
    x = np.arange(1,3133453,dtype=np.uint32)
    one = (1 << len(x)) - 1
    q = [
        int.from_bytes(np.packbits((x >> i) & 1, bitorder='little'), 'little')
        for i in range(22)
    ] + [0] * 14
    # All HMR outcomes zero. Signs and Z rotations leave the data unchanged.
    bit = [False] * 6112
    stack = [True]
    snapshots = {}
    for i, line in enumerate(lines, 1):
        if i in [18220,21034]:
            snapshots[i] = q.copy()
        if i == 21034:
            break
        op, *a = line.split()
        enabled = stack[-1]
        if 'if' in a:
            enabled = enabled and bit[int(a[-1][1:])]
            a = a[:-2]
        if op == 'PUSH_CONDITION':
            stack.append(enabled)
        elif op == 'POP_CONDITION':
            stack.pop()
        elif enabled and op in ['X', 'CX', 'CCX', 'CSWAP', 'SWAP', 'HMR', 'BIT_INVERT']:
            args = [int(v[1:]) for v in a]
            target = args[-1]
            if op == 'HMR':
                q[args[0]] = 0
                bit[target] = False
            elif op == 'BIT_INVERT':
                bit[target] = not bit[target]
            elif op in ['CSWAP', 'SWAP']:
                j, k = args[-2:]
                v = q[j] ^ q[k]
                if op == 'CSWAP':
                    v &= q[args[0]]
                q[j] ^= v
                q[k] ^= v
            else:
                v = one
                for j in args[:-1]:
                    v &= q[j]
                q[target] ^= v
    return snapshots, one


def pack(q, labels):
    v = np.zeros(3133452, dtype=np.uint32)
    for i, k in enumerate(labels):
        b = q[k].to_bytes((len(v) + 7) // 8, 'little')
        v |= np.unpackbits(np.frombuffer(b, dtype=np.uint8),
                           bitorder='little')[:len(v)].astype(np.uint32) << i
    return v


def col(x):
    return int.from_bytes(np.packbits(x, bitorder='little'), 'little')


def extend(B,v):
    while v:
        i=v.bit_length()
        if i not in B:
            B[i]=v
            break
        v^=B[i]


def reduce_coset(B,v):
    u=0
    while v:
        i=v.bit_length()
        if i in B:v^=B[i]
        else:
            bit=1<<(i-1)
            u^=bit
            v^=bit
    return u


def contract(M,row,pivot):
    # Given the first factor, return the map on all remaining minors.
    # Restriction to a pivot-free complement loses nothing by row reduction.
    T={}
    for m,t in M.items():
        x=m&row
        while x:
            y=x&-x
            if not ((m^y)&pivot):T[m^y]=T.get(m^y,0)^t
            x^=y
    return T


def canon(P):
    s=[0]
    rows=[]
    for x in P:s+=[i^x for i in s]
    for p in sorted(s):
        if p and p.bit_length() not in [i.bit_length() for i in rows]:
            rows.append(p)
    return tuple(rows)


def calculate(q,n):
    D=[35,16,34,21,18,1,27]
    Y=[23,26,8,20,12,33,10][:n-7]
    rows=np.unique(pack(q,D+Y+[7]))
    X=rows% (1<<n)
    y=col(rows>>n)
    assert len(rows)==len(np.unique(X))=={13:4223,14:5867}[n]
    print('n, states',n,len(rows))
    # The row order can be changed freely. Interleave h after D here to
    # retain a stable echelon order matching the original search.
    rows=np.unique(pack(q,D+[7]+Y))
    X=rows%128+(rows>>8)*128
    y=col((rows>>7)&1)
    B={}
    for d in range(8):
        for indices in combinations(range(n),d):
            m=sum(1<<i for i in indices)
            extend(B,col((X&m)==m))
        if n==13 and d==6:
            assert len(B)==3628
            with open('second.bin','wb') as f:
                def write(a):f.write(a.to_bytes(66*8,'little'))
                write(y)
                write((1<<len(rows))-1)
                for j in range(1,66*64+1):write(B.get(j,0))
                for i in range(13):write(col((X>>i)&1))
    gaps=[i for i in range(len(rows)) if i+1 not in B]
    def quotient(v):
        u=reduce_coset(B,v)
        return sum(((u>>j)&1)<<i for i,j in enumerate(gaps))
    b=quotient(y)
    assert b
    M={}
    for indices in combinations(range(n),8):
        m=sum(1<<i for i in indices)
        t=quotient(col((X&m)==m))
        if t:M[m]=t
    print('rank7, quotient, nonzero top columns',len(B),len(gaps),len(M))
    assert len(gaps)=={13:49,14:78}[n]
    def feasible(T):
        B={}
        for t in T.values():extend(B,t)
        return not reduce_coset(B,b)
    assert feasible(M)
    r=8
    if n==13:
        assert all(m>>12&1 for m in M)
        M={m^(1<<12):t for m,t in M.items()}
        r=7
    counts=[[0,0] for _ in range(r)]
    hits=set()
    def walk(P,T,piv):
        d=len(P)
        if d==r:
            hits.add(canon(P))
            return
        for p in range(1,1<<(n-7+d)):
            if p&piv:continue
            counts[d][0]+=1
            A=contract(T,p,p&-p)
            if not feasible(A):continue
            counts[d][1]+=1
            walk(P+[p],A,piv|(p&-p))
    walk([],M,0)
    print('per depth [tested,passed]',counts)
    print('distinct terminal subspaces', len(hits))
    assert len(hits)=={13:2048,14:0}[n]
    if n==13:
        with open('spaces.txt','w') as f:
            for P in sorted(hits):print(*P,file=f)


if __name__=='__main__':
    q,_=states()
    calculate(q[21034],14)
    calculate(q[18220],13)
