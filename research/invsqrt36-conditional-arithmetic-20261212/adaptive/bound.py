"""Adaptive erasure lower bound for the rank36.kmb two local windows.

Replay adapted from the rank36 release. Run using run.sh with rank36.kmb.
"""
from itertools import combinations
from functools import reduce
from operator import and_
import subprocess, sys

import numpy as np
from operator import xor
N=3133452
raw=__import__('kickmix').Circuit.from_file(sys.argv[2]).__str__().splitlines()
def op(r):
 gate,*args=r.split()
 cond=int(args[-1][1:]) if 'if' in args else None
 if cond!=None:args=args[:-2]
 qs=[int(a[1:]) for a in args if a.startswith('q')]
 bs=[int(a[1:]) for a in args if a.startswith('b')]
 return gate,qs,bs[0] if bs else None,cond
ops=[None]+list(map(op,raw))
def col(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def xorlist(w,L):return reduce(xor,[w[j] for j in L],0)
def replay(n=65536,seed=71,allzero=False,force=False):
 rng=np.random.default_rng(seed)
 xs=np.arange(1,N+1,dtype=np.uint32) if n==N else rng.integers(1,N+1,size=n,dtype=np.uint32)
 if n!=N:xs[:n//2]=np.arange(1,n//2+1); xs[n//2:]=rng.integers(n//2+1,N+1,size=n//2,dtype=np.uint32)
 full=(1<<n)-1
 q=[col((xs>>k)&1) for k in range(22)]+[0]*14+[full]
 b=[0]*3000
 stack=[full]
 for i,(g,w,j,cond) in enumerate(ops[1:],1):
    t=stack[-1] if cond==None else stack[-1]&b[cond]
    yield i,g,w,j,cond,q,t,b,stack
    if g=='PUSH_CONDITION':stack.append(t)
    elif g=='POP_CONDITION':stack.pop()
    elif g=='BIT_INVERT':b[j]^=t
    elif g=='HMR':
        q[w[0]]&=~t
        a=0 if allzero else (full if force else int.from_bytes(rng.bytes((n+7)//8),'little'))
        b[j]^=(a^b[j])&t
    elif g.endswith('SWAP'):
        r,s=w[-2:]
        y=(q[r]^q[s])&t
        if len(w)==3:y&=q[w[0]]
        q[r]^=y;q[s]^=y
    elif g.endswith('X'):
        q[w[-1]]^=reduce(and_,[q[k] for k in w[:-1]],t)
def solve(B,v):
    y=0
    while v:
        if not (u:=B.get(v.bit_length())):return None
        v^=u[0];y^=u[1]
    return y
def add(B,v,y):
    while v:
        if not (u:=B.get(v.bit_length())):
            B[v.bit_length()]=v,y
            return
        v^=u[0];y^=u[1]
    return y
def vec(k):return [j for j in range(k.bit_length()) if k>>j&1]


def span(values):
    b = {}
    for i, z in enumerate(values):
        add(b, z, 1 << i)
    return b

def basis(values):
    return [z for z, _ in span(values).values()]

def degree(values, d):
    return [reduce(and_, r) for k in range(1, d+1)
            for r in combinations(values, k)]

def rem(b, x):
    z = 0
    while x:
        k = x.bit_length()
        if k in b:
            x ^= b[k][0]
        else:
            h = 1 << (k-1)
            z ^= h
            x ^= h
    return z

def intersection(left, right):
    b = {k: (v, 0) for k, (v, _) in span(left).items()}
    out = []
    right_basis = basis(right)
    for i, w in enumerate(right_basis):
        # Preserve the same basis in the reconstruction below.
        e = add(b, w, 1 << i)
        if e:
            out.append(xorlist(right_basis, vec(e)))
    return out

def capture():
    data = {}
    sites = [14543,14953,14964,14969,15297,15300,15500,15559]
    for i, g, w, j, c, q, t, b, st in replay(16384, allzero=True):
        if i in sites:
            data[i] = q.copy()
        if i == sites[-1]:
            break
    return data

def prepare(data, j):
    sites = ([14953,14964] if j == 1262 else []) + [15297,15300,15500,15559]
    wires = [35,16,34,21,18,1,27,15,23,24,26,30,7,14,9,36]
    future = basis(v for i in sites for v in degree([data[i][a] for a in wires], 2))
    q = data[14543 if j == 1262 else 14969].copy()
    if j == 1315:
        q[21] ^= q[9] ^ q[27]  # undo the temporary linear change
    x = [q[k] for k in [35,16,34,21,18,1,27,7,9 if j==1262 else 15,36]]
    y = [q[k] for k in ([14,15,30] if j==1262 else [9,30])]
    return x, y, future

def splits(x, signal, plane, free):
    rows = [xorlist(x, vec(k)) for k in plane]
    products = [(a,b,xorlist(rows,vec(a)) & xorlist(rows,vec(b)))
                for a in range(1,16) for b in range(a+1,16) if (a^b)>b]
    assert len(products) == 35
    good = trials = 0
    for i, (a,b,p) in enumerate(products):
        for c,d,q in products[:i]:
            if len(span([a,b,c,d])) != 4:
                continue
            trials += 1
            mat = free.copy()
            for z in x:
                add(mat, z&p, 0)
                add(mat, z&q, 0)
            good += solve(mat, signal^(p&q)) is not None
    assert trials == 280
    return trials, good

def run(data, j):
    x, y, f = prepare(data, j)
    free = basis(degree(x,2)+f)
    s = intersection(degree(x+y,2), free)
    c3 = degree(x,3)+f
    h = c3+[v&w for v in s for w in x]
    before, after = len(span(h)), len(span(h+y))
    print(j, 'rank free / S / H / H+Y', len(free), len(s), before, after)
    assert after == before+len(y)
    mat = span(c3)
    tensors = [rem(mat,reduce(and_,r)) for r in combinations(x[:-1],4)]
    signals = [xorlist(y,vec(m)) for m in range(1,1<<len(y))]
    reduced = [rem(mat,w) for w in signals]
    piv = sorted(span(reduced+tensors))
    assert len(piv) <= 128 and all(reduced)
    print(j, 'rank C3 / quotient', len(mat), len(piv))
    for k, sig in enumerate(reduced,1):
        args = [str(len(x)-1)]
        for z in [sig]+tensors:
            m = sum(((z>>(p-1))&1)<<i for i,p in enumerate(piv))
            args.append(f'{m>>64} {m%(1<<64)}')
        res = subprocess.run([sys.argv[1]],text=True,input='\n'.join(args)+'\n',
                             capture_output=True,check=True)
        *rows, n, hits = map(int,res.stdout.split())
        assert n == 3309747 and len(rows) == 4*hits
        print(j, k, 'planes / matches', n, hits)
        for i in range(0,len(rows),4):
            plane = rows[i:i+4]
            trials, left = splits(x, signals[k-1], plane, span(free))
            print('  factors', plane, 'splits / matches', trials, left)
            assert left == 0

assert raw[14557] == 'HMR q14 b1262' and raw[14974] == 'HMR q9 b1315'
data = capture()
for tag in [1262,1315]:
    run(data,tag)
