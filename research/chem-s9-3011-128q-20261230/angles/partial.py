"""Three and four terminal products, with possible changes on a mask of angle words."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'terminal'))
from endproducts import parse,split,basis,bitmap,N
from masks import masks,W,E,f
from itertools import combinations
from math import comb
from collections import defaultdict
import numpy as np

def analyze(k,H):
    _,F,G=parse(f.parent/f'angle_k_{k}.kmb',W,k)
    U,_=split(F)
    P=[x&y for x,y,s in G]
    assert len(basis(U+[a for x,y,s in G for a in (x,y)]))==len(U)
    S=[s&sum(63<<(11+7*j) for j in range(5)) for x,y,s in G]
    n=len(P)
    assert len(set(S))==n and 0 not in S
    assert len(basis(S))==len(basis(s for x,y,s in G))
    fixed=~H[:,5*k:5*k+5]
    known=bitmap(fixed.all(axis=1))
    assert len(basis(v&known for v in U+P))==len(U)+n
    index={s:i for i,s in enumerate(S)}
    pairs=defaultdict(list)
    tri,quad=[],[]
    for i,j in combinations(range(n),2):
        q=S[i]^S[j]
        if index.get(q,-1)>j:tri.append((i,j,index[q]))
        quad.extend((a,b,i,j) for a,b in pairs[q] if b<i)
        pairs[q].append((i,j))
    report=dict(bank=k,all_fixed_rows=known.bit_count(),restricted_rank=len(U)+n,
                triples=comb(n,3),quads=comb(n,4),dependent_triples=len(tri),
                dependent_quads=len(quad)+len(tri)*(n-3),remaining3=[],remaining4=[])
    if not tri and not quad:return report
    keep=(1<<76)-1
    def col(v,j):return sum(((v>>(16*h+j))&1)<<h for h in range(76))
    def mixed(v,j):return col(v,j)^col(v,0)^(((v^(v>>j))&1)*keep)
    good=[j for j in range(16) if not any(mixed(u,j) for u in U)]
    M=[[mixed(p,j) for j in good] for p in P]
    cuts=list(combinations(range(len(good)),4))
    parts=[]
    for x,y,s in G:
        X,Y=col(x,0),col(y,0)
        parts.append(sorted((a&b for a in (X,keep^X) for b in (Y,keep^Y)),key=int.bit_count,reverse=True))
    # At an address keep the row if its known words span the required output space.
    proj=[sum(63<<(11+7*j) for j in range(5) if t>>j&1) for t in range(32)]
    masks=(fixed.astype(int)@(1<<np.arange(5)))
    patterns=[(proj[t],[col(bitmap(masks==t),j) for j in good]) for t in np.unique(masks)]
    cache={}
    def coverage(T):
        sig=0
        for b,(mask,_) in enumerate(patterns):
            if len(basis(S[i]&mask for i in T))==len(T)-1:sig|=1<<b
        if sig not in cache:
            cache[sig]=[sum(c[j] for b,(_,c) in enumerate(patterns) if sig>>b&1)for j in range(len(good))]
        return cache[sig]
    def failed(v,R,parts=(keep,)):
        # Return true if a fully known 4 x 4 submatrix has mixed rank 3.
        for group in parts:
            for i,j,a,b in cuts:
                r=group&R[i]&R[j]&R[a]&R[b]
                if r.bit_count()<4:continue
                h=r&-r
                x,y,z=(v[t]^v[i] for t in (j,a,b))
                x=(x&r)^(r if x&h else 0)
                y=(y&r)^(r if y&h else 0)
                z=(z&r)^(r if z&h else 0)
                if x and y and z and x!=y and x!=z and y!=z and x^y!=z:return True
        return False
    def xor(a,b):return [x^y for x,y in zip(a,b)]
    for T in quad:
        R=coverage(T)
        values=[xor(M[i],M[j]) for i,j in combinations(T,2)]
        values.append(xor(values[0],values[-1]))
        if not all(failed(v,R)for v in values):report['remaining4'].append(T)
    for T in tri:
        values=[xor(M[i],M[j]) for i,j in combinations(T,2)]
        if not all(failed(v,coverage(T)) for v in values):report['remaining3'].append(T)
        for l in range(n):
            if l in T:continue
            R=coverage((*T,l))
            if not all(failed(xor(v,M[l]),R) and failed(v,R,parts[l]) for v in values):
                report['remaining4'].append((*T,l))
    return report

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    H=masks(W,E)[0].copy()
    H[:76]=1
    for i,j,*_ in json.loads(Path('two.json').read_text()):H[i,j]=1
    H[:,5:]|=H[:,:-5].copy()
    r=[]
    for k in range(15):
        a=analyze(k,H)
        print(k,len(a['remaining3']),len(a['remaining4']),file=sys.stderr,flush=True)
        r.append(a)
    total={k:sum(a[k]for a in r)for k in ('triples','quads','dependent_triples','dependent_quads')}
    for k in ('remaining3','remaining4'):total[k]=sum(len(a[k])for a in r)
    print(json.dumps(dict(banks=r,total=total),indent=2))
