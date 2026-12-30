"""Try arbitrary resynthesis of four terminal products with three sequential products."""
from endproducts import basis, parse, split, N
from pathlib import Path
from itertools import combinations
from math import comb
from collections import defaultdict
import json, sys, hashlib
import numpy as np

def analyze(folder, w, k):
    path = folder / f'angle_k_{k}.kmb'
    _, F, G = parse(path, w, k)
    U, _ = split(F)
    assert len(basis(U+[a for x,y,s in G for a in (x,y)]))==len(U)
    P = [x&y for x,y,s in G]
    S = [s for x,y,s in G]
    n = len(S)
    assert 0 not in S and n==len(set(S)) and len(basis(U+P))==len(U)+n
    single = {s:i for i,s in enumerate(S)}
    pair = defaultdict(list)
    three, four = [], []
    for i,j in combinations(range(n),2):
        h = S[i]^S[j]
        if single.get(h,-1)>j:
            three.append((i,j,single[h]))
        for a,b in pair[h]:
            if b<i:
                four.append((a,b,i,j))
        pair[h].append((i,j))
    dep = len(three)*(n-3)+len(four)
    out=dict(bank=k,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
             sets=comb(n,4),independent=comb(n,4)-dep,
             triple_plus_one=len(three)*(n-3),four_way=len(four),survivors=[])
    if not dep:
        return out
    keep = (1<<76)-1
    def column(v,j):
        return sum(((v>>(16*h+j))&1)<<h for h in range(76))
    def mixed(v,j):
        return column(v,j)^column(v,0)^(((v^(v>>j))&1)*keep)
    regular=[j for j in range(16) if not any(mixed(u,j) for u in U)]
    M=[[mixed(p,j) for j in regular] for p in P]
    def xor(a,b):
        return [u^v for u,v in zip(a,b)]
    def degree(a, rows=keep):
        # Each column is made relative to a row in the class.
        return len(basis((u&rows) ^ (rows if u&(rows&-rows) else 0) for u in a))
    min_pair=min(degree(xor(a,b)) for a,b in combinations(M,2))
    assert min_pair>2
    out['minimum_pair_rank']=min_pair
    # A weight-4 relation has even parity on every new product.
    for a,b,c,d in four:
        if degree(xor(xor(M[a],M[b]),xor(M[c],M[d])))<=2:
            out['survivors'].append([a,b,c,d,'four'])
    # A weight-3 relation may use a singleton at the first step.
    groups=[]
    for x,y,s in G:
        X,Y=column(x,0),column(y,0)
        groups.append(sorted((a&b for a in (X,keep^X) for b in (Y,keep^Y)),
                             key=int.bit_count, reverse=True))
    for T in three:
        pairs=[xor(M[i],M[j]) for i,j in combinations(T,2)]
        for l in range(n):
            if l in T:
                continue
            if any(degree(xor(v,M[l]))<=2 for v in pairs):
                out['survivors'].append([*T,l,'mixed first'])
                continue
            if any(all(degree(v,rows)<=2 for rows in groups[l]) for v in pairs):
                out['survivors'].append([*T,l,'mixed second'])
    return out

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    root=Path(sys.argv[1])
    w=np.load(root/'submission.npz',allow_pickle=False)['angle_words']
    assert w.shape==(N,75)
    r=[]
    for k in range(15):
        a=analyze(root,w,k)
        print(k,a['sets'],a['four_way'],len(a['survivors']),file=sys.stderr)
        r.append(a)
    total={k:sum(a[k] for a in r) for k in ('sets','independent','triple_plus_one','four_way')}
    total['survivors']=sum(len(a['survivors']) for a in r)
    print(json.dumps(dict(banks=r,total=total),indent=2))
