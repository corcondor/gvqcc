"""Joint endpoint lower bound. No constraint on the intermediate seed or outputs."""
import sys, json, tempfile, subprocess
from pathlib import Path
from itertools import combinations
from functools import reduce as fold
from operator import and_
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'space'))
from transport import s, SHA, sym, insert, reduce, positions, span


def sample(n):
    xs=np.concatenate([np.arange(1,2049),np.random.default_rng(3601).choice(3133452-2048,n-2048,replace=False)+2049])
    sym.N=n
    sym.ALL=(1<<n)-1
    sym.ONE=sym.scalar(sym.ALL)
    X=sym.State()
    for i in range(22):
        X.q[i]=sym.scalar(int.from_bytes(np.packbits(xs>>i&1,bitorder='little'),'little'))
    def take(t):
        X.apply(s[X.clock:t])
        assert not any(any(v) for v in X.q)
        return [w.get(frozenset(),0) for w in X.q]
    q=take(17091)
    q[33]^=q[10]
    q[10]=0
    y=take(17270)
    return q,y


def primary():
    q,y=sample(8192)
    B={}
    insert(sym.ALL,B)
    ids=[i for i,w in enumerate(q) if insert(w,B) is None]
    levels=[]
    for d in (1,2,3):
        if d>1:
            for inds in combinations(ids,d):
                insert(fold(and_,(q[i]for i in inds)),B)
        C=B.copy()
        Y=[i for i,z in enumerate(y) if insert(z,C) is None]
        levels.append(dict(degree=d,rank=len(B),rank_with_Y=len(C),new_outputs=Y))
    assert [len(v['new_outputs']) for v in levels]==[12,12,11]
    assert levels[0]['new_outputs']==sorted(levels[2]['new_outputs']+[10])
    assert not reduce(y[10],B)[0]
    lower=json.loads((Path(__file__).resolve().parents[1]/'joint'/'three.json').read_text())
    assert lower['sha256']==SHA and lower['sample']==8192
    assert next(v for v in lower['cases'] if v['cut']==17091)['minimum_paid_at_least']==4
    return dict(sha256=SHA,start=17091,end=17270,sample=8192,filtration=levels,
                required_directions=12,first_two_products_outside_target=2,
                minimum_data_products=14)


def project(exe,D,H,n):
    data=f'{len(D)} {len(H)} {n//64}\n'.encode()+b''.join(v.to_bytes(n//8,'little') for v in D+H)
    p=subprocess.run([str(exe)],input=data,capture_output=True,check=True)
    assert len(p.stdout)==len(H)*n//8
    return int(p.stderr),[int.from_bytes(p.stdout[j:j+n//8],'little')for j in range(0,len(p.stdout),n//8)]


def xor(V,m):
    z=0
    for j in positions(m):
        z^=V[j]
    return z


def fourth(exe):
    n=32768
    q,y=sample(n)
    B={}
    insert(sym.ALL,B)
    ids=[i for i,w in enumerate(q) if insert(w,B) is None]
    Y=[i for i,w in enumerate(y) if insert(w,B) is None]
    D=[sym.ALL]+[fold(and_,(q[i]for i in m))for d in range(1,5)for m in combinations(ids,d)]
    r,R=project(exe,D,[y[i]for i in Y],n)
    C={}
    rels=[]
    for i,z in zip(Y,R):
        a=insert(z,C,1<<i)
        if a is not None:
            rels.append(a)
    assert rels==[1<<i for i in [8,9,10,22,24,25,31]]
    return dict(sample=n,rank_D4=r,rank_D4_plus_Y=r+len(C),outputs=Y,
                possible_basis=[list(positions(z))[0]for z in rels])


def screen(exe):
    info=fourth(exe)
    Y=info['possible_basis']
    q,y=sample(8192)
    mask=sym.ALL^q[29]
    q=[w&mask for w in q]
    y=[y[i]&mask for i in Y]
    B={}
    insert(mask,B)
    ids=[i for i,w in enumerate(q) if insert(w,B) is None]
    U=[mask]+[q[i]for i in ids]
    D=U.copy()
    for a,b in combinations(ids,2):
        if insert(q[a]&q[b],B) is None:
            D.append(q[a]&q[b])
    assert all(insert(v,B) is None for v in y)
    D3=D+[q[i]&q[j]&q[k]for i,j,k in combinations(ids,3)]
    rank,R=project(exe,D3,[z&w for z in y for w in D],8192)
    R=[R[j:j+len(D)]for j in range(0,len(R),len(D))]
    tests=[]
    for m in range(1,1<<len(Y)):
        f=xor(y,m)
        N={}
        K=[];A=[]
        for j in range(len(D)):
            u=0
            for i in positions(m):
                u^=R[i][j]
            rel=insert(u,N,1<<j)
            if rel is not None:
                z=xor(D,rel)
                K.append(z)
                if j<len(U):A.append(z)
        splits=0
        for g in span(A):
            if g in (0,mask):continue
            C={}
            for z in D:insert(g&z,C)
            if not reduce(g&f,C)[0]:splits+=1
        C={}
        for z in U+K:insert(z,C)
        for a,b in combinations(K,2):insert(a&b,C)
        fork=not reduce(f,C)[0]
        tests.append(dict(mask=m,dim_K=len(K),dim_affine=len(A),splits=splits,fork=fork))
    survivors=[v['mask']for v in tests if v['splits'] or v['fork']]
    # Mask 4 corresponds to q10, already excluded by the sharper previous test.
    survivors.remove(4)
    return dict(sha256=SHA,fourth=info,screen_inputs=mask.bit_count(),rank_D3=rank,
                tests=tests,remaining_masks=survivors,
                remaining_outputs=[[Y[j]for j in positions(m)] for m in survivors])


if __name__=='__main__':
    if '--screen' in sys.argv:
        with tempfile.TemporaryDirectory() as tmp:
            exe=Path(tmp)/'project'
            subprocess.run(['g++','-std=c++17','-O3','-march=native',str(Path(__file__).with_name('project.cpp')),'-o',str(exe)],check=True)
            result=screen(exe)
    else:
        result=primary()
    print(json.dumps(result,indent=2))
