"""Eliminate a common hidden product across four projections of an endpoint map."""
from bound import *
import numpy as np
import subprocess, tempfile, itertools
from transport import positions


def kernels(N):
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'reduce'
        subprocess.run(['g++','-O3','-std=c++17','-march=native',str(Path(__file__).with_name('nullspace.cpp')),'-o',str(exe)],check=True)
        data=(str(len(N))+'\n').encode()+b''.join(v.to_bytes(2048,'little') for v in N)
        r=subprocess.check_output([str(exe)],input=data)
    width=8*((len(N)+63)//64)
    assert len(r)%width==0
    rows=[int.from_bytes(r[i:i+width],'little') for i in range(0,len(r),width)]
    assert len(set(x.bit_length() for x in rows))==len(rows)
    for x in rows:
        v=0
        for i in positions(x):
            v^=N[i]
        assert not v
    return rows


def intersect(A,B):
    D={};out=[]
    for x in A:insert(x,D,x)
    for x in B:
        z=insert(x,D)
        if z:out.append(z)
    return out


def run_coupled():
    n=16384
    x=np.concatenate([np.arange(1,2049),np.random.default_rng(3601).choice(3133452-2048,n-2048,replace=False)+2049])
    sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
    state=sym.State()
    for j in range(22):
        state.q[j]=sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little'))
    def take(t):
        state.apply(s[state.clock:t])
        assert not any(any(v) for v in state.q)
        return [w.get(frozenset(),0) for w in state.q]
    q=take(9313);y=take(9561)
    B={};insert(sym.ALL,B)
    ids=[i for i,w in enumerate(q) if insert(w,B) is None]
    granted=[25,31]; order=[22,32,0,3,4,19,2]
    U=[sym.ALL]+[q[i] for i in ids]+[y[i] for i in granted]
    Y=[y[i] for i in order]
    assert len(B)==33
    for w in U[-2:]+Y:assert insert(w,B) is None
    B={}
    for w in U:insert(w,B)
    P=[a&b for a,b in combinations(U[1:],2) if insert(a&b,B) is None]
    Q=B.copy()
    for w in Y:assert insert(w,Q) is None
    for w in U:assert insert(Y[0]&w,B) is None
    D=U+P+[a&b&c for a,b,c in combinations(U[1:],3)]
    T=[v&u for v in Y for u in U]
    pairs=list(combinations(range(len(Y)),2))
    E=[Y[i]&Y[j] for i,j in pairs]
    C=[v&p for v in Y for p in P]
    allrows=kernels(D+T+E+C)
    R=[z>>len(D) for z in allrows if z>>len(D)]
    p=len(P);u=len(U);F=len(T)+len(E)
    # Check D3(U) intersection with the span of the seven output wires.
    Q={}
    for a in R:insert(a,Q)
    assert [k for k in range(1,128) if not reduce(sum(1<<(i*u) for i in positions(k)),Q)[0]]==[1]
    # K[i] is the projection onto the P block of Y_i.
    K=[]
    for i in range(7):
        B={}
        for z in R:insert(z>>(F+i*p)&((1<<p)-1),B)
        K.append([a for a,b in B.values()])
    def incident(z,i):
        e=sum((z>>(len(T)+k)&1)<<(a+b-i)for k,(a,b) in enumerate(pairs) if i in (a,b))
        return (e<<u)|(z>>(i*u)&((1<<u)-1))
    def matching(v):
        # Restrict R to tuples whose seven P blocks equal v tensor A.
        j=next(positions(v))
        B={}
        for z in R:
            a=(z>>(F+j*p))&((1<<p)-1)
            d=(z>>F)^sum(a<<(i*p) for i in positions(v))
            r=insert(d,B,z)
            if r:yield r
    charts=[]
    for i in (1,2,3,4):
        assert all(not incident(z,i) for z in R if not z>>F)
        match_factors=[];match_linear=[]
        for v in range(1,128):
            if v>>i&1:continue
            A={};B={}
            for z in matching(v):
                z=incident(z,i)
                insert(z>>u,A)
                insert(z,B)
            if not reduce(v,A)[0]:match_factors.append(v)
            if not reduce(1,B)[0]:match_linear.append(v)
        assert all(v>>(i-1)&1 for v in match_linear+match_factors)
        charts.append(dict(index=i,wire=order[i],factor_masks=match_factors,linear_masks=match_linear))
    dims=[]
    for choices in itertools.product([0,1],repeat=4):
        L=K[1-choices[0]]
        for i in (2,3,4):L=intersect(L,K[i-choices[i-1]])
        dims.append(len(L))
    assert not any(dims)
    return dict(sha256=SHA,sample=n,interval=[9313,9561],inputs=ids,granted=granted,
        output_order=order,rank_X=33,rank_X_plus_Y=42,dim_U=u,dim_P=p,
        columns=len(D+T+E+C),relations=len(allrows),projected_relations=len(R),
        zero_P_rows=sum(not z>>F for z in R),K_dims=list(map(len,K)),charts=charts,
        intersection_dimensions=dims,hidden_directions_at_least=3,data_products_at_least=12)


if __name__=='__main__':
    print(json.dumps(run_coupled(),indent=2))
