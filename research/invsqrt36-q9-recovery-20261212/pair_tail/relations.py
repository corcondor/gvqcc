"""Exact two-row extra relations and restricted in-place tail search."""
import sys,json,itertools
from pathlib import Path
sys.path.insert(0,str(next(d for p in Path(__file__).resolve().parents for d in (p/'space',p/'paper/space') if (d/'transport.py').is_file())))
from transport import X,s,sym,insert,reduce,span,n,np,SHA

START,END=9313,9561
j0=[9347,9353,9363,9369,9380,9386,9396,9402]
j1=[i+125 for i in j0]
def follow(state):
    V={}
    for i in sorted([START,9392,9517]+j0+j1+[END]):
        state.apply(s[state.clock:i])
        assert not any(any(t) for t in state.q)
        V[i]=[t.get(frozenset(),0) for t in state.q]
    P=[V[k][i] for js,t in [(j0,19),(j1,2)] for k,i in zip(js,[14,15,14,30,14,15,14,t])]
    return V,P

def relation_tests(inp,P):
    a,b,c,d=[inp[j] for j in (4,19,2,11)]
    u,v,q=P[7],P[15],P[14]
    return [(b^c)&(u^c),(c^d)&(v^d),
            c^(c&u)^(c&v)^(d&b)^(d&u)^(d&q)^(b&q)^(b&v)]

def ranks(q,P):
    B={}
    for v in [sym.ALL]+q+P:insert(v,B)
    r=len(B)
    for u,v in itertools.combinations(q+P,2):insert(u&v,B)
    return [r,len(B)]

def rank_tests():
    V,P=follow(X)
    used=[j for j,y in enumerate(V[START]) if y]
    T=sym.State()
    rng=np.random.default_rng(9891)
    T.q=[{} for _ in range(36)]
    for j in used:T.q[j]=sym.scalar(int.from_bytes(rng.bytes(n//8),'little'))
    T.clock=START
    W,R=follow(T)
    C={}
    for v in relation_tests(W[START],R):insert(v,C)
    assert len(C)==3
    e=ranks(V[START],P);g=ranks(W[START],R)
    assert e==[49,1126] and g==[49,1129]
    assert sum(row.startswith('CCX ')for row in s[START:END])==16
    return dict(sample_inputs=n,restricted=e,independent=g,additional_independent=len(C))

def codes(Q):
    bits=np.zeros(sym.N,dtype='u2')
    for i,a in enumerate(Q):
        x=np.unpackbits(np.frombuffer(a.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little',count=sym.N)
        bits |= x.astype('u2')<<i
    return np.unique(bits,return_counts=True)

def products(k):
    return [(i,j)for i,j in itertools.combinations(range(1,1<<k),2) if i^j>j]

def dirty(S,P,off,out,a,d,c,i):
    q=S[off]
    cs=[q[out],q[15],q[d],q[27],q[a],q[c]]
    assert cs==[S[off-4][j] for j in [out,15,d,27,a,c]]
    data=list(map(int,codes(cs+[P[i],P[i+1]])[0]))
    assert len(data)==len({x%64 for x in data})==52
    def unpack(k):return sum((x>>k&1)<<j for j,x in enumerate(data))
    A=[unpack(k)for k in range(6)]
    W=span(A);O=(1<<len(data))-1;U=unpack(7);R=unpack(6)
    assert U==A[0]^(A[4]|R)
    assert R==A[1]^((A[3]^A[1])&A[2])
    check={}
    for a0,b0 in itertools.combinations_with_replacement([O]+A,2):insert(a0&b0,check)
    assert reduce(U,check)[0]
    H=products(6)
    counts=[]
    for v in [1,2,3]:
        trials=0
        for e,b in H:
            if (e&v).bit_count()%2 or (b&v).bit_count()%2:continue
            f=W[e]&W[b]
            Z=[x^(f if (j&v).bit_count()%2 else 0)for j,x in enumerate(W)]
            base={}
            insert(O,base,64)
            for a0 in range(6):insert(Z[1<<a0],base,1<<a0)
            assert reduce(U,base)[0]
            for x,y in H:
                trials+=1
                assert reduce(U^(Z[x]&Z[y]),base)[0]
        counts.append(trials)
    return dict(start_cut=off-4,signals=[out,15,d,27,a,c],
                words=len(data),trials_by_direction=counts,hits=0)

def projected(V,P):
    a,b,c,d=[V[START][j]for j in (4,19,2,11)]
    A,B,D,p,q,U,W=a^c,b^c,d^c,P[6],P[14],P[7]^c,P[15]^c
    assert U==B^(A|p) and W==((U^D)|q)
    data,counts=codes([A,B,D,p,q,U,W])
    words=list(map(int,data))
    values=[sum((x>>j&1)<<i for i,x in enumerate(words))for j in range(7)]
    ident=[]
    for k in [5,6]:
        E=span(values[:k]);H={}
        for i,x in enumerate([(1<<len(words))-1]+values):assert insert(x,H,1<<i) is None
        for x,y in products(k):
            r,z=reduce(E[x]&E[y],H)
            if not r and z>>(k+1):ident.append([k,x,y,z])
    assert len(words)==22 and len(ident)==2
    return dict(words=words,frequencies=list(map(int,counts)),new_products=ident)

if __name__=='__main__':
    r=rank_tests()
    sym.N=3133452;sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
    V,P=follow(sym.State())
    assert not any(relation_tests(V[START],P))
    report=dict(sha256=SHA,inputs=sym.N,rank_tests=r,relation_mismatches=[0,0,0],normalized=projected(V,P),
                tails=[dirty(V,P,9396,19,4,3,2,6),dirty(V,P,9521,2,19,4,11,14)])
    print(json.dumps(report,indent=2))
