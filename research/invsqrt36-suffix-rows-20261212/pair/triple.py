"""Three-row candidate. Place next to pair/search.py. Original circuit by Syed Asad Ali."""
from search import *

START=21272
EQS=[
 ([1, 2], [1, 5], [0, 3, 5]),
 ([2, 3], [2, 5, 11], [0, 3, 4, 5, 6, 11]),
 ([4, 6], [4, 5, 12], [4, 6, 7, 8]),
 ([4, 5], [4, 7], [0, 7]),
 ([4, 5, 7, 8], [4, 7, 13], [0, 6, 9, 14]),
 ([5, 6, 8], [9], [5, 6, 8]),
 ([5, 6, 8, 9, 14], [6, 8, 9, 15], [5, 8, 9, 10, 15, 16]),
 ([6], [17], [9, 15, 16, 17]),
 ([5, 6, 8, 9, 10, 16], [5, 6, 10, 17], [0, 5, 6, 8, 9, 15, 16, 18]),
 ([6, 8, 9, 15, 16, 18], [8, 19], [0, 6, 8]),
 ([6], [20], [6, 8])
]
def get(p):
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest()=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4'
    a=tape(p)[23:]
    st=sym.State();st.apply(a[:START]);u=st.fork();u.apply(a[START:HI],True)
    wires=[12,20,26,35,31,1,16,27,34,21,18]
    empty=[7,8,9,14,15,23,24,25,30]
    for i in range(36):
        assert all(not m for m in st.q[i]) and all(not m for m in u.q[i])
        assert i in wires or st.q[i]==u.q[i]
        if i in empty:assert not st.q[i]
    assert not u.sign and not u.rot
    def words(z):
        out=np.zeros(sym.N,dtype='u4')
        for j,i in enumerate(wires):
            v=z.q[i].get(frozenset(),0)
            b=np.frombuffer(v.to_bytes((sym.N+7)//8,'little'),dtype='u1')
            out|=np.unpackbits(b,bitorder='little')[:sym.N].astype('u4')<<j
        return out
    x,y=words(st),words(u)
    x0,idx=np.unique(x,return_index=True)
    assert len(x0)==len(np.unique(x+(y<<11)))==len(np.unique(y))==768
    def pack(a):
        return [(1<<len(a))-1]+[int.from_bytes(np.packbits(a>>j&1,bitorder='little'),'little')for j in range(11)]
    print('rows, local wires, inputs, words',3,len(wires)+len(empty),sym.N,len(x0))
    return pack(x0),pack(y[idx])

def closure(U,T,d):
    P=[U[0]]
    for k in range(d):P=basis([u&v for u in U for v in P])
    M=matrix(P)[0]
    V=basis(U+T)[len(U):]
    dep=matrix([reduce_mod(M,v)for v in V])[1]
    return U+[lin(V,m) for m in dep]

def probe(X,Y):
    B=basis(X)
    print('entry rank, exit increment',len(B),increase(B,Y))
    assert len(B)==11 and increase(B,Y)==8
    assert X[11]==X[0]^X[5] and Y[5]==0 and Y[1]==X[0]^X[1]^X[5] and Y[2]==X[0]^X[1]^X[2]
    for j,(a,b,c) in enumerate(EQS):
        def pick(ids):return reduce(xor,[B[i] for i in ids],0)
        z=(pick(a)&pick(b))^pick(c)
        B.append(z)
        y=[3,4,7,None,9,None,10,None,11,6,8][j]
        if y is not None:assert Y[y]==z
    assert increase(B,Y)==0 and len(basis(B))==22
    print('products, trace rank including 1, minimum simultaneous wires',len(EQS),len(B),len(B)-1)
    U=basis(Y)
    for d in range(2,6):
        hist=[len(U)]
        while len(U)<len(B):
            V=closure(U,B,d)
            if len(V)==len(U):break
            U=V;hist.append(len(U))
        print('maximum degree',d,'closure ranks',hist)
        if d==4:assert len(U)<22
    assert len(U)==22
if __name__=='__main__':probe(*get(sys.argv[1]))
