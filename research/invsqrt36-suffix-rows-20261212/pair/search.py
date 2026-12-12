"""Exact direct synthesis and a restricted lower bound. Original builder Syed Asad Ali."""
import numpy as np
from itertools import combinations
from functools import reduce
from operator import xor,and_
from build import LO,HI,tape,equations
import sym, sys, hashlib
from pathlib import Path

def support(parent):
    assert hashlib.sha256(Path(parent).read_bytes()).hexdigest()=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4'
    a=tape(parent)[23:]
    st=sym.State()
    st.apply(a[:LO])
    def wires():
        assert all(not m for q in st.q for m in q)
        return [q.get(frozenset(),0)for q in st.q]
    x=wires()
    st.apply(a[LO:HI],True)
    y=wires()
    assert not st.sign and not st.rot
    L=[26,35,31,1,16,27,34,21,18]
    S=[7,8,9,14,15,23,24,25,30]
    assert all(x[i]==y[i]==0 for i in S)
    assert all(x[i]==y[i] for i in range(36) if i not in L)
    def key(q):
        v=np.zeros(sym.N,dtype='u4')
        for i,k in enumerate(L):
            b=np.frombuffer(q[k].to_bytes((sym.N+7)//8,'little'),dtype='u1')
            v|=np.unpackbits(b,bitorder='little')[:sym.N].astype('u4')<<i
        return v
    a,b=key(x),key(y)
    labels,ix=np.unique(a,return_index=True)
    assert len(labels)==len(np.unique(b))==len(np.unique(a+(b<<9)))==192
    def pack(vals):
        return [int.from_bytes(np.packbits((vals>>i)&1,bitorder='little'),'little') for i in range(9)]
    print('input count, words, row count',sym.N,len(labels),2)
    return [(1<<len(labels))-1]+pack(labels),pack(b[ix]),ix+1

def vec(n):
    return [i for i in range(n.bit_length())if n>>i&1]

def lin(B,m):
    return reduce(xor,(v for i,v in enumerate(B)if m>>i&1),0)

def span(B):
    V=[0]
    for v in B:V.extend([x^v for x in V])
    return V

def matrix(B):
    D={};deps=[];free=[]
    for i,t in enumerate(B):
        w=1<<i
        while t:
            k=t.bit_length()
            if k not in D:
                D[k]=t,w
                free.append(i)
                break
            a,b=D[k]
            t^=a;w^=b
        if not t:deps.append(w)
    return D,deps,free

def basis(B):
    return [B[i]for i in matrix(B)[2]]

def solve(D,t):
    w=0
    while t:
        u=D.get(t.bit_length())
        if u is None:return None
        t^=u[0];w^=u[1]
    return w

def reduce_mod(D,t):
    out=0
    while t:
        u=D.get(t.bit_length())
        if u is None:
            k=1<<(t.bit_length()-1)
            out|=k;t^=k
        else:t^=u[0]
    return out

def products(B,t):
    # B[0] is constant. Leading affine offsets cancel in the linear term.
    M=matrix(B)[0]
    v=reduce_mod(M,t)
    D=[[reduce_mod(M,x&y)for y in B]for x in B]
    A=[0]*len(B);m=0
    for k in range(1,1<<(len(B)-1)):
        j=(k&-k).bit_length();m^=1<<j
        A=[x^y for x,y in zip(A,D[j])]
        R,ker,_=matrix(A)
        r=solve(R,v)
        if r is None:continue
        # Among a,b,a+b use the first two distinct nonzero masks.
        for s in span(ker):
            z=r^s
            if z&1 or not m<z<(m^z):continue
            u=solve(M,t^(lin(B,m)&lin(B,z)))
            if u is not None:yield m,z,u

def quad(B):
    return [u&v for i,u in enumerate(B)for v in B[i:]]

def increase(U,T):
    return len(basis(U+T))-len(basis(U))

def new_targets(U,T):
    M=matrix(quad(U))[0]
    ker=matrix([reduce_mod(M,t)for t in T])[1]
    return span(ker)[1:]

def suffix(X,Y,parent):
    wires=[26,35,31,1,16,27,34,21,18]
    q=[0]*36
    for i,j in enumerate(wires):q[j]=X[i+1]
    products=[]
    for row in tape(parent)[23+LO:23+HI]:
        g,*args=row.split()
        keys=[int(x[1:])for x in args if x.startswith('q')]
        if g in ('X','CX','CCX'):
            v=reduce(and_,[q[j]for j in keys[:-1]],X[0]);q[keys[-1]]^=v
            if g=='CCX':products.append(v)
        elif g=='HMR':q[keys[0]]=0
    assert [q[j]for j in wires]==Y and len(products)==8
    assert increase(X,products)==8
    M=matrix(X+products)[0]
    vals=[solve(M,v)>>len(X)for v in Y]
    assert vals==[0,0,0,118,1,246,2,22,62]
    print('suffix XOR masks on eight parent products',vals)

def lower(X,Y):
    # Compute the affine span forced on every hypothetical six-product trace.
    U=basis(X)
    ids=[3,4,5,6,7,8]
    assert increase(U,Y)==6
    print('entry rank, exit increment',len(U),increase(U,Y))
    for j in (4,6,7,8):
        hit=new_targets(U,[Y[k]for k in ids])
        assert hit==[1<<ids.index(j)]
        proof=next(products(U,Y[j]),None)
        print('only possible next direction Y-column',j,'single AND possible',proof is not None)
        if j==8:assert proof is None
        else:
            assert proof is not None
            U.append(Y[j]);ids.remove(j)
    return U

def donors(U,F):
    # Solve F = product + product + affine; search distinct residues.
    M=matrix(U)[0]
    t=reduce_mod(M,F)
    Z=span(U[1:])
    # Encode the residue of each pair with a short XOR lookup.
    Q=[[reduce_mod(M,x&y) for y in U[1:]] for x in U[1:]]
    D={}
    for i in range(1,len(Z)):
        rows=[reduce(xor,(Q[j][k]for j in vec(i)),0)for k in range(len(U)-1)]
        V=span(rows)
        for j in range(i+1,len(Z)):
            if i^j>j:D.setdefault(V[j],(2*i,2*j))
    out={d:term for d,term in D.items() if d^t in D}
    print('two-factor residues, matchable first residuals',len(D),len(out))
    return out

def degree_possible(U,t,k):
    return solve(matrix([reduce(and_,w,U[0])for w in combinations(U[1:],k)]+quad(U))[0],t)is not None

def select(U,X,Y):
    F=Y[8];Z=Y[3]
    DD=donors(U,F)
    # Fix the retained direction d. The next target Z must be affine on
    # one side when Z=ell*(d+r)+s and Z is outside the quadratic span.
    B=U+[F]
    assert solve(matrix(quad(B))[0],Z)is None
    active=[]
    for y in span(B):
        if solve(matrix([x&y for x in B])[0],y&Z)is not None:
            ell=B[0]^y
            active.append((ell,matrix(B+[x&ell for x in B])[0]))
    D=[d for d in DD if any(solve(M,Z^(ell&d))is not None for ell,M in active)]
    print('successful intermediate residue masks',[DD[d]for d in D])
    # Require the other two erased directions to be directly correctable
    # through a single shared quadratic A, choosing the first eligible d.
    K=[X[0]]+[Y[i]for i in (0,1,3,4,5,6,7,8)]+[X[1]^X[5],X[6]^X[7]]
    u=X[6]
    for d in D:
        x=X[1]^d
        if not degree_possible(K,x,3) or solve(matrix(quad(K+[x]))[0],u)is None:continue
        print('selected residue masks',DD[d])
        assert DD[d]==(8,2048)
        return d,K
    raise ValueError('no admissible residue')

def cegis(X,Y,ix,d):
    U=basis(X)
    mask=(1<<28)-1
    targets=[Y[4],Y[6],Y[7],d,Y[8],Y[3],Y[5]]
    count=0
    for k,t in enumerate(targets):
        while True:
            # Project to the current panel. Even if dependent there, the
            # chosen affine factors are tested on all 192 observed words.
            a,b,c=next(products([x&mask for x in U],t&mask))
            diff=t^(lin(U,a)&lin(U,b))^lin(U,c)
            if not diff:break
            bit=diff&-diff
            assert not bit&mask
            print('counterexample step, x',k+1,int(ix[bit.bit_length()-1]))
            mask|=bit;count+=1
        assert [vec(i) for i in (a,b,c)]==list(equations()[k])
        print('gate',k+1,'masks',a,b,c)
        U.append(t)
    print('sample, added, final, verified word count',28,count,mask.bit_count(),len(ix))
    assert len(U)==16 and not increase(U,Y)

def phase(K,X,d):
    # Enumerate A as one product of linear forms on the low wires of K.
    x=X[1]^d;u=X[6];z=X[1]
    assert solve(matrix(quad(K))[0],x)is None
    assert solve(matrix(quad(K+[x]))[0],u)is not None
    # x has a cubic residual equal to K5*K7*K8.
    assert solve(matrix(quad(K))[0],x^(K[5]&K[7]&K[8]))is not None
    M=matrix(quad(K+[x,u]))[0]
    assert solve(M,z)is None and not degree_possible(K+[x,u],z,3)
    R=span([K[5],K[7],K[8]])
    ans=[]
    for i in range(1,8):
        for j in range(i+1,8):
            if i^j<=j:continue
            A=R[i]&R[j]
            B=K+[x,u,A]
            if solve(matrix(quad(K+[A]))[0],x)is None:continue
            Q=matrix(quad(B))[0]
            for h,l in combinations(range(1,len(K)),2):
                if solve(Q,z^(B[h]&B[l]&(A^u^K[8])))is not None:
                    ans.append((i,j,h,l))
    print('shared correction matches',ans)
    assert (2,5,4,6) in ans
if __name__=='__main__':
    X,Y,ix=support(sys.argv[1])
    suffix(X,Y,sys.argv[1])
    U=lower(X,Y)
    d,K=select(U,X,Y)
    cegis(X,Y,ix,d)
    phase(K,X,d)
