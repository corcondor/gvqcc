"""Local quadratic factorization and future HMR repair. Original builder Syed Asad Ali."""
from sym import State, ALL
from pathlib import Path
from functools import reduce
from operator import xor
import kickmix, sys


def solve(B,v):
    y=0
    while v:
        if not (u:=B.get(v.bit_length())):
            return None
        v^=u[0]
        y^=u[1]
    return y


def add(B,v,y):
    while v:
        if not (u:=B.get(v.bit_length())):
            B[v.bit_length()]=v,y
            return
        v^=u[0]
        y^=u[1]
    return y


def vec(k):
    return [j for j in range(k.bit_length()) if k>>j&1]


def mat(X):
    W={}
    for i,u in enumerate(X):
        add(W,u,1<<i)
    return W


def span(X):
    W=[0]
    for x in X:
        W+=[y^x for y in W]
    return W


def allsol(X,y):
    B={}
    null=[]
    for k,u in enumerate(X):
        v=add(B,u,1<<k)
        if v is not None:
            null.append(v)
    z=solve(B,y)
    if z is not None:
        for k in span(null):
            yield z^k


def quad(W):
    return [x&v for j,x in enumerate(W) for v in W[:j+1]]


def data(M):
    r,y,p,s,a,C,D=[sum(1<<l for l in vec(M) if l>>j&1) for j in range(7)]
    A=a&(M^p^s)
    c=C^A^M
    d=D^A^M
    b=(r^A^M)&(s^A^M)
    h=((r^s^d)&(c^d))^d
    F=(y&(M^A^b^h))^(b&h)
    T=(c&d&(A^p))^(A&(M^y))
    return [M,r,y,p,s,a,c,d],A,F,T


def wire(state,i):
    assert all(not m for m in state.q[i])
    return state.q[i].get(frozenset(),0)


def cells_to_data(cells, word):
    return reduce(xor,(cells[i] for i in vec(word)),0)


def prepare():
    tape=str(kickmix.Circuit.from_file('start.kmb')).splitlines()
    state=State()
    state.apply(tape[23:23874])
    assert all(not m for v in state.q for m in v)
    cells=[ALL]
    for j in [6,7,13,14,24,30,34]:
        w=wire(state,j)
        cells=[x&~w for x in cells]+[x&w for x in cells]
    M=sum(1<<k for k,z in enumerate(cells) if z)
    print('Reachable words',M.bit_count(),hex(M),flush=True)
    assert M==0xcff0fcf0ff0f0ffffff0ffffff0f0f00
    X,A,F,T=data(M)
    state.apply(tape[23874:23945],True)
    for k,v in [(22,F),(30,X[6]),(34,X[7])]:
        assert wire(state,k)==cells_to_data(cells,v)
    state.apply(tape[23945:24235],True)
    assert tape[24235]=='CCX q13 q24 q22'
    W=wire(state,13)&wire(state,24)
    hits=[]
    for i in range(36):
        if i==22 or any(m for m in state.q[i]):
            continue
        w=wire(state,i)&W
        if w and w==cells_to_data(cells,T):
            hits.append(i)
    assert 7 in hits
    print('Matching lines at L24236',hits)
    V=X+[A]
    R=span(V[1:])
    C=mat([x&y for x in V for y in quad(V)])
    assert len(C)==68 and solve(C,F) is None
    with open('vectors','w') as f:
        for x in [F]+[v for v,_ in C.values()]+R:
            print(x>>64,x%(1<<64),file=f)


def decompose(W,T):
    # Polarize the quadratic part. Remove one rank-two alternating block
    # at a time. The remaining diagonal and constant terms are affine.
    n=len(W)
    G=[(i,j) for i in range(n) for j in range(i+1,n)]+[(k,k) for k in range(n)]
    for f in allsol([W[i]&W[j] for i,j in G],T):
        q=[0]*n
        for x in vec(f):
            i,j=G[x]
            if i!=j:
                q[i]^=1<<j
                q[j]^=1<<i
        tot=[]
        v=T
        while any(q):
            a=next(z for z in q if z)
            b=q[(a&-a).bit_length()-1]
            tot.append((a,b))
            v^=reduce(xor,[W[i] for i in vec(a)])&reduce(xor,[W[i] for i in vec(b)])
            for i in vec(a):q[i]^=b
            for i in vec(b):q[i]^=a
        if len(tot)<=2:
            l=solve(mat(W),v)
            assert l is not None
            yield tot,l


def screen():
    M=0xcff0fcf0ff0f0ffffff0ffffff0f0f00
    X,A,F,T=data(M)
    L=span(X[1:]+[A])
    counts=[0]*5
    hits=[]
    for file in ['pair2','pair3']:
        for row in Path(file).read_text().splitlines():
            a,b,c,d,j=map(int,row.split()[:5])
            P=L[a]&L[b]
            Q=(L[c]^(P if file=='pair3' else 0))&L[d]
            R=P^(A if j&1 else 0)
            S=Q^(A if j&2 else 0)
            assert solve(mat(quad(X+[R,S])),F) is not None
            counts[0]+=1
            # With R,S available up to the last two products, inspect
            # the three possible directions for the final HMR.
            for late in [[],[T]]:
                for first,last in [(R,S),(R,R^S),(S,R)]:
                    if solve(mat(quad(X+[F])+late),last) is None:continue
                    if solve(mat(quad(X+[last,F])+late),first) is None:continue
                    counts[1+len(late)]+=1
                    if not late:continue
                    forms=list(decompose((X+[R,S])[1:],F))
                    if forms:
                        counts[3]+=1
                        counts[4]+=int(any(len(u)<2 for u,l in forms))
                        print('Candidate',file,row,'forms',forms)
                        hits.append((a,b,c,d,j))
    print('Screened pairs, immediate HMR directions, temporal HMR directions, two-product solutions, one-product solutions',counts)
    assert (32,64,2,232,3) in hits
    # Test the preferred two-product identity even on unreachable words.
    X,A,F,T=data((1<<128)-1)
    M,r,y,p,s,a,c,d=X
    P=c&d
    R=P^A
    S=((P^y)&(s^c^d^A))^A
    output=(r&(y^R^S))^((R^S)&(c^d^S))
    assert vec(output^F)==[0,1,4,5,20,21,124,125]
    assert S^(y&(s^c^d))^(R&(p^s))==T
    print('Mismatches outside the domain only',vec(output^F))


if __name__=='__main__':
    if 'prepare' in sys.argv: prepare()
    else: screen()
