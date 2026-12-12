"""Enumerate a mixed output second, then three independent XOR outputs in <=4 products.
Needs core.py, pivot.py, serial.py from this experiment.
"""
from core import *
from pivot import setup,low,pairs,decomp
from serial import filter_masks


def single(U,y):
    """Exact affine AND test. If y=ab+s, both a*y and b*y are quadratic.
    Quotient by constants and enumerate the smaller resulting kernel.
    """
    M=basis(quad(U))[0]
    if solve(M,y) is None:return
    H=basis([rem(M,u&y) for u in U])[1]
    assert H[0]==1
    D=basis(U)[0]
    V=[lin(U,h) for h in H[1:]]
    if len(V)>8:
        F=next(low(*setup(U,y),1),None)
        if F is None:return
        a,b=trim(F)
    else:
        G=[[rem(D,x&z)for z in V]for x in V]
        r=rem(D,y)
        for i in range(1,1<<len(V)):
            A=[lin(v,i)for v in G]
            j=solve(basis(A)[0],r)
            if j is not None:
                a,b=lin(H[1:],i),lin(H[1:],j)
                break
        else:return
    s=solve(D,y^(lin(U,a)&lin(U,b)))
    assert s is not None
    return (inds(a),inds(b),inds(s))


def serial_lifts(U,y,Q):
    """Restrict to lambda=1, solve a single product, lift both factors exactly."""
    K,P=filter_masks(U,y,Q)
    for m,s in P:
        lam=lin(U,m)
        V=[x&lam for x in U]
        D,H=basis(V)
        idx=sorted(q.bit_length()-1 for _,q in D.values())
        W=[V[i] for i in idx]
        z=setup(W,y^lin(U,s))
        if not z:continue
        for T in low(*z,1):
            # No affine case occurs in this run.
            a,b=trim(T)
            a=sum(1<<idx[j] for j in inds(a))
            b=sum(1<<idx[j] for j in inds(b))
            for aa in span(H):
                for bb in span(H):
                    t=lin(U,a^aa)&lin(U,b^bb)
                    r=solve(D,y^lin(U,s)^(t&lam))
                    assert r is not None
                    yield t,[(inds(a^aa),inds(b^bb),[]),([len(U)]+inds(r),inds(m),inds(s))]


def trace(eqs):
    U=B[:11]
    for a,b,c in eqs:U.append((combine(U,a)&combine(U,b))^combine(U,c))
    return U


def pair3(U,y,stats):
    """Precondition by an invertible basis change exposing a fixed polar pivot.
    This changes no allowed affine factor, and all masks are converted back.
    """
    if solve(basis(quad(U))[0],y) is None:return
    n=len(U)
    options=[]
    for j,J in [(9,[10,15]),(10,[9]),(10,[15])]:
        T=[1<<i for i in range(n)]
        T[j]^=sum(1<<h for h in J)
        V=[lin(U,t)for t in T]
        M,K=setup(V,y)
        weights=[len(trim([(v[i]<<n)|v[h] for v in K])) for i,h in combinations(range(1,n),2)
                 if M[i]>>h&1 and not any(k[i]>>h&1 for k in K)]
        if weights:options.append((min(weights),T,V))
    _,T,V=min(options)
    T.append(1<<n)
    for t,op in pairs(V,y,stats):
        yield t,[[inds(combine(T,r)) for r in gate] for gate in op]


def mixed():
    target=B[20]^B[21]
    full=basis(B[:14]+[B[j] for j in [15,17,19,20,21]])[0]
    ct=Counter();stats=Counter();ans={}
    def extend(U,R,ops):
        n=len(U)
        if n<=18:print('level',n,ct,flush=True)
        ct['prefix_'+str(n)]+=1
        if not R:
            assert len(U)==22 and U==trace(ops)
            assert U[15]==B[15] and U[17]==target
            assert set(span(U[19:]))==set(span([B[17],B[19],B[20]]))
            k=tuple(sorted(span([rem(full,U[j]) for j in [14,16,18]])))
            assert len(set(k))==8
            ans.setdefault(k,ops)
            return
        Q=basis(quad(U))[0]
        for mask,y in enumerate(span(R)):
            if not mask:continue
            j=(mask&-mask).bit_length()-1
            nxt=R[:j]+R[j+1:]
            if 22-n==len(R):
                t=single(U,y)
                if t is not None:extend(U+[y],nxt,ops+[t])
                continue
            assert n==18 and len(R)==3
            # In this branch no direct one-product target exists, so exactly
            # one non-output intermediate must precede the third target.
            assert single(U,y) is None
            seen=set()
            D=basis(U+[y])[0]
            for label,gen in [('parallel',pair3(U,y,stats)),('serial',serial_lifts(U,y,Q))]:
                for t,add in gen:
                    key=rem(D,t)
                    if key not in seen:
                        seen.add(key);ct['third_'+label]+=1
                        extend(U+[t,y],nxt,ops+add)

    first=Counter()
    assert serial_candidates(B[:14],[15,17,19,20,21])==[]
    for t,ops in pairs(B[:14],B[15],first):
        U=B[:14]+[t,B[15]]
        Q=basis(quad(U))[0]
        assert solve(Q,target) is None
        D=basis(U+[target])[0]
        seen=set()
        for x,op in serial_lifts(U,target,Q):
            k=rem(D,x)
            ct['second_lifts']+=1
            if k not in seen:
                seen.add(k)
                extend(U+[x,target],[B[17],B[19],B[20]],EQS[:3]+ops+op)
        if seen:ct['second_sources']+=1
    print('first',first)
    print('third parallel',stats)
    print('branches',ct)
    print('distinct full spaces',len(ans))
    return list(ans.values())


def serial_candidates(U,targets):
    Q=basis(quad(U))[0]
    return [m for m,y in enumerate(span([B[i]for i in targets]))
            if m and next(serial_lifts(U,y,Q),None) is not None]


if __name__=='__main__':
    result=mixed()
    Path('xor_second.json').write_text(json.dumps(result)+'\n')
