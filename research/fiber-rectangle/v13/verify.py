"""Part XIII: exact finite examples. Run without -O, Python 3.10+, no packages.

The trine is conjugated by diag(1,sqrt(3)) for rational entries. This is a
similarity, not a change of metric in the physical construction. The two-port
check uses ordinary orthonormal coordinates. No floating-point simulations.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
import json


def add(A, B):
    return tuple(a+b for a, b in zip(A, B))


def scale(r, A):
    return tuple(r*a for a in A)


def mul(A, B):
    a,b,c,d = A
    e,f,g,h = B
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def tr(A):
    return A[0]+A[3]


def det(A):
    return A[0]*A[3]-A[1]*A[2]


def inv(A):
    a,b,c,d = A
    assert det(A)>0 and a>0
    return scale(Q(1)/det(A), (d,-b,-c,a))


I = tuple(map(Q, (1,0,0,1)))
Z = scale(0, I)


def barrier(effects, steps=2, r=1):
    # d=2, phi=1/r and m=d*r^2. Keep all branches for these small cases.
    assert steps==2*r*r
    phi = Q(1,r)
    u = 2/phi
    total = Z
    for E in effects:
        assert E[1]==3*E[2] and tr(E)>0 and det(E)>=0
        total = add(total,E)
    assert total==I
    leaves=[]
    def descend(history,X,prob,w):
        v = u+len(history)
        old = tr(inv(add(scale(v,I),scale(-1,X))))
        assert old<=phi
        if len(history)==steps:
            leaves.append((history,prob,scale(1/v,w)))
            return
        H = inv(add(scale(v+1,I),scale(-1,X)))
        delta = old-tr(H)
        assert delta>0
        scores = [tr(mul(H,A))+tr(mul(mul(H,H),A))/delta for A in effects]
        S = sum(scores)
        assert 0<S<=phi+1
        for i,s in enumerate(scores):
            p = s/S
            t = S/((phi+1)*s)
            assert t*s<=1 and p*t==1/(phi+1)
            new = list(w)
            new[i]+=t
            descend(history+str(i), add(X,scale(t,effects[i])),prob*p,new)
    descend('',Z,Q(1),[Q(0)]*len(effects))
    assert sum(p for _,p,_ in leaves)==1
    mean = [sum(p*w[i] for _,p,w in leaves) for i in range(len(effects))]
    assert mean==[Q(r*r,(1+r)**2)]*len(effects)
    return leaves


def psd_rank(mat):
    """Exact symmetric elimination by congruence, skipping zero rows."""
    assert all(tuple(row)==col for row,col in zip(mat,zip(*mat)))
    A = [list(map(Q,row)) for row in mat]
    rank=0
    for i in range(len(A)):
        pivot=A[i][i]
        assert pivot>=0
        if pivot==0:
            assert not any(A[i][i:])
            continue
        rank+=1
        for j in range(i+1,len(A)):
            if A[j][i]:
                c=A[j][i]/pivot
                for l in range(i+1,len(A)):
                    A[j][l]-=c*A[i][l]
    return rank


def two_ports(d):
    # Normalized input-first tester. X=(I+swap/d)/(d²+1); successful
    # elements are normalized Bell projectors times I/(d²+1).
    ports = list(product(range(d),repeat=2))
    triples = list(product(range(d),repeat=3))
    x = lambda i,j: Q(d*(i==j)+(i==j[::-1]),d*(d*d+1))
    assert sum(x(p,p) for p in ports)==1
    assert psd_rank([[x(p,q) for q in ports] for p in ports])==d*d
    def T(i,j,h):
        return Q(int(i[0]==i[h] and j[0]==j[h] and i[3-h]==j[3-h]),d*(d*d+1))
    fail = [[(i[0]==j[0])*x(i[1:],j[1:])-T(i,j,1)-T(i,j,2)
              for j in triples] for i in triples]
    rank = psd_rank(fail)
    # Choi matrix of the reduced successful port, tracing out the other.
    for h in [1,2]:
        for i,j,l,m in product(range(d),repeat=4):
            def idx(u,v,t):
                return (u,v,t) if h==1 else (u,t,v)
            assert sum(T(idx(i,l,t),idx(j,m,t),h) for t in range(d))==Q(int(i==l and j==m),d*d+1)
    return dict(d=d,success=str(Q(2,d*d+1)),failure_rank=rank)


def compression(d,k):
    # Exact Gram coefficients of all coordinate-subset Kraus matrices.
    subsets=list(combinations(range(d),k))
    count=comb(d-1,k-1)
    for i,j in product(range(d),repeat=2):
        w=Q(sum(i in s and j in s for s in subsets),count)
        assert w==(1 if i==j else Q(k-1,d-1))
    fidelity=Q(len(subsets)*k*k,count*d*d)
    assert fidelity==Q(k,d)
    return dict(d=d,k=k,records=len(subsets),entanglement_fidelity=str(fidelity),
                diamond_error=str(2*(1-fidelity)))


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    trine = [scale(Q(1,6),E) for E in [(4,0,0,0),(1,3,1,3),(1,-3,-1,3)]]
    assert all(det(E)==0 for E in trine)
    rows=barrier(trine)
    other = [scale(Q(1,6),E) for E in [(2,0,0,1),(4,0,0,5)]]
    assert len(barrier(other,8,2))==256
    # 24 -> 22 Gram rank: antisymmetric differences are precisely the kernel.
    images=list(range(24)); images[6],images[7]=1,0
    gram=[[int(i==j) for i in images] for j in images]
    assert psd_rank(gram)==22 and sum(sum(row)==2 for row in gram)==4
    print(json.dumps(dict(trine_branches=[dict(path=h,probability=str(p),weights=list(map(str,w)))
                                        for h,p,w in rows],
          higher_rank_barrier=dict(paths=256,mean='4/9'),
          two_port_testers=[two_ports(d) for d in (2,3,4)],
          sector_checks=[compression(8,2),compression(24,22)],
          fold_gram_rank=22), indent=2))


if __name__=='__main__':
    main()
