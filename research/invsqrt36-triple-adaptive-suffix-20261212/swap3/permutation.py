"""A five-selector certificate excluding length 27 for the fixed symbol encoding.
Original circuit builder Syed Asad Ali. See NOTICE.
"""
from swap_bound import *
S=[0,4,19,1025,1026]
def symbols():
    W=[];lanes=[]
    for name,G in GROUPS.items():
        n=len(G)//2
        for block in [G[:n],G[n:]]:
            x=[1<<WIRES.index(j)for j in block]
            if name!='A':x=[u^sum(x)for u in x]+[sum(x)]
            lanes.append(list(range(len(W),len(W)+len(x))))
            W+=x
    return W,lanes
def apply_matrix(v,M):
    result=0
    for i,m in enumerate(M):
        if v>>i&1:result^=m
    return result
def signature(v,basis):
    return sum(((v&b).bit_count()%2)<<i for i,b in enumerate(basis))
def distance_to(p,q,lane):
    # Relative permutation q^{-1} after p on that orbit.
    relative={j:q.index(p[j])for j in lane}
    rem=set(lane);cost=len(lane)
    while rem:
        j=min(rem)
        while j in rem:
            rem.remove(j);j=relative[j]
        cost-=1
    return cost
def lowerbound(P,lane):
    best=(0,0,(),[])
    for k in range(2,len(S)+1):
        capacity=(k*k)//4
        for X in combinations(S,k):
            distances=[distance_to(P[i],P[j],lane)for i,j in combinations(X,2)]
            total=sum(distances)
            if best[1]==0 or total*best[1]>capacity*best[0]:
                best=(total,capacity,X,distances)
    total,cap,_,_=best
    return (total+cap-1)//cap,best
if __name__=='__main__':
    U=data_spans()
    W,lanes=symbols()
    assert len(set(W))==24
    P={}
    for c in S:
        assert len(set(signature(w,U[c]) for w in W))==24
        P[c]=[W.index(apply_matrix(w,matrix(c)))for w in W]
        for lane in lanes:assert sorted(P[c][j]for j in lane)==lane
        print('selector',c,'distinct signatures 24; output sources',P[c])
    assert P[0]==list(range(24))
    distances=[distance_to(P[i],P[j],list(range(24))) for i,j in combinations(S,2)]
    total=sum(distances);cap=len(S)**2//4
    print('pair distances',distances,'sum',total,'capacity per switch',cap)
    assert total==160 and cap==6
    slack=27*cap-total
    penalty=2*(len(S)-1)
    print('length 27 slack',slack,'minimum cost above distance if there is a cross-orbit switch',penalty)
    assert slack<penalty
    lower=[]
    for lane in lanes:
        b,proof=lowerbound(P,lane)
        print('lane',lane,'sum,divisor,selectors,distances',proof,'lower bound',b)
        lower.append(b)
    assert lower==[4,4,3,3,7,7]
    print('fixed-encoding transposition lower bound',sum(lower))
