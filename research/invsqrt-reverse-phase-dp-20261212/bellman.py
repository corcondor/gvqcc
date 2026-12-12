"""Reverse min/expectation dynamic program, units are 2^(-cap-n)."""
from heapq import heappop,heappush
from functools import lru_cache
from search import TARGET, expand, UtoW, lower, quotient

def matrix_rank(m):
    a,b=m&3,m>>2
    return int(bool(m))+int(bool(a and b and a!=b))

@lru_cache(None)
def free(V,U,W):
    for w in UtoW(U)+W:
        V=tuple(min(V[d],V[d^w]) for d in range(16))
    return V

@lru_cache(None)
def hmr(V,m):
    assert all((V[d]+V[d^m])%2==0 for d in range(16))
    return tuple((V[d]+V[d^m])//2 for d in range(16))

def plan(n,cap):
    # Scale by 2^n higher to cover reversed prefixes with live ancillas.
    unit=1<<(cap+n)
    start=((),(),tuple(unit*matrix_rank(i) for i in range(16)),TARGET)
    scores={start:(0,0)}
    previous={}
    queue=[(0,0,0,start)]
    winner=None
    best=cap*unit+1
    popped=0
    while queue:
        estimate,p,steps,k=heappop(queue)
        if estimate>=best: break
        if scores[k]!=(p,steps):continue
        U,W,V,R=k
        popped+=1
        if not(U or W or R):
            assert estimate==unit*p+V[0]
            if estimate<best:
                best,winner=estimate,k
            continue
        for cost,op,X,Y in expand(U,W,range(16),n):
            Q=tuple(t for t in R if t not in quotient(Y))
            count=p+cost
            floor=count+lower(X,Y,Q)
            if floor*unit>=best:continue
            T=hmr(V,op[1]) if op[0]=='erase' else V
            T=free(T,X,Y)
            estimate=floor*unit+min(T)
            if estimate>=best:continue
            k2=(X,Y,T,Q)
            if scores.get(k2,(cap+1,0))<=(count,steps+1):continue
            scores[k2]=(count,steps+1)
            previous[k2]=(k,op)
            heappush(queue,(estimate,count,steps+1,k2))
    assert winner is not None
    ops=[]
    while winner!=start:
        winner,op=previous[winner]
        ops.append(op)
    return dict(helpers=n,mean=best/unit,popped=popped,ops=ops)
if __name__=='__main__':
    for n in [2,3,4]:
        print(plan(n,10-n),flush=True)
