"""Reverse search. Each row stores a*y where y is a parity of two inputs.
A flag is a 4-bit coefficient mask for a*y_i*z_j, i,j=0,1.
State: live row labels, live flag labels, free suffix signs, unvisited angles.
"""
from functools import lru_cache
from heapq import heappop, heappush
from itertools import product

TARGET=(1,2,4,8,15)

def outer(u,v):
    return (v if u&1 else 0) | ((v<<2) if u&2 else 0)

def span(rows):
    ans={0}
    for x in rows:
        ans.update([a^x for a in ans])
    return tuple(sorted(ans))

@lru_cache(None)
def space(rows):
    return span(rows)

def join(A, B):
    return tuple(sorted(A+B))

@lru_cache(None)
def quotient(w):
    return tuple(i for i in TARGET if i in space(w))

@lru_cache(None)
def lower(U,W,R):
    # The prefix must supply all live flags and all still outstanding rotations.
    # Each pays for at most one dimension of their span. Their column space
    # must in turn lie in the span of the row helpers produced by the prefix.
    wc=join(W,R)
    ys=U+tuple(((v>>j)&1)|(((v>>(j+2))&1)<<1) for v in wc for j in (0,1))
    return (len(space(wc)).bit_length()-1)+(len(span(ys)).bit_length()-1)

def expand(U,W,F,n):
    # Reverse a row generation or an HMR. Pairs are measured with free CZ.
    for i,u in enumerate(U):
        yield 1,('row',u),U[:i]+U[i+1:],W
    if len(U)+len(W)<n:
        for u in (1,2,3):
            if u not in space(U):
                yield 0,('erase_row',u),join(U,(u,)),W
        # Erase a flag only if a later sign recipe is available.
        for f in F:
            if f not in space(W):
                yield 0,('erase',f),U,join(W,(f,))
    for i,w in enumerate(W):
        other=W[:i]+W[i+1:]
        for x in other:
            yield 0,('cx',x,x^w),U,join(other,(x^w,))
        for u,v in product(U,(1,2,3)):
            h=w^outer(u,v)
            if h and h in space(other):
                continue
            before=join(other,(h,)) if h else other
            yield 1,('flag',u,v,h),U,before

@lru_cache(None)
def extend(F,U,W):
    return span(F+UtoW(U)+W)

def UtoW(U):
    return tuple(outer(u,z) for u in U for z in (1,2))

def solve(n,cap,allow_delay=True):
    start=((),(),(0,),TARGET)
    best={start:(0,0)}
    path={}
    queue=[(0,0,start)]
    popped=0
    while queue:
        paid,steps,key=heappop(queue)
        if best[key]!=(paid,steps):continue
        popped+=1
        U,W,F,R=key
        if not (U or W or R):
            rows=[]
            while key!=start:
                key,op=path[key]
                rows.append(op)
            return dict(helpers=n,cap=cap,popped=popped,paid=paid,ops=rows)
        for c,op,X,Y in expand(U,W,F,n):
            if paid+c>cap:continue
            R2=tuple(i for i in R if i not in quotient(Y))
            if paid+c+lower(X,Y,R2)>cap:continue
            F2=extend(F if allow_delay else (0,),X,Y)
            k=(X,Y,F2,R2)
            score=(paid+c,steps+1)
            if score>=best.get(k,(cap+1,0)):continue
            best[k]=score
            path[k]=(key,op)
            heappush(queue,(*score,k))
    return dict(helpers=n,cap=cap,popped=popped,paid=None)

if __name__=='__main__':
    for n in (2,3,4):
        for c in range(6,9):
            z=solve(n,c)
            print(z,flush=True)
            if z['paid'] is not None:break
