from samplelev import *
from functools import lru_cache as cache
def red(a,v):
 for w in a:v=min(v,v^w)
 return v
def norm(a,v):
 return red(a,v)
# Correct canonical echelon hyperplane: eliminate row with LOWEST pivot among non-orthogonal rows
def drops(V):
 for i,x in enumerate(V):
    for z in range(1<<i):
        yield tuple([y^(x if z>>l&1 else 0)for l,y in enumerate(V[:i])]+[*V[i+1:]]),x
@cache(None)
def costs(V):
    Q=qspace(V)
    a={0:(0,[])}
    for g in [512,*span(V)[1:]]:
        k=g.bit_length()-1
        for i in range(k-1,-1,-1):
            if g>>(i+1)&((1<<(k-i-1))-1):break
            # g=T(k+1)+glo where glo indices<=i+1
            for z in range(1<<(k-i-1)):
                # f=T_{i+1}+... + glo iff sum odd
                h=(1+2*z)<<i; t=h^((g^(1<<k)) if h.bit_count()%2 else 0)
                u=red(Q,t);c=2*(k-i)-1
                if u==0:continue
                if u not in a or a[u][0]>c:a[u]=(c,[(g,i,h)])
    # min-plus xor closure
    for u,(c,ops) in sorted(a.copy().items(),key=lambda z:z[1][0]):
        if c>8:break
        for w,(k,prev)in a.copy().items():
            if w^u not in a or a[w^u][0]>c+k:a[w^u]=(c+k,ops+prev)
    return a
@cache(None)
def f(V):
    Q=qspace(V)
    H=span([1<<j for j in range(9) if 1<<j not in [1<<(w.bit_length()-1) for w in Q]])
    ans={} if V else {w:(float(c),('pay',p)) for w,(c,p) in costs(V).items()}
    for U,x in drops(V):
        sub=f(U); q=qspace(U)
        if not sub:continue
        shifts=span(rref([red(q,w) for w in Q if red(q,w)])); d=red(q,x)
        for t in H:
            for s in shifts:
                u=red(q,t)^s
                if u not in sub or u^d not in sub:continue
                C=(sub[u][0]+sub[u^d][0])/2
                if t not in ans or ans[t][0]>C:ans[t]=(C,('drop',x,U,s,u,u^d))
    # allow clearing debt right before gate
    for v,(c,p) in costs(V).items():
        if c>7:continue
        for w,(k,prev) in ans.copy().items():
            if w^v not in ans or ans[w^v][0]>k+c:ans[w^v]=(k+c,('then',p,prev))
    return ans
def desc(V):return [thresholds(w) for w in V]
if __name__=='__main__':
 for V in [A0,rref(A0+(2,)),rref(A0+(2,16))]:
    print(desc(V),f(V)[0],f.cache_info(),flush=True)
