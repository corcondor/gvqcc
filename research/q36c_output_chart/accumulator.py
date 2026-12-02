"""Research only. Drop-in replacement for #633 fused.add_prod.
Requires the original frame helpers (TENSOR, comb, bits) and disjoint banks.
No change to rank-one product count or measurement order.
"""
from collections import Counter

stats = Counter()

def stars(mask):
    p = (mask & -mask).bit_length() - 1
    return p, mask ^ (1 << p)

def dist(a,b):
    if a is None:
        return b[1].bit_count() if b else 0
    if b is None:
        return a[1].bit_count()
    return ((a[1]^b[1]).bit_count() if a[0]==b[0]
            else a[1].bit_count()+b[1].bit_count())

def build_accumulator(TENSOR,comb,bits):
    def trans(gs,a,b,output=False):
        def emit(x):
            if x is not None:
                p,mask=x
                gs.extend((33,(p,j) if output else (j,p),None,None)
                          for j in bits(mask))
        if a is not None and b is not None and a[0]==b[0]:
            emit((a[0],a[1]^b[1]))
        else:
            emit(a);emit(b)

    def accum(gs,ar,br,outs):
        terms=[]
        for a,b,w in TENSOR:
            aa=comb(ar,a);bb=comb(br,b);oo=sum(1<<outs[i] for i in bits(w))
            assert aa and bb and oo and not (aa&bb or (aa|bb)&oo)
            terms.append((stars(aa),stars(bb),stars(oo)))
        masks=[0,0,0]
        for term in terms:
            for j,(p,v) in enumerate(term):
                masks[j]|=v|1<<p
        assert not (masks[0]&masks[1] or masks[0]&masks[2] or masks[1]&masks[2])
        n=len(terms);none=(None,None,None)
        cost=lambda a,b:sum(dist(x,y) for x,y in zip(a,b))
        e=[cost(none,t) for t in terms];d=[[cost(t,u) for u in terms] for t in terms]
        def route_cost(p):
            return e[p[0]]+sum(d[i][j] for i,j in zip(p,p[1:]))+e[p[-1]]
        best=list(range(n));bc=route_cost(best)
        for s in (min(range(n),key=e.__getitem__),0,n-1):
            cur=s;todo=set(range(n));todo.remove(s);order=[s]
            while todo:
                nxt=min(todo,key=lambda j:(d[cur][j],j))
                todo.remove(nxt);order.append(nxt);cur=nxt
            c=route_cost(order)
            if c<bc:best=order;bc=c
        for _ in range(4):
            improve=False
            for l in range(n-1):
                for r in range(l+1,n):
                    a,b=best[l],best[r]
                    prev=best[l-1] if l else None
                    nxt=best[r+1] if r+1<n else None
                    old=(e[a] if prev is None else d[prev][a])+(e[b] if nxt is None else d[b][nxt])
                    new=(e[b] if prev is None else d[prev][b])+(e[a] if nxt is None else d[a][nxt])
                    if new<old:
                        best[l:r+1]=reversed(best[l:r+1]);bc+=new-old;improve=True
            if not improve:break
        assert bc==route_cost(best)
        begin=len(gs);prev=none
        for i in best:
            t=terms[i]
            for j in range(3):trans(gs,prev[j],t[j],j==2)
            gs.append((49,tuple(s[0] for s in t),None,None));prev=t
        for j in range(3):trans(gs,prev[j],None,j==2)
        assert len(gs)-begin==n+bc
        stats.update(products=1,paid=n,reset_cx=2*sum(e),persistent_cx=bc)
    return accum
