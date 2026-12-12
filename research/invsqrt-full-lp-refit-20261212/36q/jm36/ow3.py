import pickle, sys, itertools
d=pickle.load(open("ow.pkl","rb")); X,Y,B,prods=d["X"],d["Y"],d["B"],d["prods"]
one=X[0]
def reduce_(basis,v):
    for p in sorted(basis,reverse=True):
        if v>>p&1: v^=basis[p]
    return v
def mk(vs):
    bs={}
    for v in vs:
        v=reduce_(bs,v)
        if v:
            p=v.bit_length()-1
            for q in list(bs):
                if bs[q]>>p&1: bs[q]^=v
            bs[p]=v
    return bs
def inspan(bs,v): return reduce_(bs,v)==0
def canon(bs): return tuple(sorted(bs.values()))
# B coordinates
Bb=mk(B); assert len(Bb)==22
# coordinate map: express v in B basis via tracking
def coords(v):
    # solve v = sum B_i
    rows={}  # pivot -> (vec, mask)
    for i,b in enumerate(B):
        m=1<<i; x=b
        for p in sorted(rows,reverse=True):
            if x>>p&1: x^=rows[p][0]; m^=rows[p][1]
        rows[x.bit_length()-1]=(x,m)
    x=v; m=0
    for p in sorted(rows,reverse=True):
        if x>>p&1: x^=rows[p][0]; m^=rows[p][1]
    assert x==0; return m
def lin(mask): 
    v=0
    for i in range(22):
        if mask>>i&1: v^=B[i]
    return v
Yb=mk(Y)
deps=[]
for k,(a,b,c,tg) in enumerate(prods):
    m=coords(a)|coords(b)|coords(c)
    deps.append({j for j in range(11) if m>>(11+j)&1})
print("deps",deps)
best=[None]
def needs_after(done_set, order_rest):
    # future needs: a,b,c of products not done, and Y
    vs=[]
    for j in range(11):
        if j not in done_set: vs+= [coords(prods[j][0]),coords(prods[j][1]),coords(prods[j][2])]
    vs+=[coords(y) for y in Y]
    # project onto columns: X (0..10) and done products
    keep=(1<<11)-1
    for j in done_set: keep|=1<<(11+j)
    return mk([lin(m&keep) for m in vs])
seen=set(); sols=[]
def dfs(S, done, fresh, trace):
    if len(done)==11:
        if all(inspan(S,y) for y in Y):
            sols.append((len(S)-len(Yb),fresh,trace,canon(S)))
        return
    key=(canon(S),frozenset(done))
    if key in seen: return
    seen.add(key)
    for k in range(11):
        if k in done or not deps[k]<=done: continue
        a,b,c,tg=prods[k]
        if not(inspan(S,a) and inspan(S,b) and inspan(S,c)): continue
        nd=done|{k}
        K=needs_after(nd,None)  # needs projected to X+done products (includes k's own new column? no: new col is product k)
        # K expressed in old coordinates must lie in S; new product direction handled separately
        Kv=[v for v in K.values()]
        # drop the component along product k from needs: needs projected with keep incl k; split
        Kold=mk([lin(coords(v)&~(1<<(11+k))) for v in Kv])
        if not all(inspan(S,v) for v in Kold.values()): continue
        newv=(a&b)^c
        for cc in {c, c^a, c^b, c^a^b^one}:
          if inspan(mk(list(Kold.values())+[one,a,b]),cc): continue
          c=cc
          if True:
            # in-place: enumerate hyperplanes W ⊇ Kold+one, c∉W
            base=mk(list(Kold.values())+[one,a,b])
            if inspan(base,c): pass
            else:
                comp=[]; cur=dict(base)
                for v in S.values():
                    if not inspan(cur,v): comp.append(v); cur=mk(list(cur.values())+[v])
                # quotient basis comp; functional phi with phi(c)=1
                # coords of c in comp mod base
                def qc(v):
                    r=[]; 
                    for i in range(len(comp)):
                        pass
                    # brute: find mask
                    for m in range(1<<len(comp)):
                        w=v
                        for i in range(len(comp)):
                            if m>>i&1: w^=comp[i]
                        if inspan(base,w): return m
                cm=qc(c); n=len(comp)
                for phi in range(1<<n):
                    if bin(phi&cm).count("1")%2!=1: continue
                    W=list(base.values())+[comp[i]^(comp[j] if 0 else 0) for i in range(n) if not(phi>>i&1)]
                    # elements with phi=0: those comp with phi bit 0, plus sums of pairs with phi bit 1
                    ones=[i for i in range(n) if phi>>i&1]
                    W+= [comp[ones[0]]^comp[i] for i in ones[1:]]
                    S2=mk(W+[newv])
                    dfs(S2,nd,fresh,trace+[(k,"in")])
        dfs(mk(list(S.values())+[newv]),nd,fresh+1,trace+[(k,"fresh")])
Sx=mk(X)
dfs(Sx,frozenset(),0,[])
from collections import Counter
print("finals",len(sols),Counter((g,f) for g,f,_,_ in sols),"states",len(seen))
pickle.dump(sols,open("finals3.pkl","wb"))
