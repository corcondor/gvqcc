from inner import *
def greedy(U,n,ctl,seed=0,verbose=False,first_mask=0):
    size=len(U)
    R=[1<<i for i in range(n)];V=list(U[:n]);recipes=[];B=bs(U)
    assert len(B)==len(U)
    lower=(1<<size)-1
    pairs=[];sp=bs(R);marks=[]
    import random
    rng=random.Random(seed)
    def attempt(i,j,B,pairs,sp):
        p=V[i]&V[j]
        z,m=add(B,p,1<<(size+len(pairs)))
        if z:pairs.append((i,j));return
        x=m&lower
        if not add(sp,x)[0]:return
        prev=(m>>size)^(1<<len(pairs))
        use=[(i,j)]+[pairs[t]for t in ids(prev)]
        return x,use
    def put(x,use):
        if x>>ctl & 1:
            assert U[ctl]==V[17]&V[10]
            x^=1<<ctl
            use=use+[(17,10)]
        assert XX(V[i]&V[j] for i,j in use)==apply(U,x)
        V.append(apply(U,x));R.append(x);recipes.append(use)
    i=1
    while len(R)<size:
        if i<len(V):
            if i!=ctl:
                for j in range(i):
                    if j==ctl:continue
                    q=attempt(i,j,B,pairs,sp)
                    if q:put(*q)
            i+=1
            continue
        alt=B.copy();pp=pairs[:];ss=sp.copy();candidates=[]
        for j in range(1,len(V)):
            if j==ctl:continue
            q=attempt(ctl,j,alt,pp,ss)
            if q:candidates.append(q)
        if not candidates:raise ValueError(('not closed',len(R),size))
        if verbose:print('step',len(R),'choices',len(candidates),flush=True)
        marks.append(len(R))
        if first_mask and len(marks)==1:
            assert 0<first_mask<(1<<len(candidates))
            x=XX(candidates[i][0] for i in ids(first_mask))
            use=[p for i in ids(first_mask) for p in candidates[i][1]]
        else:
            x,use=rng.choice(candidates) if seed else candidates[0]
        assert add(sp,x)[0];put(x,use)
    return R,recipes,marks
