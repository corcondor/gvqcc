from scank import *
def proj(Q,v):
    for p in sorted(Q,reverse=True):
        if v>>p&1:v^=Q[p][0]
    return v
def extend(pref,pt):
    T=basis(tensor(p,t) for u, v, t in pref for p in (u,v))
    assert len(T)==180
    opts={}
    for u,v in itertools.combinations(U,2):
        ker=oker(tuple(pt[u]+pt[v]))
        p=[proj(T,tensor(u,t))for t in ker]
        q=[proj(T,tensor(v,t))for t in ker]
        if max(rank(p),rank(q))==0 or min(rank(p),rank(q))<1:continue
        for j in range(1,1<<len(ker)):
            a,b=apply(p,j),apply(q,j)
            if a and b and a!=b:opts.setdefault(tuple(sorted([a,b])),[]).append((u,v,apply(ker,j)))
    return opts
def search(line,n):
    sd,P,pt,G=pools(line); rng=random.Random(sd+543*n)
    X,Y=lift(G)
    if len(intersection(X,Y))<90:return
    cache={}
    for m in range(16):
        rng.shuffle(G)
        X,Y=lift(G)
        I=intersection(X,Y)
        pref=sorted([G[i]for i in I])
        if tuple(pref)in cache:continue
        opts=cache[tuple(pref)]=extend(pref,pt)
        if not opts or rank([s for g in opts for s in g])<8:continue
        keys=list(opts)
        log('pref',sd,len(keys),len(cache))
        CT=0
        for sh in range(1500):
            R={}; trail=[]
            for attempt in range(32):
                if len(R)==8:break
                u,v=k=rng.choice(keys)
                if all(red(R,z)[0]for z in (u,v,u^v)):
                    add(R,u);add(R,v);trail.append(rng.choice(opts[k]))
            if len(R)!=8:continue
            CT+=1
            gates=pref+trail
            rng.shuffle(gates)
            gates.sort(key=lambda c:bool(pt2L7(c[1])&8))
            BW=bs([tensor(w,t)for p,q,t in gates for w in (p,q)])
            mod.sd=sd;mod.sh=sh
            D=specialize(gates,BW)
            if D:
                D.update(P=P,line=line.strip(),serial=n)
                log('solved',n,sd,sh,D['rk_r'],CT,counts)
                verify(D)
                (SCR/f'candidate{BANK}.json').write_text(json.dumps(D))
                return D
            if CT%100==0:log(CT,counts)
        log('end',CT,counts)
        if CT>=900:return
if __name__=='__main__':
    for i,line in enumerate(Path(sys.argv[3]).read_text().splitlines()):
        if search(line,i):break
