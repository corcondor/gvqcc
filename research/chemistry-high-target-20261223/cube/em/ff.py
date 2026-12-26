from inner import *
import subprocess,time,random
from pathlib import Path
def system(U,m,v):
    R={};nulls=[]
    for x in U:
        z,c=add(R,m&x,x)
        if not z:nulls.append(c)
    z,c=red(R,m&v)
    if z:return None
    return nulls,c
def candidate(U,T,A,seed,rows):
    full=(1<<len(rows))-1
    rng=random.Random(seed)
    collect={}
    for i,row in enumerate(rows):
        k=next(iter(row.values()))&~0x70
        collect.setdefault(k,[]).append(i)
    groups=[sum(1<<i for i in s)for s in collect.values() if len(s)>1]
    def diff(v):
        z=0
        for g in groups:z|=g&(v^(-bool(v&g&-g)))
        return z
    def split(V):
        B={};new=[];K=[]
        for v in V:
            r,m=add(B,diff(v),v)
            if r:new.append(v)
            else:K.append(m)
        return new,K
    J,K=split(U)
    Q,R=split(T)
    if len(J)<2:return
    BA=bs(A)
    for attempt in range(28):
        if not attempt:a,b=J[0],J[1]
        else:
            x,y=rng.sample(range(1,1<<len(J)),2)
            a,b=apply(J,x),apply(J,y)
        u,v=diff(a),diff(b)
        sx=[u&g for g in groups]+[v&g for g in groups]
        dep={};disc=[]
        for g in sx:add(dep,g)
        for q in Q:
            r,m=add(dep,diff(q),q)
            if not r:disc.append(m)
        res,c0=red(dep,u&v)
        if res:continue
        for sub in range(6):
            c=c0^apply(disc,rng.getrandbits(len(disc)))
            w=diff(c)
            ma=mb=mc=va=vb=vc=0
            for g in groups:
                dg,eg,fg=g&u,g&v,g&w
                if not dg and not eg:continue
                # Delta equations pin the two leading bits except on rank-one blocks.
                opts=[(i,j)for i in (0,1)for j in (0,1)if (dg&eg)^(-i&eg)^(-j&dg)==fg]
                i,j=rng.choice(opts)
                if eg or j:ma|=g;va|=dg^(-i&g)
                if dg or i:mb|=g;vb|=eg^(-j&g)
                mc|=g;vc|=fg^(-(i&j)&g)
            ka=system(K,ma,a^va)
            kb=system(K,mb,b^vb)
            kc=system(R,mc,c^vc)
            if not ka or not kb or not kc:continue
            ka,aa=ka;kb,bb=kb;kc,cc=kc
            ca,cb,cc=a^aa,b^bb,c^cc
            if not red(BA,cc)[0] and all(not red(BA,x)[0] for x in kc):continue
            assert ((ca&cb)^cc)&mc==0
            assert all(not x&mc for x in kc)
            free=full^mc
            for g in groups:
                if not g&mc:free&=~(g^(g&-g))
            n=len(K)
            yield ca,cb,cc,ka,kb,kc,free
def factor_grouped(U,T,A,seed,rows):
    def ws(v):return ' '.join('%x'%((v>>(i*64))&((1<<64)-1)) for i in range(4))
    for i,(ca,cb,cc,ka,kb,kc,free) in enumerate(candidate(U,T,A,seed,rows)):
        header=f'{len(ka)} {len(kb)} {len(kc)} {len(A)} {seed*200+i}\n'
        inp=header+'\n'.join(map(ws,[ca,cb,cc,free]+ka+kb+kc+A))+'\n'
        p=subprocess.run([Path(__file__).resolve().parent/'fiber'],input=inp,text=True,capture_output=True)
        if p.returncode==2:continue
        p.check_returncode()
        r=[int(t,16)for t in p.stdout.split()]
        def join(x):return sum(w<<(64*i) for i,w in enumerate(x))
        a,b=join(r[:4]),join(r[4:])
        assert not red(bs(U),a)[0] and not red(bs(U),b)[0]
        assert red(bs(A),a&b)[0] and not red(bs(T),a&b)[0]
        print('fiber',len(U),i,p.stderr.strip(),flush=True)
        return a,b
    return None
