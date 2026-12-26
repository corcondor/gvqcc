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
    # The initial J[1] (p3) is constant on all two-row blocks, leaving
    # either two free input bits or one free bit in the a operand.
    count=1<<len(J)
    yield_a=[]
    order=rng.sample(range(4,count),min(count-4,5800))
    by_pairs=[g for g in groups if g.bit_count()==2]
    order=[apply(J,v)for v in order]
    v3=diff(J[1])
    def slope_priority(val):
        v=diff(val)
        p=sum(bool(g&v)for g in by_pairs)
        bad=sum((g&v) in (0,g&v3)for g in groups if g.bit_count()>2)
        return abs(p-5)+1.5*bad
    order.sort(key=slope_priority)
    yield_a+=order[:900]+[J[0]]
    for attempt,a in enumerate(yield_a):
        if attempt>100 and len(J)>11 and slope_priority(a)>4:continue
        b=J[1]
        u,v=diff(a),diff(b)
        sx=[u&g for g in groups]+[v&g for g in groups]
        dep={};disc=[]
        for g in sx:add(dep,g)
        for q in Q:
            r,m=add(dep,diff(q),q)
            if not r:disc.append(m)
        res,c0=red(dep,u&v)
        if res:continue
        # Minimize offsets fixing a on the remaining two-row blocks.
        groups2=[g for g in by_pairs if (g&u)and not(g&v)]
        masks=rng.sample(range(1<<len(disc)),min(1<<len(disc),1024))
        def cost(m):
            w=diff(c0^apply(disc,m))
            return sum(bool(g&w)for g in groups2)
        masks.sort(key=cost)
        choices=[]; used=set()
        for m in masks:
            if (m>>2) in used:continue
            used.add(m>>2);choices.append(m)
        choices=choices[:12 if len(J)<=6 else 4]
        if len(U)<=71:
            choices.sort(key=lambda x:abs(cost(x)-4))
        for sub in choices:
            c=c0^apply(disc,sub)
            w=diff(c)
            ma=mb=mc=va=vb=vc=patch=0
            for g in groups:
                dg,eg,fg=g&u,g&v,g&w
                if not dg and not eg:continue
                # Delta equations pin the two leading bits except on rank-one blocks.
                opts=[(i,j)for i in (0,1)for j in (0,1)if (dg&eg)^(-i&eg)^(-j&dg)==fg]
                i,j=rng.choice(opts)
                if dg and not eg and j:
                    patch|=g;mb|=g;vb|=g;continue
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
            free=full^mc^patch
            for g in groups:
                if not g&mc:free&=~(g^(g&-g))
            yield ca,cb,cc,ka,kb,kc,free,patch
def factor_grouped(U,T,A,seed,rows):
    def ws(v):return ' '.join('%x'%((v>>(i*64))&((1<<64)-1)) for i in range(4))
    batches=[]
    for y in candidate(U,T,A,seed,rows):
        ca,cb,cc,ka,kb,kc,free,patch=y
        k0=len(ka)-patch.bit_count()//2
        r=k0+len(kb)+len(kc)-free.bit_count()
        score=r-abs(len(kc)-45)*.23-.27*max(0,min(k0,len(kb))-43)
        if r<-2:continue
        batches.append((score,y))
        if len(batches)>=48 and r>1:break
    batches.sort(key=lambda z:-z[0])
    for i,(score,(ca,cb,cc,ka,kb,kc,free,patch)) in enumerate(batches[:35]):
        if i in (0,10,50):print('distribution',len(U),i,len(ka),len(kb),len(kc),free.bit_count(),patch.bit_count(),score,flush=True)
        header=f'{len(ka)} {len(kb)} {len(kc)} {len(A)} {seed*200+i}\n'
        inp=header+'\n'.join(map(ws,[ca,cb,cc,free,patch]+ka+kb+kc+A))+'\n'
        p=subprocess.run([Path(__file__).resolve().parent/'nextstep'],input=inp,text=True,capture_output=True)
        if p.returncode==2:print('miss',len(U),i,len(ka),len(kb),p.stderr.strip(),flush=True);continue
        p.check_returncode()
        r=[int(t,16)for t in p.stdout.split()]
        def join(x):return sum(w<<(64*i) for i,w in enumerate(x))
        a,b=join(r[:4]),join(r[4:])
        assert not red(bs(U),a)[0] and not red(bs(U),b)[0]
        assert red(bs(A),a&b)[0] and not red(bs(T),a&b)[0]
        print('fiber',len(U),i,p.stderr.strip(),flush=True)
        return a,b
    return None
