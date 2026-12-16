"""Blocked triangular Laurent solve with live inverse cache. Inherited Apache-2.0."""
import json
from functools import lru_cache
from pathlib import Path
import cache_conv as cc, retained_full as rf, full_integrate as fi, build, magnitude_convert as mc
from build import factors
ct=mc.ct
@lru_cache(None)
def schedule(m):
    n=m+1; p=list(range(0,2*m+1,2)); L=[2*(2*m+1)]+list(reversed(range(1,2*m+1,2)))
    Y=tuple(reversed(p[:-1]))
    @lru_cache(None)
    def best(lo,hi):
        if hi-lo==1:return 0,[('ix',p[m],L[lo])]
        opts=[]
        for mid in range(lo+1,hi):
            lc,lop=best(lo,mid);rc,rop=best(mid,hi)
            X=tuple(L[lo:mid]);Z=tuple(L[mid:hi]);Y0=Y[:hi-lo-1];k=mid-lo-1
            direct=sum(0<=i+j-k<len(Z) for i in range(len(X)) for j in range(len(Y0)))
            rank=min(direct,len(factors(len(X),len(Y0),k,len(Z))))
            opts.append((lc+rc+rank,lop+[('conv',X,Y0,Z,k)]+rop))
        return min(opts,key=lambda x:x[0])
    return best(0,n)
ORIG=mc.conversion
def conversion(m=17):
    ops=ORIG(m);p=list(range(0,2*m+1,2));u=2*(2*m+1);q=list(range(1,2*m+1,2));L=[u]+list(reversed(q));old=[]
    for j in range(m+1):
        for k in range(1,j+1):old.append(('mx',p[m-k],L[j-k],L[j]))
        old.append(('ix',p[m],L[j]))
    invert=lambda a: [({'ix':'sx','sx':'ix'}.get(k,k),*args) for k,*args in reversed(a)]
    rank,new=schedule(m); out=list(ops)
    for a,b in [(old,new),(invert(old),invert(new))]:
        hits=[i for i,x in enumerate(out) if x==a[0] and out[i:i+len(a)]==a];assert len(hits)==1,hits
        i=hits[0];out[i:i+len(a)]=b
    return out
def test(m=17,n=80):
    import random
    import packed_shared as ps
    rng=random.Random(50123);ops=ORIG(m);new=conversion(m);d=2*m+1
    admitted=0
    for _ in range(n):
        P=[1]
        for x in rng.sample(range(1,4096),d):P=ps.mul(P,[x,1])
        if not mc.profile(P):continue
        x=P[:-1]+[rng.randrange(4096) for _ in range(d)]+[0]
        y=ct.apply(x,ops);z=ct.apply(x,new)
        assert y==z and ct.apply(z,new,True)==x
        admitted+=1
    print('model',m,admitted,'old triangular products',m*(m+1)//2,'blocked products',schedule(m)[0],flush=True)
    return admitted
def main():
    model=test();assert model>0
    build.one_direct=fi.direct;build.best=fi.weighted_best;rf.sk.inverse_cache=rf.retained;cc.install();mc.conversion=conversion
    results=[]
    for back in (False,True):
        cc.COUNTS.clear();raw,rec=rf.gen(None,back,'blocked');rec['cache']=dict(cc.COUNTS);results.append(rec);print('STAGE',rec,flush=True)
    Path('blocked_stage_receipt.json').write_text(json.dumps(results,indent=2))
if __name__=='__main__':main()
