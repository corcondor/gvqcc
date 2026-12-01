"""In-place characteristic-two upper triangular Laurent transform.
Separate parity cross-block products, with a single boundary XOR per split.
Inherited original Apache-2.0 notice. Research fixed-profile only.
Run with the exact #505/#501/#500 working tree, PYTHONPATH=base:base/parent.
"""
from functools import lru_cache
from collections import Counter
import blocked_laurent as bl
import magnitude_convert as mc
from build import factors

def upper(m):
    d=2*m+1; L=[2*d]+list(reversed(range(1,d,2))); r=list(range(d+1,2*d,2))
    @lru_cache(None)
    def best(lo,hi):
        if hi-lo==1:return 0,[('sx',L[0],r[lo])],[]
        opts=[]
        for mid in range(lo+1,hi):
            a,left,la=best(lo,mid);b,right,ra=best(mid,hi);cross=[];meta=[];cost=0
            for p in range(2):
                A=[i for i in range(lo,mid) if i%2==p];B=[i for i in range(mid,hi) if i%2==p]
                if not A or not B:continue
                s,t=len(A),len(B);assert (B[0]-A[0])//2==s
                X=tuple(L[1:s+t]);Y=tuple(r[i] for i in B[::-1]);Z=tuple(r[i] for i in A[::-1]);k=t-1
                rank=min(s*t,len(factors(len(X),t,k,s)));cost+=rank
                cross.append(('conv',X,Y,Z,k));meta.append((lo,mid,hi,p,s,t,rank))
            cross.append(('xor',r[mid],r[mid-1]));opts.append((a+b+cost,left+cross+right,la+meta+ra))
        return min(opts,key=lambda x:x[0])
    cost,ops,meta=best(0,m)
    hi=(m-1)//2
    out=[('frob',L[j],1) for j in range(hi+1)]+ops+[('frob',L[j],-1) for j in reversed(range(hi+1))]
    cover=Counter((i,j) for lo,mid,h,p,s,t,c in meta for i in range(lo,mid) for j in range(mid,h) if i%2==j%2==p)
    assert cover==Counter((i,j)for i in range(m)for j in range(i+1,m)if i%2==j%2)
    return cost,out,meta

def conversion(m=17):
    d=2*m+1; L=[2*d]+list(reversed(range(1,d,2)));r=list(range(d+1,2*d,2))
    old=[('frob',L[0],1)]
    for i in range(m):
        old.append(('sx',L[0],r[i]))
        if i+1<m:old.append(('xor',r[i+1],r[i]))
        for j in range(1,(m-1-i)//2+1):old.extend([('frob',L[j],1),('mx',L[j],r[i+2*j],r[i]),('frob',L[j],-1)])
    old.append(('frob',L[0],-1))
    ops=bl.conversion(m);hits=[i for i in range(len(ops)) if ops[i:i+len(old)]==old];assert len(hits)==1,hits
    i=hits[0];cost,new,meta=upper(m)
    return ops[:i]+new+ops[i+len(old):]

if __name__=='__main__':
    import random,json
    import packed_shared as ps
    rng=random.Random(505504);checks=0
    for m in (1,2,3,5,8,17):
        n=2*m+1;a=bl.conversion(m);b=conversion(m)
        for t in range(80):
            P=[1]
            for x in rng.sample(range(1,4096),n):P=ps.mul(P,[x,1])
            if not mc.profile(P):continue
            x=P[:-1]+[rng.randrange(4096) for _ in range(n)]+[0]
            y=mc.ct.apply(x,a);z=mc.ct.apply(x,b)
            assert y==z and mc.ct.apply(z,b,True)==x,(m,t)
            checks+=1
        print(m,upper(m)[0],'original',sum((m-1-i)//2 for i in range(m)),flush=True)
    print('word_checks',checks,flush=True)
    print(json.dumps(upper(17)[2]))
