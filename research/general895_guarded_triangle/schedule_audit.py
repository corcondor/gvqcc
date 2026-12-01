"""Independent finite check of V14 schedule. Not full KMB semantics."""
from functools import lru_cache
from collections import Counter
import json
def flag_cost(i):return sum(2*(6-b)-1 for b in range(6) if i>>b&1)
def crossprice(lo,mid,hi):
    l,h=mid-lo,hi-mid;n=l+h-1;fc=sum(flag_cost(i) for i in range(lo,mid))
    choices=[(fc+12*l+42*l*h,0)]
    if l<=3:choices.append((fc+12*l+42*min(l*h,n),1))
    if l<=26:choices.append((fc+12*(1+(n-1)*l)+42*n,2))
    return min(choices)
@lru_cache(None)
def tri(lo,hi):
    if hi-lo<=1:return 0,-1,-1
    return min((tri(lo,m)[0]+tri(m,hi)[0]+crossprice(lo,m,hi)[0],m,crossprice(lo,m,hi)[1])for m in range(lo+1,hi))
def blocks(lo,hi):
    _,m,mode=tri(lo,hi)
    return [] if m<0 else blocks(m,hi)+[(lo,m,hi,mode)]+blocks(lo,m)
def audit():
    counts=Counter();products=cost=0;rows=[]
    for q in range(1,36):
        s=blocks(0,q);visited=[];written=set()
        for lo,mid,hi,mode in s:
            assert not(set(range(lo,mid))&written)
            visited.extend((i,j)for i in range(lo,mid)for j in range(mid,hi));written.update(range(mid,hi))
            counts[mode]+=2;l,h=mid-lo,hi-mid
            products+=2*(l*h if mode==0 else min(l*h,l+h-1) if mode==1 else l+h-1)
        assert sorted(visited)==[(i,j)for i in range(q)for j in range(i+1,q)]
        assert sum(crossprice(lo,m,hi)[0]for lo,m,hi,_ in s)==tri(0,q)[0]
        cost+=2*tri(0,q)[0];rows.append(dict(q=q,blocks=s,paid_per_direction=tri(0,q)[0]))
    assert dict(counts)=={0:806,1:384} and products==6302 and cost==316040
    for on in (0,1):
        for v in range(64):
            for i in range(36):
                f=on
                for b in range(6):
                    if i>>b&1:f^=on&((v>>b)==((i>>b)^1))
                assert f==int(bool(on) and v>=i)
    return dict(scope='finite schedule and guarded comparison only',cross_modes=dict(counts),products=products,static_cross_paid=cost,threshold_cases=4608,all_q=rows)
if __name__=='__main__':print(json.dumps(audit(),indent=2))
