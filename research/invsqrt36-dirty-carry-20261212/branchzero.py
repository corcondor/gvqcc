"""Look for paid operations dispatched on classical branches with zero quantum action."""
from overwrite import *
from collections import defaultdict
import inspect
def run():
    rr=random.Random(596022)
    xs=list(range(1,4097))+rr.sample(range(4097,MOD+1),4096)
    import overwrite
    body=inspect.getsource(overwrite.replay).replace('def replay(xs,mode):','def custom(xs,mode):').replace('if o==49:yield i,q[:],ONE','''
        if o in (48,49,50):
            u,v,w2=w
            p=(q[u]&q[v]&q[w2]) if o==48 else (q[u]&q[v]) if o==49 else (q[u]&(q[v]^q[w2]))
            yield i,int(bool(p)),tuple(b.items())[-35:]''')
    ns=vars(overwrite).copy()
    exec(body,ns)
    seen=defaultdict(dict); stats={}
    for m in range(90):
        for i,nz,b in ns['custom'](xs,m+2):
            hist=seen[i]
            for k,v in b:
                j=(k,v); hist[j]=hist.get(j,[0,0]);hist[j][nz]+=1
            a=stats.setdefault(i,[0,0]);a[nz]+=1
    out=[]
    for i,h in stats.items():
        if not h[0]:continue
        if not h[1]:
            out.append(dict(i=i,gate=vals[i],always_zero_sample=h[0]));continue
        good=[(k,v,n) for (k,v),(n,m) in seen[i].items() if m==0 and n>=10 and seen[i].get((k,1-v),[0,0])[1]>=10]
        if good:out.append(dict(i=i,gate=vals[i],active=h,candidates=good))
    print(json.dumps(dict(panel=len(xs),histories=90,paid_sampled=len(stats),candidates=out),indent=2))
if __name__=='__main__':run()
