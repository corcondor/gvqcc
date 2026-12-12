import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
from cubic import *
import itertools, json
N=int(sys.argv[1]); xs=sim.sample(N); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=0,hi=10**9,keep=True)
W=json.load(open(''+os.environ.get('WJSON','e36_w.json')+''))['w']
T=sorted(S)
Z={t:sum(1 for v in S[t] if v==0 or v==ONES) for t in T}
json.dump(Z,open('Z.json','w'))
cb={r[0]:r for r in json.load(open('condbits.json'))}
hm=sorted([(n,b,OPS[n][1][0],val) for (n,b),(val,m) in E.items()])
def d2(t,extra=(),excl=()):
    s=S[t]; vals=[s[i] for i in range(36) if i not in excl and s[i] and s[i]!=ONES]+list(extra)
    B={}; insert(B,ONES)
    for v in vals: insert(B,v)
    for a,b in itertools.combinations(vals,2): insert(B,a&b)
    return B
res=[]
for (n,b,k,e) in hm:
    if b not in cb or cb[b][4]: continue   # skip non-fixup / BIT_INVERT bits
    wt=cb[b][3]
    if reduce(d2(n,excl=(k,)),e)==0:
        res.append(dict(n=n,b=b,w=wt,free_at_erase=True)); continue
    opts=[]
    for (m,b2,k2,f) in hm:
        if m>=n or m<n-300: continue
        if f==0: continue
        if reduce(d2(n,extra=[f],excl=(k,)),e)==0:
            tf=None
            for t in range(n+1,min(n+400,T[-1])):
                if t in S and reduce(d2(t),f)==0: tf=t; break
            if tf:
                mz=min(Z[t] for t in range(m+1,tf+1) if t in Z)
                opts.append((m,b2,k2,tf,mz,(b2 in cb and not cb[b2][4]) ))
    res.append(dict(n=n,b=b,w=wt,opts=opts))
    print(n,b,wt,len(opts),[o for o in opts if o[4]>=1][:3],flush=True)
json.dump(res,open('gkeep.json','w'))
