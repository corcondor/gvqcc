import os
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
import itertools
lo=int(sys.argv[1]); hi=int(sys.argv[2]); N=int(sys.argv[3]) if len(sys.argv)>3 else 4000
xs=sim.sample(N); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=lo-200,hi=hi+300,keep=True)
hm=sorted([(n,b,OPS[n][1][0],val) for (n,b),(val,m) in E.items() if lo-200<=n<=hi+300])
def d2(t,extra=(),excl=()):
    s=S[t]; vals=[s[i] for i in range(36) if i not in excl and s[i] and s[i]!=ONES]+list(extra)
    B={}; insert(B,ONES)
    for v in vals: insert(B,v)
    for a,b in itertools.combinations(vals,2): insert(B,a&b)
    return B
w={}
import json; W=json.load(open(os.environ.get('WJSON','e36_w.json')))['w']
# which HMRs are 'paid' erasures: those whose bit guards a paid gate
guard=set(); stack=[]
for n,(op,idx,c,b) in enumerate(OPS):
    if op=="PUSH_CONDITION": stack.append(c); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if n>=H and 0<W[n-H]<0.98: guard|=set(stack+([c] if c else []))
for (n,b,k,e) in hm:
    if not (lo<=n<=hi): continue
    free = reduce(d2(n,excl=(k,)),e)==0
    tag="paid" if b in guard else "free"
    print(n,b,"q%d"%k,tag,"free-at-erase" if free else "")
    if tag=="paid":
        # try keeping one earlier erased value f alive
        for (m,b2,k2,f) in hm:
            if m>=n or m<n-200: continue
            if reduce(d2(n,extra=[f],excl=(k,)),e)==0:
                # when can f be erased free afterwards (within 300), with e already gone
                tf=None
                for t in range(n+1,n+300):
                    if t not in S: break
                    if reduce(d2(t),f)==0: tf=t; break
                print("   keep",m,b2,"q%d"%k2,"-> e free; f free later at",tf)
