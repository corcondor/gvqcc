import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
from cubic import *
import itertools, json
xs=sim.sample(3000); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=0,hi=10**9,keep=True)
iv=[r for r in json.load(open('idle.json')) if r[3]>=300]
def span(t,excl,deg):
    s=S[t]; vals=[s[i] for i in range(36) if i!=excl and s[i] and s[i]!=ONES]
    B={}; insert(B,ONES)
    for v in vals: insert(B,v)
    if deg>=2:
        for a,b in itertools.combinations(vals,2): insert(B,a&b)
    return B
out=[]
for (i,a,b,L,op) in iv:
    v=S[a+1][i]
    if v==0 or v==ONES: continue
    ts=sorted(set([a+1]+[a+1+k*(L//6) for k in range(1,6)]+[b-1]))
    r=[]
    for t in ts:
        if t not in S: continue
        B1=span(t,i,1); l=reduce(B1,v)==0
        B2=span(t,i,2); qd=reduce(B2,v)==0
        r.append((t,int(l),int(qd)))
    print(i,a,b,L,r,flush=True); out.append((i,a,b,L,r))
json.dump(out,open('idletest.json','w'))
