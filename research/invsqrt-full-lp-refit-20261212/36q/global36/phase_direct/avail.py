# 交差積の因子 a について：a が線の1次結合で取れる最後の時刻、[その時刻, t2] で空いている線、t2 より後に a が再び線の1次結合で現れるか
import sys, json; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
bit=sys.argv[1]; terms=json.loads(sys.argv[2])   # [[t1,w1,t2,w2],...]
xs=sim.sample(2500,seed=9); NS=len(xs); ONES=(1<<NS)-1
t1=min(t[0] for t in terms); t2=max(t[2] for t in terms)
S,E=simulate(xs,None,lo=t1,hi=len(OPS)-1,keep=True)
def inspan(s,v):
    b={}; insert(b,ONES)
    for x in s: insert(b,x)
    return reduce(b,v) in (0,)
alist=sorted(set((t[0],t[1]) for t in terms))
for (ta,wa) in alist:
    a=S[ta][wa]
    last=None
    for t in range(ta,t2+1):
        if t in S and inspan(S[t],a): last=t
        elif t in S: break
    # free wires over [last, t2]
    free=[w for w in range(36) if all(S[t][w]==0 for t in range(last,t2+1) if t in S)]
    re=[t for t in range(t2+1,len(OPS)) if t in S and inspan(S[t],a)][:1]
    print(bit,'a=(%d,q%d)'%(ta,wa),'available until',last,'need until',t2,'free wires over that span',free,'reappears at',re,flush=True)
