import os
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
N=int(sys.argv[1]); xs=sim.sample(N); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=8360,hi=19600,keep=True)
v={k:S[8369][k] for k in (13,17,28)}
for k in v: assert all(S[t][k]==v[k] for t in range(8369,19581)), k
print("idle confirmed 8369..19580")
def lin_ok(t,targets,quad=False,excl=(13,17,28)):
    s=S[t]; basis={}; insert(basis,ONES)
    w=[i for i in range(36) if i not in excl]
    for i in w: insert(basis,s[i])
    res={k:reduce(basis,v[k])==0 for k in targets}
    if quad:
        for a in range(len(w)):
            for b in range(a+1,len(w)): insert(basis,s[w[a]]&s[w[b]])
        res2={k:reduce(basis,v[k])==0 for k in targets}
        return res,res2,len(basis)
    return res
for t in [19579,19500,19400,19300,19200,19000,18500,18000,17500,17000,16000,15000,14000,13000,12000,11000,10000,9000,8400]:
    print(t,lin_ok(t,(13,17,28),quad=True),flush=True)
