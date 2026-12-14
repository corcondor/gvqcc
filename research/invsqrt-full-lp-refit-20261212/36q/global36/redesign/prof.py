import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','early36'))
from cubic import *
import itertools
xs=sim.sample(2048); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=8300,hi=18200,keep=True)
W=[7,9,22,24,30,31,35,14,15]
for w in W:
    ts=[n for n in range(8300,18200) if OPS[n][1] and w in OPS[n][1] and OPS[n][0] not in('PUSH_CONDITION','POP_CONDITION')]
    # touch gaps
    gaps=[(a,b) for a,b in zip(ts,ts[1:]) if b-a>200]
    print('q%d touches %d in 8300-18200, long gaps(>200):'%(w,len(ts)),gaps[:12])
def cls(t,w):
    v=S[t][w]
    if v in (0,ONES): return 'const'
    B={}; insert(B,ONES)
    vals=[S[t][i] for i in range(36) if i!=w and S[t][i] not in (0,ONES)]
    for u in vals: insert(B,u)
    if reduce(B,v)==0: return 'lin'
    Q=dict(B)
    for a,b in itertools.combinations(vals,2): insert(Q,a&b)
    if reduce(Q,v)==0: return 'quad'
    return 'high'
for t in (8500,9000,9400,9800,10200,10600,11000,13000,14200,15000,16000,17000,18000):
    print(t,{w:cls(t,w) for w in W})
