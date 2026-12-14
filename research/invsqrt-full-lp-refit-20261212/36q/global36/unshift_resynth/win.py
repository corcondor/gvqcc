# 区間の入口・出口の張る空間と、区間内の積と消去を調べる
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
import itertools, json
LO,HI=int(sys.argv[1]),int(sys.argv[2])
xs=sim.sample(8192); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=LO,hi=HI,keep=True)
def span(t):
    B={}; insert(B,ONES)
    for v in S[t]:
        if v not in(0,ONES): insert(B,v)
    return B
def D2(t):
    B=span(t); vals=[v for v in S[t] if v not in(0,ONES)]
    for a,b in itertools.combinations(vals,2): insert(B,a&b)
    return B
F=span(LO); G=span(HI)
FG=dict(F); 
for v in G.values(): insert(FG,v)
print('dimF',len(F),'dimG',len(G),'dim F+G',len(FG),'nonzero wires in/out',sum(v!=0 for v in S[LO]),sum(v!=0 for v in S[HI]))
# 区間内の HMR の位置と、その時点で消した値が残りの線の D2 に入るか
hm=[(n,b) for (n,b) in E if LO<=n<HI]
print('HMR',len(hm))
free=0
for (n,b) in sorted(hm):
    v,m=E[(n,b)]
    st=list(S[n]); k=OPS[n][1][0]; rest=[w for i,w in enumerate(st) if i!=k and w not in(0,ONES)]
    B={}; insert(B,ONES)
    for w in rest: insert(B,w)
    for a,c in itertools.combinations(rest,2): insert(B,a&c)
    f=reduce(B,v)==0
    free+=f
print('free HMR',free)
# 区間内で測った古典ビットが区間後に参照されるか
bits=set(b for (n,b) in hm)
used=set()
for n in range(HI,len(OPS)):
    op,idx,cond,bit=OPS[n]
    if cond in bits: used.add(cond)
print('bits referenced after window',sorted(used))
# 条件ブロック
for n in range(LO,HI):
    if OPS[n][0] in('PUSH_CONDITION','NEG','CCZ','BIT_INVERT') or OPS[n][2] is not None: print(n,OPS[n])
