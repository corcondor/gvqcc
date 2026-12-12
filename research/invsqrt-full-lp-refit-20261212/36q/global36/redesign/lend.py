# 逆計算中の Z=0 区間で、遊んでいる線を一時的に貸し出せるか（消去は無料、復元費用を数える）
import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','early36'))
from cubic import *
import json, itertools
N=int(sys.argv[1]); xs=sim.sample(N); NS=len(xs); ONES=(1<<NS)-1
g=json.load(open('../gkeep.json'))
keeps=[(d['b'],d['w'],m,tf) for d in g for (m,b2,k2,tf,mz,fx) in d.get('opts',[])]
lo=min(k[2] for k in keeps)-400; hi=max(k[3] for k in keeps)+400
S,E=simulate(xs,None,lo=lo,hi=hi,keep=True)
T=sorted(S)
Z={t:sum(1 for v in S[t] if v==0 or v==ONES) for t in T}
touch={}
for n in T:
    op,idx,cond,bit=OPS[n]
    touch[n]=set(idx) if idx else set()
def lin_basis(t,excl):
    B={}; insert(B,ONES)
    for i in range(36):
        if i!=excl and S[t][i] not in (0,ONES): insert(B,S[t][i])
    return B
def cost(t,w):
    v=S[t][w]
    if v in (0,ONES): return 0
    B=lin_basis(t,w); rv=reduce(B,v)
    if rv==0: return 0
    vals=[S[t][i] for i in range(36) if i!=w and S[t][i] not in (0,ONES)]
    red={}
    for a,b in itertools.combinations(vals,2):
        r=reduce(B,a&b); red.setdefault(r,1)
    if rv in red: return 1
    for r in red:
        if (rv^r) in red: return 2
    # quadratic span?
    Q=dict(B)
    for r in red: insert(Q,r)
    return 3 if reduce(Q,rv)==0 else 99
# stretches inside keep intervals
need=set()
for (b,wt,m,tf) in keeps:
    for t in range(m+1,tf+1):
        if t in Z and Z[t]==0: need.add(t)
need=sorted(need)
st=[]; 
for t in need:
    if st and t==st[-1][1]+1: st[-1][1]=t
    else: st.append([t,t])
print('stretches',len(st),'states',len(need),flush=True)
cache={}
def C(t,w):
    if (t,w) not in cache: cache[(t,w)]=cost(t,w)
    return cache[(t,w)]
opts=[]
for (s0,s1) in st:
    for w in range(36):
        if any(w in touch[n] for n in range(s0,s1+1)): continue
        # idle window around
        a=s0
        while a-1>=lo and w not in touch[a-1] and s0-a<300: a-=1
        bnd=s1+1
        while bnd+1<=hi and w not in touch[bnd] and bnd-s1<300: bnd+=1
        # erase point: latest t in [a,s0] with cost<=3 (fixup is Clifford)
        e=None
        for t in range(s0,a-1,-30) if s0-a>60 else range(s0,a-1,-1):
            if C(t,w)<=3: e=t; break
        if e is None: continue
        best=None
        pts=list(range(s1+1,bnd+1))
        if len(pts)>60: pts=pts[:20]+pts[20::15]
        for t in pts:
            c=C(t,w)
            if best is None or c<best[0]: best=(c,t)
            if c==0: break
        if best and best[0]<=3:
            opts.append(dict(w=w,e=e,r=best[1],cost=best[0],stretch=[s0,s1]))
    print('stretch',s0,s1,'lenders',[(o['w'],o['cost']) for o in opts if o['stretch']==[s0,s1]],flush=True)
json.dump(dict(keeps=keeps,Z={t:Z[t] for t in T},opts=opts,stretches=st),open('lend.json','w'))
