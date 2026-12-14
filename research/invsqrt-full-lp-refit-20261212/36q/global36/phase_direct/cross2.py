# W+ を、後で（逆計算側で）線の1次結合として再び現れる因子 a に限って作り、補正 e が入るかを判定
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
bit=sys.argv[1]; N=int(sys.argv[2]); WB=int(sys.argv[3]); WA=int(sys.argv[4]); SEED=int(sys.argv[5]) if len(sys.argv)>5 else 5
t0=[n for n,(op,idx,c,b) in enumerate(OPS) if op=="HMR" and b==bit][0]
xs=sim.sample(N,seed=SEED); NS=len(xs); ONES=(1<<NS)-1
S0,E0=simulate(xs,None,lo=t0-WB,hi=len(OPS)-1,keep=True)
e=E0[(t0,bit)][0]
def span(s):
    b={}; insert(b,ONES)
    for x in s: insert(b,x)
    return b
# 後の時刻の基底（線の値が変わる有料・測定イベントのときだけ作る）
later=[]; prev=None
for t in range(t0+WA+1,len(OPS)):
    if t not in S0: continue
    op=OPS[t-1][0] if t-1>=0 else ''
    if prev is None or S0[t]!=prev:
        if prev is None or op in ('CCX','CSWAP','HMR') or len(later)==0:
            later.append((t,span(S0[t])))
    prev=S0[t]
U=[];seen=set()
for t in range(t0-WB,t0+WA+1):
    if t not in S0: continue
    for w,v in enumerate(S0[t]):
        if v and v!=ONES and v not in seen:
            seen.add(v)
            re=next((tt for tt,b in later if reduce(b,v)==0),None)
            if re is not None: U.append((t,w,v,re))
V=[(t,w,v) for t in range(t0+1,t0+WA+1) if t in S0 for w,v in enumerate(S0[t]) if v and v!=ONES]
cols={}
for t in range(t0+1,t0+WA+1):
    if t not in S0: continue
    s=S0[t]
    for i in range(36):
        for j in range(i,36):
            v=s[i]&s[j]
            if v and v not in cols: cols[v]=('same',t,i,j)
nW=len(cols)
for (t1,w1,a,re) in U:
    for (t2,w2,b) in V:
        if t2<t1: continue
        v=a&b
        if v and v not in cols: cols[v]=('cross',t1,w1,t2,w2,re)
items=list(cols.items()); piv={}
for k,(v,m) in enumerate(items):
    c={k}; vv=v
    while vv:
        p=vv.bit_length()-1
        if p in piv: vv^=piv[p][0]; c^=piv[p][1]
        else: piv[p]=(vv,c); break
vv=e; c=set()
while vv:
    p=vv.bit_length()-1
    if p in piv: vv^=piv[p][0]; c^=piv[p][1]
    else: break
ok = vv==0 or vv==ONES
print(bit,'t0',t0,'reappearing factors',len(U),'cols',len(cols),'rank',len(piv),'samples',NS,'e in W+ :',ok, flush=True)
if ok: print('  cross terms',sorted(items[k][1] for k in c if items[k][1][0]=='cross'))
