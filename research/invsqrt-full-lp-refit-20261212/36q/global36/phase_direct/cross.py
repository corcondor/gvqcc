# 補正 e が W+ = Σ_t Q(A_t) + Σ (時刻t1の値)·(時刻t2の値) に入るかを判定する（t1 は測定前も可、t2 は測定後）
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
bit=sys.argv[1]; N=int(sys.argv[2]); WB=int(sys.argv[3]); WA=int(sys.argv[4])
t0=[n for n,(op,idx,c,b) in enumerate(OPS) if op=="HMR" and b==bit][0]
def build(seed):
    xs=sim.sample(N,seed=seed); NS=len(xs); ONES=(1<<NS)-1
    S0,E0=simulate(xs,None,lo=t0-WB,hi=t0+WA,keep=True)
    e=E0[(t0,bit)][0]
    U=[];seenU=set()
    for t in range(t0-WB,t0+WA+1):
        if t not in S0: continue
        for v in S0[t]:
            for vv in (v,):
                if vv and vv!=ONES and vv not in seenU: seenU.add(vv); U.append((t,vv,S0[t].index(vv)))
    V=[(t,v,w) for (t,v,w) in U if t>t0]
    cols={}
    # 同時刻の積 (W)
    for t in range(t0+1,t0+WA+1):
        if t not in S0: continue
        s=S0[t]
        for i in range(36):
            for j in range(i,36):
                v=s[i]&s[j]
                if v and v not in cols: cols[v]=('same',t,i,j)
    nW=len(cols)
    for (t1,a,w1) in U:
        for (t2,b,w2) in V:
            if t2<t1: continue
            v=a&b
            if v and v not in cols: cols[v]=('cross',t1,w1,t2,w2)
    return xs,NS,ONES,e,cols,nW
xs,NS,ONES,e,cols,nW=build(5)
print('bit',bit,'t0',t0,'samples',NS,'cols W',nW,'cols W+',len(cols),flush=True)
basis={}; insert(basis,ONES)
for v in cols: insert(basis,v)
print('rank',len(basis),'(samples %d)'%NS)
r=reduce(basis,e)
print('e in W+ on sample?',r==0)
bW={}; insert(bW,ONES)
for v,m in cols.items():
    if m[0]=='same': insert(bW,v)
print('rank W',len(bW),'e in W?',reduce(bW,e)==0)
# 使われる交差積を特定：係数を求める（ガウス消去で組合せを追跡）
items=list(cols.items())
piv={}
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
if vv==0 or vv==ONES:
    cr=[items[k][1] for k in c if items[k][1][0]=='cross']
    print('solution uses',len(c),'terms, cross',len(cr), 'const' if vv==ONES else '')
    import collections
    print('cross terms',sorted(cr)); print('all terms',[items[k][1] for k in c])
