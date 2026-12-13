# 遅らせた補正：ビット b の h が、HMR 後の任意の時点 t（条件ブロック外）で 2 次式になるか
# 全ビットを同じ時点の基底で一度に判定する
import sys,pickle,random,itertools; sys.path.insert(0,'/home/claude/b1/q24')
import numpy as np
from sim2 import load,run,H
from multiprocessing import Pool
rows=load('/home/claude/b1/data/parent.kmb')
HS=pickle.load(open('hsup.pkl','rb')); fix=HS['fix']; hmr=HS['hmr']
N=3133452; STEP=int(sys.argv[1]) if len(sys.argv)>1 else 3
full=np.arange(1,N+1,dtype=np.uint32)
HF={}
HMRL={hmr[b] for b in fix}
def recf(n,q,bits):
    if n in HMRL: HF[n]=q[int(rows[n].split()[1][1:])]
run(rows,full,record=recf,seed=1)
rng=np.random.default_rng(12); R=random.Random(5)
pick=set(rng.integers(1,N+1,2500).tolist())|set(range(1,200))
for b in fix:
    h=HF[hmr[b]]; s=bin(h)[2:][::-1]; c=s.count('1')
    if c<300000:
        idx=[i for i,ch in enumerate(s) if ch=='1']
        pick|=set(i+1 for i in (idx if len(idx)<=250 else R.sample(idx,250)))
xs=np.array(sorted(pick),dtype=np.uint32); NS=len(xs); ONES=(1<<NS)-1
snap={}
def rec(n,q,bits): snap[n]=tuple(q)
run(rows,xs,record=rec,seed=1)
depth=[0]*len(rows); d=0; inv={}
for n in range(H,len(rows)):
    depth[n]=d; l=rows[n].split()
    if l[0]=='PUSH_CONDITION': d+=1
    if l[0]=='POP_CONDITION': d-=1
    if l[0]=='BIT_INVERT' and l[1] in fix: inv.setdefault(l[1],n)
HV={b:snap[hmr[b]][int(rows[hmr[b]].split()[1][1:])] for b in fix}
def job(t):
    if depth[t]>0: return t,[]
    act=[b for b in fix if hmr[b]<t<inv.get(b,10**9)]
    if not act: return t,[]
    q=snap[t]; live=[i for i in range(36) if q[i] and q[i]!=ONES]
    piv={}
    def add(v):
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p]
            else: piv[p]=v; return
    add(ONES)
    for i in live: add(q[i])
    lin=dict(piv)
    for i,j in itertools.combinations(live,2): add(q[i]&q[j])
    def red(P,v):
        while v:
            p=v.bit_length()-1
            if p in P: v^=P[p]
            else: return v
        return 0
    out=[]
    for b in act:
        h=HV[b]
        if red(piv,h)==0: out.append((b,'L' if red(lin,h)==0 else 'Q'))
    return t,out
if __name__=='__main__':
    ts=[t for t in range(min(hmr[b] for b in fix)+1,len(rows),STEP)]
    print('sample',NS,'times',len(ts),flush=True)
    hits={}
    with Pool(4) as p:
        for t,out in p.imap_unordered(job,ts,chunksize=8):
            for b,k in out:
                hits.setdefault(b,[]).append((t,k))
    for b in sorted(hits,key=lambda b:-fix[b]):
        tt=sorted(hits[b]); far=[x for x in tt if x[0]>hmr[b]+2]
        print(b,'cost',round(fix[b],3),'HMR',hmr[b],'n',len(tt),'first',tt[:3],'far',far[:3],far[-2:],flush=True)
    pickle.dump(hits,open('late_hits.pkl','wb'))
    print('done',flush=True)
