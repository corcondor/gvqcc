import sys,numpy as np,pickle; sys.path.insert(0,'/home/claude/q23'); import av
K=av.parse(open('/home/claude/fa/invsqrt36_1415_5000.kmb','rb').read()); ops=K[-1]; av.K=K
rng=np.random.default_rng(5); N=3133452
xs=np.unique(np.concatenate([np.arange(1,4097),rng.integers(1,N+1,16000)])).astype(np.uint32)
n=len(xs); a=(1<<n)-1; one={0:a}; B,gs,coins,paid=av.meta(ops); mul,add=av.mul,av.add
big=int.from_bytes(np.packbits(xs>=16384,bitorder='little'),'little')
q=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
q=[{m:v for m,v in f.items() if v} for f in q]
sm=[]
for i,(v,w,mm,c) in enumerate(ops):
    v&=127; g={m:a for m in B.anf(gs[i])}
    sm.append(frozenset(k for k in range(36) if q[k] and all((val&big)==0 for val in q[k].values())))
    if v in (0,16,32,48,19,1,64,65,66): pass
    elif v==80: q[w[0]]=mul(q[w[0]],add(one,g))
    elif v==17: q[w[0]]=add(q[w[0]],g)
    elif v==33: q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
    elif v==49: q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
    elif v in (34,50):
        u,t=w[-2:];z=mul(add(q[u],q[t]),g)
        if v==50:z=mul(z,q[w[0]])
        q[u]=add(q[u],z);q[t]=add(q[t],z)
pickle.dump(sm,open('smallw.pkl','wb'))
sl=pickle.load(open('slack.pkl','rb'))
import numpy as np
c=np.array([len(s) for s in sm]); print('ops with >=1 small-only wire',(c>0).sum())
eff=np.array(sl)+c
print('slack0 ops',(np.array(sl)==0).sum(),' slack0 ops with a small-only wire',((np.array(sl)==0)&(c>0)).sum())
prev=None
for i in range(0,len(sm),1):
    if sm[i]!=prev: 
        if i%1==0 and len(sm[i])>0 or prev: print(i,sorted(sm[i]))
        prev=sm[i]
