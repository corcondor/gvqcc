import sys, itertools, numpy as np; sys.path.insert(0,'.'); import sim2
from deg2 import solve
rows=sim2.load('/home/claude/b1/data/parent.kmb')
cases=[('b1778',13605,13703,['b1388','b1387','b1384','b1778','b1391']),('b2137',13724,13743,['b1384','b2137','b1391'])]
xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs)
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),np.uint8),bitorder='little')[:NS]
for seed in (1,2):
  for name,te,tn,cb in cases:
    hmrw=int(rows[te].split()[1][1:])
    snap={}
    def rec(n,q,b):
        if n==te: snap['h']=q[hmrw]
        if n==tn: snap['q']=list(q); snap['b']=dict(b)
    sim2.run(rows,xs,rec,stop=tn+1,seed=seed)
    h=unpack(snap['h']); Q=[unpack(v) for v in snap['q']]; B={x:unpack(snap['b'].get(x,0)) for x in cb}
    live=[i for i in range(36) if Q[i].any() and not Q[i].all()]
    bad=0; parts=0
    for vals in itertools.product((0,1),repeat=len(cb)):
        m=np.ones(NS,bool)
        for x,v in zip(cb,vals): m&=(B[x]==v)
        idx=np.nonzero(m)[0]
        if len(idx)==0: continue
        if snap['b'] and name in cb and vals[cb.index(name)]==0: continue  # 補正不要
        parts+=1
        rng=np.random.default_rng(0); sub=idx if len(idx)<=8000 else rng.choice(idx,8000,replace=False)
        cols=[np.ones(len(sub),np.uint8)]+[Q[i][sub] for i in live]+[Q[a][sub]&Q[b][sub] for a,b in itertools.combinations(live,2)]
        C=[sim2.pack(c) for c in cols]; m_,r=solve(C,sim2.pack(h[sub]))
        if m_ is None: bad+=len(idx); print(name,'part',vals,len(idx),'no quadratic on subset'); continue
        allc=[np.ones(NS,np.uint8)]+[Q[i] for i in live]+[Q[a]&Q[b] for a,b in itertools.combinations(live,2)]
        f=np.zeros(NS,np.uint8)
        for k in range(len(allc)):
            if m_>>k&1: f^=allc[k]
        nb=int(((f^h)[idx]).sum()); bad+=nb
        if nb: print(name,'part',vals,len(idx),'residual',nb)
    print('seed',seed,name,'parts',parts,'total mismatches',bad,flush=True)
