import sys, itertools, numpy as np; sys.path.insert(0,'.'); import sim2
from deg2 import solve
rows=sim2.load('/home/claude/b1/data/parent.kmb')
xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs)
snap={}
def rec(n,q,b):
    if n in (20502,20503): snap[n]=list(q)
sim2.run(rows,xs,rec,stop=20504,seed=1)
h=snap[20502][31]; q=snap[20503]
f=q[8]^q[25]^q[29]^(q[0]&q[8])^(q[0]&q[25])^(q[2]&q[25])^(q[6]&q[8])^(q[6]&q[25])^(q[8]&q[10])^(q[8]&q[20])
d=h^f
bad=np.array([i for i in range(NS) if d>>i&1])
np.save('bad2413.npy',xs[bad]); print('bad',len(bad), xs[bad][:20])
rng=np.random.default_rng(3)
sel=np.unique(np.r_[rng.choice(NS,4000,replace=False),bad[rng.choice(len(bad),1500,replace=False)]])
def sub(v): 
    bits=np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8),bitorder='little')[:NS]
    return sim2.pack(bits[sel])
Q=[sub(v) for v in q]; Hs=sub(h); ONES=(1<<len(sel))-1
live=[i for i in range(36) if Q[i] not in (0,ONES)]
cols=[ONES]+[Q[i] for i in live]
for x,y in itertools.combinations(live,2): cols.append(Q[x]&Q[y])
m,r=solve(cols,Hs); print('quadratic with bad points included:', m is not None,'rank',r)
