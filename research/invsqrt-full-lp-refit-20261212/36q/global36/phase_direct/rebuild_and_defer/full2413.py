import sys, numpy as np; sys.path.insert(0,'.'); import sim2
rows=sim2.load('/home/claude/b1/data/parent.kmb')
for seed in (1,2):
    xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs); ONES=(1<<NS)-1
    snap={}
    def rec(n,q,b):
        if n in (20502,20503): snap[n]=list(q)
    sim2.run(rows,xs,rec,stop=20504,seed=seed)
    h=snap[20502][31]; q=snap[20503]
    f=q[8]^q[25]^q[29]^(q[0]&q[8])^(q[0]&q[25])^(q[2]&q[25])^(q[6]&q[8])^(q[6]&q[25])^(q[8]&q[10])^(q[8]&q[20])
    print('seed',seed,'mismatches',bin(h^f).count('1'),'of',NS,flush=True)
