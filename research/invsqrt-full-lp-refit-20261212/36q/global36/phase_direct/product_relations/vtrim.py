import sys, numpy as np; sys.path.insert(0,'.'); import sim2
sys.path.insert(0,'/home/claude/b1/q24'); from deg2 import solve
rows=sim2.load('/home/claude/b1/data/parent.kmb')
J=[int(x) for x in sys.argv[1].split(',')]
xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs); ONES=(1<<NS)-1
for seed in (1,2):
    snap={}
    def rec(n,q,b):
        if n in J: snap[n]=list(q)
    sim2.run(rows,xs,rec,stop=max(J)+1,seed=seed)
    for j in J:
        q=snap[j]; a=rows[j].split(); i=[int(t[1:]) for t in a if t.startswith('q')]
        p=q[i[0]]&q[i[1]]
        live=[k for k in range(36) if q[k] not in (0,ONES)]
        m,r=solve([ONES]+[q[k] for k in live],p)
        if m is None: print(seed,j,rows[j],'NOT linear on full domain'); continue
        terms=(['1'] if m&1 else [])+['q%d'%live[k-1] for k in range(1,len(live)+1) if m>>k&1]
        print(seed,j,rows[j],'p =',' + '.join(terms) if terms else '0', '| ones in p',bin(p).count('1'))
