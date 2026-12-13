# q24 を作った元の 6 個の Toffoli の制御値が、13254 時点の線の線形結合で取れるか
import sys; sys.path.insert(0,'.'); import sim2
from deg2 import solve
rows=sim2.load('/home/claude/b1/data/parent.kmb')
xs=sim2.sample(3000,seed=11); NS=len(xs); ONES=(1<<NS)-1
B=[4379,4456,4471,4608,4683,4772,4869,4894,5973,6044,6113,6178,6235,6275]  # q24 に関わる Toffoli
END=[9477,13254]
snap={}
def rec(n,q,b):
    if n in B or n in END: snap[n]=list(q)
sim2.run(rows,xs,rec,stop=13300)
for e in END:
    st=snap[e]; base=[ONES]+[st[i] for i in range(36) if i!=24]
    print('== at',e)
    for n in B:
        op,*a=rows[n].split(); idx=[int(t[1:]) for t in a if t.startswith('q')]
        qn=snap[n]; res=[]
        for i in idx[:2]:
            m,_=solve(base,qn[i]); res.append('q%d:%s'%(i,'lin' if m is not None else 'NO'))
        print(n,rows[n],res)
    m,_=solve(base,st[24]); print('q24 itself linear?',m is not None)
