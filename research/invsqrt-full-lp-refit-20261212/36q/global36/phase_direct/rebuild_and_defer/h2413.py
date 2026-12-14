import sys, itertools; sys.path.insert(0,'.'); import sim2
from deg2 import solve
rows=sim2.load('/home/claude/b1/data/parent.kmb')
xs=sim2.sample(3000,seed=11); NS=len(xs); ONES=(1<<NS)-1
snap={}
def rec(n,q,b):
    if n in (20502,20503): snap[n]=(list(q),dict(b))
sim2.run(rows,xs,rec,stop=20504)
h=snap[20502][0][31]; q,b=snap[20503]
live=[i for i in range(36) if q[i] not in (0,ONES)]
cols=[ONES]+[q[i] for i in live]; names=['1']+['q%d'%i for i in live]
for x,y in itertools.combinations(live,2): cols.append(q[x]&q[y]); names.append('q%d*q%d'%(x,y))
m,r=solve(cols,h)
print('live',live)
print(' + '.join(names[i] for i in range(len(names)) if m>>i&1))
# 並べて bits の依存も確認
print('b2412 ones frac', bin(b.get('b2412',0)).count('1')/NS)
