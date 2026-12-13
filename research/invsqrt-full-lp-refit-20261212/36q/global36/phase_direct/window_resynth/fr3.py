import sys; sys.path.insert(0,'/home/claude/b1/q24'); sys.path.insert(0,'.')
import numpy as np
from sim2 import load,run
import fullrep as F
xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs); ONES=(1<<NS)-1
S={}
def rec(n,q,bits):
    if n in (20502,20508): S[n]=(list(q),dict(bits))
run(F.rows,xs,record=rec,seed=1)
h=S[20502][0][31]; q=S[20508][0]
r=h^(q[25]&q[11])^(q[25]&q[2])^(q[25]&q[29])
print('mismatch',bin(r).count('1'))
orig=q[25]&(ONES^q[11])&(ONES^q[2])
print('h vs orig poly mismatch',bin(h^orig).count('1'), 'h pop',bin(h).count('1'))
b=S[20508][1]['b2412']; print('b2412 pop',bin(b).count('1'))
idx=[i for i in range(NS) if (r>>i)&1][:10]; print(idx, [int(xs[i]) for i in idx])
