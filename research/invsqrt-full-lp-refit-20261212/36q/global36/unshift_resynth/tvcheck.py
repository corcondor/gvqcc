import sys; sys.path.insert(0,'/home/claude/e36s'); sys.path.insert(0,'/home/claude/e36q')
from tv import *
from cubic import simulate, insert, reduce
A,B=19805,19935
gates,Q=extract(A,B)
print('gates',len(gates))
for f,u,v in gates:
    fl=[i for i in range(N) if f[i]]; ul=[i for i in range(N) if u[i]]; vl=[i for i in range(N) if v[i]]
    print('f',fl,'u',ul,'v',vl, 'v.u',int(v@u%2),'f.u',int(f[:36]@u[:36]%2))
