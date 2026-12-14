import sys; sys.path.insert(0,'.')
from mcsearch import *
from run1 import f, tt
nb=int(sys.argv[1]); maxand=int(sys.argv[2])
for c,k in [(-1,2),(0,2),(-2,2),(-1,3)]:
    T=tt(lambda a,b_,c_,d,e,q0: (f(a,b_,c_,d,e)+k*q0+c)%64,6,nb)
    print('== f+%dq0%+d bits %d'%(k,c,nb), flush=True)
    s=search(T,6,maxand); print('  sols',len(s), flush=True)
