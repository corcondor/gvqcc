from upstream import *
from bench import *
from time import monotonic
basislist=list(families().keys())
base=monotonic()
for n in [1,2,3]:
 for b in basislist:
    u=b[1:]
    # include the row vectors of each initial space through the recursive hyperplane drops
    down.cache_clear();ff.cache_clear()
    orig=D[:]
    D.extend(u)
    print(n,u,ff(u,n)[0],round(monotonic()-base,3),ff.cache_info().misses,flush=True)
    D[:]=orig
