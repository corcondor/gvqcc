"""Certificate against two-product rewrites of the first two carry outputs.
Original InvSqrt builder Syed Asad Ali. See NOTICE and LICENSE.txt.
Place beside search.py and cert.py. Run python bound.py /path/to/rank36.kmb.
"""
import sys
from itertools import combinations
import numpy as np
from cert import State, read
from search import insert, N
import sym
# All numbers are zero-based offsets after removing the 23 declarations, before dispatch.
# The last two integers identify the first and second carry outputs.
rows=[(18308,18322,18326,7,15),(18349,18360,18364,7,15),
      (18388,18399,18403,7,15),(18427,18438,18442,7,15),
      (18466,18477,18481,7,15),(18505,18517,18521,7,15),
      (18915,18934,18939,7,15),(19032,19050,19055,7,30),
      (19167,19187,19192,7,15),(19325,19346,19351,15,30),
      (19504,19526,19531,14,7)]

# A universal equality would hold for this witness set and the all-zero HMR history.
xs=np.arange(8192,dtype=np.uint32)
xs[0:4096]+=1
xs[4096:]=4097+(xs[4096:]-4096)*np.uint32(763)
assert 1<=xs.min() and xs.max()<=N
sym.N=len(xs)
sym.ALL=(1<<sym.N)-1
sym.ONE=sym.scalar(sym.ALL)
s=State()
for i in range(22):
    v=int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little')
    s.q[i]=sym.scalar(v)
tape=read(sys.argv[1])
p=0
for a,b,c,i,j in rows:
    s.apply(tape[p:a])
    assert tape[a].startswith('CCX ') and tape[a].endswith(' q23')
    X=[q.get(frozenset(),0) for q in s.q]+[sym.ALL]
    B={}
    for v in X:insert(B,v,0)
    for x,y in combinations(X,2):insert(B,x&y,0)
    r=len(B)
    s.apply(tape[a:b])
    u=s.q[i].get(frozenset(),0)
    s.apply(tape[b:c])
    v=s.q[j].get(frozenset(),0)
    for w in (u,v):insert(B,w,0)
    print(a,r,len(B),len(B)-r,flush=True)
    assert len(B)-r==(2 if a!=19504 else 0)
    p=c
