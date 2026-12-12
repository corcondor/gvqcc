from research import *
from itertools import combinations
def gen(n=65536,i0=13447):
 Q=next(q for i,g,w,j,c,q,t,b,st in replay(n,allzero=True)if i==i0)
 I=list(range(15,22))+[30,35]
 h=idx(Q,I);spec=[i for i,b in enumerate(h)if b]
 return spec
