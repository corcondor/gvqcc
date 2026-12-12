"""Exact adaptive erasure under monotone prefix order and prefix-only restoration.
A prefix bit j denotes f_j. f9 is a free linear function of output bits."""
from functools import cache,reduce
from itertools import combinations,product
from operator import xor
import json
def pos(v):return (v&-v).bit_length()-1
def ids(v):
 while v:
  yield pos(v);v&=v-1
def span(U):
 a=[0]
 for v in U:a+=[x^v for x in a]
 return a
def red(U,v):
 for x in U:
  if v>>pos(x)&1:v^=x
 return v
def rref(U):
 V=[]
 for v in U:
  v=red(V,v)
  if v:V=[x^(v if x>>pos(v)&1 else 0)for x in V]+[v]
 return tuple(sorted(V,key=pos))
@cache
def truth(v):return reduce(xor,((2<<j)-1 for j in ids(v)),0)
def coeff(v):return (v^(v>>1))&511
def mul(v,w):return coeff(truth(v)&truth(w))
@cache
def q(U):return rref(list(U)+[mul(a,b)for a,b in combinations(U,2)])
@cache
def extensions(U):
 Z={}
 if len(q(U))==len(U):return Z
 for a,b in combinations(span(U)[1:],2):
  d=mul(a,b);r=red(U,d)
  if r and r not in Z:Z[r]=(a,b)
 return Z
@cache
def adjust(U,V):
 return span(rref([red(q(V),z)for z in q(U)]))
def domain(h):
 G=[coeff(v)for v in h]
 return rref(G)
def sample():
 return {r['index']:domain(r['basis'])for r in json.load(open('spaces.json'))}
@cache
def get(U,d):
 # canonical at entry d mod Q(U). Remaining debts all low ones correspond to consumed signals.
 assert d==red(q(U),d)
 if not U:
  if d:return 2*(9-pos(d))-1,('fix',9,0)
  return 0,('end',)
 best=1e6;action=None
 def consider(v,a):
  nonlocal best,action
  if v<best:best=v;action=a
 i=pos(U[0])
 if d and pos(d)<i:
  # pay a nested product-chain up to any anchor in the live linear span
  for j in range(i,10):
   if j<9 and red(U,1<<j):continue
   r=red(q(U),d&~((1<<j)-1));price=2*(j-pos(d))-1
   consider(price+get(U,r)[0],('fix',j,r))
 # zero or nonzero outcome of the next independent measurement
 V=U[1:]
 D=adjust(U,V)
 for a in D:
  x=red(q(V),d^a);y=red(q(V),x^U[0])
  p=get(V,x)[0];w=get(V,y)[0]
  consider((p+w)/2,('hmr',a,x,y))
 for z in extensions(U):
  W=rref(U+(z,));r=red(q(W),d)
  consider(1+get(W,r)[0],('add',z,r))
 return best,action
if __name__=='__main__':
 for k,U in sorted(sample().items()):
  v,a=get(U,0);print(k,U,v,3+v,a,flush=True)
 print(get.cache_info())
