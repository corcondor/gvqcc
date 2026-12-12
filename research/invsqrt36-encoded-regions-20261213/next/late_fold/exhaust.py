import itertools,functools
from functools import lru_cache
n=512;o=(1<<n)-1
a,b,c,d,*z=[sum(((i>>j)&1)<<i for i in range(n)) for j in range(9)]
p=a&(b^c);r=p&(o^b)
A=[o^a^c,a^b^c,o^b^p,c^r,r]
C=[d];Y=[]
for i in range(5):
 C.append(C[-1]^((A[i]^C[-1])&z[i]))
 Y.append(z[i]^A[i])
E=[p,r]+C[1:]
U=[o,a,b,c,d]+Y
def span(B):
 W=[0]
 for x in B:W.extend([k^x for k in W])
 return W
V=span(E)
def red(x,B):
 while x and x.bit_length() in B:x^=B[x.bit_length()]
 return x
def basis(L):
 B={}
 for x in L:
  x=red(x,B)
  if x:B[x.bit_length()]=x
 return B
def Q(U):return [x&y for i,x in enumerate(U) for y in U[i:]]
def simplify(T):
 B=[]
 for x in T:
  for y in B:x=min(x,x^y)
  if x:B=sorted([min(y,y^x) for y in B]+[x],reverse=True)
 return tuple(B)
def split(T):
 for i,t in enumerate(T):
  for j in range(1<<i):
   yield t,simplify(u^(t if j>>k&1 else 0) for k,u in enumerate(T) if i!=k)
base=basis(Q(U))
M=[[red(x&y,base) for y in U] for x in V]
N=[[red(x&y,base) for y in V] for x in V]
@lru_cache(None)
def free(W):
 return basis([m for i in W for m in M[i]]+[N[i][j] for i,j in itertools.combinations(W,2)])
def can(W,t):
 return not red(red(V[t],base),free(W))
@lru_cache(None)
def dfs(W):
 if not W:return []
 for t,Z in split(W):
  if can(Z,t):
   k=dfs(Z)
   if k!=None:return [(t,Z)]+k
 return None
if __name__=='__main__':
 import sys,kickmix,numpy as np,json
 from pathlib import Path
 root=Path(sys.argv[1] if len(sys.argv)>1 else '..')
 sys.path.insert(0,str(root/'base'));import sym
 s=str(kickmix.Circuit.from_file(str(root/'early36.kmb'))).splitlines()[23:]
 S=sym.State();S.apply(s[:14073]);assert all(not m for q in S.q for m in q)
 # Fixed a,b,c,d: the transformation from the five y inputs to z is triangular.
 vals=np.zeros(sym.N,dtype='u2')
 for i,j in enumerate([5,10,33,6,29,25,31,22,32]):
  word=S.q[j][frozenset()]
  vals|=np.unpackbits(np.frombuffer(word.to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N].astype('u2')<<i
 assert len(np.unique(vals))==512
 T=(64,32,16,8,4,2,1)
 allsets=[(t,W)for t,W in split(T) if 64 in W]
 now=[(t,W)for t,W in allsets if can(W,t)]
 solved=[(t,W) for t,W in now if dfs(W)!=None]
 print(json.dumps(dict(local_words=512,axes=['p','r','c1','c2','c3','c4','c5'],
 hyperplanes_with_c5=len(allsets),free_first_erase=len(now),full_free_cleanup=len(solved),
 states_visited=dfs.cache_info().misses,solved=solved),indent=2))
