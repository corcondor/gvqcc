"""Close the paid-product spaces over the 11 selector classes, modulo free affine changes."""
from topo import *
from functools import lru_cache
def flags(v):return sum(int(bool(t&v))<<i for i,t in enumerate(classes))
def canonical(W):
 m=basis(W)[0]
 return tuple(rem({t:q for t,q in m.items()if t<j},v) for j,(v,s) in sorted(m.items()))
def norm(v):return v^2047 if v>>5&1 else v
initial=canonical([norm(flags(v))for v in G[:5]])
def expand(sets):
 for w in sets:
  M=basis(w)[0];V=span(w)
  for t in {rem(M,a&b)for a,b in combinations(V,2)}-{0}:yield canonical(w+(t,))
def null(W):return basis([sum(((w>>i)&1)<<j for j,w in enumerate(W+(2047,))) for i in range(11)])[1]
def options(k):
 c=lanes[k]
 q,D=table(c);n=len(q);J=list(range(n));E=list(combinations(J,2))
 # Class 5 has distinct input symbols. The final permutation is fixed.
 assert len(set(D[5][0]))==n
 pi=[D[5][0].index(y)for y in D[5][1]]
 for T in product(E,repeat=len(c)):
  if any(a>b and not set(a).intersection(b)for a,b in zip(T,T[1:])):continue
  Z=[]
  for j,(x,y) in enumerate(D):
   r=[w for w in (range(1<<len(c))if j!=5 else [0]) if tuple(apply(x,T,w)[i]for i in pi)==y]
   if not r:break
   Z.append(r)
  if len(Z)==11:yield Z
def possible(W,perms):
 H=null(W)
 return any(choices(z,H)!=None for z in perms)
def solve_spaces():
 A=list(options(0));BB=list(options(2));print('A and B switch tables',len(A),len(BB),flush=True)
 # Check 2nd lanes independently if needed, first lane failure already rules out the pair.
 level={initial}
 for t in range(4):
  L=sorted(level);Y=[w for w in L if possible(w,BB)];Z=[w for w in Y if possible(w,A)]
  print('products',t,'spaces',len(L),'B',len(Y),'B+A',len(Z),flush=True)
  Path('low'+str(t)+'.json').write_text(json.dumps(Z))
  if t<3:level=set(expand(level))
if __name__=='__main__':solve_spaces()
