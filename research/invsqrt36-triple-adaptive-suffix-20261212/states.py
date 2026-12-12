from core import *
import functools
Z=H+J
def col(mask):return [L[k] for k in E+inds(mask)]
def mask(z):return sum(1<<i for i in z)
@cache
def stat(m,d=2):
 V=col(m);Q=basis(quad(V)if d==2 else prod(V,d))[0];t=[rem(Q,L[i]) for i in Z]
 return [mask([Z[j] for j in inds(k)])&~m for k in basis(t)[1] if k&(k-1) or not mask([Z[k.bit_length()-1]])&m]
def free(s):
 seen={s};q=[s]
 while q:
  m=q.pop()
  for i in inds(m):
   t=m^(1<<i)
   if t not in seen and 1<<i in stat(t):q.append(t);seen.add(t)
 return sorted(seen,key=int.bit_count)
if __name__=='__main__':
 f=free(mask(Z))
 print('f',len(f),Counter(x.bit_count() for x in f))
 leaves=[m for m in f if not any(m^(1<<i) in f and 1<<i in stat(m^(1<<i)) for i in inds(m))]
 print(len(leaves))
 for m in leaves[:25]:
  print('leaf',inds(m), [(i,next((d for d in range(3,6)if 1<<i in span(stat(m^(1<<i),d))),-1))for i in inds(m)])
