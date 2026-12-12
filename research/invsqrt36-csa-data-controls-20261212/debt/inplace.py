"""In-place CCX projection, using actual data before last 2 carry gates. Syed Asad Ali original InvSqrt."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from functools import reduce
from operator import xor
import sys,numpy as np,kickmix
sys.path.insert(0,'../base')
import sym
def lin(X,s):return reduce(xor,(v for i,v in enumerate(X)if s>>i&1),0)
def red(B,x):
 for b in B:x=min(x,x^b)
 return x
def basis(X):
 B=[]
 for x in X:
  x=red(B,x)
  if x:B=sorted(B+[x],reverse=True)
 return tuple(B)
def solve(X,Y):
 S=basis(X);T=basis(list(S)+Y);n=len(X)-1
 assert len(S)==len(X)
 if len(T)!=len(S)+2:return 'rank exception'
 A=range(1,1<<n)
 first=set()
 for m in A:
  # intersection of old and required observables must survive the 1st update
  k=(m&-m).bit_length()-1
  R=[X[0]]+[X[i+1]^(X[k+1]if m>>i&1 else 0)for i in range(n)if i!=k]
  if len(basis(R+Y))==len(T):continue
  for l,r in combinations([lin(R[1:],j)for j in range(1,1<<(n-1))],2):
   g=l&r
   if red(T,g) or not red(S,g):continue
   first.add(basis(R+[X[k+1]^g]))
 c=0;z=0
 for V in first:
  if len(basis(list(V)+Y))!=len(V)+1:continue
  c+=1
  # Last update even allowed to append a new independent wire
  H=[red(V,x)for x in Y if red(V,x)]
  assert len(set(H))==1
  # constants in factors only add affine parts
  P=basis([red((X[0],),v)for v in V])
  values=[lin(P,j)for j in A]
  if any(red(V,a&b)==H[0]for a,b in combinations(values,2)):z+=1
 return len(first),c,z
def col(r):
 assert all(not z for z in r);return r.get(frozenset(),0)
def main():
 t=sym.State()
 s=str(kickmix.Circuit.from_file('../base/csa5_merged36.kmb')).splitlines()[23:]
 for j in range(14):
  k=s.index('HMR q14 b'+str(2206+12*j),9235)
  u=next(i for i in range(k-20,k)if s[i].startswith('CX q15 q')and s[i+2].startswith('CCX ')and s[i+1].startswith('CX q15 q'))
  t.apply(s[t.clock:u]);X=[col(z) for z in t.q]
  w=[15]+sorted({int(a[1:])for r in s[u:k]for a in r.split()if a.startswith('q')}-{14,15})
  assert len(w)==5
  t.apply(s[u:k]);Y=[col(z)for z in t.q]
  for v in [w]+([w+[19]] if j==0 else []):
   pp=np.zeros(sym.N,dtype='u2')
   for a in [X[h] for h in v]+[Y[h] for h in v[1:]]:
    pp*=2;pp|=np.unpackbits(np.frombuffer(a.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N]
   U=np.flatnonzero(np.bincount(pp))
   C=[int.from_bytes(np.packbits((U>>i)&1,bitorder='little'),'little')for i in reversed(range(2*len(v)-1))]
   C=[(1<<len(U))-1]+C
   print(j,u,v,len(U),solve(C[:len(v)+1],C[len(v)+1:]),flush=True)
if __name__=='__main__':main()
