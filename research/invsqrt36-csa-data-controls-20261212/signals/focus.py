from pathlib import Path
import sys,numpy as np,kickmix
BASE=Path('../base')
sys.path.insert(0,str(BASE))
import sym
def fetch(name):return str(kickmix.Circuit.from_file(str(BASE/(name+'.kmb')))).splitlines()[23:]
def inspect(name):
 t=fetch(name)
 for i,r in enumerate(t):
  if i>=len(t)-860 and r.split()[0] in ['CCX','CCZ','CSWAP','HMR']:print(i,r)
if __name__=='__main__':inspect('double36')
XQ=[0,1,2,3,4,5,6,10,11,12,16,18,19,20,21,22,26,27,32,33,34,35]
FQ=[13,17,28,29,9,25,30,31,8,24]
def basis(X):
 D={};K=[]
 for i,v in enumerate(X):
  m=1<<i
  while v and v.bit_length() in D:
   w,h=D[v.bit_length()];v^=w;m^=h
  if v:D[v.bit_length()]=(v,m)
  else:K.append(m)
 return D,K
def rem(D,x):
 z=0
 while x:
  a=x.bit_length()
  if a in D:x^=D[a][0]
  else:y=1<<(a-1);z^=y;x^=y
 return z
def trim(X):return [v for v,m in basis(X)[0].values()]
def span(X):
 P=[0]
 for v in X:P+=[a^v for a in P]
 return P
def xor(X,m):
 v=0
 while m:
  l=m&-m;v^=X[l.bit_length()-1];m^=l
 return v
def inds(m):return [i for i in range(m.bit_length())if m>>i&1]
def masks(n=8400):
 if n:
  # stratified samples across all 11 classes
  r=np.random.default_rng(123)
  A=np.concatenate([np.unique(r.integers(4**j,min(4**(j+1),3133453),size=n//11)) if 3*4**j>n//11 else np.arange(4**j,4**(j+1))for j in range(11)])
 else:A=np.arange(1,3133453)
 sym.N=len(A);sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
 u=sym.State()
 def enc(v):return int.from_bytes(np.packbits(v,bitorder='little'),'little')
 u.q=[sym.scalar(enc((A>>i)&1))for i in range(22)]+[{} for i in range(14)]
 classes=[enc((A>=4**i)&(A<4**(i+1)))for i in range(11)]
 return u,classes
def cuts(name='double36',n=8400):
 t=fetch(name);u,C=masks(n)
 I=[i for i,r in enumerate(t)if r.startswith('CSWAP')][-28:]
 J=[i for i,r in enumerate(t[:I[0]]) if r.startswith('CCX')][-1];Q=[]
 k=0
 for i in [J]+I+[I[-1]+1]:
  u.apply(t[k:i]);k=i
  assert all(not p for q in u.q for p in q)
  X=[q.get(frozenset(),0)for q in u.q]
  Q.append(X)
 return t,[J]+I+[I[-1]+1],Q,C
