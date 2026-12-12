from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"base"))
import sym,kickmix,numpy as np
parent=Path(__file__).resolve().parent.parent/'csa5_merged36.kmb'
if not parent.exists():parent=parent.parent/'base'/parent.name
s=str(kickmix.Circuit.from_file(str(parent))).splitlines()[23:]
def q(t):
 assert all(not k for z in t.q for k in z)
 return [z.get(frozenset(),0)for z in t.q]+[sym.ALL]
from itertools import combinations
n=sym.N;x=sym.State()
x.apply(s[:9235]);A=q(x)
ids=[i for i,z in enumerate(A[:36])if z]
words=np.zeros(n,np.uint64)
for i in ids:words|=np.unpackbits(np.frombuffer(A[i].to_bytes((n+7)//8,'little'),dtype='u1'),bitorder='little')[:n].astype('u8')<<i
pick=np.r_[np.arange(4096),np.random.default_rng(9235).integers(0,n,32768-4096)]
Z=[np.ones(32768,'u1')]+[((words[pick]>>i)&1).astype('u1') for i in ids]
Z=np.packbits(np.asarray(Z),bitorder='little',axis=1)
import subprocess
reply=subprocess.run(['./pivots'],input=Z.tobytes(),capture_output=True,check=True)
print(reply.stderr.decode().strip(),flush=True)
K=np.frombuffer(reply.stdout,dtype=np.uint64).reshape((-1,95))
U=[()]+[(j,)for j in ids]+list(combinations(ids,2))+list(combinations(ids,3))
print('total',len(U),'kernel',len(K))
for z in K:
 v=int.from_bytes(z.tobytes(),"little");terms=[c for i,c in enumerate(U) if v>>i&1];w=0
 for c in terms:
  term=sym.ALL
  for j in c:term&=A[j]
  w^=term
 print("kernel",len(terms),terms[:18],"full errors",w.bit_count(),flush=True)
for j in ids:
 ids1=[i for i,c in enumerate(U)if j in c and len(c)>1]
 U1=[int.from_bytes(z.tobytes(),'little') for z in K]
 M={}
 for v in U1:
  u=(v>>U.index((j,))&1)|sum((v>>h&1)<<i for i,h in enumerate(ids1,1))
  while u:
   k=u.bit_length()
   if k not in M:M[k]=u,v;break
   u^=M[k][0];v^=M[k][1]
 if 1 in M:print('possible',j,M[1][1].bit_count(),flush=True)
a=sorted([j for j in ids if not any(f'q{j}'in t.split()for t in s[9235:10209])])
print('dormant through stage 7',a,flush=True)
key=np.uint64(sum(1<<j for j in a));J=np.argsort(words&~key);w=words[J]
b=np.r_[0,np.where(((w[1:]^w[:-1])&~key)!=0)[0]+1,n]
print('class sizes',np.bincount(np.diff(b)),flush=True)
F=set()
for k in range(1,np.max(np.diff(b))):
 ii=np.flatnonzero(((w[k:]^w[:-k])&~key)==0)
 F.update(np.unique(w[ii]^w[ii+k]).tolist())
print('forbidden affine kernels',len(F),'out of',(1<<len(a))-1,flush=True)
for j in a:print('bit',j,'forbidden',1<<j in F)
