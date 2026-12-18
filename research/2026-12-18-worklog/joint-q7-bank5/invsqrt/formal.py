if not __debug__:raise RuntimeError('run without optimization')
import sys, time, os, hashlib, kickmix as km
from pathlib import Path
start=time.process_time();ts=time.monotonic()
oldp,newp=sys.argv[1:]
p,m=[km.Circuit.from_file(v)for v in [oldp,newp]]
d=['']+str(p).splitlines()
new=['']+str(m).splitlines()
assert p.num_qubits==m.num_qubits==36 and p.num_bits==m.num_bits==6112
assert p.reaction_depth()==1363 and m.reaction_depth()==1361
def sha(z):return hashlib.sha256(Path(z).read_bytes()).hexdigest()
assert sha(oldp)=="d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b"
assert sha(newp)=="5fcdab1568a4a20df307a9ccc4f45e0f4b7c691abe1058a4d0f3c850cef7c313"
print('START',sha(oldp),sha(newp),len(d)-1,len(new)-1,flush=True)
i=15907;e=17674;ee=e+len(new)-len(d)
assert d[:i]==new[:i] and d[e:]==new[ee:]
old=d[i:e];k=new[i:ee]
from fractions import Fraction as F
from functools import reduce
import numpy as np
N=3133452
M=(1<<N)-1
I={0:M}
x=np.arange(1,N+1,dtype=np.uint32)
def var(j):
 return {0:int.from_bytes(np.packbits(((x>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')}
def add(a,b):
 c=a.copy()
 for k,v in b.items():
  z=c.get(k,0)^v
  if z:c[k]=z
  else:c.pop(k,None)
 return c
def mul(a,b):
 if a==I:return b
 if b==I:return a
 c={}
 for i,v in a.items():
  for j,w in b.items():
   k=i|j;z=c.get(k,0)^(v&w)
   if z:c[k]=z
   else:c.pop(k,None)
 return c
def prob(g):
 # Real multilinear polynomial for XOR(t in g)
 z={}
 for u,v in g.items():
  assert v==M
  for w,c in list(z.items()):z[w|u]=z.get(w|u,0)-2*c
  z[u]=z.get(u,0)+1
 return sum(F(c,1<<w.bit_count())for w,c in z.items())
def sim(seq,state=None):
 if state is None:q,b,V=[var(i)for i in range(22)]+[{}]*14,[{}]*6112,{}
 else:q,b,V=[p.copy()for p in state[:3]]
 h=I;st=[];s={};price=[]
 for line in seq:
  op,*p=line.split()
  if op in ['REGISTER','APPEND_TO_REGISTER']:continue
  if op=='POP_CONDITION':h=st.pop();continue
  g=h
  if 'if' in p:g=mul(h,b[int(p[-1][1:])]);p=p[:-2]
  if op=='PUSH_CONDITION':st.append(h);h=g;continue
  if op=='Z_POW':
   if state is not None:price.append((p[1],mul(g,q[int(p[0][1:])])))
   continue
  a=[int(i[1:]) for i in p]
  t=a[-1] if a else None
  
  if op=='BIT_INVERT':b[t]=add(b[t],g)
  elif op=='HMR':
   j=a[0];r={1<<t:M}
   assert not mul(V.get(t,{}),g)
   V[t]=add(V.get(t,{}),g)
   if state is not None:s=add(s,mul(g,mul(r,q[j])))
   q[j]=mul(add(g,I),q[j])
   b[t]=add(mul(add(g,I),b[t]),mul(g,r))
  elif op in ['X','CX','CCX']:q[t]=add(q[t],reduce(mul,[q[j]for j in a[:-1]],g))
  elif op in ['SWAP','CSWAP']:
   j=a[-2];e=mul(add(q[j],q[t]),g)
   if op=='CSWAP':e=mul(e,q[a[0]])
   q[j]=add(q[j],e);q[t]=add(q[t],e)
  else:
   assert op in ['NEG','Z','CZ','CCZ']
   if state is not None:s=add(s,reduce(mul,[q[j]for j in a],g))
 assert not st and h==I
 return q,b,V,s,price



head=sim(d[1:i])
print('head',len(head[2]),max(map(len,head[0])),round(time.process_time()-start,3),flush=True)
r=sim(old,head)
t=sim(k,head)
assert r[:5]==t[:5]
assert len(r[4])==33
print('PASS all',N,'inputs, all measurement histories, exact data, classical bits, guard, sign parity, 33 rotation predicates and angles')
print('reaction depth',p.reaction_depth(),m.reaction_depth(),'wall',round(time.monotonic()-ts,3))
