if not __debug__:raise RuntimeError('run without optimization')
import sys, time, os, hashlib, kickmix as km
from pathlib import Path
start=time.process_time();ts=time.monotonic()
oldp,newp=sys.argv[1:]
p,m=[km.Circuit.from_file(v)for v in [oldp,newp]]
d=['']+str(p).splitlines()
new=['']+str(m).splitlines()
assert p.num_qubits==m.num_qubits==36 and p.num_bits==m.num_bits==6112
assert p.reaction_depth()==1364 and m.reaction_depth()==1363
def sha(z):return hashlib.sha256(Path(z).read_bytes()).hexdigest()
assert sha(oldp)=="5b16f31a32f9e3d1272e9c76d3a7c321c5cc90ca4b5549471baf299c9d480efa"
assert sha(newp)=="d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b"
print('START',sha(oldp),sha(newp),len(d)-1,len(new)-1,flush=True)
i=16707;e=17201;ee=e+len(new)-len(d)
assert d[:i]==new[:i] and d[e:]==new[ee:]
old=d[i:e];k=new[i:ee]
# In the parent compare on the legal history b294=b524=0.
# Both bits are fresh when measured in the parent. They remain zero in the child.
# b292 is a fresh private child HMR and is never read in the common suffix.
for t in (294,524):
 assert not any(('b'+str(t)) in line.split()for line in d[:i])
 assert not any(('b'+str(t)) in line.split()for line in new[1:ee])
assert not any('b292' in l.split()for l in d)
assert not any('b292' in l.split()for l in new[ee:])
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
   j=a[0];r={} if t in (294,524) else {1<<t:M}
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
assert r[0]==t[0]
for j in range(6112):
 if j!=292:assert r[1][j]==t[1][j],j
 if j not in (292,294,524):assert r[2].get(j)==t[2].get(j),j
assert r[2][294]==r[2][524]==t[2][292]==I
assert 292 not in r[2] and 294 not in t[2] and 524 not in t[2]
assert r[3]==t[3]
assert sorted(v for v,_ in r[4])==sorted(v for v,_ in t[4])
assert len(set(v for v,_ in r[4]))==len(r[4])
assert len(r[4])==len(t[4])
br={d[17168].split()[-1]:7,d[17188].split()[-1]:1}
for angle,mask in r[4]:
 diff=add(mask,dict(t[4])[angle])
 expected=br.get(angle,0)
 assert diff==({0:expected} if expected else {}),(angle,list(diff.keys()))
 if expected:
  assert mask=={} or not any(v&expected for v in mask.values())
  print('angle',angle[:26],'mask',expected,'all changed activations 0 to 1')
print('PASS all',N,'inputs, all child measurement histories, exact data and sign parity, predicates agree except x=1,2,3')
print('reaction depth',p.reaction_depth(),m.reaction_depth(),'wall',round(time.monotonic()-ts,3))
