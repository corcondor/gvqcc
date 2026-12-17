"""D1092: prove the changed interval equivalent to the local R5 input.
Usage: python verify_d1092.py R5.kmb D1092.kmb (KickMix 1.0.0, NumPy).
All legal x are bit-packed. HMR coins are Boolean indeterminates.
This is not a substitute for the two official salted runs.
"""
if not __debug__: raise RuntimeError('Use Python without -O')
from pathlib import Path
import hashlib,sys,tempfile
import kickmix as km
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

P,D=map(Path,sys.argv[1:3])
assert sha(P)=='edb01847302ff237578766aa13361c95bf7edf28ada332fbd107b8ecc46c147c'
assert sha(D)=='47f84d39b8940823488481c92550dd7069ed5b276f3457c2e8ec9bedfed05c83'
def decode(f):
 with tempfile.TemporaryDirectory() as d:
  k=Path(d)/'r.kmx';km.Circuit.from_file(str(f)).to_file(str(k),format='kmx')
  return ['']+k.read_text().splitlines()
d=decode(P)

new=decode(D)
i=25221;e=26609
assert d[:i]==new[:i] and d[e:]==new[e+len(new)-len(d):]
old=d[i:e];k=new[i:e+len(new)-len(d)]
assert all('Z_POW'not in w for w in old+k)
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
 h=I;st=[];s={};price=F(0)
 for line in seq:
  op,*p=line.split()
  if op in ['REGISTER','APPEND_TO_REGISTER']:continue
  if op=='POP_CONDITION':h=st.pop();continue
  g=h
  if 'if' in p:g=mul(h,b[int(p[-1][1:])]);p=p[:-2]
  if op=='PUSH_CONDITION':st.append(h);h=g;continue
  if op=='Z_POW':assert state is None;continue
  a=[int(i[1:]) for i in p]
  t=a[-1] if a else None
  if state is not None and op in ['CCX','CSWAP','CCZ']:price+=prob(g)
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
for i0 in [325,331,2147]:assert head[1][i0]=={1<<i0:M}
assert not head[1][1766] and not head[2].get(1766)
costs=[]
for u0 in range(8):
 b=head[1][:]
 b[325]=I if u0&1 else {}
 b[331]=I if u0&2 else {}
 b[2147]=I if u0&4 else {}
 branch=(head[0],b,head[2])
 r=sim(old,branch)
 t=sim(k,branch)
 print("D1092",u0,len(r[3]),len(t[3]),r[4],t[4],r[4]-t[4],flush=True)
 for j in range(3):
  if r[j]!=t[j]:
   print('FAIL',j,[i for i in set(r[j])|set(t[j]) if r[j].get(i)!=t[j].get(i)]if j==2 else[i for i,(a,b)in enumerate(zip(r[j],t[j])) if a!=b]);raise AssertionError
 diff=add(r[3],t[3])
 if diff:
  for m,z in list(diff.items())[:5]:print("phase error",[j for j in range(m.bit_length())if m>>j&1],z.bit_count(),(z&-z).bit_length())
  raise AssertionError
 costs.append((r[4],t[4]))
means=tuple(sum(vals,F(0))/8 for vals in zip(*costs))
assert means[0]-means[1]==F(3,32)
print('full equivalence',N,means,means[0]-means[1])


# Full execution counts: independent fresh random bit for each physical HMR.
from functools import cache
from collections import Counter
from pathlib import Path
N=[]
@cache
def node(i,x,y):
 if x==y:return x
 N.append((i,x,y));return len(N)+1
def vx(p):return N[p-2][0] if p>1 else -1
def choose(p,k):return N[p-2][1:] if vx(p)==k else (p,p)
@cache
def apply(a,b,op):
 if b<a:return apply(b,a,op)
 if b<2:return a*b if op=='&' else a^b
 if a==0:return 0 if op=='&' else b
 if a==b:return a if op=='&' else 0
 k=max(vx(a),vx(b))
 return node(k,*(apply(x,y,op) for x,y in zip(choose(a,k),choose(b,k))))
def mul(a,b):return apply(a,b,'&')
def add(a,b,*args):return apply(a,b,'+')
@cache
def ex(a):return F(a)if a<2 else (ex(N[a-2][1])+ex(N[a-2][2]))/2
def run(p):
 q=km.Circuit.from_file(p)
 b=[0 for i in range(q.num_bits)];ones=1;h=ones;st=[];c=Counter();uid=0
 for j,l in enumerate(str(q).splitlines(),1):
  op,*v=l.split();g=h
  if op=='POP_CONDITION':h=st.pop();continue
  if 'if' in v:g=mul(h,b[int(v[-1][1:])]);v=v[:-2]
  if op=='PUSH_CONDITION':st.append(h);h=g;continue
  if op=='BIT_INVERT':
   t=int(v[0][1:]);b[t]=add(b[t],g)
  if op=='HMR':
   t=int(v[1][1:]);b[t]=add(b[t],mul(g,add(node(uid,0,1),b[t])));uid+=1
  if op in ('CCX','CCZ','CSWAP'):c[op]+=ex(g)
  if op=='Z_POW':
   d=F(v[1]).denominator
   if d>=4:c['T'if d==4 else'angle']+=ex(g)
 assert not st and h==ones
 paid=sum(c[k]for k in('CCX','CCZ','CSWAP'))
 print(hashlib.sha256(Path(p).read_bytes()).hexdigest()[:16],q.num_qubits,q.num_bits,len(q),q.reaction_depth(),c,paid,float(paid),flush=True)
 return (paid,c['T'],c['angle'])
assert [run(p) for p in sys.argv[1:3]]==[(F(x,32),6,33) for x in [44485,44482]]
