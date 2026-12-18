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
from pathlib import Path
from itertools import combinations
import sys, kickmix as km, hashlib, math
if not __debug__:raise RuntimeError('require asserts')
f=next(Path('.').glob('InvSqrt36_QROM*.kmb'))
assert hashlib.sha256(f.read_bytes()).hexdigest()=='d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b'
d=['']+str(km.Circuit.from_file(str(f))).splitlines()

def trace(end=99999):
 q,b,V=[var(i)for i in range(22)]+[{}]*14,[{}]*6112,{}
 h=I;st=[]
 for j,line in enumerate(d[1:end],1):
  op,*p=line.split()
  if op in ['REGISTER','APPEND_TO_REGISTER']:continue
  if op=='POP_CONDITION':h=st.pop();continue
  g=h
  if 'if' in p:g=mul(h,b[int(p[-1][1:])]);p=p[:-2]
  if op=='PUSH_CONDITION':st.append(h);h=g;continue
  a=[int(i[1:]) for i in p if i.startswith(('b','q'))]
  t=a[-1] if a else None
  yield j,op,a,q,b,g,h
  if op=='BIT_INVERT':b[t]=add(b[t],g)
  elif op=='HMR':
   w=a[0];r={1<<j:M}
   q[w]=mul(add(g,I),q[w])
   b[t]=add(mul(add(g,I),b[t]),mul(g,r))
  elif op in ['X','CX','CCX']:q[t]=add(q[t],reduce(mul,[q[u]for u in a[:-1]],g))
  elif op in ['SWAP','CSWAP']:
   w=a[-2];e=mul(add(q[w],q[t]),g)
   if op=='CSWAP':e=mul(e,q[a[0]])
   q[w]=add(q[w],e);q[t]=add(q[t],e)
 assert not st and h==I
 assert q==[var(j)for j in range(22)]+[{}]*14
 print('data and workspace pass',flush=True)
# Symbolic phase in eighths of a full turn. Coefficients are packed domain vectors.
L=[{},{},{}]
def phase(v,m):
 for k in range(3):
  if m>>k&1:
   p=v
   for i in range(k,3):
    c=L[i];L[i]=add(c,p)
    if i<2:p=mul(c,p)
rot=[]
for n,op,a,q,b,g,h in trace():
 if op=='HMR':phase(mul(mul(g,q[a[0]]),{1<<n:M}),4)
 elif op in ('NEG','Z','CZ','CCZ'):phase(reduce(mul,[q[j]for j in a],g),4)
 elif op=='Z_POW':
  f=F(d[n].split()[2]);v=mul(g,q[a[0]])
  if f.denominator<=4:phase(v,int(f*4))
  else:
   assert not (set(v)-{0})
   rot.append((v.get(0,0),f))
 else:assert op in ('SWAP','CSWAP','CCX','CX','X','BIT_INVERT')
 if n%5000==0:print('line',n,[len(m)for m in L],flush=True)
print('phase polys',list(map(len,L)),len(rot),flush=True)
assert len(rot)==33 and all(not(set(v)-{0})for v in L)
print('PASS all measurement outcomes independent')
# Exact rational summation of the binary fractions in Z_POW, including overflow normalization.
def limbs(bits):
 return np.unpackbits(np.frombuffer(bits.to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:N].astype(np.uint64)
rots=rot+[(v.get(0,0),F(1<<i,4))for i,v in enumerate(L)]
den=max(f.denominator for _,f in rots)
assert den&(den-1)==0
a=np.zeros(N,dtype=np.uint64)
# bit positions 0..62 of limb use limited-width addends to keep intermediate exact
D=den.bit_length()
pos=D-64
assert pos>=0
num=[(u,int(v*den))for u,v in rots]
for k in range(0,pos,48):
 p=min(48,pos-k)
 if k+p==pos:a+=np.uint64(1<<(p-1))
 for u,v in num:a+=limbs(u)*np.uint64((v>>k)&((1<<p)-1))
 a>>=np.uint64(p)
for u,v in num:a+=limbs(u)*np.uint64((v>>pos)&((1<<64)-1))
theta=a
sys.path.insert(0,sys.argv[1])
import verify_submission_invsqrt as ver
assert hashlib.sha256(Path(ver.__file__).read_bytes()).hexdigest()=='ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a'
spec=ver.ProblemSpecInvSqrt.for_n_p(10)
target,tol=ver.reference_values(spec,x.astype(np.uint64))
err=(theta-target).view(np.int64)
assert (np.abs(err).astype(np.uint64)<=tol).all()
print('minimum margin',min(tol-np.abs(err).astype(np.uint64)))
margin=tol-np.abs(err).astype(np.uint64)
print('index of min margin',int(margin.argmin())+1)
print('first three',err[:3].tolist())
ratio=np.abs(err)/tol
print('max ratio',float(ratio.max()),'x',int(ratio.argmax())+1)
assert int(margin.min())==58803291
print('PASS full domain with all HMR symbols independent')
