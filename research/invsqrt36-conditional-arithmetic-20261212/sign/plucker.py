"""InvSqrt phase certificate on rank36.kmb. Original builder Syed Asad Ali."""
from pathlib import Path
import hashlib, sys, kickmix
import numpy as np
from itertools import combinations
from functools import reduce
from operator import and_,xor
N=3133452
assert hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()=="777e33487aec0e91d9a4c5e4bc1aeddebe2a255f9c38ffbc0118fab89ae9ddd3"
raw=str(kickmix.Circuit.from_file(sys.argv[1])).splitlines()
def col(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def capture():
 xs=np.arange(1,N+1,dtype=np.uint32);full=(1<<N)-1
 q=[col((xs>>k)&1) for k in range(22)]+[0]*14+[full]
 bits=set();stack=[True];D={}
 sites={15787,15996,15998,16029,16049,16085,16086,16090,16098,16103,16112,16155,16156,16161,16166,16171,16235,16237,16246}
 for i,row in enumerate(raw,1):
  g,*args=row.split()
  w=[int(x[1:])for x in args if x.startswith('q')]
  b=[int(x[1:])for x in args if x.startswith('b')]
  active=stack[-1] and ('if' not in args or b[-1] in bits)
  if i==15787:
   assert row=='HMR q30 b1778';U=q[30]
  if i in sites:
   D[i]=q.copy()
   if i==15787:D[i][30]=0
  if i==max(sites):return D,U
  if g=='PUSH_CONDITION':stack.append(active)
  elif g=='POP_CONDITION':stack.pop()
  elif active:
   if g=='BIT_INVERT':bits.symmetric_difference_update([b[0]])
   elif g=='HMR':q[w[0]]=0;bits.discard(b[0])
   elif g.endswith('SWAP'):
    r,s=w[-2:];d=q[r]^q[s]
    if len(w)==3:d&=q[w[0]]
    q[r]^=d;q[s]^=d
   elif g.endswith('X'):q[w[-1]]^=reduce(and_,[q[k] for k in w[:-1]],full)
   elif g not in ['NEG','Z','CZ','CCZ','Z_POW','REGISTER','APPEND_TO_REGISTER']:raise ValueError(row)
def add(B,v,y):
 while v:
  u=B.get(v.bit_length())
  if u is None:
   B[v.bit_length()]=v,y
   return None
  v^=u[0];y^=u[1]
 return y
I=[0,2,3,4,5,6,8,9,10,11,12,14,15,19,20,23,24,26,33]
W=I+[7,30,36]
def main():
 D,U=capture()
 def arr(x):return np.unpackbits(np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:N]
 q=D[15787]
 key=sum(arr(x).astype(np.uint32)<<i for i,x in enumerate([q[k]for k in I]+[U]))
 ids=np.unique(key,return_index=True)[1]
 print('panel',len(ids))
 def pack(x):
  a=np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype=np.uint8)
  return col((a[ids//8]>>(ids%8))&1)
 M={};terms=[]
 def insert(x,d):
  if add(M,x,1<<len(terms))==None:terms.append(d)
 for k,v in D.items():
  V={i:pack(v[i]) for i in W}
  for idx,i in enumerate(W):
   for j in W[:idx+1]:insert(V[i]&V[j],(k,i,j))
 print('quadratic',len(M))
 triples=list(combinations(I,3));n=len(terms)
 V={i:pack(q[i]) for i in I}
 ns=[]
 for t,(i,j,k) in enumerate(triples):
  y=add(M,V[i]&V[j]&V[k],1<<(n+t))
  if y is not None:ns.append(y>>n)
 f=add(M.copy(),pack(U),0)
 print('with cubics',len(M),'cubic nullity',len(ns))
 assert f is not None
 terms.extend([(15787,)+t for t in triples])
 y=U
 for i,(k,*w) in enumerate(terms):
  if f>>i&1:y^=reduce(and_,[D[k][j]for j in w])
 print('mismatches on all rows for unrestricted cubic',y.bit_count())
 assert y==0
 print('unrestricted cubic terms',[(i,j,k)for t,(i,j,k)in enumerate(triples)if (f>>(n+t))&1])
 mask=reduce(int.__or__,ns,0)
 values=[]
 for tr in [(2,14,15),(2,20,24),(2,14,20),(2,15,24),(2,14,24),(2,15,20)]:
  t=triples.index(tr)
  b=None if mask>>t&1 else f>>(t+n)&1
  print('coefficient',tr,b);values.append(b)
 print('values',values)
 assert values==[1,0,0,1,1,1]
 print('Plucker obstruction',sum(values[j]*values[j+1]for j in (0,2,4))%2)
if __name__=='__main__':main()
