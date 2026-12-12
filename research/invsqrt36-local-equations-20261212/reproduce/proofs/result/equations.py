"""Local truth equations for an 8f175a39 phase window. Original builder Syed Asad Ali."""
import hashlib
from pathlib import Path
import sys
import kickmix
import numpy as np

def check(path):
 assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407'
 raw=str(kickmix.Circuit.from_file(path)).splitlines()
 N=65536
 rng=np.random.default_rng(71)
 xs=rng.integers(1,3133453,size=N,dtype=np.uint32)
 xs[:N//2]=np.arange(1,N//2+1);xs[N//2:]=rng.integers(N//2+1,3133453,size=N//2,dtype=np.uint32)
 one=(1<<N)-1
 q=[int.from_bytes(np.packbits(xs>>j&1,bitorder='little').tobytes(),'little')for j in range(22)]+[0]*14
 stack=[one];bits=[0]*3000
 cols=[]
 for i,st in enumerate(raw[23:11035],24):
  op,*A=st.split()
  enabled=stack[-1]
  if 'if'in A:
   enabled&=bits[int(A[-1][1:])]
   A=A[:-2]
  W=[int(x[1:])for x in A if x[0]=='q']
  if i==10984:
   x,y,r,s,z,a,b,c=[q[k]for k in (20,28,32,33,21,35,14,10)]
   assert q[18]==q[19]==0
   d=((one^r)&(one^s)&(one^z))^one^r^s
   u=d^(y&a);f=(x^y)&u
   v=u^((x^y)&(a^b));g=f^u^v^(x&(v^a))
   w=v^(x&(a^c));h=g^v^w^((x^y)&(w^b^c))^w
  if i==11001:assert q[18]==d and q[19]==0 and q[20]==x^y
  if i in (11005,11018,11034):
   assert op=='Z_POW' and enabled==one
   cols.append(q[W[0]])
  if op=='PUSH_CONDITION':stack.append(enabled)
  elif op=='POP_CONDITION':stack.pop()
  elif op=='BIT_INVERT':bits[int(A[0][1:])]^=enabled
  elif op=='HMR':
   q[W[0]] &=~enabled
   t=int(A[1][1:]);bits[t]^=(int.from_bytes(rng.bytes(N//8),'little')^bits[t])&enabled
  elif op.endswith('SWAP'):
   u1,v1=W[-2:];v0=(q[u1]^q[v1])&enabled
   if len(W)==3:v0&=q[W[0]]
   q[u1]^=v0;q[v1]^=v0
  elif op.endswith('X'):
   t=enabled
   for j in W[:-1]:t&=q[j]
   q[W[-1]]^=t
  else:assert op in ('NEG','Z','CZ','CCZ','Z_POW')
 assert cols==[one^f,one^g,one^h]
 C=[one,x,y,a,b,c,d]+cols
 def un(v):return np.unpackbits(np.frombuffer(v.to_bytes(N//8,'little'),np.uint8),bitorder='little')
 T=np.unique(np.stack([un(v)for v in C],axis=1),axis=0)
 assert len(T)==55
 print(len(T))
 print(*(sum(int(v)<<i for i,v in enumerate(t))for t in T.T))
if __name__=='__main__':check(sys.argv[1])
