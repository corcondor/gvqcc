"""GF(2) symbolic product-coordinate profile. Classical HMR results fixed to 0 for inverse sqrt."""
import sys, math, csv, hashlib
from fractions import Fraction as F
from pathlib import Path
import kickmix as km
import numpy as np
from collections import Counter

def generate(N,width):
 xs=np.arange(N,dtype=np.uint32)+(N!=1219)
 yield (1<<N)-1
 for i in range(width):
  yield int.from_bytes(np.packbits((xs>>i)&1,bitorder='little').tobytes(),'little')

def rank(v):
 b={}
 for x in v:
  while x:
   j=x.bit_length()
   if j not in b:b[j]=x;break
   x^=b[j]
 return len(b)
class Basis:
 # A projection gives tentative coefficients. Only a full-vector equality can certify dependence.
 def __init__(self,N):
  self.N=N;self.R=[];self.B={};self.extra=[]
 def small(self,v):
  if self.N<20000:return v
  u=v.to_bytes((self.N+7)//8,'little')
  y=int.from_bytes(u[:512]+u[::97],'little')
  for k in self.extra:y=(y<<1)|((v>>k)&1)
  return y
 def add(self,v):
  t=self.small(v);a=0
  while t:
   k=t.bit_length()
   if k not in self.B:
    i=len(self.R);self.B[k]=(t,a^(1<<i));self.R.append(v)
    return 1<<i
   y,b=self.B[k];t^=y;a^=b
  d=v;h=a
  while h:d^=self.R[(h&-h).bit_length()-1];h&=h-1
  if not d:return a
  # Extend the projection by one separating coordinate and rebuild by independence.
  self.extra.append(d.bit_length()-1)
  prev=self.R;self.R=[];self.B={}
  for i,x in enumerate(prev):assert self.add(x)==1<<i
  return self.add(v)
def scan(f,inv=False):
 N,wi=(3133452,22)if inv else(1219,11)
 circ=km.Circuit.from_file(str(f));rows=str(circ).splitlines()
 init=list(generate(N,wi));I=init[0];B=Basis(N)
 base=[B.add(v) for v in init];q=init[1:]+[0]*(circ.num_qubits-wi);s=base[1:]+[0]*(circ.num_qubits-wi)
 if not inv:
  idx=int(f.stem.split('_')[-1])
  ww=np.load(f.parent/'submission.npz')['angle_words']
  def words(k):
   return [0]*35 if k<0 else [int.from_bytes(np.packbits((ww[:,5*k+i//7]>>(i%7))&1,bitorder='little'),'little')for i in range(35)]
  q[11:46]=words(idx-1)
  s[11:46]=[B.add(v)for v in q[11:46]]
 def snap():return [1]+s.copy()
 v0=snap();cuts=[(0,0,v0)];ang=[];H=[];W=[];count=Counter();guard=True;stack=[];bits=[False]*circ.num_bits
 for n,line in enumerate(rows,1):
  op,*p=line.split()
  if op in ('REGISTER','APPEND_TO_REGISTER'):continue
  if op=='POP_CONDITION':guard=stack.pop();continue
  cond=guard
  if 'if'in p:cond=cond and bits[int(p[-1][1:])];p=p[:-2]
  if op=='PUSH_CONDITION':stack.append(guard);guard=cond;continue
  if not cond:continue
  if op=='Z_POW':
   if F(p[1]).denominator>4:ang.append((len(H),s[int(p[0][1:])]))
   continue
  if op in ('NEG','CZ','CCZ','Z'):continue
  a=[int(v[1:])for v in p];t=a[-1];i=a[0]
  if op=='BIT_INVERT':bits[t]=not bits[t]
  elif op=='HMR':bits[t]=False;q[i]=0;s[i]=0
  elif op=='X':q[t]^=I;s[t]^=1
  elif op=='CX':q[t]^=q[i];s[t]^=s[i]
  elif op=='SWAP':q[t],q[i]=q[i],q[t];s[t],s[i]=s[i],s[t]
  elif op in ('CCX','CSWAP'):
   j=a[1];u=q[i]&(q[j] if op=='CCX'else q[j]^q[t]);w=B.add(u)
   H.append(w);W.append(n);count[op]+=1
   q[t]^=u;s[t]^=w
   if op=='CSWAP':q[j]^=u;s[j]^=w
   cuts.append((n,len(H),snap()))
  else:raise ValueError(line)
 assert not stack and guard
 if inv:assert s==v0[1:] and len(ang)==33
 else:assert q==init[1:]+words(idx)+[0]*(circ.num_qubits-46)
 cuts[-1]=(len(rows),len(H),snap())
 def metric(lo,hi):
  start,k,U=cuts[lo];end,l,V=cuts[hi]
  A=[v for i,v in ang if k<=i<l or l==len(H)==i]
  a=rank(U);b=rank(U+V)-a;c=rank(U+V+A)-a;d=rank(U+H[k:l])-a
  assert 0<=b<=c<=d<=l-k
  return [start+1,end,l-k,a,b,c,d,l-k-b,l-k-c,l-k-d]
 print(f.name,dict(count),'global',metric(0,len(H)),'rot',len(ang),'extra',len(B.extra),flush=True)
 with open(f.stem+'.csv','w')as out:
  wr=csv.writer(out);wr.writerow('start end products input_rank out_mod_in out_angles_mod_in products_mod_in product_gap angle_gap dependence'.split())
  wr.writerow(metric(0,len(H)))
  for k in [8,16,32,64,128,256]:
   for i in range(0,len(H)-k+1,k//2):wr.writerow(metric(i,i+k))
 return len(H)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('enable assertions')
 f=Path(sys.argv[1]);assert hashlib.sha256(f.read_bytes()).hexdigest()=='d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b'
 scan(f,True)
 d=Path(sys.argv[2]);assert sum(scan(d/f'angle_k_{i}.kmb')for i in range(15))==3156
