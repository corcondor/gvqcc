"""KMB builder adapted from saved PR175 port; preserves HMR phase correction."""
from gf2 import bits,xor,solve
from native_kmb import Op
C=1<<300
HEADS=[0,1,5,7,11]
DATA=[11+7*j+b for j in range(5) for b in range(6)]
TAG=[17+7*j for j in range(5)]
X=[7,8,9]
Y=[0,1,2,3,4,5,6,10]
def mob(v,n):
 z=[(v>>i)&1 for i in range(1<<n)]
 for i in range(n):
  for m in range(1<<n):
   if m>>i&1:z[m]^=z[m^(1<<i)]
 return [m for m,b in enumerate(z)if b]
class Builder:
 def __init__(self,k): self.k=k;self.ops=[];self.m=0;self.next=50;self.stack=[];self.low={0:C,1:1<<X[0],2:1<<X[1],4:1<<X[2]}
 def op(self,t,*q,cond=None,measurement=None):self.ops.append(Op(t,tuple(q),measurement,cond))
 def apply(self,seq):self.ops.extend(seq)
 def pre(self,a,b):
  aa=a&~C;bb=b&~C
  assert aa and bb
  p=(aa&-aa).bit_length()-1
  z=[Op(33,(r,p))for r in bits(aa^(1<<p))]
  if a&C:z.append(Op(17,(p,)))
  if b>>p&1:b^=a^(1<<p)
  bb=b&~C&~(1<<p);assert bb,(a,b)
  q=(bb&-bb).bit_length()-1
  z.extend(Op(33,(r,q))for r in bits((b&~C)^(1<<q)))
  if b&C:z.append(Op(17,(q,)))
  return z,p,q
 def compute(self,a,b,t):
  z,p,q=self.pre(a,b);assert t not in (p,q) and not ((a|b)>>t&1)
  self.apply(z);self.op(49,p,q,t);self.apply(z[::-1]);self.stack.append((z,p,q,t))
 def retire(self):
  z,p,q,t=self.stack.pop();self.apply(z);self.op(80,t,measurement=self.m);self.op(160,p,q,cond=self.m);self.m+=1;self.apply(z[::-1])
 def fan(self,form,outs):
  for t in outs:
   assert not(form>>t&1)
   if form&C:self.op(17,t)
   for r in bits(form&~C):self.op(33,r,t)
 def product(self,a,b,outs):
  if not outs:return
  # Constant and equal cases are affine; otherwise one AND on an arbitrary dirty output.
  if not a or not b or a==(b^C):return
  if a==C or b==C:self.fan(b if a==C else a,outs);return
  if a==b:self.fan(a,outs);return
  z,p,q=self.pre(a,b);t=outs[0];assert not ((a|b)>>t&1)
  v=[Op(33,(t,r))for r in outs[1:]]
  self.apply(v);self.apply(z);self.op(49,p,q,t);self.apply(z[::-1]);self.apply(v[::-1])
 def begin(self):
  for j in range(5):self.op(33,TAG[j]-1,TAG[j])
  for m in (3,5,6,7):
   a=m&-m;b=m^a;q=46+len(self.stack);self.compute(self.low[a],self.low[b],q);self.low[m]=1<<q
 def lowform(self,u):return xor(self.low[m]for m in mob(u<<1,3))
 def finish(self):
  while self.stack:self.retire()
  for j in range(5):self.op(33,TAG[j]-1,TAG[j])
