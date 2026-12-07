"""Reuse exact rank42 #655 multiply-add, identical kernel for comparator and new recurrence."""
from fused import *
from rank42 import CODES,T42
from forney_full import const_ops
class Rank42:
 def scale(self,a,k):
  if k==1:return
  for op,i,j,_,_,_ in const_ops(k):self.gop(op,a[i],a[j])
 def maddc(self,a,b,z,k=1):
  if not k:return
  assert len(set(a+b+z))==36
  if k!=1:self.scale(z,inv(k))
  q=a+b+z
  for c in CODES:
   x,y=q[c%64],q[c//64%64]
   if c<4096:self.cx(x,y)
   else:self.cc(x,y,q[c//4096-1])
  if k!=1:self.scale(z,k)
 def muldebt(self,a,b,coins,k=1):
  self.tmp=S[:3];self.product_debt([1<<q for q in a],[1<<q for q in b],[(l,r,mul(w,k)) for l,r,w in T42],coins)
 def erase_prod(self,a,b,z):self.muldebt(a,b,[self.hmr(q) for q in z])
 def phase3(self,a,b,c):
  x,y,z=S[:3]
  for l,r,w in T42:
   self.form(compose([1<<q for q in a],l),x);self.form(compose([1<<q for q in b],r),y)
   mask=sum(tr(mul(w,1<<i))<<i for i in range(12));L=compose([1<<q for q in c],mask)
   if L:self.form(L,z);self.ccz(x,y,z);self.form(L,z)
   self.form(compose([1<<q for q in b],r),y);self.form(compose([1<<q for q in a],l),x)
class Ref42(Rank42,Emit):pass
class Mix42(Rank42,MixedGauge):pass
class Block42(Rank42,BlockGauge):
 def minor_debt(self,k,kind,coins,square=False):
  for a,b,h in self.minor_terms(k,kind):
   self.tmp=S[:3];self.product_debt([1<<q for q in a],[1<<q for q in b],[(l,r,power(mul(w,h),2) if square else mul(w,h)) for l,r,w in T42],coins)
if __name__=='__main__':
 for mode in ('ref42','mixed42','block42'):
  e={'ref42':Ref42,'mixed42':Mix42,'block42':Block42}[mode]();e.build(True);r=e.save(Path(__file__).with_name(mode+'.kmb'));Path(__file__).with_name(mode+'.json').write_text(json.dumps(r,indent=2)+'\n');print(mode,r,flush=True)
