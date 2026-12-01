"""Independent bit-parallel adapter test; no native KickMix required."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent/'parent'))
import phase as P
import native_trace4 as N
from frontier_native import open_cache,close_cache as old_close
NCASE=4096;F=(1<<NCASE)-1
Q=[sum(((i>>j)&1)<<i for i in range(NCASE)) for j in range(6)]
M=[sum(((i>>(6+j))&1)<<i for i in range(NCASE)) for j in range(6)]
def mul(a,b,mod):
 z=0
 while b:
  if b&1:z^=a
  a<<=1;b>>=1
  if a&64:a^=mod
 return z
class KM:
 array=staticmethod(list)
 def __init__(self,mod):self.mod=mod
 def GF2Field(self,n):
  assert n==6;mod=self.mod
  return type('GF',(),{'mul':staticmethod(lambda a,b:mul(a,b,mod))})()
class B:
 def __init__(self,k,h,old=False):
  self.q=dict(enumerate(Q));self.b={};self.nq=6;self.nb=100;self.n=0;self.stack=[F];self.p=0;self.paid=0;self.static=0;self.peak=6;self.k=k;self.h=h;self.old=old
 def alloc_qubits(self,n):
  r=list(range(self.nq,self.nq+n));self.nq+=n;self.q.update({i:0 for i in r});self.peak=max(self.peak,len(self.q));return r
 def alloc_bits(self,n):
  r=list(range(self.nb,self.nb+n));self.nb+=n;self.b.update({i:0 for i in r});return r
 def free(self,ws):
  for i in ws:
   if i in self.q:assert not self.q[i];del self.q[i]
   else:del self.b[i]
 def push_condition(self,m):self.stack.append(self.stack[-1]&self.b[m])
 def pop_condition(self):self.stack.pop()
 def bit_store(self,bs,v):
  for m in (bs if isinstance(bs,list) else [bs]):self.b[m]=(self.b[m]&~self.stack[-1])|(self.stack[-1] if v else 0)
 def x(self,a):self.q[a]^=self.stack[-1]
 def cx(self,a,b):
  if b in self.b:
   assert a is True or a in self.b;self.b[b]^=(F if a is True else self.b[a])&self.stack[-1]
  else:self.q[b]^=self.q[a]&self.stack[-1]
 def ccx(self,a,b,c):self.static+=1;self.paid+=self.stack[-1].bit_count();self.q[c]^=self.q[a]&self.q[b]&self.stack[-1]
 def swap(self,a,b):x=(self.q[a]^self.q[b])&self.stack[-1];self.q[a]^=x;self.q[b]^=x
 def hmr(self,qs,bs):
  for i,j in zip(qs,bs):
   r=self.n;self.n+=1
   v=M[r-(6-self.k)] if 6-self.k<=r<12-self.k and not self.old else F if self.h==r else 0
   g=self.stack[-1];self.b[j]=(self.b[j]&~g)^(v&g);self.p^=v&g&self.q[i];self.q[i]&=~g
 def z(self,a):self.p^=self.q[a]&self.stack[-1]
 def cz(self,a,b):self.p^=self.q[a]&self.q[b]&self.stack[-1]
 def neg(self):self.p^=self.stack[-1]
def test():
 out={}
 for mod in (0x43,0x61):
  km=KM(mod);iv=[0]+[next(b for b in range(1,64) if mul(a,b,mod)==1) for a in range(1,64)]
  want=[sum(((iv[i%64]>>j)&1)<<i for i in range(NCASE)) for j in range(6)]
  for k in range(3):
   cases=[None]+[i for i in range(16) if not 6-k<=i<12-k]
   for h in cases:
    b=B(k,h);v,ticket=open_cache(b,km,list(range(6)),k);assert [b.q[i] for i in v]==want
    N.close_cache(b,km,list(range(6)),v,ticket);assert b.q==dict(enumerate(Q)) and b.p==0 and not b.b and b.stack==[F]
    assert b.paid==NCASE*19+63*64*4 and b.peak==18 and b.static==23
   old=B(k,None,True);v,t=open_cache(old,km,list(range(6)),k);old_close(old,km,list(range(6)),v,t);assert old.q==dict(enumerate(Q)) and old.p==0
   out[f'{mod:02x}:{k}']=dict(old_paid=old.paid/NCASE,expected_paid=b.paid/NCASE,static_paid=b.static,peak=b.peak,checks=NCASE*len(cases),hmr=b.n,errors=0)
 print(json.dumps(out,indent=2));return out
if __name__=='__main__':
 out=test();Path(__file__).with_name('native_adapter_receipt4.json').write_text(json.dumps(out,indent=2)+'\n')
