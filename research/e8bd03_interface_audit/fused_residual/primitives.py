#!/usr/bin/env python3
"""D10/D11 projected polynomial identity phase check, real KMB component.
4 degree<=16 GF4096 polynomials, 3 fresh nonbase GF24 evaluations, Toeplitz56.
No classical measurement of quantum data except HMR with exact phase repayment.
"""
import argparse, collections, hashlib, random, struct, json
from pathlib import Path
F=4096;MOD=0x1053;D=17;R=55;W=72;Q=900
TERMS=[(272,1447),(820,439),(318,415),(608,2315),(233,2313),(510,762),(714,1430),(592,3494),(2282,301),(48,1875),(729,1070),(393,1755),(701,1900),(218,2936),(2016,2420),(1877,2355),(1906,2314),(81,3794),(1776,1958),(1697,3283),(321,2933),(2162,2384),(723,3125),(119,845),(515,2791),(2617,3352),(156,1263),(2286,3548),(3165,460),(3726,3284),(3982,3570),(1636,225),(1947,1272),(3855,1022),(999,1457),(3423,3672),(4027,3519),(3879,99),(3943,3),(3439,1197),(484,3785),(2300,1275)]
def bits(v):
 while v:
  a=v&-v;yield a.bit_length()-1;v^=a
def mul(a,b):
 z=0
 while b:
  if b&1:z^=a
  b>>=1;a<<=1
  if a&F:a^=MOD
 return z
def tr(a):
 z=0
 for _ in range(12):z^=a;a=mul(a,a)
 assert z in (0,1);return z
DELTA=next(x for x in range(F) if tr(x)==1)
def xor(xs):
 a=0
 for x in xs:a^=x
 return a
for i in range(12):
 for j in range(12):assert xor(z for a,z in TERMS if a>>i&1 and a>>j&1)==mul(1<<i,1<<j)
class Circuit:
 def __init__(self):self.g=[];self.B=0;self.seed=[]
 def alloc(self,n):a=list(range(self.B,self.B+n));self.B+=n;return a
 def emit(self,t,a=0,b=0,c=0,m=0,k=0):self.g.append((t,a,b,c,m,k))
 def zero(self,b):self.emit(64,m=b)
 def one(self,b):self.emit(65,m=b)
 def cx(self,a,b):assert a!=b;self.emit(194,m=b,k=a)
 def setif(self,a,b):self.emit(193,m=b,k=a)
 def clearif(self,a,b):self.emit(192,m=b,k=a)
 def push(self,a):self.emit(129,k=a)
 def pop(self):self.emit(1)
 def andxor(self,a,b,t):
  assert t not in (a,b)
  if a==b:self.cx(a,t)
  else:self.push(a);self.cx(b,t);self.pop()
 def copy(self,a,b):
  for x,y in zip(a,b):self.zero(y);self.cx(x,y)
 def const(self,b,v):
  for i,x in enumerate(b):self.one(x) if v>>i&1 else self.zero(x)
 def lin(self,a,b,c,reset=True):
  if reset:
   for x in b:self.zero(x)
  for i,x in enumerate(a):
   for j in bits(mul(1<<i,c)):self.cx(x,b[j])
 def clmul(self,a,b,t):
  for x in t:self.zero(x)
  for i,x in enumerate(a):
   for j,y in enumerate(b):
    for k in bits(mul(1<<i,1<<j)):self.andxor(x,y,t[k])
 def qc(self,a,b,k=None):assert a!=b;self.emit(33 if k is None else 161,a,b,k=0 if k is None else k)
 def qx(self,a):self.emit(17,a)
 def ccx(self,a,b,t):assert len({a,b,t})==3;self.emit(49,a,b,t)
 def cz(self,a,b,k=None):assert a!=b;self.emit(32 if k is None else 160,a,b,k=0 if k is None else k)
 def hmr(self,q,b):self.emit(80,q,m=b)
 def random(self,n):
  a=self.alloc(n)
  for x in a:self.hmr(899,x)
  self.seed.append(a);return a
 def form(self,bank,mask,t,plus=False):
  for i in bits(mask):self.qc(bank+i,t)
  if plus:
   for i in bits(mask):self.qc(bank+12+i,t)
 def write(self,path):
  ss={i:bytearray() for i in range(1,10)};pack=lambda x:struct.pack('<I',x)
  for t,a,b,z,m,k in self.g:
   ss[1].append(t);ar=t>>4&3
   if ar==1:ss[7]+=pack(a)
   elif ar==2:ss[5]+=pack(a);ss[6]+=pack(b)
   elif ar==3:ss[2]+=pack(a);ss[3]+=pack(b);ss[4]+=pack(z)
   if t&64:ss[8]+=pack(m)
   if t&128:ss[9]+=pack(k)
  def pkt(f,k,v):f.write(struct.pack('<QQ',k,len(v)));f.write(v)
  with open(path,'wb') as f:
   f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'));f.write(struct.pack('<4I9Q',2,Q,self.B,4*D,len(self.g),sum(t in (48,49) for t,*_ in self.g),len(ss[5])//4,len(ss[7])//4,len(ss[8])//4,len(ss[9])//4,0,0,0))
   for b,name in enumerate('ABCD'):
    for j in range(D):
     n=f'{name}{j}'.encode();pkt(f,0,struct.pack('<II',len(n),12)+n+b''.join(pack(0x80000000|((b*D+j)*12+k)) for k in range(12)))
   for k,v in ss.items():pkt(f,k,v)
   pkt(f,10,b'');pkt(f,11,bytes(8))
  return hashlib.sha256(Path(path).read_bytes()).hexdigest()
