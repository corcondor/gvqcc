#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Original field tensor and GVQCC lineage: Copyright 2026 Syed Asad Ali.
# Preserve upstream LICENSE/NOTICE. Standalone research component generator, NOT raw-DQI.
import sys,hashlib,json,itertools,struct,functools
from pathlib import Path
from array import array
from collections import Counter
from functools import lru_cache
N=4095;Q=889;C=12*N;DEG=35;IN=210;OUT=210;SCR=588
E=[1]*(2*N);L=[-1]*4096
for i in range(N):
 a=E[i];L[a]=i;E[i+N]=a
 if i+1<N:E[i+1]=(a<<1)^(0x1053 if a&2048 else 0)
assert len(set(E[:N]))==N
U=[E[65*j] for j in range(63)];SUB=[0]+U
P=next(c for c in itertools.combinations(range(12),6) if len({sum(((a>>i)&1)<<j for j,i in enumerate(c)) for a in SUB})==64)
def enc(a):return sum(((a>>i)&1)<<j for j,i in enumerate(P))
DEC={enc(a):a for a in SUB}
def m(a,b):return E[L[a]+L[b]] if a and b else 0
def pw(a,k):return 1 if not k else E[L[a]*k%N] if a else 0
T=((321,321,2933),(272,272,1447),(2016,2016,2420),(81,81,3794),(1697,1697,3283),(1776,1776,1958),(3855,3855,1022),(592,592,3494),(608,608,2315),(3423,3423,3672),(3439,3439,1197),(48,48,1875),(2617,2617,3352),(2282,2282,301),(1636,1636,225),(723,723,3125),(3165,3165,460),(3726,3726,3284),(3879,3879,99),(2162,2162,2384),(156,156,1263),(1877,1877,2355),(4027,4027,3519),(2286,2286,3548),(393,393,1755),(820,820,439),(510,510,762),(701,701,1900),(119,119,845),(714,714,1430),(3943,3943,3),(2300,2300,1275),(3982,3982,3570),(1947,1947,1272),(233,233,2313),(1906,1906,2314),(729,729,1070),(318,318,415),(218,218,2936),(999,999,1457),(515,515,2791),(484,484,3785))
DEG=35;SRC=420
def bits(x):
 while x:
  v=x&-x;yield v.bit_length()-1;x^=v
def pivot(b,word,mask):
 j=(mask&-mask).bit_length()-1;w=word+j
 for i in bits(mask^(1<<j)):b.g(33,word+i,w)
 return w
class Builder:
 def __init__(self):self.code=bytearray();self.a={i:array('I') for i in range(2,10)};self.paid=0;self.hmr=0
 def g(self,k,*ws,me=None,c=None):
  self.code.append(k|(128 if c is not None else 0));self.paid+=k==49;self.hmr+=k==80
  for j,v in zip({0:(),1:(7,),2:(5,6),3:(2,3,4)}[(k&48)>>4],ws):self.a[j].append(v)
  if k&64:self.a[8].append(me)
  if c is not None:self.a[9].append(c)
class PowerBuilder(Builder):
 def __init__(self):super().__init__();self.hmr_words=0
 def product(self,a,b,t=None,weights=None):
  assert (t is None)!=(weights is None)
  for l,r,v in T:
   x=pivot(self,a,l);y=pivot(self,b,r)
   target=[t+j for j in bits(v)] if weights is None else weights[v]
   if target:
    u=target[0]
    for z in target[1:]:self.g(33,u,z)
    self.g(49,x,y,u)
    for z in reversed(target[1:]):self.g(33,u,z)
   pivot(self,b,r);pivot(self,a,l)
 def erase_product(self,a,b,t):
  for j in range(12):self.g(80,t+j,me=C+j)
  for l,r,v in T:
   x=pivot(self,a,l);y=pivot(self,b,r)
   for j in bits(v):self.g(32,x,y,c=C+j)
   pivot(self,b,r);pivot(self,a,l)
  for j in range(12):self.g(64,me=C+j)
  self.hmr_words+=1
 def write(self,path):
  self.g(17,888);self.g(17,888)
  with open(path,'wb') as f:
   f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'))
   f.write(struct.pack('<4I9Q',2,Q,C+12,4165,len(self.code),len(self.a[2]),len(self.a[5]),len(self.a[7]),len(self.a[8]),len(self.a[9]),0,0,0))
   for i in range(4165):
    isq=i<70;j=i if isq else i-70;name=('S' if isq else 'E')+str(j)
    b=struct.pack('<2I',len(name),12)+name.encode()+struct.pack('<12I',*[(0x80000000 if isq else 0)+12*j+k for k in range(12)])
    f.write(struct.pack('<2Q',0,len(b)));f.write(b)
   f.write(struct.pack('<2Q',1,len(self.code)));f.write(self.code)
   for j in range(2,10):f.write(struct.pack('<2Q',j,4*len(self.a[j])));self.a[j].tofile(f)
   f.write(struct.pack('<2Q',10,0));f.write(struct.pack('<3Q',11,8,0))
  return dict(path=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),ops=len(self.code),paid=self.paid,HMR=self.hmr,Q=Q)
D=35;IN=420;I,F,NN,V=840,852,864,876
ANF=[pw(DEC[i],-1) if i else 0 for i in range(64)]
for j in range(6):
 for s in range(64):
  if s>>j&1:ANF[s]^=ANF[s^(1<<j)]
assert not ANF[0]
assert all(pw(DEC[x],-1)==functools.reduce(int.__xor__,(v for s,v in enumerate(ANF) if s&x==s),0) for x in range(64))
class B(PowerBuilder):
 def copy(self,a,b,func=lambda x:x):
  for k in range(12):
   for j in bits(func(1<<k)):self.g(33,a+k,b+j)
 def swap(self,a,b):
  for j in range(12):self.g(33,a+j,b+j);self.g(33,b+j,a+j);self.g(33,a+j,b+j)
 def inverse_sub_xor(self,a,b,tmp):
  xs=[a+j for j in P]
  def emit(s,t,k,last):
   for j in bits(ANF[s]):self.g(33,t,b+j)
   for i in range(last+1,6):
    ss=s|(1<<i)
    if not any(v and z&ss==ss for z,v in enumerate(ANF)):continue
    z=tmp+k;self.g(49,t,xs[i],z);emit(ss,z,k+1,i);self.g(80,z,me=C);self.g(32,t,xs[i],c=C);self.g(64,me=C)
  for i,x in enumerate(xs):emit(1<<i,x,0,i)
 def invxor(self):
  self.copy(0,F,lambda x:pw(x,64));self.product(0,F,NN);self.copy(0,F,lambda x:pw(x,64))
  self.inverse_sub_xor(NN,V,F);self.copy(0,F,lambda x:pw(x,64));self.product(F,V,I);self.copy(0,F,lambda x:pw(x,64))
  self.inverse_sub_xor(NN,V,F);self.copy(0,F,lambda x:pw(x,64));self.erase_product(0,F,NN);self.copy(0,F,lambda x:pw(x,64))
 def shift(self,R):
  a=R[-1]
  for j in range(1,D):self.product(a,12*j,R[j-1])
  self.product(a,0,F);self.erase_product(I,F,a)
  self.copy(F,a);self.copy(a,F)
  return [a]+R[:-1]
 def canonical(self,R):
  for j in range(D):
   target=IN+12*j
   if R[j]==target:continue
   k=R.index(target);self.swap(R[j],R[k]);R[j],R[k]=R[k],R[j]
def lagrange(points):
 n=len(points);res=[[0]*n for _ in range(n)]
 for t,x in enumerate(points):
  a=[1];d=1
  for j,y in enumerate(points):
   if j==t:continue
   d=m(d,x^y);b=[0]*(len(a)+1)
   for k,v in enumerate(a):b[k]^=m(v,y);b[k+1]^=v
   a=b
  iv=pw(d,-1)
  for k,v in enumerate(a):res[k][t]=m(v,iv)
 return res
@lru_cache(None)
def nodes(L):
 xs=tuple(E[:L]);return xs,lagrange(xs)
def word(i):return IN+12*i
def p(i):return 12*i if 0<=i<35 else None
def f(i):return 12*(35-i) if 1<=i<=35 else None
class Blocked(B):
 def __init__(self):super().__init__();self.counts=Counter();self.calls=[]
 def evlin(self,items,target):
  for src,c,sq in items:
   if not c:continue
   self.copy(src,target,lambda x,c=c,sq=sq:m(c,pw(x,2) if sq else x))
 def middle(self,src,dst,coeff,label):
  if not src or not dst:return
  pairs=[(s,a,sq,k,b,coeff(k-s)) for s,a,sq in src for k,b in dst if coeff(k-s) is not None]
  if not pairs:return
  lo=min(s for s,a,sq in src);hi=max(s for s,a,sq in src);dl=min(k for k,b in dst);dh=max(k for k,b in dst)
  L=hi-lo+dh-dl+1
  if len(pairs)<=L:
   for s,a,sq,k,b,pc in pairs:
    if sq:self.copy(a,F,lambda x:pw(x,2));self.product(F,pc,b);self.copy(a,F,lambda x:pw(x,2))
    else:self.product(a,pc,b)
   self.counts[label+'.scalar']+=len(pairs);self.calls.append([label,'schoolbook',len(pairs),L]);return
  xs,iv=nodes(L);base=dl-hi;before=self.paid
  for t,x in enumerate(xs):
   av=[(a,pw(x,hi-s),sq) for s,a,sq in src]
   bv=[(coeff(base+i),iv[i][t],False) for i in range(L) if coeff(base+i) is not None and iv[i][t]]
   if not bv:continue
   self.evlin(av,F);self.evlin(bv,NN)
   weights={v:[b+j for k,b in dst for j in bits(m(v,pw(x,k-dl)))] for v in {t[2] for t in T}}
   self.product(F,NN,weights=weights);self.evlin(bv,NN);self.evlin(av,F)
  products=(self.paid-before)//42;self.counts[label+'.middle']+=products;self.calls.append([label,'middle',products,len(pairs)])
 def reciprocal_block(self,m0,n):
  dest=[(k,word(30-k)) for k in range(m0,n)]
  for k,b in dest:
   self.copy(f(k),b)
   if not k%2:self.copy(word(30-k//2),b,lambda x:pw(x,2))
  src=[(2*j,word(30-j),True) for j in range(1,min(m0,(n+1)//2))]
  self.middle(src,dest,f,'reciprocal')
 def reciprocal(self,reverse=False):
  windows=[];i=1
  while i<31:
   j=min(31,2*i);windows.append((i,j));i=j
  if not reverse:self.g(17,word(30))
  for a,b in (reversed(windows) if reverse else windows):self.reciprocal_block(a,b)
  if reverse:self.g(17,word(30))
 def scale(self,i,reverse):
  a=word(i)
  if i>30:return
  if i==30:
   self.copy(0,a);self.g(17,a);return
  if not reverse:
   self.product(a,0,F);self.erase_product(I,F,a)
  else:
   self.product(a,I,F);self.erase_product(0,F,a)
  self.copy(F,a);self.copy(a,F);self.counts['scale']+=1
 def cross(self,lo,mid,hi):
  for i in range(lo,mid):
   if i==30:
    for k in range(mid,hi):self.copy(p(k-i),word(k))
  src=[(i,word(i),False) for i in range(lo,min(mid,30))];dst=[(k,word(k)) for k in range(mid,hi)]
  self.middle(src,dst,p,'convolution')
 def convolution(self,lo,hi,reverse=False):
  if hi-lo==1:self.scale(lo,reverse);return
  mid=(lo+hi)//2
  if not reverse:
   self.convolution(mid,hi);self.cross(lo,mid,hi);self.convolution(lo,mid)
  else:
   self.convolution(lo,mid,True);self.cross(lo,mid,hi);self.convolution(mid,hi,True)
 def forward(self):
  self.reciprocal();self.invxor();self.convolution(0,35);self.invxor()
 def backward(self):
  self.invxor();self.convolution(0,35,True);self.invxor();self.reciprocal(True)
DP=[0]*36
for n in range(2,36):DP[n]=min(DP[k]+DP[n-k]+min(k*(n-k),n-1) for k in range(1,n))
V_COST=[0]+[2*DP[k]+k+min(k*(35-k),34) for k in range(1,36)]
DPC=[0]+[10**8]*65;CHOICE=[0]*66
for n in range(1,66):DPC[n],CHOICE[n]=min((DPC[n-k]+V_COST[k],k) for k in range(1,min(n,35)+1))
SCHEDULE=[];n=65
while n:SCHEDULE.append(CHOICE[n]);n-=CHOICE[n]
assert SCHEDULE==[16,16,16,17] and DPC[65]==603
class Live(Blocked):
 def scale_word(self,a,reverse):
  if not reverse:self.product(a,0,F);self.erase_product(I,F,a)
  else:self.product(a,I,F);self.erase_product(0,F,a)
  self.copy(F,a);self.copy(a,F);self.counts['scale']+=1
 def triangle(self,W,coeff,unit,reverse=False):
  n=len(W)
  if n==1:
   if not unit:self.scale_word(W[0],reverse)
   return
  k=n//2;A=W[:k];B=W[k:]
  def cross():self.middle([(i,w,False) for i,w in enumerate(A)],[(i+k,w) for i,w in enumerate(B)],coeff,'triangular')
  if not reverse:self.triangle(B,coeff,unit);cross();self.triangle(A,coeff,unit)
  else:self.triangle(A,coeff,unit,True);cross();self.triangle(B,coeff,unit,True)
 def block_shift(self,k,reverse=False):
  W=[word(i) for i in range(35)]
  if not reverse:
   lo=W[:35-k];hi=W[35-k:]
   self.triangle(hi[::-1],f,True,True)
   self.middle([(i,w,False) for i,w in enumerate(hi)],[(k+i,w) for i,w in enumerate(lo)],p,'cross')
   self.triangle(hi,p,False,False);self.canonical(hi+lo)
  else:
   hi=W[:k];lo=W[k:]
   self.triangle(hi,p,False,True)
   self.middle([(i,w,False) for i,w in enumerate(hi)],[(k+i,w) for i,w in enumerate(lo)],p,'cross')
   self.triangle(hi[::-1],f,True,False);self.canonical(lo+hi)
 def action(self,reverse=False):
  self.invxor()
  for k in (reversed(SCHEDULE) if reverse else SCHEDULE):self.block_shift(k,reverse)
  self.invxor()
EXPECTED={
 'norm_residue_889.kmb':'ca3c660b3272198756b42a14247a2328b5e5eb4269ee20499beccd7835f651d1',
 'blocked_norm_residue_889.kmb':'5ca5673213a16993c5fe53f0ae18fb32315284b305bdcc0918a103898ce9fa23',
 'blocked_roundtrip_889.kmb':'f4184f9ef660d2a5b0235ad5dd9b5c62feb462d5ba17c7deadacfe21c1224608',
 'live_opt_norm_action_889.kmb':'164c34fdb41b78d4d828bc45ec632061c5981b20240c394a0b488ce00915da46',
 'live_opt_roundtrip_889.kmb':'e1c90e590f1e8184764d450c9e3d6fe65e1dc3a8fb79f888a2046f2c5b574693',
 'live_moment_phase_889.kmb':'ba5f3cb083f5cdf422a2b14478a2e8ff08b7d1f2f42b39e08022663be187aa05'}
def build(name,path):
 if name=='norm_residue_889.kmb':
  b=B();b.invxor();R=list(range(IN,840,12))
  for j,w in enumerate(R):b.copy(12*j,w)
  for _ in range(30):R=b.shift(R)
  b.canonical(R);b.invxor()
 elif name.startswith('blocked'):
  b=Blocked();b.forward()
  if 'roundtrip' in name:b.backward()
 elif name.startswith('live_opt'):
  b=Live();b.action()
  if 'roundtrip' in name:b.action(True)
 elif name=='live_moment_phase_889.kmb':
  b=Live();b.action();b.triangle([word(i) for i in range(34,-1,-1)],f,True,True)
  for i in range(35):
   for j in range(12):b.g(16,word(34-i)+j,c=12*i+j)
  b.triangle([word(i) for i in range(34,-1,-1)],f,True,False);b.action(True)
 else:raise ValueError(name)
 r=b.write(path);assert r['sha256']==EXPECTED[name],r
 return r
if __name__=='__main__':
 out=Path(sys.argv[1] if len(sys.argv)>1 else '.');out.mkdir(exist_ok=True,parents=True)
 names=sys.argv[2:] or list(EXPECTED)
 for name in names:print(json.dumps(build(name,out/name)),flush=True)
