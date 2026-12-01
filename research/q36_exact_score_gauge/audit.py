#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact donor comparison, mixed classical/quantum support audit and phase-gauge witness.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh and team; Mizero Lucky Gall.
Use the inherited upstream NOTICE and LICENSE. No submission or official score claim.
"""
import base64,lzma,json,math,random,sys
from collections import Counter,defaultdict
from itertools import combinations
from functools import reduce
from operator import xor
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36_submitted_base'))
from transplant import reconstruct,DONOR_B64,combined,read,sha,SOURCE,OUT
MAX=3133452
WITNESS=[68719513602,68870471680,68873237376,68876144352,68878875692,68892881776,68905350780,68912385008,68920773436,68943280624,68954195136,68975524688,69141606892,69188026204,69441126392,69509276582]
def mask(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def unpack(x,n):return np.unpackbits(np.frombuffer(x.to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little',count=n).astype(np.uint64)
def panels(n,seed):
 rng=np.random.default_rng(seed)
 a=np.arange(1,n//4+1,dtype=np.uint32)
 b=np.concatenate([rng.integers(4**k,min(4**(k+1),MAX+1),n//44,dtype=np.uint32) for k in range(11)])
 return np.r_[a,b,rng.integers(1,MAX+1,n-len(a)-len(b),dtype=np.uint32)]
class Run:
 def __init__(self,xs,seed,nb):
  self.n=len(xs);self.F=(1<<self.n)-1;self.q=[mask((xs>>i)&1) for i in range(22)]+[0]*14;self.initial=self.q[:];self.b=[0]*nb;self.s=[self.F];self.sign=0;self.rot=[];self.paid=0;self.seed=seed;self.occ=Counter()
 def guard(self,o):return self.s[-1] if o[3] is None else self.s[-1]&self.b[o[3]]
 def step(self,o):
  op,w,m,c,ang=o;k=op&127;g=self.guard(o);q=self.q;b=self.b
  if k in (48,49,50):self.paid+=g.bit_count()
  if op==129:self.s.append(g)
  elif op==1:self.s.pop()
  elif k in (17,33,49):
   for i in w[:-1]:g&=q[i]
   q[w[-1]]^=g
  elif k in (34,50):
   if k==50:g&=q[w[0]]
   a,t=w[-2:];d=g&(q[a]^q[t]);q[a]^=d;q[t]^=d
  elif k==80:
   self.occ[m]+=1;coin=random.Random((self.seed<<40)+(m<<16)+self.occ[m]).getrandbits(self.n)
   self.sign^=g&coin&q[w[0]];q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
  elif k==64:b[m]&=~g
  elif k==65:b[m]|=g
  elif k==66:b[m]^=g
  elif k==19:self.rot.append((ang,g&q[w[0]]))
  elif k in (0,16,32,48):
   for i in w:g&=q[i]
   self.sign^=g
  else:raise ValueError(op)
 def restore(self):
  z=0
  for a,b in zip(self.q,self.initial):z|=a^b
  assert len(self.s)==1
  return z.bit_count()
def parts(r,o):
 g=r.guard(o);q=r.q;w=o[1];k=o[0]&127
 if k==49:return g,q[w[0]]&q[w[1]],[((),0)]+[((j,),q[j]) for j in range(36) if j!=w[-1]]
 if k==48:return g,q[w[0]]&q[w[1]]&q[w[2]],[((),0)]+[((j,),q[j]) for j in range(36)]+[((j,k),q[j]&q[k]) for j,k in combinations(w,2)]
 if k==50:
  d=q[w[1]]^q[w[2]];return g,q[w[0]]&d,[((),0),((-1,),d)]
 raise ValueError(k)
def branch(rows,nb,xs,seed,prior=None):
 r=Run(xs,seed,nb);recent={};out=[];tests=0;D=defaultdict(list)
 if prior is not None:
  for x in prior:D[x[0]].append(x)
 for i,o in enumerate(rows):
  if o[0]&127 in (48,49,50) and (prior is None or i in D):
   g,f,terms=parts(r,o)
   if prior is None and g:
    for b in list(recent)[-32:]:
     for v,h in [(1,g&r.b[b]),(0,g&~r.b[b])]:
      n=h.bit_count()
      if n<64 or n==g.bit_count():continue
      tests+=1;want=h&f
      for ws,z in terms:
       a=h&z
       if a==want or a^h==want and o[0]&127!=50:
        out.append((i,b,v,ws,int(a!=want),n));break
   elif prior is not None:
    d=dict(terms)
    for x in D[i]:
     _,b,v,w,inv,_=x;h=g&(r.b[b] if v else ~r.b[b])
     if h and not(h&(f^d[w]^(r.F if inv else 0))):out.append(x)
  r.step(o)
  if o[2] is not None:recent.pop(o[2],None);recent[o[2]]=i
 assert not r.restore()
 return out,tests
class Basis:
 def __init__(self):self.d={};self.mask=0;self.terms=[]
 def proj(self,x):
  t=0
  while y:=x&self.mask:
   j=y.bit_length()-1;z,r=self.d[j];x^=z;t^=r
  return x,t
 def add(self,x,label):
  z,t=self.proj(x)
  if not z:return
  j=z.bit_length()-1;self.d[j]=(z,t^(1<<len(self.terms)));self.mask|=1<<j;self.terms.append(label)
 def solve(self,x):
  r,t=self.proj(x)
  if r:return None
  return [w for i,w in enumerate(self.terms) if t>>i&1]
def mixed(rows,nb):
 xs=panels(8192,2187);r=Run(xs,2187,nb);recent={};tested=cols=0;fits=[]
 for i,o in enumerate(rows):
  k=o[0]&127;w=o[1]
  if k in (48,49):
   g=r.guard(o)
   if g.bit_count()>=128:
    tested+=1
    if k==49:
     f=g&r.q[w[0]]&r.q[w[1]];base=[((),g)]+[((j,),g&r.q[j]) for j in range(36) if j!=w[-1]]
     ctrl=[((),g)]+[((j,),g&r.q[j]) for j in w[:2]]
    else:
     f=g&r.q[w[0]]&r.q[w[1]]&r.q[w[2]];base=[((),g)]+[((j,),g&r.q[j]) for j in range(36)]+[((a,b),g&r.q[a]&r.q[b]) for a,b in combinations(range(36),2)]
     ctrl=[((),g)]+[((j,),g&r.q[j]) for j in w]+[((a,b),g&r.q[a]&r.q[b]) for a,b in combinations(w,2)]
    B=Basis()
    for z,v in base:B.add(v,(z,None));cols+=1
    for b in list(recent)[-24:]:
     for z,v in ctrl:B.add(v&r.b[b],(z,b));cols+=1
    fit=B.solve(f)
    if fit is not None:fits.append([i,fit])
  r.step(o)
  if o[2] is not None:recent.pop(o[2],None);recent[o[2]]=i
 assert not r.restore()
 assert (tested,cols,len(fits))==(1697,186706,0),(tested,cols,fits)
 return dict(tested=tested,columns=cols,fits=fits)
def gauge(rows,nb):
 seen=set();counts=[]
 for n,seed in [(8192,2321),(65536,2322),(131072,2323)]:
  r=Run(panels(n,seed),seed,nb)
  for o in rows:r.step(o)
  assert not r.restore();p=np.zeros(n,np.uint64)
  for k,(_,v) in enumerate(r.rot):p|=unpack(v,n)<<np.uint64(k)
  ps=set(map(int,np.unique(p)));counts.append(len(ps));seen.update(ps)
  if n==8192:assert set(WITNESS)<=ps
 assert counts==[7191,54657,107519] and len(seen)==148660
 assert reduce(xor,WITNESS,0)==1<<27 and len(WITNESS)%2==0
 B=Basis()
 for v in seen:B.add(v,None)
 assert len(B.terms)==37
 return dict(counts=counts,patterns=len(seen),rank=37,witness=WITNESS,xor=1<<27)
def tolerance(r,xs):
 n=len(xs);M=(1<<64)-1;hi=unpack(r.sign,n)<<np.uint64(63);lo=np.zeros(n,np.uint64)
 for ang,mask0 in r.rot:
  a=int.from_bytes(ang,'little');z=unpack(mask0,n);d=z*np.uint64(a&M);ll=lo+d;hi+=z*np.uint64(a>>64)+(ll<lo).astype(np.uint64);lo=ll
 val=hi+(lo>=np.uint64(1<<63)).astype(np.uint64)
 rr=[math.isqrt((1<<130)//int(x)) for x in xs];target=np.array([((v+1)>>1)&M for v in rr],np.uint64);tol=np.array([v>>25 for v in rr],np.uint64);d=val-target;err=np.minimum(d,-d)
 return int(np.count_nonzero(err>tol)),int(np.min(tol.astype(np.int64)-err.astype(np.int64)))
def compare(a,b):
 h,_,ra=read(a);j,_,rb=read(b);results=[]
 for seed in (83123,95125):
  S=Counter();margin=(1<<63)-1
  for start in range(1,MAX+1,262144):
   xs=np.arange(start,min(start+262144,MAX+1),dtype=np.uint32);u=Run(xs,seed+start,h[3]);v=Run(xs,seed+start,j[3])
   for o in ra:u.step(o)
   for o in rb:v.step(o)
   d=0
   for (x,p),(y,q) in zip(u.rot,v.rot,strict=True):assert x==y;d|=p^q
   e,m=tolerance(v,xs);margin=min(margin,m)
   S.update(shots=len(xs),base_restore=u.restore(),new_restore=v.restore(),phase=(u.sign^v.sign).bit_count(),rotation=d.bit_count(),tol_errors=e,base_paid=u.paid,new_paid=v.paid)
  assert not any(S[k] for k in ('base_restore','new_restore','phase','rotation','tol_errors'))
  assert S['base_paid']==S['new_paid'] and margin==58803256
  results.append(dict(S,seed=seed,margin=margin));print(results[-1],flush=True)
 return results
def main():
 a=reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True)));assert sha(a)==SOURCE
 b=combined(a);assert sha(b)==OUT;h,_,rows=read(b)
 x,t=branch(rows,h[3],panels(8192,89122),89122)
 y,_=branch(rows,h[3],panels(65536,7381),7381,x)
 z,_=branch(rows,h[3],panels(131072,4291),4291,y)
 assert (t,len(x),len(y),len(z))==(95862,7,0,0),(t,x,y,z)
 receipt=dict(source=SOURCE,research=OUT,branch=dict(tests=t,train=len(x),heldout=len(y),accepted=len(z)),mixed=mixed(rows,h[3]),gauge=gauge(rows,h[3]),paired=compare(a,b),official=False,score_gain=False)
 Path('exact_score_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
