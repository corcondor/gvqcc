#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Guard-latched deferred coherent erasure on the exact #488 full tape.
Branch-zero simulation is only a synthesis screen. It never authorizes postselection.
Original circuit attribution and license inherited from the #488 parent.
"""
import importlib.util,sys,json,random
from pathlib import Path
from fractions import Fraction
from collections import Counter
from copy import copy
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('hmr488',ROOT/'q36_hmr_exact_guard/reproduce.py')
parent=importlib.util.module_from_spec(spec);spec.loader.exec_module(parent)
BASE='4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'
def mask(xs,j):return int.from_bytes(np.packbits((xs>>j)&1,bitorder='little').tobytes(),'little')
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
  return None if r else [w for i,w in enumerate(self.terms) if t>>i&1]
class Run:
 def __init__(self,xs,seed,nb):
  self.N=len(xs);self.F=(1<<self.N)-1;self.q=[mask(xs,i) for i in range(22)]+[0]*14;self.b=[0]*nb;self.s=[self.F];self.sign=0;self.rot=[];self.seed=seed;self.occ=Counter()
 def step(self,o):
  raw,w,m,c,ang=o;k=raw&127;q,b,s=self.q,self.b,self.s;g=s[-1] if c is None else s[-1]&b[c]
  if raw==129:s.append(g)
  elif raw==1:s.pop()
  elif k in (17,33,49):
   for i in w[:-1]:g&=q[i]
   q[w[-1]]^=g
  elif k in (34,50):
   if k==50:g&=q[w[0]]
   a,t=w[-2:];v=g&(q[a]^q[t]);q[a]^=v;q[t]^=v
  elif k==80:
   self.occ[m]+=1;coin=random.Random((self.seed<<40)+(m<<16)+self.occ[m]).getrandbits(self.N)
   self.sign^=g&coin&q[w[0]];q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
  elif k==64:b[m]&=~g
  elif k==65:b[m]|=g
  elif k==66:b[m]^=g
  elif k==19:self.rot.append(g&q[w[0]])
  elif k in (0,16,32,48):
   for i in w:g&=q[i]
   self.sign^=g
  else:raise ValueError(raw)
def inputs(n,seed):
 rng=np.random.default_rng(seed);return np.concatenate([np.arange(1,n//8+1,dtype=np.uint32),rng.integers(1,3133453,n-n//8,dtype=np.uint32)])
def scan(raw,n,seed,horizon=160):
 h,regs,rows=parent.read(raw);D,gs,ids=parent.guards(rows,h[3])
 bs={a[0]:a for a in parent.budgets(D,gs,ids,rows) if Fraction(a[-1])>0}
 assert len(bs)==38
 r=Run(inputs(n,seed),seed,h[3]);stats=Counter();fits=[]
 for i,o in enumerate(rows):
  if i in bs:
   assert len(r.s)==1
   p=copy(r);p.q=r.q[:];p.b=r.b[:];p.s=r.s[:];p.rot=r.rot[:];p.occ=r.occ.copy()
   rawop,w,m,c,ang=o;g=p.s[-1] if c is None else p.s[-1]&p.b[c];w=w[0];target=p.q[w]&g
   assert g
   p.q[w]&=~g;p.b[m]&=~g
   alive={j for j,q in enumerate(p.q) if not q&g};last=None
   for j in range(i+1,min(i+horizon+1,len(rows))):
    if not alive:break
    if len(p.s)==1:
     state=tuple(z&g for z in p.q)
     if state!=last:
      last=state;stats['cuts']+=1;B=Basis();B.add(g,36);v=[(k,z) for k,z in enumerate(state) if z and k not in alive]
      for k,z in v:B.add(z,k)
      sol=B.solve(target);pq=None
      if sol is None:
       rem=B.proj(target)[0]
       for a,u in v:
        for b,t in v:
         if b>=a:break
         stats['pairs']+=1
         if B.proj(u&t)[0]==rem:sol=B.solve(target^(u&t));pq=(b,a);break
        if sol is not None:break
      if sol is not None:
       stats['fit_cuts']+=1;fits.append(dict(hmr=i,scratch=min(alive),end=j,linear=sol,product=pq));break
    oo=rows[j];h0=p.s[-1] if oo[3] is None else p.s[-1]&p.b[oo[3]]
    if h0&g:alive.difference_update(oo[1])
    p.step(oo)
  r.step(o)
 return dict(source=parent.sha(raw),n=n,seed=seed,stats=dict(stats),fits=fits)
def main():
 cross=parent.cross;official=cross.reconstruct(cross.lzma.decompress(cross.base64.b64decode(cross.DONOR_B64,validate=True)))
 assert parent.sha(official)==cross.OFFICIAL
 orig=cross.fuse(official);base=cross.pr469.prune(orig);raw,_=cross.merge(orig,base,'469')
 new,_=parent.emit(raw);assert parent.sha(new)==BASE
 results=[scan(new,n,s) for n,s in ((4096,54419),(8192,77329))]
 for r in results:assert r['stats']=={'cuts':959,'pairs':499039} and not r['fits'],r
 Path('deferred_coordinate_receipt.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
if __name__=='__main__':main()
