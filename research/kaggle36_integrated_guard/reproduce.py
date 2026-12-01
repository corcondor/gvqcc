#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact c04 -> #466 -> #469 + #476. Research only.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh/team;
Mizero Lucky Gall. Retain inherited NOTICE and LICENSE.
"""
import base64,lzma,collections,random,json,sys
from itertools import combinations
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'mizero_joint_phase_functional_rank'))
from reproduce import fuse,read,write,sha,reconstruct,DONOR_B64
C='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
S='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
P='1dea9641abd86406957e345a9d5dfe98355262d5c3425989d2fd56409ccb8a29'
A='580129b355f41617fe6ed0c42367df8c15367742600970ac66748ce0f56776f8'
T='6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4'
def prune(raw):
 h,regs,rows=read(raw);assert all(o[2]!=2124 for o in rows)
 out=[];depth=0
 for o in rows:
  if depth:depth+=(o[0]==129)-(o[0]==1);continue
  if o[3]==2124:depth=int(o[0]==129);continue
  out.append(o)
 assert not depth
 return write(h,regs,out)
def adapt(raw):
 assert sha(raw)==S
 h,regs,rows=read(raw)
 assert rows[35278]==(80,(28,),1626,None,None)
 assert rows[35289]==(80,(33,),1627,None,None)
 a,b,d=28,33,32;m,n,r=1626,1627,2122
 def g(op,q=(),guard=None,bit=None):return (op|(128 if guard is not None else 0),tuple(q),bit,guard,None)
 out=[g(80,(a,),bit=m)]
 out.extend([g(49,(16,17,d),m),g(33,(b,d),m),g(16,(b,),m),g(32,(b,16),m),g(32,(b,17),m),g(32,(b,d),m)])
 out.extend([g(80,(b,),m,r),g(1,(),m),g(16,(d,),r),g(0,(),r),g(16,(20,),r),g(16,(21,),r),g(32,(16,17),r),g(1)])
 out.extend([g(34,(b,d),m),g(17,(d,),m),g(33,(20,d),m),g(33,(21,d),m),g(80,(b,),bit=n)])
 out.extend([g(17,(18,)),g(17,(19,)),g(48,(18,19,d),n),g(17,(19,)),g(17,(18,))])
 out.extend([g(1,(),m),g(16,(d,),n),g(32,(16,17),n),g(1),g(17,(d,)),g(33,(20,d)),g(33,(21,d))])
 result=write(h,regs,rows[:35278]+out+rows[35303:]);assert sha(result)==A
 return result
def mask(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def inputs(n,seed):
 rng=np.random.default_rng(seed)
 return np.concatenate([np.arange(1,n//8+1,dtype=np.uint32),rng.integers(1,3133453,n-n//8,dtype=np.uint32)])
class Run:
 def __init__(self,xs,seed,nb):
  self.F=(1<<len(xs))-1;self.q=[mask((xs>>i)&1) for i in range(22)]+[0]*14;self.initial=self.q[:];self.b=[0]*nb;self.s=[self.F];self.phase=0;self.rot=[];self.paid=0;self.seed=seed;self.occ=collections.Counter()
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
   self.occ[m]+=1;coin=random.Random((self.seed<<40)+(m<<16)+self.occ[m]).getrandbits(self.F.bit_length())
   self.phase^=g&coin&q[w[0]];q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
  elif k==64:b[m]&=~g
  elif k==65:b[m]|=g
  elif k==66:b[m]^=g
  elif k==19:self.rot.append((ang,g&q[w[0]]))
  elif k in (0,16,32,48):
   for i in w:g&=q[i]
   self.phase^=g
  else:raise ValueError(op)
 def restore(self):
  e=0
  for a,b in zip(self.q,self.initial):e|=a^b
  assert len(self.s)==1
  return e.bit_count()
def effect(r,o):
 g=r.guard(o);q=r.q;w=o[1];k=o[0]&127
 a=q[w[0]]&q[w[1]] if k==49 else q[w[0]]&q[w[1]]&q[w[2]] if k==48 else q[w[0]]&(q[w[1]]^q[w[2]])
 return g,g&a
def scan(raw,xs,seed,mode,prior=None):
 h,_,rows=read(raw);r=Run(xs,seed,h[3]);recent={};out=[];pairs=0;zero=[];targets={} if prior is None else {a['index']:a for a in prior}
 for i,o in enumerate(rows):
  if o[0]&127 in (48,49,50):
   g,a=effect(r,o)
   if prior is not None:
    if i in targets:
     t=targets[i];u,v=[r.b[j] for j in t['bits']];ex=0
     for k,z in enumerate((g&~u&~v,g&u&~v,g&~u&v,g&u&v)):
      if t['absent']>>k&1:ex|=z
     if not(a&ex):out.append(dict(t,check_save=ex.bit_count()/len(xs)))
   elif mode=='lut':
    if g and not a:zero.append(i)
    if a.bit_count()>=8 and g!=a:
     best=None
     for b,d in combinations(list(recent)[-64:],2):
      pairs+=1;u=r.b[b]&a;v=r.b[d]&a
      absent=(not(a&~u&~v))|((not(u&~v))<<1)|((not(v&~u))<<2)|((not(u&v))<<3)
      if not absent:continue
      u=r.b[b];v=r.b[d];ex=0
      for k,z in enumerate((g&~u&~v,g&u&~v,g&~u&v,g&u&v)):
       if absent>>k&1:ex|=z
      save=ex.bit_count()
      if save and (best is None or save>best[0]):best=(save,[b,d],absent)
     if best:out.append(dict(index=i,bits=best[1],absent=best[2],train_save=best[0]/len(xs),active=a.bit_count()))
   elif a.bit_count()>=32 and g!=a:
    best=None;D=collections.defaultdict(list)
    for b in list(recent)[-96:]:
     v=r.b[b];u=v&a;D[u].append(b)
     if u in (0,a):
      inv=int(u==0);v^=r.F if inv else 0;save=(g&~v).bit_count()
      if save and (best is None or save>best[0]):best=(save,[b],inv)
    for sig,bs in D.items():
     for sig2,inv in ((sig,1),(sig^a,0)):
      for b in bs:
       for d in D.get(sig2,[]):
        if b>=d:continue
        pairs+=1;v=r.b[b]^r.b[d]^(r.F if inv else 0);save=(g&~v).bit_count()
        if save and (best is None or save>best[0]):best=(save,[b,d],inv)
    if best and best[0]>=len(xs)*.0001:out.append(dict(index=i,bits=best[1],invert=best[2],train_save=best[0]/len(xs)))
  r.step(o)
  if o[2] is not None:recent.pop(o[2],None);recent[o[2]]=i
 assert not r.restore()
 return out,pairs,zero
def stats(raw):
 h,_,r=read(raw)
 return dict(sha=sha(raw),qubits=h[2],ops=len(r),static_paid=sum(o[0]&127 in (48,49,50) for o in r),ccx=sum(o[0]&127==49 for o in r),hmr=sum(o[0]&127==80 for o in r))
def replay(a,b):
 h,_,ra=read(a);j,_,rb=read(b);out=[]
 for seed in (2381,73412):
  s=collections.Counter()
  for start in range(1,3133453,262144):
   xs=np.arange(start,min(start+262144,3133453),dtype=np.uint32);u=Run(xs,seed+start,h[3]);v=Run(xs,seed+start,j[3])
   for o in ra:u.step(o)
   for o in rb:v.step(o)
   diff=0
   for (x,p),(y,q) in zip(u.rot,v.rot,strict=True):assert x==y;diff|=p^q
   s.update(shots=len(xs),base_restore=u.restore(),new_restore=v.restore(),phase=(u.phase^v.phase).bit_count(),rotation=diff.bit_count(),base_paid=u.paid,new_paid=v.paid)
  assert not any(s[k] for k in ('base_restore','new_restore','phase','rotation'));assert s['base_paid']==s['new_paid']
  out.append(dict(s,seed=seed));print(out[-1],flush=True)
 return out
def main():
 c=reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True)));assert sha(c)==C
 s=fuse(c);assert sha(s)==S
 p=prune(s);assert sha(p)==P
 a=adapt(s);t=prune(a);assert sha(t)==T
 linear,lc,_=scan(p,inputs(16384,7192),7192,'affine');assert not linear and lc==151436
 lut,pc,z=scan(p,inputs(8192,8134),8134,'lut');assert len(lut)==106 and pc==3371657 and not z
 v,_,_=scan(p,inputs(65536,5491),5491,'lut',lut);assert not v
 reports=replay(c,t)
 receipt=dict(variants=[stats(x) for x in (c,s,p,a,t)],linear_pairs=lc,lut_pairs=pc,lut_candidates=lut,lut_holdout=v,reports=reports,official=False,adopted=False)
 Path('integrated36.kmb').write_bytes(t)
 Path('integration_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
if __name__=='__main__':main()
