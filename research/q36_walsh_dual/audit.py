#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Full-domain numerical replay and Walsh-Hadamard dual-pricing screen.
Research only. Source: exact #488, inherited upstream NOTICE/LICENSE.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh/team; Mizero Lucky Gall.
"""
import sys, json, math, random, hashlib, importlib.util
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("pr488",ROOT/"q36_hmr_exact_guard/reproduce.py")
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
EXPECTED="4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e"
M=3133452; U=(1<<64)-1
def pack(a):return int.from_bytes(np.packbits(a,bitorder="little").tobytes(),"little")
def unpack(a,n):return np.unpackbits(np.frombuffer(a.to_bytes((n+7)//8,"little"),dtype=np.uint8),bitorder="little",count=n).astype(np.uint64)

def collect(raw):
 h,regs,rows=mod.read(raw);D,gs,_=mod.guards(rows,h[3])
 assert mod.expected(D,gs,rows)==1435
 A=[int.from_bytes(o[4],"little") for o in rows if o[0]&127==19]
 P=[];E=[];T=[];total_paid=0
 for start in range(1,M+1,262144):
  x=np.arange(start,min(start+262144,M+1),dtype=np.uint32);n=len(x);F=(1<<n)-1
  q=[pack((x>>i)&1) for i in range(22)]+[0]*14;initial=q[:];b=[0]*h[3];stack=[F];sign=0;rot=[];paid=0;occ=Counter();seed=2351+start
  for op,w,m,c,a in rows:
   k=op&127;g=stack[-1] if c is None else stack[-1]&b[c]
   if k in (48,49,50):paid+=g.bit_count()
   if op==129:stack.append(g)
   elif op==1:stack.pop()
   elif k in (17,33,49):
    for i in w[:-1]:g&=q[i]
    q[w[-1]]^=g
   elif k in (34,50):
    if k==50:g&=q[w[0]]
    u,v=w[-2:];d=g&(q[u]^q[v]);q[u]^=d;q[v]^=d
   elif k==80:
    occ[m]+=1;coin=random.Random((seed<<40)+(m<<16)+occ[m]).getrandbits(n)
    sign^=g&coin&q[w[0]];q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
   elif k==64:b[m]&=~g
   elif k==65:b[m]|=g
   elif k==66:b[m]^=g
   elif k==19:rot.append(g&q[w[0]])
   elif k in (0,16,32,48):
    for i in w:g&=q[i]
    sign^=g
   else:raise ValueError(op)
  assert q==initial and len(stack)==1
  hi=unpack(sign,n)<<np.uint64(63);lo=np.zeros(n,np.uint64);p=np.zeros(n,np.uint64)
  for i,(a,v) in enumerate(zip(A,rot,strict=True)):
   z=unpack(v,n);p|=z<<np.uint64(i);s=lo+z*np.uint64(a&U);hi+=z*np.uint64(a>>64)+(s<lo).astype(np.uint64);lo=s
  val=hi+(lo>=np.uint64(1<<63)).astype(np.uint64)
  rr=[math.isqrt((1<<130)//int(y)) for y in x]
  target=np.array([((v+1)>>1)&U for v in rr],np.uint64);tol=np.array([v>>25 for v in rr],np.int64);err=(val-target).view(np.int64)
  assert np.all(abs(err)<=tol);P.append(p);E.append(err);T.append(tol);total_paid+=paid
 p,e,t=map(np.concatenate,(P,E,T));assert (t-abs(e)).min()==58803256
 return A,p,e,t,total_paid/M
def fwht(w):
 for k in range(22):
  s=1<<k;v=w.reshape(-1,s*2);a=v[:,:s].copy();b=v[:,s:].copy();v[:,:s]=a+b;v[:,s:]=a-b
 return w
def parity(x,m):
 a=x&np.uint32(m);a=a-((a>>1)&0x55555555);a=(a&0x33333333)+((a>>2)&0x33333333);a=(a+(a>>4))&0x0f0f0f0f
 return (((a*0x01010101)>>24)&1).astype(float)
def solve(X,e,t,active=None):
 n,d=X.shape
 if active is None:active=np.unique(np.r_[np.argpartition(t-abs(e),min(1024,n)-1)[:1024],np.arange(0,n,max(1,n//512))])
 for step in range(12):
  Y=X[active]; AA=np.r_[np.c_[Y,np.ones(len(Y))],np.c_[-Y,np.ones(len(Y))]]; B=np.r_[t[active]-e[active],t[active]+e[active]]
  r=linprog(np.r_[np.zeros(d),-1.],A_ub=AA,b_ub=B,bounds=[(None,None)]*(d+1),method="highs")
  if not r.success:return None
  sl=t-abs(e+X@r.x[:-1]);lo=float(sl.min());up=float(r.x[-1])
  if lo>=up-1e-8:return r,active,lo,up
  active=np.unique(np.r_[active,np.argpartition(sl,min(256,n)-1)[:256]])
 return r,active,lo,up
def price(r,active,x):
 w=np.zeros(1<<22);d=r.ineqlin.marginals;l=len(active);w[x[active]]=d[:l]-d[l:];fwht(w)
 score=abs((w[0]-w)/2);score[0]=0
 return w,score
def cost(n,margin,paid=0):
 if margin<=0:return None
 return 36*(1435+paid+(1+n*(0.56*math.log2(n*(1<<64)/(math.pi*margin*1e9))+5.3))/4)
def main():
 c=mod.cross
 official=c.reconstruct(c.lzma.decompress(c.base64.b64decode(c.DONOR_B64,validate=True)));orig=c.fuse(official);base=c.pr469.prune(orig);raw,_=c.merge(orig,base,"469")
 candidate,_=mod.emit(raw);assert hashlib.sha256(candidate).hexdigest()==EXPECTED
 A,P,E,T,mean=collect(candidate);E=E.astype(float)/1e9;T=T.astype(float)/1e9;mar=T-abs(E)
 J=np.array([i for i,a in enumerate(A) if a%(1<<125)!=0],np.uint64);assert len(J)==33
 ang=np.array([((A[int(i)]+(1<<127))%(1<<128)-(1<<127))/2**64/1e9 for i in J])
 rng=np.random.default_rng(12931);ix=np.unique(np.r_[np.argpartition(mar,12000)[:12000],np.arange(8192),rng.integers(0,M,16384)]).astype(np.int64)
 X=((P[ix,None]>>J)&1).astype(float);e=E[ix];t=T[ix];x=ix.astype(np.uint32)+1
 r,ac,lo,up=solve(X,e,t);w,score=price(r,ac,x)
 masks=sorted(map(int,np.argpartition(score,-96)[-96:]),key=lambda z:score[z],reverse=True)
 pairs=[]
 for i,u in enumerate(masks[:48]):
  for v in masks[i+1:48]:
   for a,b in ((0,0),(0,1),(1,0),(1,1)):
    su=1 if a==0 else -1;sv=1 if b==0 else -1
    pairs.append((abs((w[0]+su*w[u]+sv*w[v]+su*sv*w[u^v])/4),u,v,a,b))
 pairs.sort(reverse=True)
 items=[("parity",m) for m in masks[:32]]+[("parity",m) for m in masks if m.bit_count()<=4][:12]+[("and",u,v,a,b) for _,u,v,a,b in pairs[:20]]
 add=[]
 for it in dict.fromkeys(items):
  if it[0]=="parity":y=parity(x,it[1]);extra=0
  else:
   _,u,v,a,b=it;y=(parity(x,u)==a).astype(float)*(parity(x,v)==b);extra=1
  fit=solve(np.c_[X,y],e,t,ac.copy())
  if fit is not None:
   z,_,l,u=fit;add.append(dict(item=it,margin=l,upper=u,optimistic_cost=cost(34,u,extra)))
 small=sorted(range(len(J)),key=lambda k:abs(ang[k]))[:5];prune=[]
 for pair in combinations(small,2):
  keep=[k for k in range(len(J)) if k not in pair];Z=X[:,keep];e2=e-X[:,pair]@ang[list(pair)]
  fit=solve(Z,e2,t)
  if fit is None:continue
  r,ac2,l,u=fit;w,s=price(r,ac2,x)
  for m in sorted(map(int,np.argpartition(s,-8)[-8:]),key=lambda a:s[a],reverse=True):
   q=solve(np.c_[Z,parity(x,m)],e2,t,ac2.copy())
   if q is not None:
    z,_,l,u=q;prune.append(dict(removed=[int(J[k]) for k in pair],mask=m,margin=l,upper=u,optimistic_cost=cost(32,u)))
 basecost=cost(33,58803256/1e9)
 assert len(add)==52 and len(prune)==80
 assert all(a["optimistic_cost"] is None or a["optimistic_cost"]>basecost for a in add)
 assert all(p["upper"]<0 for p in prune)
 result=dict(source=EXPECTED,domain=M,mean_paid=mean,exact_expected_paid=1435,margin_units=58803256,panel=len(ix),walsh_masks=(1<<22)-1,pair_screen=len(pairs),add=add,prune=prune,base_cost_estimate=basecost,accepted=0,official=False)
 Path("walsh_replay.json").write_text(json.dumps(result,indent=2)+"\n")
 print(json.dumps(dict(domain=M,panel=len(ix),add=len(add),prune=len(prune),base=basecost,best_add=min(a["optimistic_cost"] for a in add if a["optimistic_cost"] is not None),best_prune=max(p["upper"] for p in prune)),indent=2))
if __name__=="__main__":main()
