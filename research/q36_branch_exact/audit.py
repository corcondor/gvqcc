#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact all-coin-history MTBDD on finite input panels. Research audit only.
Original builder Syed Asad Ali and upstream contributors; preserve inherited NOTICE/LICENSE.
Finite panels are not all-input certification. No postselection or new official cost.
"""
import importlib.util,sys,json,time,collections
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('r488',ROOT/'q36_hmr_exact_guard/reproduce.py')
R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)
def source():
 c=R.cross
 old=c.reconstruct(c.lzma.decompress(c.base64.b64decode(c.DONOR_B64,validate=True)))
 f=c.fuse(old);base=c.pr469.prune(f);raw,_=c.merge(f,base,'469')
 new,_=R.emit(raw)
 assert R.sha(new)=='4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'
 return new
class M:
 def __init__(self,n):
  self.F=(1<<n)-1;self.val=[0,self.F];self.terms={0:-1,self.F:-2};self.nodes=[None];self.uniq={}
 def terminal(self,v):
  z=self.terms.get(v)
  if z is None:self.val.append(v);z=-len(self.val);self.terms[v]=z
  return z
 def node(self,v,l,h):
  if l==h:return l
  k=(v,l,h);z=self.uniq.get(k)
  if z is None:z=len(self.nodes);self.nodes.append(k);self.uniq[k]=z
  return z
 def var(self,v):return self.node(v,-1,-2)
 @lru_cache(maxsize=200000)
 def xor(self,a,b):
  if a>b:return self.xor(b,a)
  if a==b:return -1
  if a==-1:return b
  if b==-1:return a
  if a<0 and b<0:return self.terminal(self.val[-a-1]^self.val[-b-1])
  return self.apply(self.xor,a,b)
 @lru_cache(maxsize=200000)
 def and_(self,a,b):
  if a>b:return self.and_(b,a)
  if a==b:return a
  if a==-1 or b==-1:return -1
  if a==-2:return b
  if b==-2:return a
  if a<0 and b<0:return self.terminal(self.val[-a-1]&self.val[-b-1])
  return self.apply(self.and_,a,b)
 def neg(self,a):return self.xor(a,-2)
 def ite(self,g,a,b):return self.xor(self.and_(g,a),self.and_(self.neg(g),b))
 def apply(self,f,a,b):
  va,la,ha=self.nodes[a] if a>0 else (-1,a,a)
  vb,lb,hb=self.nodes[b] if b>0 else (-1,b,b)
  v=max(va,vb)
  if va!=v:la=ha=a
  if vb!=v:lb=hb=b
  return self.node(v,f(la,lb),f(ha,hb))
 @lru_cache(maxsize=200000)
 def prob(self,a):
  if a<0:
   assert a in (-1,-2);return Fraction(a==-2)
  v,l,h=self.nodes[a];return (self.prob(l)+self.prob(h))/2
 def support(self,a):
  seen=set();vs=set();q=[a]
  while q:
   u=q.pop()
   if u<0 or u in seen:continue
   seen.add(u);v,l,h=self.nodes[u];vs.add(v);q.extend([l,h])
  return sorted(vs)
 def affine(self,q,target,g,maxstates=4096):
  stack=[(tuple(q)+(target,),g,-2)];sol=[];cnt=0
  while stack:
   A,g,hist=stack.pop()
   if g==-1:continue
   cnt+=1
   if cnt>maxstates:return [],cnt
   v=max([self.nodes[x][0] for x in A+(g,) if x>0],default=-1)
   if v<0:
    B={}
    for k,u in enumerate(A[:-1]):
     z=self.val[-u-1];tag=1<<k
     while z:
      j=z.bit_length()-1
      if j in B:x,t=B[j];z^=x;tag^=t
      else:B[j]=(z,tag);break
    z=self.val[-A[-1]-1];tag=0
    while z:
     j=z.bit_length()-1
     if j not in B:break
     x,t=B[j];z^=x;tag^=t
    if not z:sol.append((hist,tag))
    continue
   b=self.var(v)
   for k in (0,1):
    def cof(a):return self.nodes[a][1+k] if a>0 and self.nodes[a][0]==v else a
    gg=cof(g)
    if gg!=-1:stack.append((tuple(cof(x) for x in A),gg,self.and_(hist,b if k else self.neg(b))))
  return sol,cnt
def panel(N,seed):
 rng=np.random.default_rng(seed)
 return np.concatenate([np.arange(1,N//8+1,dtype=np.uint32),rng.integers(1,3133453,N-N//8,dtype=np.uint32)])
def audit(raw,N,seed):
 h,_,rows=R.read(raw);xs=panel(N,seed);m=M(N)
 b=[-1]*h[3];s=[-2];n=0;paid=[];hist=collections.Counter();hits=[]
 for op,w,z,c,a in rows:
  t=op&127;g=s[-1] if c is None else m.and_(s[-1],b[c])
  if t in (48,49,50):paid.append(g)
  if op==129:s.append(g)
  elif op==1:s.pop()
  elif t==80:n+=1;b[z]=m.ite(g,m.var(n),b[z])
  elif t in (64,65,66):b[z]=m.ite(g,-1 if t==64 else -2 if t==65 else m.neg(b[z]),b[z])
 influences=set(v for g in paid for v in m.support(g))
 expected=sum(m.prob(g) for g in paid);assert expected==1435
 q=[m.terminal(int.from_bytes(np.packbits((xs>>j)&1,bitorder='little').tobytes(),'little')) for j in range(22)]+[-1]*14
 initial=q[:];b=[-1]*h[3];s=[-2];n=0
 def test(name,i,cols,target,g):
  sol,count=m.affine(cols,target,g);hist[name+'_states']+=count
  hist[name+'_sites']+=1
  if count>4096:hist['state_limit']+=1
  if sol:hits.append((name,i,len(sol)))
 for i,(op,w,z,c,a) in enumerate(rows):
  t=op&127;g=s[-1] if c is None else m.and_(s[-1],b[c])
  if op==129:s.append(g);continue
  if op==1:s.pop();continue
  if t==80:
   n+=1
   if n in influences:test('influential_hmr',i,[-2]+[x for k,x in enumerate(q) if k!=w[0]],q[w[0]],g)
   b[z]=m.ite(g,m.var(n),b[z]);q[w[0]]=m.and_(q[w[0]],m.neg(g));continue
  if t in (64,65,66):b[z]=m.ite(g,-1 if t==64 else -2 if t==65 else m.neg(b[z]),b[z]);continue
  if t==48:
   p=m.and_(m.and_(q[w[0]],q[w[1]]),q[w[2]])
   cols=[-2]+q+[m.and_(q[a],q[b0]) for a in range(36) for b0 in range(a)]
   test('ccz_clifford',i,cols,p,g);continue
  if t in (0,16,19,32):continue
  if t==17:p=-2
  elif t==33:p=q[w[0]]
  elif t==49:
   p=m.and_(q[w[0]],q[w[1]])
   cols=[-2]+[x for k,x in enumerate(q) if k!=w[2]]
   test('ccx_affine',i,cols,p,g)
   test('ccx_affine_post',i,cols,m.xor(q[w[2]],p),g)
  elif t==34:p=m.xor(q[w[0]],q[w[1]])
  elif t==50:p=m.and_(q[w[0]],m.xor(q[w[1]],q[w[2]]))
  else:raise ValueError(op)
  p=m.and_(p,g);q[w[-1]]=m.xor(q[w[-1]],p)
  if t in (34,50):q[w[-2]]=m.xor(q[w[-2]],p)
 assert q==initial and len(s)==1
 assert hist['ccx_affine_sites']==1690 and hist['ccz_clifford_sites']==7 and hist['influential_hmr_sites']==189
 assert not hist['state_limit'] and not hits,(hist,hits)
 result=dict(lanes=N,seed=seed,source=R.sha(raw),expected_paid=str(expected),stats=dict(hist),hits=hits,nodes=len(m.nodes),terminals=len(m.val),official=False)
 # Clear method caches between panels to avoid retaining large managers.
 for fn in (M.xor,M.and_,M.prob):fn.cache_clear()
 return result
if __name__=='__main__':
 raw=source()
 report=[audit(raw,N,s) for N,s in [(8192,61231),(16384,61342)]]
 print(json.dumps(report,indent=2))
 Path('branch_exact_receipt.json').write_text(json.dumps(report,indent=2)+'\n')
