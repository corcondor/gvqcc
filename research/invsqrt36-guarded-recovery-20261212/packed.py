# SPDX-License-Identifier: Apache-2.0
from kmb import read,write
from pathlib import Path
from itertools import combinations
import numpy as np, time, json, hashlib, argparse, collections
MAX=3133452; PIN='f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4'; START=6930; ROW=112; COUNT=14

def vec(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
def inputs(xs):return [vec((xs>>i)&1) for i in range(22)]+[0]*14

def execute(rows,q,mask,coins=None,cb=None,skip=frozenset(),start=0,measure=None,rot=None,track_phase=False,hook=None,cut_hook=None,paid_hook=None):
 q=q[:]; b=cb.copy() if cb is not None else {}; stack=[mask];phase=0;paid=0
 for j,(o,w,m,c,a) in enumerate(rows,start):
  if cut_hook is not None:cut_hook(j,q,stack[-1])
  if j in skip:continue
  k=o&127;g=stack[-1] & (b.get(c,0) if c is not None else mask)
  if paid_hook is not None and k in (48,49,50):paid_hook(j,w,q,g)
  if k==1:
   if o&128:stack.append(g)
   else:stack.pop()
  elif k==17:q[w[0]]^=g
  elif k==33:q[w[1]]^=g&q[w[0]]
  elif k==49:q[w[2]]^=g&q[w[0]]&q[w[1]];paid+=g.bit_count()
  elif k in (34,50):
   d=g&(q[w[-1]]^q[w[-2]])
   if k==50:d&=q[w[0]];paid+=g.bit_count()
   q[w[-1]]^=d;q[w[-2]]^=d
  elif k==80:
   v=(coins.get(m,0) if coins is not None else 0)&g
   if measure is not None:measure[m]=q[w[0]]&g
   if hook is not None:hook(j,m,w[0],q,g)
   if track_phase:phase^=v&q[w[0]]
   q[w[0]]&=mask^g;b[m]=(b.get(m,0)&(mask^g))^v
  elif k==66:b[m]=b.get(m,0)^g
  elif k in (64,65):b[m]=(b.get(m,0)&(mask^g))^(g if k==65 else 0)
  elif k in (0,16,32,48):
   if k==48:paid+=g.bit_count()
   if track_phase:
    for z in w:g&=q[z]
    phase^=g
  elif k==19:
   if rot is not None:rot.append((a,q[w[0]]&g))
  else:raise ValueError((j,o,w,m,c))
 assert len(stack)==1
 return q,b,phase,paid

def basis(vectors):
 d={}
 for j,v in enumerate(vectors):
  s=1<<j
  while v:
   p=v.bit_length()-1
   if p not in d:d[p]=(v,s);break
   w,t=d[p];v^=w;s^=t
 return d

def solve(d,v):
 s=0
 while v:
  p=v.bit_length()-1
  if p not in d:return None
  w,t=d[p];v^=w;s^=t
 return s

def frame(parent,child,mask):
 d=basis(child+[mask]); base=[solve(d,v) for v in parent]
 if any(x is None for x in base):return None
 if len(basis(parent+[mask]))!=len(d):return None
 kern=[];bb={}
 for i,v in enumerate(child+[mask]):
  u=1<<i
  while v:
   p=v.bit_length()-1
   if p not in bb:bb[p]=(v,u);break
   w,s=bb[p];v^=w;u^=s
  if not v:kern.append(u)
 out=[];rank={36:(1<<36,0)}
 def insert(v):
  for p in sorted(rank,reverse=True):
   if v>>p&1:v^=rank[p][0]
  if not v:return False
  rank[v.bit_length()-1]=(v,0);return True
 for x in base:
  if insert(x):out.append(x);continue
  for k in kern:
   if insert(x^k):out.append(x^k);break
  else:return None
 assert len(rank)==37
 return out

def xor_selected(s,v):
 a=0
 while s:
  k=(s&-s).bit_length()-1;a^=v[k];s&=s-1
 return a

def phase_basis(q,mask):
 terms=[()]+[(i,) for i in range(36)]; vals=[mask]+q
 for i,j in combinations(range(36),2):terms.append((i,j));vals.append(q[i]&q[j])
 return basis(vals),terms

def sample(n,seed):
 rng=np.random.default_rng(seed)
 return np.unique(np.concatenate([np.arange(1,min(4096,n//4)+1),np.geomspace(1,MAX,max(128,n//8)).astype(np.uint32),rng.integers(1,MAX+1,size=n,dtype=np.uint32)]))

