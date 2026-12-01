#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Inherit #488 attribution, NOTICE and license. Research only.
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import importlib.util, sys, json, inspect
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('hmr488',ROOT/'q36_hmr_exact_guard/reproduce.py')
M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
SOURCE='4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'
A,B=23924,23925
def source():
 C=M.cross
 official=C.reconstruct(C.lzma.decompress(C.base64.b64decode(C.DONOR_B64,validate=True)))
 orig=C.fuse(official);raw,_=C.merge(orig,C.pr469.prune(orig),'469')
 new,_=M.emit(raw);assert M.sha(new)==SOURCE;return new
def span(vs,target):
 B={}
 for v in vs:
  while v:
   p=v.bit_length()-1
   if p not in B:B[p]=v;break
   v^=B[p]
 while target:
  p=target.bit_length()-1
  if p not in B:return False
  target^=B[p]
 return True
def scan(raw):
 h,_,rows=M.read(raw);D,g,coins=M.guards(rows,h[3])
 @lru_cache(None)
 def fix(a,v,k):
  if a<2:return a
  w,l,hi=D.nodes[a]
  if w<v:return a
  if w==v:return hi if k else l
  return D.node(w,fix(l,v,k),fix(hi,v,k))
 C=Counter(gi for r,gi in zip(rows,g) if r[0]&127 in (48,49,50))
 budget=defaultdict(Fraction)
 for a,n in C.items():
  for u,v in combinations(sorted(D.support(a)),2):
   eq=(D.prob(fix(fix(a,u,0),v,0))+D.prob(fix(fix(a,u,1),v,1)))/2
   budget[u,v]+=n*(D.prob(a)-eq)
 pairs=[]
 for i,v in coins.items():
  o,w,m,c,ang=rows[i]
  if g[i]!=1 or o!=80:continue
  for j in range(i+1,min(i+257,len(rows))):
   op,ww,mm,cc,aa=rows[j]
   if w[0] in ww or mm==m or cc==m or v in D.support(g[j]):break
   if j in coins and op==80 and g[j]==1:
    k=coins[j];pairs.append((i,j,str(budget[v,k])))
 active=[p for p in pairs if Fraction(p[2])]
 assert active==[(A,B,'3/8')],active
 # Compute exact conditional saving on earlier outcome guards.
 bits=[0]*h[3];u,v=coins[A],coins[B]
 for i,(o,w,m,c,ang) in enumerate(rows[:A]):
  k=o&127
  if k==80:bits[m]=D.ite(g[i],D.node(coins[i],0,1),bits[m])
  elif k in (64,65,66):bits[m]=D.ite(g[i],0 if k==64 else 1 if k==65 else D.neg(bits[m]),bits[m])
 terms=Counter();relevant=set()
 for a,n in C.items():
  if not {u,v}<=D.support(a):continue
  for x,y in product((0,1),repeat=2):
   z=fix(fix(a,u,x),v,y);terms[z]+=n*(1 if x!=y else -1)
   relevant|={i for i in D.support(z) if i<u}
 def delta(a):return sum(n*D.prob(D.and_(z,a)) for z,n in terms.items())/4
 avail={}
 for i,a in enumerate(bits):
  if a>=2 and D.support(a)<=relevant:avail.setdefault(a,i)
 lits=[(a,(i,True)) for a,i in avail.items()]+[(D.neg(a),(i,False)) for a,i in avail.items()]
 pred={1:()}
 for k in (1,2,3):
  for t in combinations(lits,k):
   z=1
   for a,_ in t:z=D.and_(z,a)
   if z:pred.setdefault(z,tuple(b for _,b in t))
 viable=[(p,labels,delta(p)) for p,labels in pred.items() if delta(p)]
 assert len(viable)==3 and delta(1)==Fraction(3,8)
 # Execute inherited independent bit-parallel simulator with an observation hook at the exact cut.
 orig=M.cross.test.__globals__['run']
 src=inspect.getsource(orig)
 src=src.replace('def run(rows,xs,seed,nb):','def trace(rows,xs,seed,nb,hook):').replace('for raw,w,m,c,ang in rows:','for i,(raw,w,m,c,ang) in enumerate(rows):').replace('if k in (48,49,50):paid+=g.bit_count()','hook(i,q,b,F)\n        if k in (48,49,50):paid+=g.bit_count()')
 env=dict(orig.__globals__);exec(src,env);trace=env['trace']
 results=[]
 for N,seed in [(16384,746127),(32768,832053),(32768,113837),(131072,407393)]:
  rng=np.random.default_rng(seed)
  xs=np.concatenate([np.arange(1,N//4+1,dtype=np.uint32),rng.integers(1,257,N//8,dtype=np.uint32),rng.integers(1,3133453,N-N//4-N//8,dtype=np.uint32)])
  result=[]
  def hook(i,q,b,F):
   if i!=A:return
   w,z=rows[A][1][0],rows[B][1][0]
   live=[q[k] for k in range(len(q)) if k not in (w,z)]+[q[w]^q[z]]
   for p,ls,d in viable:
    mask=F
    for j,sgn in ls:mask&=b[j] if sgn else F^b[j]
    if mask.bit_count()<512:continue
    result.append(dict(labels=ls,lanes=mask.bit_count(),budget=str(d),fit=span([mask]+[x&mask for x in live],q[z]&mask)))
  trace(rows[:A+1],xs,seed,h[3],hook)
  assert len(result)==3 and not any(x['fit'] for x in result),result
  results.append(dict(N=N,seed=seed,results=result))
 assert len(budget)==451 and len(pairs)==218
 return dict(source=SOURCE,expected_paid=str(sum(n*D.prob(a) for a,n in C.items())),co_support_pairs=len(budget),postponable_pairs=len(pairs),active=active,panels=results,accepted=False,official=False)
if __name__=='__main__':
 r=scan(source());Path('parity_code_receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
