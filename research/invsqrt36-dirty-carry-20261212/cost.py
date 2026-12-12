# SPDX-License-Identifier: Apache-2.0
from kmb import *
from fractions import Fraction
from functools import lru_cache
import sys,json
from pathlib import Path
class BDD:
 def __init__(self):self.nodes=[None,None];self.tab={}
 def node(self,v,l,h):
  if l==h:return l
  k=(v,l,h)
  if k not in self.tab:self.tab[k]=len(self.nodes);self.nodes.append(k)
  return self.tab[k]
 @lru_cache(None)
 def neg(self,a):
  if a<2:return 1-a
  v,l,h=self.nodes[a];return self.node(v,self.neg(l),self.neg(h))
 @lru_cache(None)
 def binary(self,op,a,b):
  if a>b:return self.binary(op,b,a)
  if op=='and':
   if a==0:return 0
   if a==1 or a==b:return b
  if op=='xor':
   if a==0:return b
   if a==b:return 0
   if a==1:return self.neg(b)
  va,al,ah=self.nodes[a];vb,bl,bh=self.nodes[b];v=min(va,vb)
  if va!=v:al=ah=a
  if vb!=v:bl=bh=b
  return self.node(v,self.binary(op,al,bl),self.binary(op,ah,bh))
 def a(self,x,y):return self.binary('and',x,y)
 def x(self,x,y):return self.binary('xor',x,y)
 @lru_cache(None)
 def prob(self,a):
  if a<2:return Fraction(a)
  _,l,h=self.nodes[a];return (self.prob(l)+self.prob(h))/2

def cost(rows):
 bdd=BDD();bits={};s=[1];counts=collections.defaultdict(Fraction);v=0
 for o,w,m,c,a in rows:
  k=o&127;g=bdd.a(s[-1],bits.get(c,0)) if c is not None else s[-1]
  if k==1:
   if o&128:s.append(g)
   else:s.pop()
  elif k==80:
   coin=bdd.node(v,0,1);v+=1;old=bits.get(m,0);bits[m]=bdd.x(bdd.a(g,coin),bdd.a(bdd.neg(g),old))
  elif k==66:bits[m]=bdd.x(bits.get(m,0),g)
  elif k in (64,65):bits[m]=bdd.x(bdd.a(bdd.neg(g),bits.get(m,0)),g if k==65 else 0)
  if k in (48,49,50,80,19):counts[k]+=bdd.prob(g)
 assert len(s)==1
 return {str(k):str(x) for k,x in counts.items()}|{'paid':str(sum(counts[x] for x in (48,49,50))),'bdd_nodes':len(bdd.nodes)}
if __name__=='__main__':
 for path in sys.argv[1:]:
  _,_,r=read(Path(path).read_bytes());print(path,cost(r),flush=True)

def sensitivity(rows):
 bdd=BDD();bits={};s=[1];v=0;guard_weight=collections.Counter();meas=[]
 for j,(o,w,m,c,a) in enumerate(rows):
  k=o&127;g=bdd.a(s[-1],bits.get(c,0)) if c is not None else s[-1]
  if k==1:
   if o&128:s.append(g)
   else:s.pop()
  elif k==80:
   coin=bdd.node(v,0,1);meas.append((j,m,w[0],g));v+=1;old=bits.get(m,0);bits[m]=bdd.x(bdd.a(g,coin),bdd.a(bdd.neg(g),old))
  elif k==66:bits[m]=bdd.x(bits.get(m,0),g)
  elif k in (64,65):bits[m]=bdd.x(bdd.a(bdd.neg(g),bits.get(m,0)),g if k==65 else 0)
  if k in (48,49,50):guard_weight[g]+=1
 mass=collections.defaultdict(Fraction,guard_weight);delta=collections.defaultdict(Fraction)
 for j in range(len(bdd.nodes)-1,1,-1):
  if not mass[j]:continue
  v,l,h=bdd.nodes[j];w=Fraction(mass[j])/2
  delta[v]+=w*(bdd.prob(h)-bdd.prob(l))
  mass[l]+=w;mass[h]+=w
 return sorted([dict(index=j,bit=m,wire=q,guard=str(bdd.prob(g)),save_zero=str(delta[i]),save=float(delta[i])) for i,(j,m,q,g) in enumerate(meas) if delta[i]!=0],key=lambda d:d['save'],reverse=True)

