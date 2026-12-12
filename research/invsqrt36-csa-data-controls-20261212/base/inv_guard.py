from native_kmb import *
import collections,zipfile,json,sys,math,functools
from pathlib import Path
class BDD:
 def __init__(self):self.nodes=[None,None];self.tab={};self.nvars=0;self.cache={};self.pcache={0:0.,1:1.}
 def node(self,v,l,h):
  if l==h:return l
  k=v,l,h
  if k not in self.tab:self.tab[k]=len(self.nodes);self.nodes.append(k)
  return self.tab[k]
 def fresh(self):v=self.nvars;self.nvars+=1;return self.node(v,0,1)
 def apply(self,op,a,b):
  if a>b:a,b=b,a
  if op=='&':
   if a==0:return 0
   if a==1:return b
   if a==b:return a
  if op=='^':
   if a==0:return b
   if a==b:return 0
  if a<2 and b<2:return (a&b) if op=='&' else (a^b)
  k=op,a,b
  if k in self.cache:return self.cache[k]
  va=self.nodes[a][0] if a>=2 else math.inf;vb=self.nodes[b][0] if b>=2 else math.inf;v=min(va,vb)
  x,y=self.nodes[a][1:] if va==v else (a,a);z,w=self.nodes[b][1:] if vb==v else (b,b)
  r=self.node(v,self.apply(op,x,z),self.apply(op,y,w));self.cache[k]=r;return r
 def AND(self,a,b):return self.apply('&',a,b)
 def XOR(self,a,b):return self.apply('^',a,b)
 def NOT(self,a):return self.XOR(a,1)
 def OR(self,a,b):return self.XOR(self.XOR(a,b),self.AND(a,b))
 def prob(self,x):
  if x not in self.pcache:
   _,a,b=self.nodes[x];self.pcache[x]=(self.prob(a)+self.prob(b))*.5
  return self.pcache[x]
 def mux(self,g,a,b):return self.XOR(b,self.AND(g,self.XOR(a,b)))
def audit(k):
 B=BDD();b=[0]*k.header[2];stk=[1];guards=[];d=[];events=[];dead=set();p=collections.defaultdict(float);read=[]
 for i,o in enumerate(k.ops):
  c=o.raw&127;co=o.condition;v=1 if co is None else b[co&0x7fffffff];v=B.NOT(v) if co is not None and co>>31 else v;g=B.AND(stk[-1],v);guards.append(g);d.append(len(stk)-1);read.append(v)
  if c==1:
   if co is not None:stk.append(g);events.append((i,g))
   else:
    s,g0=events.pop();stk.pop()
    if g0==0:dead.update(range(s,i+1))
   continue
  if g==0:dead.add(i);continue
  p[c]+=B.prob(g)
  if c==80:b[o.measurement]=B.mux(g,B.fresh(),b[o.measurement])
  elif c in (64,65):b[o.measurement]=B.mux(g,c-64,b[o.measurement])
  elif c==66:b[o.measurement]=B.XOR(b[o.measurement],g)
 assert len(stk)==1
 return B,guards,d,dead,p
