from native_kmb import *
from inv_guard import audit
import collections,sys,json
from pathlib import Path
class Poly:
 def __init__(self,B):self.B=B
 def xor(self,a,b):
  r=a.copy();B=self.B
  for m,v in b.items():
   z=B.XOR(r.get(m,0),v)
   if z:r[m]=z
   elif m in r:del r[m]
  return r
 def scale(self,a,g):
  if g==1:return a.copy()
  if not g:return {}
  return {m:z for m,v in a.items() if (z:=self.B.AND(v,g))}
 def mul(self,a,b):
  B=self.B;r={}
  for m,v in a.items():
   for n,w in b.items():
    k=m|n;z=B.XOR(r.get(k,0),B.AND(v,w))
    if z:r[k]=z
    elif k in r:del r[k]
  return r

def simulate(k,B,G,lo,hi,clean,coins):
 P=Poly(B);q=[{} if i in clean else {1<<i:1} for i in range(k.header[1])];phase={};init=[x.copy() for x in q];measure={};paid=0;records=[]
 for i in range(lo,hi):
  o=k.ops[i];c=o.raw&127;w=o.wires;g=G[i]
  if not g:continue
  if c==17:q[w[0]]=P.xor(q[w[0]],{0:g})
  elif c==33:q[w[1]]=P.xor(q[w[1]],P.scale(q[w[0]],g))
  elif c==34:
   a,b=w;v=P.scale(P.xor(q[a],q[b]),g);q[a]=P.xor(q[a],v);q[b]=P.xor(q[b],v)
  elif c==49:q[w[2]]=P.xor(q[w[2]],P.scale(P.mul(q[w[0]],q[w[1]]),g));paid+=B.prob(g)
  elif c==50:
   a,b,t=w;v=P.scale(P.mul(q[a],P.xor(q[b],q[t])),g);q[b]=P.xor(q[b],v);q[t]=P.xor(q[t],v);paid+=B.prob(g)
  elif c in (0,16,32,48):
   v={0:g}
   for a in w:v=P.mul(v,q[a])
   phase=P.xor(phase,v);paid+=B.prob(g) if c==48 else 0
  elif c==80:
   a=w[0];v=P.scale(q[a],B.AND(g,coins[i]));phase=P.xor(phase,v);measure[i]=q[a];q[a]=P.scale(q[a],B.NOT(g))
  elif c==19:raise ValueError('rotation')
  elif c in (1,64,65,66):continue
  else:raise ValueError(c)
  if i%100==0:records.append((i,len(phase),max(map(len,q))))
 print('block',lo,hi,'paid',paid,'q degree',[max([m.bit_count() for m in x]+[0]) for x in q], 'q size',[len(x) for x in q],'phase degree distribution',collections.Counter(m.bit_count() for m in phase),'coeffs',len(set(phase.values())),flush=True)
 print('changed q',[(i,len(a),len(b)) for i,(a,b) in enumerate(zip(init,q)) if a!=b],flush=True)
 return q,phase,measure,records
