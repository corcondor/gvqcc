from pathlib import Path
from native_kmb import NativeKMB,Op
import numpy as np,itertools,os,time
from collections import Counter,defaultdict
from functools import reduce
from operator import xor
N=1219; F=(1<<N)-1
Z=np.load('dfthcsos/submission.npz')
WW=Z['angle_words']
def mask(a):return int.from_bytes(np.packbits(np.asarray(a,dtype=np.uint8),bitorder='little'),'little')
def XX(it):return reduce(xor,it,0)
def ids(x):
 while x:
  l=x&-x;yield l.bit_length()-1;x^=l
def red(B,v,m=0,add=False):
 while v:
  k=v.bit_length()-1
  if k not in B:
   if add:B[k]=(v,m)
   break
  w,r=B[k];v^=w;m^=r
 return v,m
def add(B,v,m=0):return red(B,v,m,True)
def bs(X):
 B={}
 for j,v in enumerate(X):add(B,v,1<<j)
 return B
def apply(X,x):return XX(X[j]for j in ids(x))
def rank(X):return len(bs(X))
def getwords(k):
 if k<0:return [0]*35
 return [mask((WW[:,5*k+i//7]>>(i%7))&1)for i in range(35)]
addr=[mask((np.arange(N)>>i)&1)for i in range(11)]
def load(k):return NativeKMB.read(Path('dfthcsos')/('angle_k_%d.kmb'%k))
def simulate(k,init=None,save=False,t=None):
 if t is None:t=load(k)
 if init is None:init=getwords(k-1)
 q=[*addr,*init,*([0]*82)]
 tr=[];phase=[];coin={};hist=[];events=[]
 for i,o in enumerate(t.ops):
  op=o.raw&127;w=o.wires;cond=o.condition
  if op==49:
   assert cond is None
   a,b,c=w;v=q[a]&q[b];tr.append((i,w,q[a],q[b],v))
   if save:events.append((i,'G',len(tr)-1,q[:]))
   q[c]^=v
  elif op==33:
   assert cond is None
   a,b=w;q[b]^=q[a]
  elif op==17:
   assert cond is None
   q[w[0]]^=F
  elif op==80:
   a=w[0];coin[o.measurement]=len(phase);phase.append(q[a]);hist.append((i,a,q[a]))
   if save:events.append((i,'H',len(hist)-1,q[:]))
   q[a]=0
  elif op in(0,16,32):
   phase[coin[cond]]^=F if op==0 else q[w[0]] if op==16 else q[w[0]]&q[w[1]]
  else:raise ValueError(o)
 return q,tr,phase,hist,events
