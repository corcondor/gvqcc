import sys, json, hashlib, time
sys.path.insert(0,'rebuild')
import arch, trace, chemistry_exact as ce
import numpy as np
from pathlib import Path
p=Path('parent/dfthcsos'); z=np.load(p/'submission.npz'); w=z['angle_words']; edges=z['tree_edges']; n=len(w); F=(1<<n)-1; ar=np.arange(n); start=time.time()
def bit(v): return trace.mask(np.asarray(v,dtype=np.uint8))
def inds(v):
 while v:
  a=v&-v;yield a.bit_length()-1;v^=a
def apply(cols,x):
 y=0
 for i in inds(x):y^=cols[i]
 return y
def basis_add(B,v,m=0):
 while v:
  k=v.bit_length()-1
  if k not in B:B[k]=(v,m);return None
  a,b=B[k];v^=a;m^=b
 return m
def reduce(B,v):
 m=0
 while v:
  k=v.bit_length()-1
  if k not in B:return v,m
  a,b=B[k];v^=a;m^=b
 return v,m
def forward(rows,initial):
 q=[bit((ar>>i)&1) for i in range(11)]+[0]*117
 for j in range(35):q[11+j]=bit((initial[:,j//7]>>(j%7))&1)
 prod={}
 for i,(o,ws,m,c,a) in enumerate(rows):
  k=o&127
  if k==80:q[ws[0]]=0
  elif k in (17,33,49):
   v=F
   for j in ws[:-1]:v &= q[j]
   if k==49:prod[i]=v
   q[ws[-1]]^=v
  elif k==34:q[ws[0]],q[ws[1]]=q[ws[1]],q[ws[0]]
  elif k not in (0,16,32,48):raise ValueError(o)
 return prod
def backward(rows):
 v=[1<<(35+i) for i in range(11)]+[1<<i for i in range(35)]+[1<<(46+i) for i in range(82)]
 good={}
 for i in reversed(range(len(rows))):
  o,ws,m,c,a=rows[i]; k=o&127
  if k==49:
   x,y,t=ws
   if v[t] is not None and 0<v[t]<(1<<35):good[i]=v[t]
   v[x]=v[y]=None
  elif k==33:
   x,y=ws;v[x]=None if v[x] is None or v[y] is Non¶»§q«^