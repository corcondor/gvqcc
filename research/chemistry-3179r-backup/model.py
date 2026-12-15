from pathlib import Path
from native_kmb import NativeKMB,Op
import numpy as np,itertools,os,time
from collections import Counter,defaultdict
from functools import reduce
from operator import xor
N=1219; F=(1<<N)-1
Z=np.load('parent/submission.npz')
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
def load(k):return NativeKMB.read(Path('parent')/('angle_k_%d.kmb'%k))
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
def partition(k,L=(4,5,6)):
 q,tr,ph,H,e=simulate(k,save=True)
 assert q[:46]==addr+getwords(k) and not any(q[46:]+ph)
 r,tr2,ph2,*_=simulate(k,getwords(k))
 assert r[:46]==addr+getwords(k-1) and not any(r[46:]+ph2)
 assert all(a[2:]==b[2:] for a,b in zip(tr,tr2))
 A=[i for i in range(11)if i not in L]
 low=np.array([sum(((x>>l)&1)<<j for j,l in enumerate(L))for x in range(N)])
 high=np.array([sum(((x>>l)&1)<<j for j,l in enumerate(A))for x in range(N)])
 a0=list(np.flatnonzero(high==0));b0=list(np.flatnonzero(low==0))
 def restrict(x,S):return sum(((x>>int(i))&1)<<j for j,i in enumerate(S))
 def split(x):
  lo=restrict(x,a0);hi=restrict(x,b0);lo^=255 if lo&1 else 0
  if x!=XX([mask(np.array([(lo>>int(i))&1 for i in low])),mask(np.array([(hi>>int(i))&1 for i in high]))]):raise ValueError('Not split')
  return lo>>1,hi
 init=getwords(k-1);tags=[init[7*j+5]^init[7*j+6]for j in range(5)]
 hi0=[F]+[addr[j]for j in A]+(tags if k else [])
 hi0=[split(x)[1]for x in hi0]
 W=bs([F,*addr,*tags]);d=[];mixed=[];lowp=[];highp=[]
 for j,(i,w,a,b,z)in enumerate(tr):
  r1,s=split(a);r2,t=split(b)
  if r1 and r2 and not s and not t:lowp.append(j)
  elif not r1 and not r2:highp.append(j)
  else:mixed.append((j,r1,r2,s,t))
  if not add(W,z,1<<(j+17))[0]:d.append(j)
 O=[red(W,init[j]^q[j+11])for j in range(35)]
 assert not any(x[0]for x in O)
 out=[sum(((o>>(j+17))&1)<<i for i,(_,o)in enumerate(O))for j in range(len(tr))]
 return tr,H,e,split,hi0,mixed,highp,lowp,out,b0,low,high,d
def flat(k):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,d=partition(k)
 Lhi=(1<<len(b0))-1
 # The fourth low monomial of Banks 1/11 is emitted late with negated controls.
 if k in [1,11]:
  late=[j for j,a,b,s,t in mix if s in (0,Lhi)and t in (0,Lhi)]
  assert len(late)==4
  mix=[t for t in mix if t[0]not in late];ll=late
 X=[split(tr[j][4])[1]for j in hh]
 M=[s for j,a,b,s,t in mix for s in (s,t)]
 MM=[XX((out[j]<<(35*i))for i in ids(v))for j,a,b,s,t in mix for v in (b,a)]
 cells=[sum(1<<int(a)for a in lo[hi==i])for i in range(len(b0))]
 flat=[XX(Y for Y,v in zip(MM,M)if v>>j&1)for j in range(len(b0))]
 cmasks=[XX(((1<<35)-1)<<(i*35)for i in ids(c>>1))for c in cells]
 return tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,d,X,M,MM,cells,flat,cmasks
def relations(k):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,d,X,M,MM,cells,flatv,cmasks=flat(k)
 W=hi0+X; D={};dep={}
 for i in range(160):
  x=XX(1<<j for j,r in enumerate(W)if r>>i&1)
  res,m=add(D,x,1<<i)
  if not res:dep[i]=m
 print(k,'nrel',len(dep),'support',[(j,x.bit_count())for j,x in dep.items()if j<147])
 z=[XX(1<<j for j,r in enumerate(M)if r>>i&1)for i in range(160)]
 S=[out[j]for j,*_ in mix]
 def correction(q):return apply(S,XX((1<<i)for i in range(95)if (q>>(2*i)&3)==3))
 raw=[x^y for x,y in zip(getwords(k),getwords(k-1))]
 def f0(i):return sum(((u>>int(b0[i]))&1)<<j for j,u in enumerate(raw))
 h=[f0(i)^correction(z[i])for i in range(160)]
 free=hi0 if k else hi0+[split(getwords(0)[7*i+5]^getwords(0)[7*i+6])[1]for i in range(5)]
 freev=[XX(1<<j for j,r in enumerate(free)if r>>i&1)for i in range(160)]
 def syn(y,d):return apply(h,d)^f0(y)^correction(apply(z,d))
 for y in range(144,160):
  B={};null=[]
  for j in range(144):
   v=(flatv[j]&cmasks[y])<<14|freev[j]
   w,d=add(B,v,1<<j)
   if not w:null.append(d)
  r,p=red(B,(flatv[y]&cmasks[y])<<14|freev[y])
  if y in dep and syn(y,dep[y]^(1<<y)):print('fail',y,'extended?',hex(dep[y]>>144),hex(syn(y,dep[y]^(1<<y))))
  if y<147:
   if k==0 and y==146:assert not syn(y,p^apply(null,105));dep[146]=(p^apply(null,105))|(1<<y)
 return tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev
