from pathlib import Path
import json,random,hashlib,time,subprocess,sys
from collections import Counter
from operator import xor
from functools import reduce
from native_kmb import NativeKMB,Op
import model as md
def get():
 data=json.load(open('truth.json'))
 return data['W'],data['R'],data['U'],data['T0']
W,R,U,T0=get()
def rem(B,x):
 for t in sorted(B,reverse=True):
  if x>>(t-1)&1:x^=B[t][0]
 return x
remap=rem
def add(B,v,m):
 while v and v.bit_length()in B:
  a,b=B[v.bit_length()];v^=a;m^=b
 if v:B[v.bit_length()]=v,m
 return v,m
def span(V):
 B={}
 for i,v in enumerate(V):add(B,v,1<<i)
 return B
def proj(B,v):
 m=0
 while v and v.bit_length()in B:
  a,b=B[v.bit_length()];v^=a;m^=b
 return v,m
def ix(v):
 while v:
  j=v&-v;v^=j;yield j.bit_length()-1

def trans(rows,n):
 out=[0]*n
 for j,y in enumerate(rows):
  for k in ix(y):out[k]|=1<<j
 return out
def ker(X):
 b={};out=[]
 for i,v in enumerate(X):
  u,m=add(b,v,1<<i)
  if not u:out.append(m)
 return out
def val(x,C):
 return reduce(xor,[C[k]for k in ix(x)],0)
def orth(X,n):
 return ker(trans(X,n))
def express(B,z):
 a,b=proj(B,z)
 assert not a
 return b
class Compile:
 def __init__(s):
  s.W=[None,0,1,2,3,7,8,9,10,17,24,31,38,45]+list(range(46,65))
  s.P=[11+j*7+h for j in range(5)for h in range(6)]
  s.L=[None,4,5,6,67,68,69,70]
  s.a=[0,1,2,4,3,5,6,7];s.B=span([255,170,204,240,136,160,192,128])
  s.O=[];s.count=Counter()
 def cx(s,a,b):
  assert a!=b
  s.O.append(Op(33,(a,b))if a is not None else Op(17,(b,)))
 def aff(s,target,lines):
  for q in lines:s.cx(q,target)
 def prod(s,A,B,Y=None,kind='prod'):
  assert max(A+B,key=lambda q:q or 0)<126
  s.aff(126,A);s.aff(127,B)
  if Y is None:s.O.append(Op(160,(126,127),None,0))
  else:
   q,*tail=Y
   for z in tail:s.cx(q,z)
   s.O.append(Op(49,(126,127,q)))
   for z in tail:s.cx(q,z)
   s.count[kind]+=1
  s.aff(127,B);s.aff(126,A)
 def erase(s,t):s.O.append(Op(80,(t,),0))
 def out(s,y):return [s.P[i]for i in ix(y)]
 def h(s,x):return [s.W[i]for i in ix(x)]
 def low(s,x):return [s.L[i]for i in ix(express(s.B,x))]
 def tag(s):
  for q in s.W[9:14]:s.cx(q-1,q)
def pairmake(W,x,rng):
 B=span(W);n=len(W);assert len(B)==n
 for i in range(300):
  a=rng.getrandbits(n)&~1;u=val(a,W)
  S=[u&v for v in W];p,s=proj(span(W+S),x)
  if not p:
   b=s>>n;y=s&((1<<n)-1)
   assert b and val(y,W)^(u&val(b,W))==x
   return a,b,y
 raise AssertionError()
def save(k,p,folder):
 t=md.load(k);t.ops=p.O;d=Path(folder);d.mkdir(exist_ok=True)
 f=d/f'angle_k_{k}.kmb';f.write_bytes(t.to_bytes());t=NativeKMB.read(f)
 for x,y in ((k-1,k),(k,k-1)):
  z,P,phase,hist,_=md.simulate(k,md.getwords(x),t=t);correct=md.addr+md.getwords(y)+[0]*82
  assert z==correct,[(i,(v^w).bit_count(),next(ix(v^w)))for i,(v,w) in enumerate(zip(z,correct))if v!=w][:8]
  assert not any(phase),[j for j,w in enumerate(phase)if w][:12]
 print(folder,k,len(P),len(phase),len(p.O),hashlib.sha256(f.read_bytes()).hexdigest(),dict(p.count),flush=True)
