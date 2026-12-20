"""Carry two physical parities across all controls. Verify synthesized gates against every transition."""
import json,shutil
from pathlib import Path
from types import SimpleNamespace
from itertools import product
import sys
from functools import lru_cache

if not __debug__: raise RuntimeError("Assertions required")
if len(sys.argv)!=3: raise SystemExit("python compile26.py ORIGINAL_DFTHCSOS OUTPUT_DIR")
SRC=Path(sys.argv[1])
OUT=Path(sys.argv[2])/'dfthcsos'
if OUT.exists():raise FileExistsError(OUT)
OUT.mkdir(exist_ok=False,parents=True)
from pathlib import Path
from native_kmb import NativeKMB,Op
import numpy as np,itertools,os,time
from collections import Counter,defaultdict
from functools import reduce
from operator import xor
N=1219; F=(1<<N)-1
Z=np.load(SRC/'submission.npz')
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
def load(k):return NativeKMB.read(SRC/('angle_k_%d.kmb'%k))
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
def Dwords(k):
 return [x^y for x,y in zip(getwords(k-1),getwords(k))]
def delta(k):
 return Dwords(k) if k==0 else [x for j,x in enumerate(Dwords(k))if j%7!=6]
def mat(V,n):
 return [XX(1<<i for i,v in enumerate(V)if (v>>j)&1)for j in range(n)]
def express(B,x):
 a,u=red(B,x)
 assert not a, ('not in span',a.bit_count(),len(B),list(ids(a))[:5])
 return u
class Emit:
 def __init__(sf):
  sf.ops=[];sf.audit=[]
  sf.D=[11+i*7+j for i in range(5)for j in range(6)]
  sf.w=[None]+list(range(11))+[17+i*7 for i in range(5)]+list(range(46,128))
  sf.tag=[Op(33,(i-1,i))for i in sf.w[12:17]]
def test(k,t):
 old=getwords(k-1);new=getwords(k)
 for x,y in [(old,new),(new,old)]:
  out,tr,ph,hist,events=simulate(k,x,t=t)
  expect=addr+y+[0]*82
  assert out==expect,[(i,(a^b).bit_count())for i,(a,b)in enumerate(zip(out,expect))if a!=b]
  assert not any(ph)
 return len(tr),len(ph)
def decode(k):
 t=NativeKMB.read(SRC/f'angle_k_{k}.kmb')
 q,tr,ph,hist,_=simulate(k,t=t)
 assert not any(ph) and q==addr+getwords(k)+[0]*82
 init=getwords(k-1)
 G=[F]+addr+[init[i*7+5]^init[i*7+6]for i in range(5)]+[r[4]for r in tr]
 h=len(ph); assert h<=80
 H=bs(G); assert len(H)==len(G)
 assert [r[2]for r in hist]==G[17:17+h][::-1]
 R=[express(H,v)for v in delta(k)]
 S=mat(R,len(G))
 head=[];tail=[]
 for j,(_,_,x,y,z)in enumerate(tr):
  a,b=express(H,x),express(H,y)
  assert (a|b)>>(17+min(j,h))==0
  if j<h:head.append((a,b,j))
  else:tail.append((a,b,S[17+j],j))
 return SimpleNamespace(k=k,head=head,tail=tail,free=[v&((1<<(17+h))-1)for v in R],source=t)

def step(s,a):
 x,y=s
 return (x^y,y)if a==0 else(x,y^x)
def frames():
 d={}
 for n in range(4):
  for path in product((0,1),repeat=n):
   s=1,2
   for f in path:s=step(s,f)
   if s not in d:d[s]=path
 assert len(d)==6
 return list(d.items())
GL=frames()
def score(cur,dst):
 a,b=cur;x,y=dst
 A=0,a,b,a^b
 return min([((x^a).bit_count()+(y^b).bit_count(),-1)]+[(((x^A[i])|(y^A[j])).bit_count()+(len(path)or 2),r) for r,((i,j),path)in enumerate(GL)])
def dist(cur,dst):
 a,b=cur;x,y=dst
 A=0,a,b,a^b
 return min((x^a).bit_count()+(y^b).bit_count(),min(((x^A[i])|(y^A[j])).bit_count()+(len(path)or 2) for (i,j),path in GL))

class Carry(Emit):
 def __init__(self,h):
  super().__init__()
  self.cur=0,0
  self.Q=self.w[17+h:19+h]
  self.count=Counter()
 def move(self,dst):
  a,b=self.cur
  x,y=dst
  cost,r=score(self.cur,dst)
  if r==-1:i,j=1,2;path=()
  else:
   (i,j),path=GL[r]
   if not path:path=(0,0)
  A=0,a,b,a^b
  u=x^A[i];v=y^A[j]
  agree=u&v if path else 0
  u^=agree;v^=agree
  O=self.ops;Q=self.Q;W=self.w
  def act(mask,j):
   if mask&1:O.append(Op(17,(Q[j],)))
   for t in ids(mask&~1):O.append(Op(33,(W[t],Q[j])))
  n0=len(O)
  for t,d in enumerate(path):
   if t==len(path)-1:act(agree,1-d)
   O.append(Op(33,(Q[1-d],Q[d])))
  act(u,0);act(v,1)
  assert len(O)-n0==cost
  self.cur=dst
 def linear(self,pg):
  W=self.w;D=self.D;O=self.ops
  for j,v in enumerate(pg.free):
   if v&1:O.append(Op(17,(D[j],)))
  # Keep a 4-bit parity on a pivot, with the other three following Gray order.
  for u in range(1,17+len(pg.head),4):
   m=min(4,17+len(pg.head)-u)
   for i in range(m):
    p=W[u+i]
    old=0
    for n in range(1<<(m-1-i)):
     v=n^(n>>1)
     J=[j for j,a in enumerate(pg.free)if ((a>>u)&((1<<m)-1))==((2*v+1)<<i)]
     if not J:continue
     for t in ids(v^old):O.append(Op(33,(W[u+i+t+1],p)))
     for j in J:O.append(Op(33,(p,D[j])))
     old=v
    for t in ids(old):O.append(Op(33,(W[u+i+t+1],p)))
 def tails(self,pg):
  D=self.D;O=self.ops;Q=self.Q
  pending=pg.tail[:]
  seq=[]
  cur=self.cur
  while pending:
   p=max(range(30),key=lambda i:sum(s>>i&1 for a,b,s,j in pending))
   cand=[t for t in pending if t[2]>>p&1]
   pending=[t for t in pending if not t[2]>>p&1]
   fan=1<<p
   while cand:
    cost,t=min((dist(cur,(a,b))+(s^fan).bit_count(),(a,b,s,j)) for a,b,s,j in cand)
    cand.remove(t)
    a,b,s,j=t
    seq.append((p,a,b,s,j))
    fan=s;cur=(a,b)
  W=self.w
  n=17+len(pg.head)
  forms=[self.cur]+[(a,b)for p,a,b,s,j in seq]
  change=[]
  for iteration in range(3):
   # Track both coefficient rows of each transition in a 2xL binary matrix.
   columns=[(0,0)for j in range(n)]
   for k,((a,b),(x,y)) in enumerate(zip(forms,forms[1:])):
    r=score((a,b),(x,y))[1]
    i,j=GL[r][0] if r!=-1 else(1,2)
    A=0,a,b,a^b
    u=x^A[i];v=y^A[j]
    for t in ids(u|v):
     gu,gv=columns[t]
     columns[t]=gu^(((u>>t)&1)<<k),gv^(((v>>t)&1)<<k)
   start=len(change)
   for _ in range(3):
    for j in sorted(range(1,n),key=lambda i:-(columns[i][0]|columns[i][1]).bit_count()):
     a,b=columns[j]
     best,i=min((((a^u)|(b^v)).bit_count(),i)for i,(u,v)in enumerate(columns) if i and i!=j)
     if best+2>=(a|b).bit_count():continue
     u,v=columns[i]
     columns[j]=a^u,b^v
     change.append((i,j))
     forms=[(x^(((x>>i)&1)<<j),y^(((y>>i)&1)<<j))for x,y in forms]
   if start==len(change):break
  for i,j in change:O.append(Op(33,(W[j],W[i])))
  self.cur=forms[0]
  for k,(p,a,b,s,j)in enumerate(seq):
   if k==0 or p!=seq[k-1][0]:fan=1<<p
   for q in ids(fan^s):O.append(Op(33,(D[p],D[q])))
   self.move(forms[k+1])
   self.audit.append(['out',j,len(O),p])
   O.append(Op(49,(*Q,D[p])))
   fan=s
   if k==len(seq)-1 or p!=seq[k+1][0]:
    for q in ids(fan^(1<<p)):O.append(Op(33,(D[p],D[q])))
  for i,j in reversed(change):O.append(Op(33,(W[j],W[i])))
  self.cur=seq[-1][1:3]
  self.audit.append(['basis',change])
 def build(self,pg):
  O=self.ops;W=self.w;Q=self.Q
  O.extend(self.tag)
  forward=[]
  for a,b,j in pg.head:
   forward.append(1+max((forward[i-17]for i in ids(a|b)if i>=17),default=0))
  row=sorted(range(len(pg.head)),key=forward.__getitem__) if pg.k in (9,10,13,14) else range(len(pg.head))
  for i in row:
   u,v,j=pg.head[i]
   self.move((u,v))
   self.audit.append(['head',j,len(O)])
   O.append(Op(49,(*Q,W[17+i])))
  self.count['head']=len(O)
  self.linear(pg)
  self.count['linear']=len(O)-sum(self.count.values())
  self.tails(pg)
  self.count['tail']=len(O)-sum(self.count.values())
  layers=defaultdict(list)
  level=[]
  for u,v,j in pg.head:
   h=1+max((level[i-17]for i in ids(u|v)if i>=17),default=0)
   level.append(h)
   layers[h].append((u,v,j))
  self.nbits=max(map(len,layers.values()))
  for h in sorted(layers,reverse=True):
   todo=layers[h]
   next_item=lambda:min(todo,key=lambda t:dist(self.cur,t[:2]))
   self.move(next_item()[:2])
   loc={j:(b,len(O)+b)for b,(u,v,j) in enumerate(todo)}
   for u,v,j in todo:
    O.append(Op(80,(W[17+j],),loc[j][0]))
   while todo:
    t=next_item()
    todo.remove(t)
    u,v,j=t
    self.move((u,v))
    b,m=loc[j]
    self.audit.append(['erase',j,m,len(O),h,b])
    O.append(Op(160,tuple(Q),None,b))
  self.move((0,0));O.extend(self.tag)
  self.count['erase']=len(O)-sum(self.count.values())
  t=pg.source
  t.ops=O
  t.header=tuple(1+max(max(g.wires)for g in O) if i==1 else self.nbits if i==2 else z for i,z in enumerate(t.header))
  return NativeKMB.parse(t.to_bytes())

def run(k):
 pg=decode(k);old=pg.source.stats()
 e=Carry(len(pg.head));t=e.build(pg)
 a,h=test(k,t)
 assert (a,h)==(old['toffoli'],old['hmr'])
 OUT.mkdir(exist_ok=True,parents=True)
 p=OUT/f'angle_k_{k}.kmb'
 p.write_bytes(t.to_bytes())
 data={'old':old,'new':t.stats(),'segments':dict(e.count),'parity':e.Q,'pc':e.audit}
 (OUT.parent/f'carry{k}.json').write_text(json.dumps(data,indent=1))
 import kickmix as km
 print(k,km.Circuit.from_file(str(p)).reaction_depth(),old['instructions'],len(t.ops),t.header[1],a,h,dict(e.count),flush=True)

if __name__=='__main__':
 for k in (2,3,4,6,8,9,10,12,13,14):run(k)
 for k in (0,1,5,7,11):
  name=f'angle_k_{k}.kmb'
  shutil.copyfile(SRC/name,OUT/name)
 shutil.copyfile(SRC/'submission.npz',OUT/'submission.npz')
