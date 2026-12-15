# New native synthesis for the C45/3185 bank0 relation.
# Parent KMB credits and inherited phase1 machinery: see NOTICE.txt, NOTICE_v4.txt, head/NOTICE.upstream.txt and LICENSE.txt.
from pair236R27 import *
import json,hashlib
def inc(A,v,m):
 r,c=add(A,v,m);assert r
def solve(A,v):
 r,t=red(A,v);assert not r, ('missing',v.bit_count(),r.bit_count());return t
def matbasis(table):
 D={}
 for i,v in table.items():inc(D,v,1<<i)
 return D
def undual(rows,N):
 B=bs(rows)
 f=next(j for j in range(N) if j not in B)
 r=1<<f
 for j in sorted(B):
  if (B[j][0]&r).bit_count()&1:r|=1<<j
 assert not any((v&r).bit_count()&1 for v in rows)
 return r
class Emit:
 def __init__(self,a,plan,order,anchors,seed=8231):
  self.a=a
  self.C,self.ms,self.hs,self.zz,self.cr,self.early=plan
  self.order=order;self.anchors=anchors;self.seed=seed;self.rng=random.Random(seed)
  self.ops=[];self.events=[];self.hwork={};self.peak=0;self.HM=0
  self.compact=False;self.one=1<<128;self.erasures=[]
  self.Hi=a[4]
  self.hw=dict(zip([128,0,1,2,3,7,8,9,10],self.Hi))
  self.lo={128:255,4:170,5:204,6:240}
  self.lowops=[(4,5,46),(4,6,47),(5,6,48),(4,48,49)]
  self.cb=self.C[:];self.later={}
  for pos,j in enumerate(order):
   ix=[]
   for h in self.ms[2*j:2*j+2]:
    if rank(self.cb+[h])>len(self.cb):
     ix.append(len(self.cb));self.cb.append(h)
   self.later[j]=ix
  assert len(self.cb)==146
  self.Hout=[0]*146
  D=bs(self.cb)
  for b in range(35):
   v=sum(((x>>b)&1)<<y for y,x in enumerate(self.hs))
   t=solve(D,v)
   for i in ids(t):self.Hout[i]|=1<<b
  self.out=a[20]
  low=lowrows(a);self.chips=[x^y for x,y in zip(self.ms,low)]
  for j in order:
   for i in self.later[j]:
    l=2*j+(self.cb[i]==self.ms[2*j+1] and self.cb[i]!=self.ms[2*j]);self.cb[i]=self.chips[l]
  assert rank(self.cb+LOW)==153
  lxx=[]
  for x in range(8):
   f=sum(int(WW[16*x,j])<<(7*j)for j in range(5))
   for j,(_,u,v,s,t)in enumerate(a[5]):
    uu=(u<<1>>x)&1;vv=(v<<1>>x)&1
    if (uu^(self.zz[0]>>(2*j)&1))&(vv^(self.zz[0]>>(2*j+1)&1)):f^=self.out[j]
   for i,r in enumerate(self.cb):
    if x and r>>(159+x)&1:f^=self.Hout[i]
   lxx.append(f^self.hs[0])
  self.lxx=lxx
 def op(self,raw,*w,cond=None,m=None):
  self.ops.append(Op(raw,tuple(w),measurement=m,condition=cond))
 def cx(self,u,v):
  assert u!=v
  if u==128:self.op(17,v)
  else:self.op(33,u,v)
 def lin(self,m,t):
  for j in ids(m&~(1<<t)):self.cx(j,t)
 def fan(self,q,targets):
  for z in ids(targets):self.cx(q,11+z)
 def andgate(self,a,b,target,extra=0):
  f=a&(self.one-1);g=b&(self.one-1)
  assert f and g and f!=g and not ((f|g)>>target&1)
  if not (f&~g):f,g,a,b=g,f,b,a
  u=next(ids(f&~g));v=next(ids(g))
  self.lin(a,u);self.lin(b,v)
  if extra:self.fan(target,extra)
  self.op(49,u,v,target)
  if extra:self.fan(target,extra)
  self.lin(b,v);self.lin(a,u)
 def normalize(self):
  # Isolate a high-only subspace by exact XORs. Preserve the four low controls.
  piv={};fixed=[4,5,6,48]
  for q in fixed:assert add(piv,self.hw[q]>>160,1<<q)[0]
  for q in self.hw:
   if q in fixed:continue
   u=self.hw[q]>>160
   if not u:continue
   r,c=red(piv,u)
   self.lin(c,q);self.hw[q]^=XX(self.hw[t]for t in ids(c))
   assert self.hw[q]>>160==r
   if r:assert add(piv,r,1<<q)[0]
 def high(self):return [(q,u)for q,u in self.hw.items()if not u>>160]
 def closephase(self,v):
  plain=v&((1<<160)-1);h=v>>160
  tags=[(4,),(5,),(6,),(4,5),(4,6),(48,),(4,48)]
  mm=solve(bs([u>>160 for u in LOW]),h)
  for i in ids(mm):
   w=tags[i];self.op(128+16*len(w),*w,cond=0)
  v=plain
  # prefix hardware: Z / CZ conditioned only on the new measurement b0.
  vals=self.high();B={};R=[]
  def push(x,w):
   add(B,x,1<<len(R));R.append(w)
  for q,u in vals:push(u,()if q==128 else(q,))
  for i,(q,u)in enumerate(vals):
   if q==128:continue
   if not red(B,v)[0]:break
   for r,w in vals[i+1:]:push(u&w,(q,r))
  rem,t=red(B,v)
  self.erasures.append((self.HM,len(self.hw),len(B),rem.bit_count(),t.bit_count()))
  if rem:raise ValueError(("phase obstruction",self.erasures[-1]))
  for i in ids(t):
   q=R[i]
   self.op(128+16*len(q),*q,cond=0)
 def insert(self,loc,x,y,h):
  t=next(t for t in range(46 if self.compact else 50,128)if t not in self.hw)
  D=matbasis(self.hw);a,b=solve(D,x),solve(D,y)
  self.andgate(a,b,t)
  self.lin(solve(D,h^(x&y)),t)
  self.hw[t]=h
  self.fan(t,self.Hout[loc])
  self.peak=max(self.peak,len(self.hw))
 def make(self,i):
  h=self.cb[i];D=matbasis(self.hw);values=[x for q,x in self.high()]
  assert red(D,h)[0]
  for z in range(2000):
   u=apply(values,self.rng.getrandbits(len(values)))
   B={k:(v,0)for k,(v,w)in D.items()}
   for j,w in enumerate(values):add(B,u&w,1<<j)
   r,t=red(B,h)
   if r:continue
   v=apply(values,t)
   assert not red(D,h^(u&v))[0]
   self.insert(i,u,v,h);return
  raise ValueError('cannot cover coset')
 def drop(self,keep,exact=None):
  D=matbasis(self.hw)
  protected=[v for v in self.hw if v==128 or v<46 or v==48]
  rows=[solve(D,v)for v in keep]+[1<<q for q in self.hw if q in protected]
  slots=sorted(t for t in self.hw if t not in protected)
  def transfer(w):return sum(((w>>t)&1)<<i for i,t in enumerate(slots))
  dr=undual([transfer(x)for x in rows],len(slots))
  dr=sum(1<<slots[i]for i in ids(dr))
  if exact is None:t=next(ids(dr));v=self.hw[t]
  else:t=next(ids(dr&solve(D,exact)));v=exact
  for s in ids(dr^(1<<t)):
   self.cx(t,s);self.hw[s]^=self.hw[t]
  if exact is not None:
   m=solve(matbasis(self.hw),v);assert m>>t&1;self.lin(m,t)
  self.op(80,t,m=0);del self.hw[t];self.HM+=1
  self.normalize();self.closephase(v)
 def finish(self):
  self.normalize()
  H=[x for q,x in self.high()]
  assert rank(H+self.anchors)==len(H)
  while len(self.hw)>len(H)+4:self.drop(H)
  ranks,S=complete(H,self.Hi)
  if len(S)!=len(H):raise ValueError(('closure failed',len(H),ranks))
  for j in reversed(range(len(self.Hi),len(S))):self.drop(S[:j],S[j])
  self.op(80,48,m=0);self.HM+=1;self.op(160,5,6,cond=0)
  return ranks
 def run(self):
  for i,(u,v,t) in enumerate(self.lowops):
   self.op(49,u,v,t);self.lo[t]=self.lo[u]&self.lo[v]
  L=matbasis(self.lo)
  for j in range(35):
   x=sum(((v>>j)&1)<<i for i,v in enumerate(self.lxx))
   self.lin(solve(L,x),11+j)
  for i,q in enumerate(self.hw):self.fan(q,self.Hout[i])
  for j,(u,v)in enumerate(self.cr):
   self.insert(9+j,apply(self.C,u),apply(self.C,v),self.C[9+j])
  self.compact=True
  for q,v in self.lo.items():
   if q!=128:self.hw[q]=(v>>1)<<160
  combo=[x^y for x,y in zip(self.ms,lowrows(self.a))]
  for pos,j in enumerate(self.order):
   for loc in self.later[j]:
    T=self.Hi+PROTECT+self.anchors+[combo[2*l+b]for l in self.order[pos:]for b in [0,1]]
    if len(self.hw)>=94:
     keep=intersect(self.cb[:loc]+LOW,T,167)
     assert len(keep)<94,(loc,pos,len(keep))
     self.drop(keep)
    self.make(loc)
   _,u,v,_,_=self.a[5][j]
   B=matbasis(self.hw)
   left=solve(B,combo[j*2])
   right=solve(B,combo[j*2+1])
   t=next(ids(self.out[j]))
   self.events.append([pos,j,len(self.ops),self.later[j],self.HM])
   self.andgate(left,right,t+11,self.out[j]^(1<<t))
  ranks=self.finish()
  assert len(self.erasures)==140 and self.peak<=94
  raw=load(0);raw.ops=self.ops
  blob=raw.to_bytes();new=NativeKMB.parse(blob)
  assert new.to_bytes()==blob
  assert new.stats()['toffoli']==236 and self.HM==141
  for k in [0,1]:
   q,tr,ph,h,e=simulate(0,init=getwords(k-1),t=new)
   assert not any(ph)and not any(q[46:]) and q[:11]==addr and q[11:46]==getwords(-k)
  meta={**new.stats(),'seed':self.seed,'closure':ranks,'events':self.events,'max_joint_rank_including_constant':self.peak,'preflight':self.erasures}
  return blob,meta
