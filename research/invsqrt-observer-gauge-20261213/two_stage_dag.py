"""Two-stage InvSqrt affine SSA scheduling on the owner-provided exact parent.
Original circuit builder: Syed Asad Ali (Apache-2.0); retain NOTICE and LICENSE.
No competitive saving claimed. Requires the pinned parent beside repro.py.
"""
from repro import *
lo,hi=17031,17402
ops=K[-1];B,gs,coins,paid=meta(ops)
xs=np.unique(np.r_[np.arange(1,4097,dtype=np.uint32),np.random.default_rng(16945).integers(1,N+1,8192,dtype=np.uint32)])
st,*_=trace(ops,xs,lo,hi);A=(1<<len(xs))-1
q0=[f.get(0,0) for f in st[lo]]
assert all(set(f)<={0} for t in st for f in st[t])
V=[A];Q=[]
for v in q0:
 if v:Q.append(1<<len(V));V.append(v)
 else:Q.append(0)
base=len(V);q=Q[:];products=[];meas={};ph=collections.defaultdict(int)
localm={o[2] for o in ops[lo:hi] if o[0]&127==80}
def xorvs(v):
 r=0
 while v:
  a=v&-v;r^=V[a.bit_length()-1];v^=a
 return r
for i in range(lo,hi):
 c,w,m,b=ops[i];c&=127
 if c in (16,32,48):
  if b in localm:continue
  assert c==16 and b is not None;ph[b]^=q[w[0]]
 elif c==17:q[w[0]]^=1
 elif c==33:q[w[1]]^=q[w[0]]
 elif c==49:
  u,v,t=w;z=1<<len(V);products.append((q[u],q[v],z,i));V.append(xorvs(q[u])&xorvs(q[v]));q[t]^=z
 elif c==80:meas[m]=q[w[0]];q[w[0]]=0
 else:raise ValueError((i,c))
 assert all(xorvs(x)==y.get(0,0) for x,y in zip(q,st[i+1])),i
T=q[:];m=len(products);I=(1<<base)-1
def idx(x):
 while x:
  a=x&-x;yield a.bit_length()-1;x^=a
def rb(vs):
 B={}
 for v in vs:
  while v:
   p=v.bit_length()-1
   if p in B:v^=B[p]
   else:B[p]=v;break
 for p in sorted(B):
  for j in B:
   if j>p and B[j]>>p&1:B[j]^=B[p]
 return tuple(B[p] for p in sorted(B))
def reduce(B,x):
 for v in reversed(B):
  if x>>(v.bit_length()-1)&1:x^=v
 return x
@functools.lru_cache(None)
def needed(done):
 M=I|(done<<base);vs=[t&M for t in T]
 for j,(u,v,p,i) in enumerate(products):
  if not done>>j&1:vs.extend([u&M,v&M])
 for v in ph.values():
  if v&~M:vs.append(v&M)
 return rb(vs+[1])
@functools.lru_cache(None)
def sched(done):
 if done==(1<<m)-1:return (len(needed(done)),())
 best=(100,())
 for j,(u,v,p,i) in enumerate(products):
  if done>>j&1 or ((u|v)>>base)&~done:continue
  val,seq=sched(done|1<<j);vv=max(val,len(needed(done))+1)
  if vv<best[0]:best=(vv,(j,)+seq)
 return best
if __name__=='__main__':
 print(json.dumps(dict(sample=len(xs),product_count=m,entry_rank=len(rb(Q+[1]))-1,union_rank=len(rb(V)),external_phase_count=len(ph),private_measurements=len(meas),relaxed_clean_peak_rank=sched(0)[0]),indent=2))
