"""Original circuit builder Syed Asad Ali. See NOTICE. See README for theorem scope."""
from functools import lru_cache
from collections import defaultdict
import json
D=json.load(open('quotient.json'))
W=D['words'];Z=D['output']
V=[sum((w>>k&1)<<i for i,w in enumerate(W))for k in range(8)]
ALL=(1<<len(W))-1
def span(v):
 t=[0]
 for w in v:t+=[x^w for x in t]
 return t
def label(w):
 x=(w^w>>7)&127
 if x&4:x^=5
 return x&3|((x>>3)<<2)
def lift(v):return sum(((v>>label(w))&1)<<i for i,w in enumerate(W))
U=[lift(v) for v in D['P']]+[Z^(V[7]&(V[0]^V[7])),Z]
class GF:
 def __init__(self):self.b={}
 def add(self,x):
  t=1<<len(self.b)
  while x:
   k=x.bit_length()
   if k not in self.b:self.b[k]=(x,t);return
   v,r=self.b[k];x^=v;t^=r
  raise ValueError('not independent')
def gates(U):
 b=GF()
 for v in U+[ALL]:b.add(v)
 assert len(b.b)==len(U)+1
 d=b.b
 W={}
 sx=span(U)
 for i,x in enumerate(sx[1:],1):
   D={};h=[]
   for j in range(i.bit_length()):
      y=x&U[j];a=0;c=1<<j
      while y:
        k=y.bit_length()
        if k in d:z,t=d[k]
        elif k in D:z,t,o=D[k];c^=o
        else:D[k]=y,a,c;break
        y^=z;a^=t
      else:h.append((a,c))
   for r in range(1,1<<len(h)):
     p=q=0
     for j,(a,c) in enumerate(h):
       if r>>j&1:p^=a;q^=c
     if q>=i or i^q>=i or i^q<q:continue
     key=q>>8,i>>8,p>>8
     if key not in W:W[key]=(q,i,p)
 return W
raw=list(gates(V+U).values())
ops=[]
for i,(a,b,p) in enumerate(raw):
 x=a>>8;y=b>>8;r=p>>8&511
 if r not in [0,x,y,x^y]:ops.append((x,y,r,i))
@lru_cache(None)
def red(K,x):
 for a in K:x=min(x,x^a)
 return x
@lru_cache(None)
def basis(K):
 B=[]
 for x in sorted(K):
  for a in B:x=min(x,x^a)
  if x:B=sorted([min(a,a^x) for a in B]+[x],reverse=True)
 return tuple(B)
@lru_cache(None)
def expand(K):return set(span(K))
@lru_cache(None)
def cuts(V):
 yield0=[]
 for m in range(1,1<<len(V)):
   pivot=m.bit_length()-1;t=V[pivot]
   W=basis(tuple(v^(t if m>>i&1 else 0) for i,v in enumerate(V) if i!=pivot))
   yield0.append((W,t))
 return yield0
@lru_cache(None)
def options(V):
 out={(V,0)}
 for W,t in cuts(V):
  out.add((W,t))
  out.update(options(W))
 return sorted(out)
@lru_cache(None)
def required(K):
 z=expand(K);D=[256]
 for a,b,p,_ in ops:
   if p not in z:D.extend([a,b])
 R=basis(tuple(p for a,b,p,_ in ops if p not in z))
 P={red(R,x):x for x in z}
 assert len(P)==len(z)
 return basis(tuple(P[red(R,x)] for x in D))
@lru_cache(None)
def nexts(K,V):
 out=[]
 for a,b,p,i in ops:
    v=expand(V)
    if not (a in v and b in v) or p in expand(K):continue
    kn=basis(K+(p,))
    req=required(kn)
    if len(req)>4:continue
    for W,t in options(V):
      w=expand(W)
      if a not in w or b not in w or len(W)>=4:continue
      for use in ([False,True] if t else [False]):
        vn=basis(W+((t if use else 0)^p,))
        if any(r not in expand(vn) for r in req):continue
        out.append((kn,vn,i,W,t,use))
 return out
assert len(ops)==9 and len(basis(tuple(p for a,b,p,_ in ops)))==9
def closure(v):
 # Determine attainable product directions under linear dependence, granting free storage.
 z=()
 while True:
    w=expand(z)
    t=basis(z+tuple(p for a,b,p,i in ops if a in w and b in w and i!=v))
    if t==z:return z
    z=t
assert all(256 not in expand(closure(i))for a,b,p,i in ops)
@lru_cache(None)
def toQ(x):
 y=0
 while x:
    b=x&-x;x^=b;y^=D['quotient'][b.bit_length()-1]
 return y
def finish(h,g=(256,)):
 G=span(U)
 z=list(g)
 while True:
    terms=V+[G[i] for i in z]+[ALL]
    qb=basis(tuple(toQ(a&b)for a in terms for b in terms))
    extra=[i for i in expand(h) if not red(qb,toQ(G[i])) and i not in expand(tuple(z))]
    if not extra:return basis(tuple(z))
    z=list(basis(tuple(z+extra)))

@lru_cache(None)
def possible(k,h):
 g=basis((256,)+tuple(p for a,b,p,_ in ops if p not in expand(k)))
 f=finish(h,g)
 return set(h)<=expand(f)
def run():
 d={((),()):1};hist=[];stopped=[]
 for t in range(9):
    n=defaultdict(int)
    for (K,V),mult in d.items():
      for kn,vn,i in set((kn,vn,i) for kn,vn,i,*_ in nexts(K,V)):n[(kn,vn)]+=mult
    d={k:m for k,m in n.items()if possible(*k)}
    if not d and n:
       for k,h in sorted(n):
          g=basis((256,)+tuple(p for a,b,p,_ in ops if p not in expand(k)))
          stopped.append(dict(generated=k,held=h,grant=g,closure=finish(h,g),histories=n[(k,h)]))
    hist.append([t+1,len(n),sum(n.values()),len(d),sum(d.values())])
 assert not d and len(stopped)==5 and sum(r['histories'] for r in stopped)==49
 print(json.dumps(dict(gate_classes=len(raw),new_classes=ops,steps=hist,stopped=stopped,terminal_states=list(d)),indent=1))
if __name__=='__main__':run()
