"""Backward synthesis of carried differences across BOTH rows, not CCZ editing."""
from endpoint import *
from itertools import combinations
import numpy as np
from itertools import product
def span(xs):
 v=[0]
 for a in xs:v+=[x^a for x in v]
 return v
def library():
 # The 35 two-dimensional planes modulo affine terms; 20 ordered
 # decompositions of the rank-four quadratic form.
 O=65535
 a,b,c,d=[sum(((w>>j)&1)<<w for w in range(16)) for j in range(4)]
 V=span([a,b,c,d,O]);S=(a&b)^(c&d)
 planes={(i,j):V[i]&V[j] for i,j in combinations(range(1,16),2) if i^j>j}
 assert len(planes)==35
 for left,u in planes.items():
  for right,v in planes.items():
   if u^v^S in V:
    yield left,right,V.index(u^v^S)
lib=list(library())
assert len(lib)==20
def backward(q,w):
 Y,p,r,D,E,k,b=exit_values(q,w)
 a=[q[z]for z in A]+[sym.ALL];y=[q[z]for z in w[1:]];t=y[9]^y[10]
 paths={(E[7]^sym.ALL,0):[()]}
 trace=[]
 for j in reversed(range(1,8)):
  ABCD=[a[j]^p[j-1],D[j],a[j-1]^(r[j-2] if j!=1 else b),E[j-1]]
  V=span(ABCD+[sym.ALL]);W=span([V[1]^sym.ALL,V[2]^sym.ALL,V[4]^sym.ALL,V[8],sym.ALL])
  assert V[1]^V[2]^V[8]==p[j-1]^(r[j-2]if j!=1 else b)^t
  allow_in=V[1]^V[2]^V[8] if j!=1 else 0
  allow_out=p[j]^r[j-1]^t if j!=7 else sym.ALL
  res={};hit=0
  for c,(m,l,cor)in enumerate(lib):
   for e in range(32):
    h0=(V[m[0]]&V[m[1]])^V[e]^(V[1]&V[2])
    h1=(W[m[0]]&W[m[1]])^W[e]^(V[1]&V[2])^sym.ALL
    for (mask,value),comb in paths.items():
     if value&~allow_out:continue
     mask|=sym.ALL^allow_out
     bad0=mask&(value^h0)
     if bad0&~allow_in:continue
     bad1=mask&(value^h1)&allow_in
     if bad1&bad0:continue
     hit+=1
     res.setdefault((bad0|bad1,bad0),[]).extend(((c,e),)+seq for seq in comb)
  trace.append(dict(column=j,suffix_classes=len(paths),tested=len(paths)*640,
               viable_edges=hit,new_classes=len(res),suffixes=sum(map(len,res.values()))))
  paths=res
 return trace,sorted(seq for comb in paths.values()for seq in comb)

def exchanges():
 # Prove the 4 possible basis-switch transitions as Boolean identities.
 trans={}
 a,b,c,d=[sum(((w>>j)&1)<<w for w in range(16)) for j in range(4)]
 for prev,nxt in product([0,1],repeat=2):
  inp=(a^b^d)*prev
  out=(a^b^d^(a&b)^(c&d))*nxt
  V=span([a^inp,b^inp,c^inp,d,65535]);found=[]
  for idx,(m,l,k) in enumerate(lib):
   for e in range(32):
    u=inp^(V[m[0]]&V[m[1]])^V[e]^(a&b)
    v=inp^(V[l[0]]&V[l[1]])^V[e^k]^(c&d)
    if u==v==out:found.append((idx,e))
  assert len(found)==1
  trans[prev,nxt]=found[0]
 lines=[]
 for h in product([0,1],repeat=6):
  code=(0,)+h+(0,)
  lines.append(tuple(trans[x,y]for x,y in zip(code,code[1:])))
 return sorted(lines)
def run():
 full=sym.N
 n=16384
 x=np.r_[np.arange(1,2049),2049+np.random.default_rng(479).choice(full-2048,n-2048,replace=False)]
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 X=sym.State()
 for j in range(22):X.q[j]=sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little'))
 rec=[];first=None
 for i,st,t,end,w in cases():
  X.apply(s[X.clock:t])
  trace,seqs=backward(bits(X.q),w)
  if first is None:first=seqs
  assert seqs==exchanges()
  rec.append(dict(span=[st,end],trace=trace,paths=len(seqs),same_as_first=seqs==first))
 return dict(sha=SHA,sample=n,planes=lib,possibilities_per_column=640,possibilities=640**7,
             all_paths_are_exchanges=True,first_sequences=first,results=rec)
if __name__=='__main__':print(json.dumps(run(),indent=1))
