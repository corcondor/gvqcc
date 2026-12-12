"""Two-row carry wavefront on early36, instructions [9313,9561)."""
import sys,itertools,json,hashlib
from pathlib import Path
sys.path.insert(0,str(next(q for p in Path(__file__).resolve().parents for q in (p,p/'longadder',p/'paper'/'longadder') if (q/'long.py').exists())))
from long import EARLY,SHA,sym,kickmix
import numpy as np
from functools import lru_cache

assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
state=sym.State();state.apply(s[:9340])
def plain(x):
 assert not any(x)
 return x.get(frozenset(),0)
x=[plain(a) for a in state.q]
one=sym.ALL
ids=[29,25,31,22,32,0,3,4,19]
w=[x[i]for i in ids]
A=[x[i]for i in [35,16,34,21,18,1,27]]+[one]
c=x[2]^x[11]
P=[];D=[];v=one^x[24]
for i in range(8):
 d=w[i]^v;D.append(d)
 v^=d&(A[i]^v);P.append(v)
R=[];Z=[];seed=D[0]^A[0]^c;v=seed
for i in range(8):
 z=v^(D[i+1]^A[i+1]^c if i<7 else w[8]^P[7]^x[11])
 Z.append(z);v^=z&(A[i]^v);R.append(v)
def basis(i,j):
 Y=x.copy();Y[29]=seed
 for k in range(min(7,i)):Y[ids[k+1]]=D[k+1]
 if i==8:Y[19]^=P[7]
 for k in range(j):Y[ids[k+1]]=Z[k]
 if j==8:
  Y[29]^=one;Y[35]^=seed;Y[24]^=x[2];Y[2]^=R[7]
 return Y
state.apply(s[9340:9561])
assert basis(8,8)==[plain(a) for a in state.q]
assert not any(x[k] for k in [9,14,15,30])
I=[k for k in range(36)if x[k]]
assert len(I)==32
inds=np.r_[np.arange(64),np.random.default_rng(9091).choice(sym.N-64,2048-64,replace=False)+64]
def take(z):
 raw=np.frombuffer(z.to_bytes((sym.N+7)//8,'little'),dtype=np.uint8)
 return int.from_bytes(np.packbits(np.unpackbits(raw,bitorder='little')[inds],bitorder='little'),'little')
def bits(m):
 while m:
  b=m&-m;yield b.bit_length()-1;m^=b
def reduce(H,v):
 while v and (k:=v.bit_length()) in H:v^=H[k]
 return v
def add(H,v):
 v=reduce(H,v)
 if v:H[v.bit_length()]=v
 return bool(v)
def spanbasis(V):
 H={}
 for v in V:add(H,v)
 return list(H.values())
def spaces(i,j,extra=False):
 # All monomials in the current data and previously generated carries.
 Y=basis(i,j);marks=list(range(min(i,7)))+list(range(7,7+min(j,7)))
 if extra:marks=list(range(14))
 vals=[(take(one),-1)]+[(take(Y[k]),-1)for k in I]+([(take(R[7]),-1)]if extra else [])+[(take((P+R)[k if k<7 else k+1]),k)for k in marks]
 H={};labels=[];rel=[]
 for a,(v,m) in enumerate(vals):
  for b,(z,n) in enumerate(vals[:a]):
   labels.append((m,n,b==0))
   t=v&z;h=1<<(len(labels)-1)
   while t and (k:=t.bit_length()) in H:
    z0,c0=H[k];t^=z0;h^=c0
   if t:H[t.bit_length()]=t,h
   else:rel.append(h)
 # Include the constant.
 labels.append((-1,-1,True))
 t=vals[0][0];h=1<<(len(labels)-1)
 while t and (k:=t.bit_length()) in H:
  z0,c0=H[k];t^=z0;h^=c0
 if not t:rel.append(h)
 cov=[0]*len(labels)
 for r,h in enumerate(rel):
  for l in bits(h):cov[l]|=1<<r
 # Writing F for the relation polynomial, directional derivatives
 # must equal the translation of the target for every hidden direction.
 size=len(vals);lin=[0]*14;edges=[[0]*size for _ in range(14)]
 pos={k:t+33+extra for t,k in enumerate(marks)}
 for idx,((a,b,islin),v) in enumerate(zip(labels,cov)):
  if a<0 or not v:continue
  if islin:lin[a]=v
  else:
   # Recover second physical column from triangular ordering.
   col=idx-pos[a]*(pos[a]-1)//2
   edges[a][col]=v
   if b>=0:edges[b][pos[a]]=v
 @lru_cache(None)
 def deriv(m):
  R=[0]*size;v=0
  for k in bits(m):
   v^=lin[k]^R[pos[k]]
   for i,q in enumerate(edges[k]):R[i]^=q
  return spanbasis(R),v
 allmask=sum(1<<k for k in marks)
 @lru_cache(None)
 def solveK(S):
  pivs={u.bit_length()-1:u for u in S}
  H={};R=[]
  for k in bits(allmask^sum(1<<i for i in pivs)):
   m=1<<k
   for i,v in pivs.items():
    if v>>k&1:m|=1<<i
   U,b=deriv(m)
   for h in U:add(H,h)
   R.append((m,b))
  I={};deny={}
  for m,b in R:
   while b:
    i=b.bit_length()
    if i in H:b^=H[i]
    elif i in I:
     x,y=I[i];b^=x;m^=y
    else:
     I[i]=b,m;break
   if not b:add(deny,m)
  return tuple(deny.values())
 return solveK,marks,len(rel)
def limits(i,j):
 # Hard data dependencies of the canonical recurrences.
 need=0
 if 0<i<8:need|=1<<(i-1)
 if 0<j<8:need|=1<<(j+6)
 if i==j and 2<=j<8:need|=1<<(j+5)
 return need


def basisadd(S,v):
 for x in S:
  if v>>(x.bit_length()-1)&1:v^=x
 if not v:return S
 h=v.bit_length()-1
 return tuple(sorted([v]+[x^v if x>>h&1 else x for x in S],reverse=True))
def allows(S,v):
 return len(basisadd(S,v))==len(S)
def hyper(S,required,bound):
 r=len(S)
 for n in range(1,1<<r):
  j=n.bit_length()-1;w=S[j];T=()
  for k,x in enumerate(S):
   if k!=j:T=basisadd(T,x^w if n>>k&1 else x)
  if any(v.bit_count()>bound for v in T):continue
  if all(allows(T,1<<i)for i in bits(required)):yield T,w

def extensions(deny,S,allmask):
 rows=sorted(deny);pivot=sum(1<<(x.bit_length()-1)for x in rows)
 V=()
 for idx in bits(allmask^pivot):
  v=1<<idx
  for row in rows:
   if (v&row).bit_count()%2:v|=1<<(row.bit_length()-1)
  for x in S:
   if v>>(x.bit_length()-1)&1:v^=x
  V=basisadd(V,v)
 U=[0]
 for x in V:U+=[y^x for y in U]
 return tuple(sorted(U[1:],key=int.bit_count))

def bounds(j):
 F,ids,_=spaces(8,j,True)
 known=7+max(0,j-1)
 U=tuple(1<<t for t in reversed(range(known,14)))
 levels=[{U}]
 for k in range(known):
  levels.append({basisadd(S,v) for S in levels[-1]for v in extensions(F(S),S,(1<<14)-1)})
 @lru_cache(None)
 def minrepair(S):
  T=U
  for v in S:T=basisadd(T,v)
  for k in range(len(T)-len(U),known+1):
   for X in levels[k]:
    if all(allows(X,v) for v in S):return k-len(T)+len(U)
  return 99
 return minrepair,[len(V)for V in levels]

def solve(bound=2,limit=6):
 dp={(0,0):{():{(0,0):(0,())}}};states=[]
 for i in range(9):
  for j in range(i+1):
   solveK,ids,ker=spaces(i,j)
   req=limits(i,j);allmask=sum(1<<k for k in ids)
   @lru_cache(None)
   def free_combinations(S):
    rows=sorted(solveK(S));pivot=sum(1<<(x.bit_length()-1)for x in rows)
    V=()
    for idx in bits(allmask^pivot):
     v=1<<idx
     for row in rows:
      if (v&row).bit_count()%2:v|=1<<(row.bit_length()-1)
     for x in S:
      if v>>(x.bit_length()-1)&1:v^=x
     V=basisadd(V,v)
    U=[0]
    for x in V:U+=[y^x for y in U]
    return tuple(sorted(U[1:],key=int.bit_count))
   @lru_cache(None)
   def repair(S,k,budget):
    deny=solveK(S)
    if all((z&k).bit_count()%2==0 for z in deny):return 0,()
    if not budget or len(S)>=4:return 99,()
    blocked=0
    for z in deny:blocked|=z
    out=(99,())
    for v in free_combinations(S):
     V=basisadd(S,v)
     if len(V)==len(S):continue
     d,seq=repair(V,k,min(budget-1,out[0]-2 if out[0]<99 else budget-1))
     if d+1<out[0]:out=(d+1,(v,)+seq)
     if d==0:return out
    return out
   if i==8:
    minrepair,history=bounds(j)
   g=dp.setdefault((i,j),{})
   for size in range(4,-1,-1):
    for S in [S for S in g if len(S)==size]:
     f=g[S];moves=[]
     if i==8:
      d=minrepair(S)
      f={c:z for c,z in f.items()if z[0]+d<=limit}
      if not f:continue
     for T,k in hyper(S,req,bound):
      price,aux=repair(T,k,min(4-len(T),limit-min(p for p,_ in f.values())))
      if price<99:moves.append((i,j,T,price,('D' if not price else 'M')+str(k)+'>'+str(T)+('('+','.join(map(str,aux))+')'if aux else '')))
     if i<8 and (i==7 or size<4):
      moves.append((i+1,j,basisadd(S,1<<i)if i<7 else S,0,'P'+str(i)))
     if j<i and (j==7 or size<4):
      moves.append((i,j+1,basisadd(S,1<<(j+7))if j<7 else S,0,'R'+str(j)))
     for a,b,T,d,t in moves:
      if not all(allows(T,1<<q)for q in bits(limits(a,b))):continue
      for c,(cost,path)in f.items():
       if cost+d>limit:continue
       key=(max(c[0],b if a<8 else 0),max(c[1],b if a<8 or any(x&127 for x in T) else 0))
       h=dp.setdefault((a,b),{}).setdefault(T,{})
       if key not in h or cost+d<h[key][0]:h[key]=(cost+d,path+(t,))
   states.append([i,j,ker,len(g),solveK.cache_info().currsize,history if i==8 else []])
   print(states[-1],file=sys.stderr,flush=True)
   if (i,j)!=(8,8):dp.pop((i,j))
   repair.cache_clear();solveK.cache_clear();free_combinations.cache_clear()
 out=[dict(before_P7=c[0],before_P_cleanup=c[1],min_restore_if_one=v,path=path) for c,(v,path) in sorted(dp[8,8].get((),{}).items())]
 return dict(parent=SHA,endpoint_verified=sym.N,restriction=len(inds),bound=bound,limit=limit,results=out,states=states)
if __name__=='__main__':print(json.dumps(solve(*map(int,sys.argv[1:])),indent=2))
