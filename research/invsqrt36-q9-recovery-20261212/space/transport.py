"""Look for recoverable affine directions crossing multiple arithmetic windows."""
from pathlib import Path
import numpy as np,kickmix,sys,json,hashlib
ROOT=next(p for parent in Path(__file__).resolve().parents for p in (parent,parent/'result')
          if (p/'base'/'sym.py').exists() and (p/'projection'/'early36.kmb').exists())
sys.path.insert(0,str(ROOT/'base'))
import sym
from inv_guard import audit,NativeKMB
from functools import lru_cache
K=ROOT/'projection'/'early36.kmb'
SHA=hashlib.sha256(K.read_bytes()).hexdigest()
assert SHA=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
windows=[(11501,11967),(12247,12527),(12671,12878),(14004,14063),(14098,14151),(14257,14312),(16415,16465),(16698,16783),(16814,16918),(16951,17075),(17110,17253),(17438,17526),(17818,17912)]
k=NativeKMB.read(K)
B,g,depth,*_=audit(k)
s=str(kickmix.Circuit.from_file(str(K))).splitlines()[23:]
n=8192
x=np.concatenate([np.arange(1,2049),np.random.default_rng(3601).choice(sym.N-2048,n-2048,replace=False)+2049])
sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
X=sym.State()
for i in range(22):X.q[i]=sym.scalar(int.from_bytes(np.packbits(x>>i&1,bitorder='little'),'little'))
def positions(w):
 while w:
  i=(w&-w).bit_length()-1
  yield i;w^=1<<i
def reduce(x,b,z=0):
 while x and x.bit_length() in b:
  y,v=b[x.bit_length()];x^=y;z^=v
 return x,z
def insert(x,b,z=0):
 x,z=reduce(x,b,z)
 if x:b[x.bit_length()]=(x,z);return None
 return z
def span(B):
 r=[0]
 for x in B:r += [x^y for y in r]
 return r
def null(B):
 v=[]
 for i in range(36):
  if i+1 in B:continue
  x=1<<i
  for j in sorted(B):
   if (x&B[j][0]).bit_count()%2:x^=1<<(j-1)
  v.append(x)
 return v
def forms(q):
 b={};ind=[];rel=[];pol=[]
 insert(sym.ALL,b)
 for i,y in enumerate(q):
  m=insert(y,b,1<<i)
  if m is None:ind.append(i)
  else:rel.append(m)
 for i in ind:
  for j in ind:
   if j>=i:break
   m=insert(q[i]&q[j],b,1<<(36+len(pol)))
   pol.append((i,j))
   if m is None:continue
   M=[0]*36
   for z in positions(m>>36):
    a,c=pol[z];M[a]^=1<<c;M[c]^=1<<a
   yield m%2**36,M
 return rel
def cuts():
 cs={}
 fixed={9454,9829,9954,10704,13231,13243,14001,10079,11014,11489,11978,12148,12565,12890,13135,13214,13337,13746,13987,13988,14013}|{a for a,b in windows}|{b for a,b in windows}|{8735,11489,13746,14000,14369,14607,16068,16200,16681,16798,16933,17091,17270,17437,17802,18050,18400,19306,19409}
 for t in sorted(set(range(7000,19600,45))|fixed):
  if depth[t]:continue
  X.apply(s[X.clock:t])
  if any(any(v) for v in X.q):continue
  q=[v.get(frozenset(),0) for v in X.q]
  gen=forms(q);F=[]
  while True:
   try:F.append(next(gen))
   except StopIteration as stop:rel=stop.value;break
  cs[t]=(rel,F)
 return cs
def transport(M,A,i):
 o=k.ops[i];w=o.wires;r=o.raw&127
 if not g[i]:return
 if r==33:
  a,b=w
  if g[i]==1:M[b]^=M[a]
  else:insert(M[a],A)
 elif r==34:
  a,b=w
  if g[i]==1:M[a],M[b]=M[b],M[a]
  else:insert(M[a]^M[b],A)
 elif r==50:
  a,b,c=w;insert(M[a],A);insert(M[b]^M[c],A)
 elif r in (16,19,32,48,49,80):
  for a in (w[:2] if r==49 else w):insert(M[a],A)
 else:assert r in (0,1,17,66),r
def xorrows(M,v):
 u=0
 for j in positions(v):u^=M[j]
 return u
def scan():
 cs=cuts()
 @lru_cache(None)
 def solve(t,v):
  D={};I=list(positions(v))
  for i,(l,M) in enumerate(cs[t][1]):
   w=xorrows(M,v)
   a=((l&v).bit_count()+sum((M[j]&v&((1<<j)-1)).bit_count() for j in I))%2
   if insert((w<<1)|a,D,1<<i) is None and 1 in D:break
  if 1 not in D:return -1
  L={}
  for i in positions(D[1][1]):
   for j,w in enumerate(cs[t][1][i][1]):L[j]=L.get(j,0)^w
  C={}
  for w in L.values():insert(w,C)
  return len(C)//2
 stats=dict(checkpoints=len(cs),intervals=0,maximum_dimension=0,with_direction=0,directions=0,nonstationary=0,quadratic_exit=0,quadratic_both=0)
 hits=[]
 for a,(rel,F) in cs.items():
  M=[1<<i for i in range(36)];A={}
  for h in rel:insert(h,A)
  last=a
  for b in cs:
   if b<a+200:continue
   for i in range(last,b):transport(M,A,i)
   last=b
   wlist=[i for i,(l,h) in enumerate(windows) if a<=l and h<=b]
   if len(wlist)<2:continue
   stats['intervals']+=1
   D=A.copy()
   for h in cs[b][0]:insert(xorrows(M,h),D)
   V=null(D)
   assert len(V)<=20
   stats["maximum_dimension"]=max(stats["maximum_dimension"],len(V))
   if not V:continue
   stats['with_direction']+=1
   T=[v|(sum(((w&v).bit_count()%2)<<j for j,w in enumerate(M))<<36) for v in V]
   for uv in span(T)[1:]:
    v=uv%(1<<36);u=uv>>36
    assert u
    stats['directions']+=1
    stats['nonstationary']+=int(u!=v)
    cost=solve(b,u)
    if cost<0:continue
    stats['quadratic_exit']+=1
    prev=solve(a,v)
    stats['quadratic_both']+=int(prev>=0)
    hits.append([a,b,v,u,cost,prev,len(wlist)])
 print(json.dumps(dict(sha256=SHA,sample=n,windows=windows,stats=stats,cut_list=list(cs),hit_fields=['start','end','input_direction','output_direction','one_exit_solution_rank_over_two','one_entry_solution_rank_over_two','covered'],hits=hits),indent=1))
if __name__=='__main__':scan()
