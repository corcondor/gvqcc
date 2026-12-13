"""Whole-suffix simultaneous paid-product search. Original builder Syed Asad Ali; preserve NOTICE/LICENSE. First-order signatures are a heuristic, nonlinear replay checks every proposed joint subset."""
import collections,random,numpy as np,sys,time,json,hashlib
from pathlib import Path
from native_kmb import NativeKMB,Op
from inv_guard import audit
p=Path(sys.argv[1]);k=NativeKMB.read(p);B,gs,dep,dead,P=audit(k);Q=1<<125
A=dict(k.sections)[10];it=iter(int.from_bytes(A[j:j+16],'little') for j in range(0,len(A),16));angles={i:next(it) for i,o in enumerate(k.ops) if o.raw&127==19}
rot={i:j for j,i in enumerate(i for i,a in angles.items() if a%Q)}
n=int(sys.argv[2]);seed=int(sys.argv[3]);rng=np.random.default_rng(seed);rr=random.Random(seed);X=np.r_[np.arange(1,129),np.round(np.geomspace(1,3133452,128)),rng.integers(1,3133453,n)].astype(np.uint32);N=len(X);ALL=(1<<N)-1
pack=lambda x:int.from_bytes(np.packbits(x,bitorder='little'),'little');q=[pack((X>>j)&1) for j in range(22)]+[0]*14;init=q[:];coins=[rr.getrandbits(N) for _ in range(B.nvars)];gm={0:0,1:ALL}
def guard(g):
 if g not in gm:
  j,a,b=B.nodes[g];gm[g]=(guard(a)&(ALL^coins[j]))^(guard(b)&coins[j])
 return gm[g]
g=[guard(x) for x in gs];hmr={};h=0
for i,o in enumerate(k.ops):
 if o.raw&127==80 and gs[i]:hmr[i]=h;h+=1
assert h==B.nvars
ops=[(o.raw&127,o.wires,g[i],angles.get(i,4*Q),coins[hmr[i]] if i in hmr else 0) for i,o in enumerate(k.ops)]
def step(q,o):
 c,w,v,ang,m=o
 if not v:return 0
 if c==17:q[w[0]]^=v
 elif c==33:q[w[1]]^=v&q[w[0]]
 elif c==49:q[w[2]]^=v&q[w[0]]&q[w[1]]
 elif c in (34,50):
  a,b=w[-2:];v&=q[a]^q[b];v=v&q[w[0]] if c==50 else v;q[a]^=v;q[b]^=v
 elif c==80:
  a=w[0];f=v&m&q[a];q[a]&=ALL^v;return f
 elif c in (0,16,32,48,19):
  for j in w:v&=q[j]
  return v
 return 0
S=[];ph=[]
for o in ops:S.append(q[:]);ph.append(step(q,o))
S.append(q[:]);assert q==init

def add(p,v,n):
 carry=0
 for j in range(3):
  c=v if n>>j&1 else 0;t=p[j];p[j]=t^c^carry;carry=(t&c)|(t&carry)|(c&carry)
def evalset(ids):
 ids=set(ids);i=min(ids);last=max(ids);q=S[i][:];dp=[0,0,0];rotv=[0]*len(rot);finish=len(ops)
 for j in range(i,len(ops)):
  f=0 if j in ids else step(q,ops[j]);f0=ph[j];z=f^f0
  if z:
   a=ops[j][3]
   if j in rot:rotv[rot[j]]=z
   elif a%Q:raise ValueError(j)
   elif a//Q%8==4:dp[2]^=z
   else:
    v=a//Q%8;add(dp,z&f,v);add(dp,z&f0,(-v)%8)
  if j>=last and q==S[j+1]:finish=j+1;break
 return tuple(a^b for a,b in zip(q,S[finish]))+tuple(rotv)+tuple(dp),finish

def encode(v):
 r=0
 for t in v[::-1]:r=(r<<N)|t
 return r
sites=[i for i,o in enumerate(k.ops) if o.raw&127 in (48,49,50) and gs[i]]
start=time.monotonic();basis={};null=[];col=[];ends=[];hist=collections.Counter()
for j,i in enumerate(sites):
 v,end=evalset([i]);ends.append(end);s=encode(v);col.append(s);m=1<<j;hist['single_zero']+=not s
 while s:
  b=s.bit_length()-1
  if b not in basis:basis[b]=(s,m);break
  t,z=basis[b];s^=t;m^=z
 if not s:null.append(m);hist['null_weight_'+str(m.bit_count())]+=1
 if j%200==0:print('capture',j,len(sites),'rank',len(basis),'null',len(null),'sec',round(time.monotonic()-start,1),flush=True)
print('null hist',hist,flush=True)
b2={};n2=[];mask=(1<<((36+len(rot))*N))-1
for j,s in enumerate(col):
 s&=mask;m=1<<j
 while s:
  b=s.bit_length()-1
  if b not in b2:b2[b]=(s,m);break
  t,z=b2[b];s^=t;m^=z
 if not s:n2.append(m)
print('data+rot rank',len(b2),'null',len(n2),'weights',collections.Counter(m.bit_count() for m in n2),flush=True)
def inds(m):
 while m:
  w=m&-m;yield w.bit_length()-1;m^=w
prob=[B.prob(gs[i]) for i in sites]
def evaluate(m):
 jj=list(inds(m));ii=[sites[j] for j in jj];v,end=evalset(ii);s=encode(v);return s,end,ii,sum(prob[j] for j in jj)
seen=set();hits=[];near=[];counts=collections.Counter()
def trial(m,kind):
 if m in seen or m.bit_count()<5:return
 seen.add(m);s,end,ii,paid=evaluate(m);counts[kind]+=1;counts['weight_'+str(len(ii))]+=1
 if not s:
  x=dict(ids=ii,expected_gain=paid,end=end,kind=kind);hits.append(x);print('HIT',x,flush=True)
 elif not s&mask:
  x=dict(ids=ii,expected_gain=paid,end=end,kind=kind,phase_bit_count=(s>>((36+len(rot))*N)).bit_count());near.append(x)
 return s
for m in null+n2:trial(m,'basis')
D=[]
for m in dict.fromkeys(null+n2):
 a=list(inds(m));D.append((min(sites[j] for j in a),max(ends[j] for j in a),m))
for i,(a,b,m) in enumerate(D):
 group=[n for c,d,n in D if n!=m and a<=d and c<=b]
 if not group:continue
 for n in group:trial(m^n,'pair_basis')
 for r in (3,4,5,6,8,12,16):
  if len(group)<r-1:continue
  for z in range(8):
   t=m
   for n in rr.sample(group,r-1):t^=n
   trial(t,'higher_basis')
 if i%30==0:print('joint',i,len(D),'tested',len(seen),'hits',len(hits),'near',len(near),'sec',round(time.monotonic()-start,1),flush=True)
near.sort(key=lambda z:(z['phase_bit_count']/z['expected_gain'],-z['expected_gain']))
result=dict(sha=hashlib.sha256(p.read_bytes()).hexdigest(),samples=N,seed=seed,products=len(sites),rank=len(basis),data_rank=len(b2),null_hist=dict(hist),data_null_weights=dict(collections.Counter(m.bit_count() for m in n2)),counts=dict(counts),hits=hits,near=near[:100],near_total=len(near),seconds=time.monotonic()-start)
Path(sys.argv[4]).write_text(json.dumps(result,indent=2));print('DONE', {a:b for a,b in result.items() if a not in ('hits','near')},flush=True)
