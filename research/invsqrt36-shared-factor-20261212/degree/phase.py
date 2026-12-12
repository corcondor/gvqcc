from pathlib import Path
import numpy as np,sys,hashlib,time
from collections import Counter
from functools import reduce
from operator import xor,and_
N=3133452
import kickmix,subprocess
sha=hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()
new=sha=="8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df"
assert new or sha=='b361632ae8a3edeb5aea8e8df3decfd1b71f207862bdaaadcac386e2fff4ed6e'
raw=str(kickmix.Circuit.from_file(sys.argv[1])).splitlines()
def op(r):
 gate,*args=r.split()
 cond=int(args[-1][1:]) if 'if' in args else None
 if cond!=None:args=args[:-2]
 qs=[int(a[1:]) for a in args if a.startswith('q')]
 bs=[int(a[1:]) for a in args if a.startswith('b')]
 return gate,qs,bs[0] if bs else None,cond
ops=[None]+list(map(op,raw))
def col(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def xorlist(w,L):return reduce(xor,[w[j] for j in L],0)
def replay(n=65536,seed=71,allzero=False,force=False):
 rng=np.random.default_rng(seed)
 xs=np.arange(1,N+1,dtype=np.uint32) if n==N else rng.integers(1,N+1,size=n,dtype=np.uint32)
 if n!=N:xs[:n//2]=np.arange(1,n//2+1); xs[n//2:]=rng.integers(n//2+1,N+1,size=n//2,dtype=np.uint32)
 full=(1<<n)-1
 q=[col((xs>>k)&1) for k in range(22)]+[0]*14+[full]
 b=[0]*3000
 stack=[full]
 for i,(g,w,j,cond) in enumerate(ops[1:],1):
    t=stack[-1] if cond==None else stack[-1]&b[cond]
    yield i,g,w,j,cond,q,t,b,stack
    if g=='PUSH_CONDITION':stack.append(t)
    elif g=='POP_CONDITION':stack.pop()
    elif g=='BIT_INVERT':b[j]^=t
    elif g=='HMR':
        q[w[0]]&=~t
        a=0 if allzero else (full if force else int.from_bytes(rng.bytes((n+7)//8),'little'))
        b[j]^=(a^b[j])&t
    elif g.endswith('SWAP'):
        r,s=w[-2:]
        y=(q[r]^q[s])&t
        if len(w)==3:y&=q[w[0]]
        q[r]^=y;q[s]^=y
    elif g.endswith('X'):
        q[w[-1]]^=reduce(and_,[q[k] for k in w[:-1]],t)
def add(B,v,y):
    while v:
        if not (u:=B.get(v.bit_length())):
            B[v.bit_length()]=v,y
            return
        v^=u[0];y^=u[1]
    return y

def span(V):
 B={}
 for i,v in enumerate(V):add(B,v,1<<i)
 return B

from itertools import combinations
def capture(n=16384):
 D={}
 for i,g,w,j,c,q,t,b,st in replay(n,allzero=True):
  if i in [14613,15008,15019,15030,15352,15355,15555,15614,22227,22828,22829,22839,22840,22852,23322,23324,23620,23688,23740]:D[i]=q.copy()
  if i==23740:break
 return D
def quad(W):return [v&u for i,v in enumerate(W)for u in W[:i+1]]

def setup(j=1315,n=16384,ex=0):

 a,l,w,h,start,end,s={1315:(22852,22949,35,22,22853,22949,[35,27,34]),1262:(22227,22318,34,35,22228,22318,[22,27,34])}[j]
 if new:
  a,w,h,end={1262:(14613,14,9,14693),1315:(15030,9,15,15125)}[j]
  start=a+1
 V=D[a].copy();V[w]=0;Y=V.copy();t=0
 for i in range(start,end+1):
  g,v,u,c=ops[i]
  if c!=None and c!=j:continue
  if g=='HMR':Y[v[0]]=0
  elif g.endswith("X"):Y[v[-1]]^=reduce(and_,[Y[k]for k in v[:-1]],V[36])
  elif g.endswith('Z')or g=='NEG':t^=reduce(and_,[Y[k]for k in v],V[36])
 assert Y==V
 W=([35,16,34,21,18,1,27,7,h] if new else list(range(15,22))+[30,h])
 return t,V,W,s
def eliminate(B,x):
 z=0
 while x:
  k=x.bit_length()
  if k in B:x^=B[k][0]
  else:h=1<<(k-1);z^=h;x^=h
 return z
def run(j,ex):
 t,V,W,_=setup(j)
 if ex is not None:W=W+[ex]
 X=[V[k]for k in W]
 columns=quad(X+[V[36]])
 sites=([22829,22840]if j==1262 else [])+[23322,23324,23620,23688]
 if new:sites=([15008,15019] if j==1262 else [])+[15352,15355,15555,15614]
 future=([35,16,34,21,18,1,27,15,23,24,26,30,7,14,9,36] if new else list(range(15,22))+[22,23,24,26,27,30,34,35,36])
 for k in sites:
  columns.extend(quad([D[k][h] for h in future]))
 c3=[reduce(and_,r) for r in combinations(X,3)]
 c4=[reduce(and_,r) for r in combinations(X,4)]
 C=span(columns+c3)
 T=C.copy()
 for x in c4:add(T,x,0)
 assert not eliminate(T,t)
 # A projected mismatch suffices to disprove equality. Retain at most
 # 128 coordinates, and explicitly include a nonzero one of the target.
 proj=sorted(k-1 for k in T if k not in C)
 witness=eliminate(C,t).bit_length()-1
 assert witness>=0 and witness in proj
 proj=([witness]+[k for k in proj if k!=witness])[:128]
 data=[str(len(W))]
 for x in [t]+c4:
  z=eliminate(C,x)
  m=sum((z>>k&1)<<i for i,k in enumerate(proj))
  data.append(f'{m>>64} {m%(1<<64)}')
 r=subprocess.run([sys.argv[2]],text=True,input='\n'.join(data)+'\n',capture_output=True,check=True)
 n,h=map(int,r.stdout.split())
 print(f'{j} {ex} {len(C)} {len(T)-len(C)} {n} {h}',flush=True)
 assert h==0
 return n
D=capture(16384)
print('flag extra rank3 quotient4 tested hits')
for j in [1262,1315]:
 t,V,W,_=setup(j)
 extras=[None]+[k for k in range(36)if k not in W and V[k]]
 print('total',j,sum(run(j,k) for k in extras))
