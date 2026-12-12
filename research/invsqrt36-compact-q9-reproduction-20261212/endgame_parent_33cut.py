import json
from pathlib import Path
from itertools import combinations,combinations_with_replacement
import kickmix,sym,numpy as np
N=16384
s=str(kickmix.Circuit.from_file('compact36.kmb')).splitlines()[23:]
cuts=[11034,11156,11174,11196,11209,11224,11238,11248,11258,11271,11295,11351,11352,11839,11842,11847,11875,11894,11917,11941,11942,11947,11952,12345,12346,12357,12363,12367,12369,12691,12694,12939,13012]
assert s[8702]=='CCZ q9 q15 q21 if b534'
def sample(n):
 if not n:return sym.State()
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 t=sym.State()
 x=np.random.default_rng(548).integers(1,3133453,n,dtype='u4');x[:n//2]=np.arange(1,n//2+1)
 t.q=[sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little')) for j in range(22)]+[{} for j in range(14)]
 return t
def base(t):
 t.apply(s[:8702])
 return sym.mul(sym.mul(t.q[9],t.q[15]),t.q[21])
def col(v):
 return None if any(v) else v.get(frozenset(),0)
Q={}; L=[]
def reduce(x,c=0):
 while x:
  z=Q.get(x.bit_length())
  if z is None:break
  a,b=z;x^=a;c^=b
 return x,c
t=sample(N);f=col(base(t));assert f is not None
states=[]; local=None
for k in cuts:
 t.apply(s[t.clock:k]);X=[col(q) for q in t.q]+[sym.ALL]
 if k==11034:local=[X[j] for j in [35,16,34,21,18,1,27,7,9]]
 for a,b in combinations_with_replacement(range(37),2):
  if X[a] is None or X[b] is None:continue
  v,c=reduce(X[a]&X[b],1<<len(L))
  if v:Q[v.bit_length()]=v,c;L.append((k,a,b))
 # BDD push nesting is separately checked in the trace below.
 r,m=reduce(f);states.append((k,len(Q),r==0))
 print(states[-1],flush=True)
r,m=reduce(f)
labels=[p for j,p in enumerate(L) if m>>j&1] if r==0 else []
out=dict(cuts=states,rank=len(Q),samples=N,match=not r,labels=labels)
if labels:
 sym.N=3133452;sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
 t=sample(0); F=col(base(t)); assert F is not None
 bad=0
 for k,a,b in labels:
  t.apply(s[t.clock:k]);X=[col(q) for q in t.q]+[sym.ALL]
  if X[a] is None or X[b] is None:bad+=1
  else:F^=X[a]&X[b]
 out.update(full_residual=F.bit_count(),non_data_cols=bad,full_certificate=(not bad and not F))
for tag,xs in [('d3_eight',local[:8]),('d3_with_restored_q9',local)]:
 assert all(x is not None for x in xs)
 for a,b,c in combinations(xs,3):
  v,_=reduce(a&b&c)
  if v:Q[v.bit_length()]=v,0
 vv,_=reduce(f)
 info=dict(rank=len(Q),match=not vv)
 if vv:
  h=1<<(vv.bit_length()-1)
  for k,(a,b) in sorted(Q.items()):
   if (a&h).bit_count()&1:h^=1<<(k-1)
  assert (h&f).bit_count()&1 and all(not ((h&a).bit_count()&1) for a,b in Q.values())
  info['dual_positions']=[i for i in range(N) if h>>i&1]
 out[tag]=info
 print(tag,info['rank'],info['match'],len(info.get('dual_positions',[])),flush=True)
Path('endgame_parent_33cut.json').write_text(json.dumps(out,indent=2)+'\n')

