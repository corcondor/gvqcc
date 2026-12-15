import numpy as np
from itertools import combinations
import markerReplay as M
X=list(map(int,np.unique(np.r_[np.arange(1,2049),np.linspace(1,3133452,8192,dtype=int)])))
M.K=['']+M.read('child726.kmb')
M.K=[('Z '+w.split()[1]) if w.startswith('Z_POW ') else w for w in M.K]
want={12207:15,12209:15,12218:15,12220:15,12230:15,12235:15,12238:15,12242:18}
obs={}
for k,g,p,h,q,b in M.replay(X,0,12242):
 if k==12205: Q=tuple(q)
 if k in want:obs[k]=q[want[k]]
one=(1<<len(X))-1
def elim(d,x):
 while x and x.bit_length() in d:x^=d[x.bit_length()]
 return x
def span(vals):
 d={}
 for x in vals:
  x=elim(d,x)
  if x:d[x.bit_length()]=x
 return d
def quad(v):return span([one]+v+[a&b for a,b in combinations(v,2)])
local=[Q[i]for i in (8,9,10,14,15,18,28)]
for name,base in [('local',span([one]+local)),('local_quad',quad(local)),('all',span([one,*Q])),('all_quad',quad(list(Q)))]:
 print(name,len(base),[(k,elim(base,q).bit_count()) for k,q in obs.items()])
print('inputs',len(X))
rot=[obs[k] for k in [12209,12220,12235]]
basis=quad(list(Q))
import hashlib,json
from pathlib import Path
def lift(base,y):
 while y:
  p=y.bit_length()-1
  if p not in base:return p
  y^=base[p]
 raise ValueError("dependent")
basis={key-1:v for key,v in basis.items()}

# Construct a dual functional for every standard basis vector of observation space.
B=quad(list(Q));cert=[]
for j in range(3):
 # Solve B^T weight=0 and the three observation coordinates = e_j.
 rows=list(B.values())+rot
 d={}
 for k,row in enumerate(rows):
  rhs=int(k==len(rows)-3+j)
  while row:
   p=row.bit_length()-1
   if p not in d:d[p]=row,rhs;break
   old,b=d[p];row^=old;rhs^=b
  else: assert rhs==0
 w=0
 for p,(r,b) in sorted(d.items()):
  if ((r&w).bit_count()&1)!=b:w^=1<<p
 assert all(not ((w&r).bit_count()&1) for r in [one,*Q]+[a&b for a,b in combinations(Q,2)])
 assert [(w&r).bit_count()&1 for r in rot]==[int(i==j) for i in range(3)]
 cert.append([x for i,x in enumerate(X) if w>>i&1])
print("witness sizes",list(map(len,cert)))
Path('mio726_rotation_rank_witness.json').write_text(json.dumps(dict(sha256=hashlib.sha256(Path('child726.kmb').read_bytes()).hexdigest(),cut=12205,readouts=[12209,12220,12235],raw=0,witnesses=cert)))
