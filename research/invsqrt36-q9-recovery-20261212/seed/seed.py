import sys, itertools
from pathlib import Path
sys.path.insert(0,str(next(q for p in Path(__file__).resolve().parents for q in (p,p/'longadder',p/'paper'/'longadder') if (q/'long.py').exists())))
from long import *
import numpy as np
assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
w=sym.State();u=0
R=np.r_[np.arange(256),np.random.default_rng(19893).choice(sym.N-256,16384-256,replace=False)+256]
one=(1<<len(R))-1
def read(a):
 assert all(not m for m in a)
 z=a.get(frozenset(),0)
 raw=np.frombuffer(z.to_bytes((sym.N+7)//8,'little'),dtype=np.uint8)
 return int.from_bytes(np.packbits(np.unpackbits(raw,bitorder='little')[R],bitorder='little'),'little')
class G:
 def __init__(self,vals=()):
  self.b={}
  for v in vals:self.add(v)
 def red(self,v):
  while v and (k:=v.bit_length()) in self.b:v^=self.b[k]
  return v
 def add(self,v):
  z=self.red(v)
  if z:self.b[z.bit_length()]=z
  return z
def test(base,Y):
 q=G(a&b for a,b in itertools.combinations_with_replacement(base,2))
 return [bool(q.red(y))for y in Y],len(q.b)
def span(y):
 A=[0]
 for z in y:A+=[v^z for v in A]
 return A

summary=[]
for a,b,seed,A,D,target,scratch,old in rows:
 w.apply(s[u:a]);u=a
 i=[i for i in range(a,b) if s[i].startswith('CCX')][0]
 v=w.fork();v.apply(s[a:i+1])
 p0=read(v.q[int(s[i].split()[-1][1:])])^read(w.q[seed])
 y=w.fork();y.apply(s[a:b])
 B={j:read(q) for j,q in enumerate(y.q)if q and j not in scratch+[seed]}
 anc=[read(w.q[seed]),p0]

 err,dim=test([one]+list(B.values()),span(anc)[1:])
 assert err==[False,True,True]
 B2={-1:sym.ALL,**{i:y.q[i][frozenset()]for i in B}}
 terms=list(itertools.combinations_with_replacement(B2,2))
 H={};mask=0
 for m,(j,k) in enumerate(terms):
  z=B[j] if j!=-1 else one
  z&=B[k] if k!=-1 else one
  bits=1<<m
  while z and (h:=z.bit_length())in H:
   q,d=H[h];z^=q;bits^=d
  if z:H[z.bit_length()]=z,bits
 z=anc[0]
 while z:
  q,d=H[z.bit_length()];z^=q;mask^=d
 corr=[list(term) for m,term in enumerate(terms) if mask>>m&1]
 z=w.q[seed][frozenset()]
 for j,k in corr:z^=B2[j]&B2[k]
 assert z==0,(a,z.bit_count())
 summary.append(dict(start=a,end=b,seed=seed,seed_terms=corr,seed_checked=sym.N,output_wire_count=len(B),free_rank=dim,
                     outside_quadratics=dict(seed=err[0],p0=err[1],p0_xor_seed=err[2])))
w.apply(s[u:17913]);M={i:read(x) for i,x in enumerate(w.q) if x};q7,q8,q14,q23=[M[j] for j in [7,8,14,23]]
controls=[5,6,8,10,11,12,20,26,31,33,35]
def fit(cs,T):
 V=[M[j] for j in cs];Y=[one]+V
 F=G(a&b for a,b in itertools.combinations_with_replacement(Y,2))
 def reduce(z):
  for k,v in sorted(F.b.items(),reverse=True):
   if z>>(k-1)&1:z^=v
  return z&((1<<128)-1)
 t=reduce(T)
 p=[[ [reduce(x&y&z) for z in V] for y in V ]for x in V]
 masks=[m for m in range(1,1<<len(V)) if m.bit_count()<=11]
 W=span(V)
 def lin(X,m):
  r=0
  while m:
   b=m&-m;r^=X[b.bit_length()-1];m^=b
  return r
 checked=0
 for a in masks:
  A=[[lin(y,a) for y in x] for x in p]
  for b in masks:
   if a>=b or a^b<b:continue
   checked+=1
   Z=[lin(y,b) for y in A]
   if not G(Z).red(t):
    c=span(Z).index(t)
    return [[j for k,j in enumerate(cs) if m>>k&1]for m in (a,b,c)]
 return checked
pairs=fit(controls,q23)
assert pairs==2047*2046//6
# q14 correction with q7 omitted. Solve for free phases and check on all inputs.
Q={k:w.q[k][frozenset()] for k in controls+[23,14]}
target=Q[14]^((Q[5]^Q[10])&(Q[5]^Q[33])&(Q[26]^Q[23]))
V={-1:sym.ALL,**{i:Q[i] for i in controls+[23]}}
terms=[(i,j) for i,j in itertools.combinations_with_replacement(V,2)]
H={};mask=0
for m,(i,j) in enumerate(terms):
 v=V[i]&V[j];b=1<<m
 while v and (k:=v.bit_length()) in H:
  q,d=H[k];v^=q;b^=d
 if v:H[v.bit_length()]=v,b
while target:
 v,b=H[target.bit_length()];target^=v;mask^=b
corr=[list(term) for m,term in enumerate(terms) if mask>>m&1]
print(json.dumps(dict(parent=SHA,restriction_size=len(R),seed_projection=summary,
                      omitted_wire=7,cut=17913,controls=controls,
                      q23_two_dimensional_spaces=pairs,q23_single_cubic_found=False,
                      q14_cubic_factors=[[5,10],[5,33],[26,23]],q14_identity_checked=sym.N,
                      q14_quadratic_terms=corr),indent=2))
