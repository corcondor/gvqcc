"""Upper-only 3-AND lower bound on the fully verified csa5 merger."""
from pathlib import Path
import hashlib, itertools, json, subprocess
import kickmix, numpy as np
from native_kmb import NativeKMB
from sym import State, N
from synth5 import add, solve, basis, bx
root=Path(__file__).resolve().parent
path=str(root/'csa5_merged36.kmb')
assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='f5f462889794905dc385d7c46a7f7b74b3275da1f98440b7b022dfdfd2facf1f'
c=NativeKMB.read(path); lo,hi=15957,16073
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
S=State();S.apply(rows[:lo]); U=sorted({w for o in c.ops[lo:hi] for w in o.wires})
assert U==[2,4,5,7,8,9,12,15,16,19,20,23,24,26,33,34,35]
assert all(not m for i in U for m in S.q[i])
D=np.zeros(N,dtype=np.uint32)
for k,i in enumerate(U):
 v=S.q[i].get(frozenset(),0).to_bytes((N+7)//8,'little')
 D|=np.unpackbits(np.frombuffer(v,dtype=np.uint8),count=N,bitorder='little').astype(np.uint32)<<k
w=np.unique(D); assert len(w)==11520
O=(1<<len(w))-1;q={i:int.from_bytes(np.packbits((w>>k)&1,bitorder='little').tobytes(),'little') for k,i in enumerate(U)}
initial=q.copy(); tagged={i:0 for i in U}; upper=[]; lower=[]
for t,o in enumerate(c.ops[lo:hi],lo):
 g=o.raw;x=o.wires
 if g==49:
  assert not tagged[x[0]] and not tagged[x[1]]
  value=q[x[0]]&q[x[1]]
  if t in (15972,16011,16050):
   tagged[x[-1]]^=1<<len(upper); upper.append(value)
  else:lower.append(value)
  q[x[-1]]^=value
 elif g==33:q[x[-1]]^=q[x[0]]; tagged[x[-1]]^=tagged[x[0]]
 elif g==17:q[x[0]]^=O
 elif g==80:q[x[0]]=0;tagged[x[0]]=0
 elif g==160:pass
 else:raise ValueError(g)
assert len(upper)==3 and len(lower)==6
assert tagged[24]==7 and not any(v for i,v in tagged.items() if i!=24)
target=bx(upper)
chosen=[2,4,5,8,9,12,16,19,20,24,26,33,34,35]
S0=[O]+[initial[i] for i in chosen]+lower
A=basis(S0);assert len(A)==21
pairs=list(itertools.combinations(range(20),2));M={};ker=[]
for k,(i,j) in enumerate(pairs):
 z=solve(A,S0[i+1]&S0[j+1],True)
 m=solve(M,z)
 if m is None:add(M,z,1<<k)
 else:ker.append(m^(1<<k))
assert len(M)==172 and len(ker)==18
p=solve(M,solve(A,target,True));assert p is not None
def mat(coeff):
 a=[0]*20
 for k,(i,j) in enumerate(pairs):
  if coeff>>k&1:a[i]^=1<<j;a[j]^=1<<i
 return a
table=[mat(p)]+[mat(r) for r in ker]
inp='20 18 '+ ' '.join(str(x) for a in table for x in a)
out=subprocess.run([str(root/'polar')],input=inp,capture_output=True,text=True,check=True).stdout.splitlines()
hist={i:n for i,n in enumerate(map(int,out[0].split())) if n}
best=list(map(int,out[1].split()))
assert hist=={6:1,8:99,10:3238,12:43466,14:162620,16:52720}
assert best==[52224,786752,0,0,1043808,847312,1043762,204832,257138,0,1042801,992625,0,1035760,992625,992625,847312,847312,257138,257138]
def rank(X):return len(basis(X))
lattice=[(262208,[23,32,256,512,4096,4219975,32768,4259840]),(262210,[23,32,256,512,4096,25671,32768,65536]),(262210,[32,256,535,4096,3153920,3163216,32768,65536]),(262210,[32,256,535,4096,1056770,1066066,32768,65536]),(262210,[32,256,535,4096,2105367,2114631,32768,65536]),(139329,[6291458,32,256,6291989,4096,4219984,32768,4259840])]
raw=[int(x)|sum(((v>>j)&1)<<(len(U)+i) for i,v in enumerate(lower)) for j,x in enumerate(w)]
decode={x:j for j,x in enumerate(raw)};assert len(decode)==len(w)
pick=[U.index(i) for i in chosen]+list(range(17,23))
def to_affine(x,constant=1):return constant|sum(((x>>q)&1)<<(j+1) for j,q in enumerate(pick))
lrows=[];flat_ranks=[]
for x,axes in lattice:
 pts=[x]
 for v in axes:pts += [r^v for r in pts]
 assert len(set(pts))==256 and all(r in decode for r in pts)
 z=[(target>>decode[r])&1 for r in pts]
 polar=[sum((z[0]^z[1<<i]^z[1<<j]^z[(1<<i)^(1<<j)])<<j for j in range(8)) for i in range(8)]
 # Confirm the actual function on the legal flat is quadratic, not just its 2-jet.
 affine=z[0]; terms=[(0,affine)]+[(1<<i,affine^z[1<<i]) for i in range(8)]+[((1<<i)|(1<<j),(polar[i]>>j)&1) for i in range(8) for j in range(i+1,8)]
 assert all(v==bx(c for m,c in terms if (m&i)==m) for i,v in enumerate(z))
 flat_ranks.append(rank(polar));lrows.extend([(to_affine(x),1)]+[(to_affine(v,0),0) for v in axes])
assert flat_ranks==[4]*6
idx={}; 
for row,rhs in lrows:
 while row:
  k=row.bit_length()-1
  if k not in idx:idx[k]=(row,rhs); break
  q,b=idx[k]; row^=q;rhs^=b
 else:assert not rhs
assert len(idx)==15
free=[i for i in range(21) if i not in idx]
cands=[]
for word in range(1<<len(free)):
 w0=sum((word>>j&1)<<i for j,i in enumerate(free))
 for j,(row,rhs) in sorted(idx.items()):
  w0|=(rhs^((row&w0).bit_count()&1))<<j
 cands.append(w0)
assert len(cands)==64 and 1 in cands
sizes=[]
for l in cands:
 if l==1:continue
 zero=O^bx(q for i,q in enumerate(S0) if l>>i&1)
 b=basis([q&zero for q in S0]);assert solve(b,target&zero) is None
 sizes.append(zero.bit_count())
assert min(sizes)==2432 and max(sizes)==7040
# A rank-6 alternating matrix broken into three rank-2 summands has all
# summand columns in its 6-space. Count unordered triples inside that space.
B={}; C=[x for x in best if add(B,x,0)];assert len(C)==6
vv=[0]
for x in C:vv += [x^r for r in vv]
def ext(x,y):
 return bx(1<<k for k,(i,j) in enumerate(pairs) if (((x>>i)&1)*((y>>j)&1))^(((x>>j)&1)*((y>>i)&1)))
f=bx(1<<k for k,(i,j) in enumerate(pairs) if best[i]>>j&1)
planes=sorted({ext(vv[i],vv[j]) for i,j in itertools.combinations(range(1,64),2) if j<i^j})
assert len(planes)==651
known=set(planes)
cnt=sum(1 for a,b in itertools.combinations(planes,2) if b<(f^a^b) and (f^a^b) in known)
assert cnt==1120
print(json.dumps(dict(window=[lo,hi],words=len(raw),affine_rank=len(A),quadratic_quotient_rank=len(M),kernel_dim=len(ker),polar_ranks=hist,unique_rank_six_rows=best,flat_ranks=flat_ranks,flat_constraint_rank=len(idx),serial_affine_factors_excluded=len(sizes),serial_zero_set_size=[min(sizes),max(sizes)],exact_minimum_upper_ANDs=3,three_product_planes=cnt),indent=2))

