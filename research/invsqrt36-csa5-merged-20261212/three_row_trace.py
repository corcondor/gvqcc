from native_kmb import NativeKMB
from sym import State,N
from synth5 import add,solve,basis,bx
import kickmix,numpy as np,json
from itertools import combinations
path='joined_merged36.kmb'
C=NativeKMB.read(path)
lo,hi=15961,16077
window=C.ops[lo:hi]
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
S=State();S.apply(rows[:lo])
used=sorted({w for o in window for w in o.wires})
assert all(not m for i in used for m in S.q[i])
data=np.zeros(N,dtype=np.uint32)
for j,i in enumerate(used):
 bits=S.q[i].get(frozenset(),0).to_bytes((N+7)//8,'little')
 data|=np.unpackbits(np.frombuffer(bits,dtype=np.uint8),count=N,bitorder='little').astype(np.uint32)<<j
u,ix=np.unique(data,return_index=True)
n=len(u);O=(1<<n)-1
q=[None]*36
def pack(vec):return int.from_bytes(np.packbits(vec,bitorder='little').tobytes(),'little')
for j,k in enumerate(used):q[k]=pack((u>>j)&1)
before=q.copy(); prod=[]
for i,o in enumerate(window,lo):
 g=o.raw;w=o.wires
 if g==49:
  value=q[w[0]]&q[w[1]];prod.append(value);q[w[-1]]^=value
 elif g==33:q[w[-1]]^=q[w[0]]
 elif g==17:q[w[0]]^=O
 elif g==80:q[w[0]]=0
 elif g==160:pass
 else:raise ValueError(g)
def ind(X):
 b={};return [u for u in X if add(b,u,0)]
def qspace(X):
 n={};
 for i,a in enumerate(X):
  for b in X[i:]:add(n,a&b,0)
 return n
def intersect(T,D):
 m={}; out=[]
 for i,a in enumerate(T):
  r=solve(D,a,True)
  if (c:=solve(m,r)) is None:add(m,r,1<<i)
  else:out.append(a^bx(t for j,t in enumerate(T) if c>>j&1))
 return out
A=ind([O]+[before[i] for i in used]+prod[::3]);Y=ind(A+[q[i] for i in used]);W=ind(Y+prod)
from itertools import product
sol=[]
for f in range(1,1<<(len(W)-len(Y))):
 first=(f&-f).bit_length()-1; g=W[len(Y)+first]
 T=Y+[p^(g if f>>i&1 else 0) for i,p in enumerate(W[len(Y):]) if i!=first]
 h=[len(A)];a=A
 while True:
  a2=intersect(T,qspace(a))
  if len(a2)==len(a):break
  a=a2;h.append(len(a))
 sol.append(dict(plane=f,history=h,attains=len(a)==len(T)))
result=dict(window=[lo,hi],words=n,inputs_rank=len(A),data_outputs_added=len(Y)-len(A),
 total_directions_added=len(W)-len(A),plane_rows=sol)
with open('three_row_trace.json','w') as f:json.dump(result,f,indent=2)
print(json.dumps(result),flush=True)

def actual(T, initial):
 a=initial[:];M=basis(T);trail=[]
 while len(a)<len(T):
  current=basis(a)
  # First factors formed from one or two available basis columns.
  candidates=[(1<<i,a[i]) for i in range(1,len(a))]
  candidates += [(1<<i|1<<j,a[i]^a[j]) for i,j in combinations(range(1,len(a)),2)]
  hit=None
  for mask,L in candidates:
   D={}
   for j,R in enumerate(a):
    t=solve(M,L&R,True);c=solve(D,t)
    if c is None:add(D,t,1<<j);continue
    b=(1<<j)^c; prod=L&bx(x for k,x in enumerate(a) if b>>k&1)
    if solve(current,prod) is None:
     hit=(mask,b,prod);break
   if hit:break
  if hit is None:return a,trail
  mask,b,prod=hit;trail.append([mask,b]);a.append(prod)
 return a,trail
for rec in sol:
 if not rec['attains']:continue
 f=rec['plane'];first=(f&-f).bit_length()-1;g=W[len(Y)+first]
 T=Y+[p^(g if f>>i&1 else 0) for i,p in enumerate(W[len(Y):]) if i!=first]
 a,trail=actual(T,A); rec['actual_rank_sparse_first_factor']=len(a); rec['product_masks']=trail
 print(json.dumps(rec),flush=True)
with open('three_row_trace.json','w') as f:json.dump(result,f,indent=2)

