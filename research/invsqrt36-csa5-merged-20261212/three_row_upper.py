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
A=[O]+[q[i] for i in used];mask=[0]*36
high=[];low=[]; target=0
for i,o in enumerate(window,lo):
 g=o.raw;w=o.wires
 if g==49:
  assert not (mask[w[0]] or mask[w[1]])
  value=q[w[0]]&q[w[1]]
  if i in (15976,16015,16054):
   mask[w[-1]]^=1<<len(high);high.extend([q[w[0]],q[w[1]]]);target^=value
  else:
   A.append(value);low.append(i)
  q[w[-1]]^=value
 elif g==33:q[w[-1]]^=q[w[0]];mask[w[-1]]^=mask[w[0]]
 elif g==17:q[w[0]]^=O
 elif g==80:q[w[0]]=0;mask[w[0]]=0
 elif g==160:pass
 else:raise ValueError(g)
assert not any(mask[i] for i in used if i!=24) and mask[24]==21
def ind(X):
 b={};return [u for u in X if add(b,u,0)]
A=ind(A)
H=ind([O]+high)[1:]
B=basis(A); d=len(H)
values=[0]
for h in H:values += [a^h for a in values]
Y=solve(B,target,True)
print(json.dumps(dict(window=[lo,hi],wires=used,words=n,base_rank=len(A),factor_rank=d,lower_indices=low,upper_indices=[15976,16015,16054],tot_upper=len(high)//2)),flush=True)
P=[[solve(B,L&w,True) for w in A] for L in values]
tries=0; ok=[]
for i,j in combinations(range(1,len(values)),2):
 if j>=i^j:continue
 tries+=1
 G={}
 for k,t in enumerate(P[i]+P[j]):add(G,t,1<<k)
 m=solve(G,Y)
 if m is not None:ok.append((i,j,m))
out=dict(pairs_tried=tries,two_products=len(ok),first=ok[:10])
print(json.dumps(out),flush=True)
with open('three_row_upper.json','w') as f:json.dump(out,f,indent=2)

