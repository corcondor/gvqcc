"""Scoped q9 loan checks on the measured csa5_merged36 KMB."""
import json,hashlib
from pathlib import Path
from itertools import combinations
import kickmix,numpy as np
from sym import State,N
from native_kmb import NativeKMB
from synth5 import add,solve,basis
p=Path('csa5_merged36.kmb')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='f5f462889794905dc385d7c46a7f7b74b3275da1f98440b7b022dfdfd2facf1f'
c=NativeKMB.read(p); rows=str(kickmix.Circuit.from_file(str(p))).splitlines()[23:]
q0,q1,q2=9234,11034,11187
lives=[i for i in range(36) if all(i not in o.wires for o in c.ops[q0:q2])]
assert lives==[13,17,28] and all(9 not in o.wires for o in c.ops[q0:q1]) and 9 in c.ops[q1].wires
st=State();st.apply(rows[:q0]); B=st.q.copy()
st.apply(rows[q0:11022]); C=st.q.copy()
st.apply(rows[11022:q1]); D=st.q.copy()
coords=[35,16,34,21,18,1,27,7,9]
assert all(B[i]==D[i] for i in coords) and B[35]!=C[35]
assert all(not k for k in D[9])
st.apply(rows[q1:q2]); F=st.q.copy()
def zero(q):return q.get(frozenset(),0)
def values(X,x,slots):
 return sum((zero(X[i])>>(x-1)&1)<<k for k,i in enumerate(slots))
cases=[([13,17,28],[64,256,1024,4096,16384,65536]),([13,17],[1,4,16]),([13,28],[64,256,16384]),([17,28],[64,1024,16384])]
collisions=[]
for wires,xs in cases:
 aslots=[k for k in range(36) if k not in wires]
 record=[]
 for S in (B,F):
  names=[values(S,x,aslots) for x in xs]
  vals=[values(S,x,wires) for x in xs]
  assert len(set(names))==1 and len(set(vals))==len(xs)
  record.append(vals)
 collisions.append(dict(wires=wires,xs=xs,values_by_cut=record))
# Test a lower-degree instantaneous restore using every other wire.
rng=np.random.default_rng(671304)
xs=np.unique(np.concatenate([np.arange(1,4097),rng.integers(1,N+1,4096)]))
def pack(q):
 raw=zero(q).to_bytes((N+7)//8,'little')
 b=np.frombuffer(raw,dtype=np.uint8); ix=xs-1
 return int.from_bytes(np.packbits((b[ix//8]>>(ix%8))&1,bitorder='little').tobytes(),'little')
O=(1<<len(xs))-1
bb={}; panel=[O]+[pack(D[i]) for i in range(36) if i!=9]
L=[v for v in panel if add(bb,v,0)]
target=pack(D[9])
b={}; ledger=[]
for d in range(5):
 for f in combinations(L[1:],d):
  v=O
  for w in f:v&=w
  add(b,v,0)
 ok=solve(b,target) is not None
 ledger.append(dict(degree=d,rank=len(b),contains=ok))
 if ok:break
print(json.dumps(dict(parent=p.name,q9_loan=[q0,q1],spectator_interval=[q0,q2],q35_equal_at_11022=False,old_q9_and_eight_coordinates_equal=True,collisions=collisions,legal_zero_coin_test_count=len(xs),legal_zero_coin_affine_rank=len(L),degree_test=ledger),indent=2))

