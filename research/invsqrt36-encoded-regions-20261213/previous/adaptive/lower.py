"""Construct or verify a witness against a single CCZ over the w2-deletion space.
Usage: python lower.py early36.kmb witness.json path/to/base [--verify]
"""
from paired_emit import *
from itertools import combinations
import numpy as np,subprocess,struct,math
parent=sys.argv[1] if len(sys.argv)>1 else '../early36.kmb'
out=pathlib.Path(sys.argv[2] if len(sys.argv)>2 else 'witness.json')
p=pathlib.Path(parent)
assert hashlib.sha256(p.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
raw=str(kickmix.Circuit.from_file(str(p))).splitlines()[23:]
v=generate(raw)
st=sym.State()
st.apply(raw[:9313]+v[:v.index('HMR q9 b2214')])
assert all(not m for c in st.q for m in c)
q=[f.get(frozenset(),0) for f in st.q]
# Give the hypothetical one-CCZ solver all unmodified d4,...,d8
# simultaneously in addition to all lines still available after the HMR.
def extra_d():
 predecessor=q[30]
 for a,t in zip([q[k] for k in (21,18,1,27)]+[sym.ALL],(32,0,3,4,19)):
  predecessor^=(a^predecessor)&(q[t]^predecessor)
  yield predecessor
V=[sym.ALL]+q[:9]+q[10:]+list(extra_d())
def project(ids):
 return [int.from_bytes(np.packbits(np.unpackbits(np.frombuffer(x.to_bytes((sym.N+7)//8,'little'),dtype=np.uint8),bitorder='little')[ids],bitorder='little'),'little') for x in V+[q[9]]]
if '--verify' not in sys.argv:
 ids=np.random.default_rng(7331).choice(sym.N,16384,replace=False)
 A=project(ids)
 stream=struct.pack('<ii',len(ids),len(V)-1)+b''.join(x.to_bytes(len(ids)//8,'little') for x in A)
 rank,pivot,*mask=map(int,subprocess.check_output(['./dual'],input=stream).split())
 assert pivot>=0
 rec=dict(parent_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),at='just before HMR q9 b2214 in the paired candidate',
  target='w2=c3 XOR d2 on q9',wires='35 remaining qubits plus d4,d5,d6,d7,d8',
  sample_size=len(ids),sample_cubic_rank=rank,sample_augmented_rank=rank+1,
  witness_size=len(mask),parity_witness_inputs=[int(ids[j])+1 for j in mask])
 out.write_text(json.dumps(rec,indent=1)+'\n')
rec=json.loads(out.read_text())
ids=np.asarray(rec['parity_witness_inputs'])-1
assert min(ids)>=0 and max(ids)<sym.N and len(set(ids))==len(ids)
U=project(ids);t=U.pop()
assert t.bit_count()%2
count=0
for i,x in enumerate(U):
 for j in range(i,len(U)):
  if i==j and i>0:continue
  y=x&U[j]
  for k in range(j,len(U)):
   if k==j and j>0:continue
   assert not (y&U[k]).bit_count()%2
   count+=1
assert count==sum(math.comb(len(V)-1,i) for i in range(4))
print('PASS',len(ids),'inputs;',count,'monomials annihilated, target parity = 1')
