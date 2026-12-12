"""Check [9313,9561) in early36. Usage: python extract_contract.py early36.kmb path/to/base"""
import sys, pathlib, hashlib, json, kickmix
sys.path.insert(0, sys.argv[2] if len(sys.argv)>2 else '../base')
from sym import N, ALL, State, add, mul, scalar
path=sys.argv[1] if len(sys.argv)>1 else '../early36.kmb'
digest=hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()
assert digest=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
actual=State()
actual.apply(rows[:9313])
assert all(not k for f in actual.q for k in f)
assert all(not actual.q[i] for i in (9,14,15,30))
q=[f.get(frozenset(),0) for f in actual.q]
# Write the input shear explicitly rather than copying the parent's row assignments.
h,e,g=q[19],q[2],q[11]
m=h^e
a=[q[35]^h,q[16],q[34],q[21],q[18],q[1],q[27],ALL]
y=[q[i]^a[j+1]^m for j,i in enumerate((29,25,31,22,32,0))]+[q[3]^m^ALL,q[4]^e]
c=[q[24]^a[0]^m]
def row(c,y):
 z=[]
 for i in range(8):
  z.append(y[i]^c[i])
  c.append(c[i]^((a[i]^c[i])&z[i]))
 return z
z=row(c,y)
n=e^g
d=[z[0]^a[0]^n]
v=[z[i]^a[i]^n for i in range(1,8)]+[h^c[8]^g]
u=row(d,v)
# Only the combined carry information is used for updating data.
w=[c[i+1]^d[i] for i in range(8)]
data=[y[i+1]^a[i+1]^n^w[i] for i in range(7)]+[h^g^w[7]]
assert data==u
for i,x in zip((25,31,22,32,0,3,4,19),data):q[i]=x
q[24]=ALL^c[0]^e
q[29]=ALL^d[0]
q[35]=a[0]^d[0]
q[2]=e^d[8]
phase={}
def term(j,v):
 global phase
 phase=add(phase,mul(actual.bits[f'b{j}'],scalar(v)))
# b_(431+i) is the phase of c_(i+1); b_(423+i) that of d_i, i>=1.
# For i=7 there is no b438 phase of c8 in this region.
for i in range(7):
 term(431+i,w[i])
 term(431+i,d[i])
for i in range(1,8):term(423+i,d[i])
actual.apply(rows[9313:9561],True)
assert len(set(actual.hmr))==len(actual.hmr)==14
assert not (set(actual.hmr)&set(' '.join(rows[9561:]).split()))
assert actual.q==[scalar(x) for x in q]
assert not add(actual.sign,phase)
assert not actual.rot
print(json.dumps(dict(sha256=digest, interval=[9313,9561],end_exclusive=True, inputs=N,
 prior_phase_bits=list(range(424,438)),new_measurements=actual.hmr, fresh_HMR_in_residual=0,
 nonzero_phase_coefficients=len(phase),exit_sign_mismatches=0,qubit_mismatches=0,restored=[9,14,15,30],
 live_measured_bits=[],status='PASS'),indent=2))
