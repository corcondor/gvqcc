"""Exact classical probabilities for both binaries, plus salted public measurements."""
from expected import count
from inv_guard import NativeKMB,audit
from pathlib import Path
from hashlib import sha256
import json,math
def collect(file,parent=False):
 z=count(file)
 k=NativeKMB.read(file)
 b,g,*_=audit(k)
 assert z['sha256']==sha256(Path(file).read_bytes()).hexdigest()
 stop=19206 if parent else 18961+425
 z['window']={n:sum(b.prob(g[i])for i in range(18961,stop)if k.ops[i].raw&127==t)
              for t,n in [(49,'ccx'),(48,'ccz'),(50,'cswap'),(80,'hmr')]}
 z['window']['paid']=sum(z['window'][n]for n in ('ccx','ccz','cswap'))
 assert z['qubits']==36 and z['mean_rot']==33 and z['mean_T']==5.5
 assert z['mean_paid']==(1426.5625 if parent else 1426.3125)
 assert z['window']['paid']==(13.25 if parent else 13)
 for salt in ['default','notebook']:
  r=json.loads(Path(('base/parent_' if parent else '')+salt+'64.json').read_text())
  assert r['status']=='PASS' and r['verified_shots']==64*3133452 and r['circuit_sha256']==z['sha256']
  assert r['rotation_count']==33 and r['num_qubits']==36 and r['worst_x']==716 and r['worst_error_over_tolerance']==0.9985689384124458
  assert r['rotation_eps']==3.034714522048628e-13
  z[salt+'_measured']=r['score']
  z['reaction_depth']=r['reaction_depth']
  assert r['num_ops']==z['num_ops']
 z['expected_cost']=36*(z['paid_plus_T_over_4']+(0.56*math.log2(1/r['rotation_eps'])+5.3)*33/4)
 return z
p=collect('joined_merged36.kmb',True)
r=collect('flex36.kmb')
assert p['expected_cost']-r['expected_cost']==9
print(json.dumps(dict(parent=p,adopted=r,delta={k:r[k]-p[k]for k in r if isinstance(r[k],(int,float))}),indent=2))
