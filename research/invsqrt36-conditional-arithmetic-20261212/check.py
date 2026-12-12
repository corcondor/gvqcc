from expected import count
from pathlib import Path
import json, math, hashlib
eps=None
for tag,name in [('rank_','rank36.kmb'),('','path36.kmb')]:
 r=count(name)
 for salt in ['default','notebook']:
  proof=json.loads(Path(tag+salt+'64.json').read_text())
  assert proof['status']=='PASS' and proof['verified_shots']==3133452*64
  assert proof['circuit_sha256']==r['sha256']==hashlib.sha256(Path(name).read_bytes()).hexdigest()
  assert proof['num_qubits']==36 and proof['rotation_count']==33 and proof['worst_x']==716
  assert proof['num_ops']==r['num_ops']
  if eps==None:eps=proof['rotation_eps']
  assert eps==proof['rotation_eps']
  print(name,salt,proof['toffoli_count'],proof['score'],proof['reaction_depth'])
 print('expectation',r,36*(r['paid_plus_T_over_4']+33*(0.56*math.log2(1/eps)+5.3)/4))
assert count('rank36.kmb')['mean_paid']==1429.75
assert count('late/plus.kmb')['mean_paid']==1427.75
assert count('path36.kmb')['mean_paid']==1427.6875
