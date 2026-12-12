"""Control probability audit and salted public cost comparison."""
from expected import count
from inv_guard import NativeKMB,audit
from pathlib import Path
from hashlib import sha256
import json,math,sys,collections
receipts={'flex36':'base/flex_','delay36':'','split36':'split_','orbit30_739':'orbit_','distant36':'far_','double36':'double_'}
def report(f):
 z=count(str(f))
 assert z['sha256']==sha256(f.read_bytes()).hexdigest()
 assert z['qubits']==36 and z['mean_rot']==33 and z['mean_T']==5.5 and z['cswap']==54
 z['expected_cost']=36*(z['paid_plus_T_over_4']+(0.56*math.log2(1/3.034714522048628e-13)+5.3)*33/4)
 if f.stem in receipts:
  k=NativeKMB.read(str(f));b,g,*_=audit(k)
  z['suffix']={n:sum(b.prob(g[i])for i in range(19386,len(g)-26)if k.ops[i].raw&127==t)
              for t,n in [(49,'ccx'),(48,'ccz'),(50,'cswap'),(80,'hmr')]}
  z['suffix']['paid']=sum(z['suffix'][n]for n in ('ccx','ccz','cswap'))
  assert z['suffix']['paid']==z['mean_paid']-1386.8125
 return z
def public(data):
 for key,prefix in receipts.items():
  z=data[key+'.kmb']
  for salt in ['default','notebook']:
   r=json.loads(Path(prefix+salt+'64.json').read_text())
   assert r['status']=='PASS' and r['verified_shots']==64*3133452 and r['circuit_sha256']==z['sha256']
   assert r['rotation_count']==33 and r['num_qubits']==36 and r['worst_x']==716 and r['worst_error_over_tolerance']==0.9985689384124458
   assert r['rotation_eps']==3.034714522048628e-13 and r['num_ops']==z['num_ops']
   z[salt+'_measured']=r['score']
   z['reaction_depth']=r['reaction_depth']
   z['max_paid']=r['max_toffoli_count']
 print(json.dumps({k:data[k+'.kmb']for k in receipts},indent=2))
if __name__=='__main__':
 if '--public' in sys.argv:public(json.loads(Path('all_costs.json').read_text()))
 else:
  Z={f.name:report(f)for f in sorted(Path('.').glob('*.kmb'))}
  assert Z['double36.kmb']['mean_paid']==min(z['mean_paid'] for z in Z.values())==1425.9375
  assert len(Z)==60
  print(json.dumps(Z,indent=2))
