"""Validate KMB hashes, expected costs and salts. This reads receipts. For replay see verify.sh."""
from pathlib import Path
import json,math,sys
sys.path.insert(0,'base')
from expected import count
from verify_submission_invsqrt import rotation_t_count
def summarize():
 files={'base/csa5_merged36':'base/','base/csa_double36':'base/combo_', 'signals/dynamic36':'signals/dynamic_', 'compact/compact36':'compact/compact_','debt/extra37':None}
 r={}
 for name,p in files.items():
  k=count(name+'.kmb')
  bs={}
  if p:
   for salt in ['default','notebook']:
    d=json.loads(Path(p+salt+'64.json').read_text())
    assert d['status']=='PASS' and d['circuit_sha256']==k['sha256'] and d['verified_shots']==3133452*64
    assert d['num_ops']==k['num_ops'] and d['rotation_count']==k['mean_rot']==33 and d['num_qubits']==k['qubits']==36
    assert d['worst_error_over_tolerance']<1
    if not r:eps=d['rotation_eps']
    assert d['rotation_eps']==eps
    bs[salt]=d['score']
  k.update(expected_score=k['qubits']*(k['paid_plus_T_over_4']+k['mean_rot']*rotation_t_count(eps)/4),public_scores=bs)
  r[name]=k
 return r
if __name__=='__main__':print(json.dumps(summarize(),indent=2))
