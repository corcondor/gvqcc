"""Reproduce exact expected costs and authenticate receipts and reference files."""
from expected import count
import json,sys
from pathlib import Path
def validate():
 out={}
 for name,mean,ops in [('start',1431.5,34879),('compact',1431.5,21925),('invsqrt',1431,34864),('small',1431,21919),('small_noswap',1431,22027),('minimal',1431,34863),('forest',1447.75,34198)]:
  s=count('../'+name+'.kmb');out[name]=s
  assert s['mean_paid']==mean and s['mean_rot']==33 and s['mean_T']==5.5 and s['qubits']==36 and s['num_ops']==ops
  assert s['cswap']==(0 if name=='small_noswap' else 54)
 for f in Path('receipts').glob('*.json'):
  if f.name=="expected.json":continue
  j=json.loads(f.read_text())
  if 'circuit_sha256' not in j:continue
  assert j['status']=='PASS' and j['circuit_sha256'] in [z['sha256']for z in out.values()]
  assert j['verified_shots']==3133452*(64 if '64' in f.name else 1)
 return out
if __name__=='__main__':print(json.dumps(validate(),indent=2))
