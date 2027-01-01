"""Cross-check one flat ANGLE submission and three records."""
import hashlib,json,sys,zipfile
from pathlib import Path
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def check(folder,prefix):
 p=Path(folder)
 fs=[p/f'angle_k_{k}.kmb' for k in range(15)]+[p/'submission.npz']
 assert set(p.iterdir())==set(fs)
 h=hashlib.sha256()
 for f in fs[:-1]:h.update(f.read_bytes())
 with zipfile.ZipFile(fs[-1]) as z:
  for key in ('U','W','H2_I','H1_I','Hsym_lower','tree_edges'):h.update(z.read(key+'.npy'))
 receipts=[json.loads(Path(str(prefix)+'_'+s+'.json').read_text()) for s in ('exact','default','notebook')]
 e,a,b=receipts
 assert all(z['status']=='PASS' and z['submission_sha256']==h.hexdigest() for z in receipts)
 assert e['npz_sha256']==sha(fs[-1])
 assert len(e['banks'])==15
 for i,d in enumerate(e['banks']):
  assert d['bank']==i and sha(fs[i])==d['sha256']
 assert e['transitions']==36570 and e['all_histories'] and e['max_angle_width']<=128
 for z in (a,b):
  assert z['verified_shots']==78016
  for key in ('reaction_depth','num_ops'):assert z[key]==e[key]
  assert z['resources']['angles_toffoli_per_pass']==e['decimal_paid']
  assert z['resources']['angles_qubits']==e['max_angle_width'] and z['score']==a['score']
 print(folder, e['submission_sha256'],e['decimal_paid'],a['score'],e['reaction_depth'],e['num_ops'],e['hmr_per_pass'],'PASS')
if __name__=='__main__':
 assert __debug__
 check(*sys.argv[1:])
