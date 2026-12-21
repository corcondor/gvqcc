"""Match the exact evaluation, both salts and on-disk candidate by SHA."""
from pathlib import Path
import sys,json
from exact import ensure,sha,digest
BASE=240576774.17715952
def main():
 folder=Path(sys.argv[1]);out=Path(sys.argv[2])
 info=json.loads((out/'exact.json').read_text())
 ident=digest(folder)
 ensure(ident==info['submission_sha256'] and info['status']=='PASS','exact result does not match')
 for r in info['banks']:
  ensure(sha(folder/f"angle_k_{r['bank']}.kmb")==r['sha256'],'changed bank')
 scores={};paid={};shots=0
 for salt in ('default','notebook-verification'):
  a=json.loads((out/(salt+'.json')).read_text())
  ensure(a['status']=='PASS'and a['submission_sha256']==ident,'verification failed or wrong digest')
  ensure(a['verified_shots']==78016 and a['num_circuits']==15 and a['batch_size']==5 and a['brot']==7,'wrong test size')
  ensure(a['num_ops']==info['num_ops'] and a['reaction_depth']==info['reaction_depth'],'cost metadata')
  ensure(a['resources']['angles_qubits']==info['max_angle_width']<=128 and a['num_qubits']<=405,'width')
  scores[salt]=a['score'];paid[salt]=a['resources']['angles_toffoli_per_pass']
  shots+=a['verified_shots']
 expect=info['decimal_paid']
 print(json.dumps(dict(status='PASS',submission_sha256=ident,verified_shots=shots,transitions=info['transitions'],
   paid_expected=expect,paid_observed=paid,score=scores,all_lower=expect<3127 and max(scores.values())<BASE and max(paid.values())<3127),indent=2))
if __name__=='__main__':main()
