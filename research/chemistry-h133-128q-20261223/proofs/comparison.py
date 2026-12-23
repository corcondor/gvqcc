"""Direct, like-for-like comparison to the re-run of PR #700, not the baseline in summarize.py."""
from pathlib import Path
import json,sys
from fractions import Fraction
base=Path(__file__).resolve().parents[1]
def read(path):
    return json.loads((base/path).read_text())
def view(path):
    r=read(path+'/exact.json')
    salts={}
    for name in ('default','notebook-verification'):
        t=read(path+'/'+name+'.json')
        assert t['status']==r['status']=='PASS'
        assert t['submission_sha256']==r['submission_sha256']
        assert t['verified_shots']==78016 and t['resources']['angles_qubits']==r['max_angle_width']==128
        assert t['num_qubits']==405
        salts[name]=dict(score=t['score'],sampled_paid=t['resources']['angles_toffoli_per_pass'])
    assert r['transitions']==36570 and r['all_histories'] and len(r['banks'])==15
    return dict(sha=r['submission_sha256'],exact=r['angles_toffoli_per_pass'],paid=r['decimal_paid'],
                max_cost=max(v['score'] for v in salts.values()),salts=salts,
                depth=r['reaction_depth'],ops=r['num_ops'],hmr=r['hmr_per_pass'])
a,b,c=map(view,('parent','checks','results'))
X,Y=map(read,('parent/exact.json','results/exact.json'))
for key in ('reference_sha256','table_sha256','npz_sha256'):assert X[key]==Y[key]
changed={}
for k,(x,y)in enumerate(zip(X['banks'],Y['banks'])):
    assert x['bank']==k==y['bank']
    if x!=y:
        changed[k]={'from':x['paid'],'to':y['paid'],'delta_paid':float(Fraction(y['paid'])-Fraction(x['paid'])),
                    'delta_ops':y['ops']-x['ops'],'delta_depth':y['depth']-x['depth']}
assert set(changed)=={0,1,5,7,11}
assert sum(z['delta_paid']for z in changed.values())==c['paid']-a['paid']==-4.25
assert read('proofs/audit.json')['max']==3079 and c['max_cost']<a['max_cost']
print(json.dumps(dict(PR700=a,bank0_only=b,final=c,changed=changed,
                      savings_max=a['max_cost']-c['max_cost'],
                      savings_by_salt={k:a['salts'][k]['score']-v['score']for k,v in c['salts'].items()}),indent=2))
