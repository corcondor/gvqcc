"""Compare to the actual 3142 parent rather than the older fixed validation reference."""
from pathlib import Path
from check26 import M,verify
import json,sys

def read(folder, logs, tag):
    folder,logs=Path(folder),Path(logs)
    verify(folder, M[tag])
    exact=json.loads((logs/'exact.json').read_text())
    if exact['status']!='PASS' or exact['transitions']!=36570 or not exact['all_histories']:
        raise ValueError('coverage')
    for b in exact['banks']:
        if b['sha256']!=M[tag]["angle_k_%d.kmb"%b['bank']]:
            raise ValueError('bank digest')
    metrics={k:exact[k] for k in ('submission_sha256','num_ops','reaction_depth','decimal_paid','max_angle_width','hmr_per_pass')}
    for salt in ('default','notebook-verification'):
        data=json.loads((logs/(salt+'.json')).read_text())
        if data['status']!='PASS' or data['verified_shots']!=78016:
            raise ValueError('salt result')
        if not all(data[k]==metrics[k]for k in ('num_ops','reaction_depth','submission_sha256')):
            raise ValueError('salt for a different circuit')
        if data['resources']['angles_toffoli_per_pass']!=metrics['decimal_paid']:
            raise ValueError('paid')
        metrics['score_'+salt]=data['score']
    return metrics

if __name__=='__main__':
    if len(sys.argv)!=5:raise SystemExit('python compare26.py PARENT_PATH PARENT_LOGS CHILD_PATH CHILD_LOGS')
    p=read(sys.argv[1],sys.argv[2],'parent')
    c=read(sys.argv[3],sys.argv[4],'child')
    print(json.dumps(dict(parent=p,child=c,delta={k:c[k]-p[k]for k in c if k!='submission_sha256'}),indent=2))
