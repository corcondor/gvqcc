"""Check archived numbers, SHA and all compressed KMB. No simulation."""
import json,hashlib,subprocess
from pathlib import Path
root=Path(__file__).resolve().parent
def j(name):return json.loads((root/'records'/(name+'.json')).read_text())
panels=None
for tag,stage in [('', 'phase'),('lazy_', 'tower'),('wr_', 'wr')]:
    d=j(tag+'decoder')
    p=json.loads((root/'next/phase'/(stage+'_build.json')).read_text())
    k=d['full']
    assert d['phase']==p['sha256']
    assert sum(d['prefix_paid_by_step'].values())==d['prefix']['paid']
    assert 2*d['prefix']['paid']+p['paid']==k['paid']
    path=root/'next/root'/(k['file']+'.zst')
    with subprocess.Popen(['zstd','-dc',str(path)],stdout=subprocess.PIPE) as r:
        assert hashlib.file_digest(r.stdout,'sha256').hexdigest()==k['sha256'] and r.wait()==0
    for salt in ('default','notebook-verification'):
        t=j(tag+salt)
        assert t['circuit_sha256']==k['sha256'] and t['status']=='PASS'
        assert t['verified_shots']==102400 and t['value_errors']==t['phase_errors']==0
        assert t['num_qubits']==k['Q'] and t['toffoli_count']==k['paid']
        paid=sum(t['shot_operation_counts'].get(g,0) for g in ('CCX','CCZ','CSWAP'))
        assert paid==t['verified_shots']*k['paid']
    u=j(tag+'native')
    assert u['sha256']==k['sha256']
    samples=[z['input_sha256'] for z in u['tests']]
    if panels is None:panels=samples
    assert panels==samples and len(samples)==5
    for trial in u['tests']:
        for step in ('prefix','full'):
            r=trial[step]
            assert r['shots']==256 and r['executed_paid_per_shot']==d[step]['paid']
            assert all(v==0 for key,v in r.items() if key.endswith('errors') or key=='wrong_words')
    print(k['file'],k['sha256'],k['Q'],k['paid'])
v=j('wr_regression');w=j('wr_singles_raw')
assert v['sha256']==w['sha256']==k['sha256']
assert len(v['replays'])==4 and all(x['shots']==102400 for x in v['replays'])
assert v['forced']['shots']==631 and w['counts']['tested']==98280
assert len({x['seeds_sha256'] for x in v['replays']})==4
for row in v['replays']+[v['forced'],w['counts']]:
    assert not any(val for key,val in row.items() if key.endswith('errors'))
print('Archived KMB hashes, cost breakdowns, official and regression receipts agree.')
