"""Rank actual ZIPs by measured score, with separate labels for the XOR requirement."""
from pathlib import Path
import hashlib, io, json, math, sys, zipfile
import numpy as np

FILES = {'W15':'Chemistry_3012_W15_128Q.zip','A9':'Chemistry_3013_A9_128Q.zip',
         'W15R':'Chemistry_3012_W15R_128Q.zip','A9R2':'Chemistry_3013_A9R2_128Q.zip'}
ROOT = Path(__file__).resolve().parent

def sha(x):
    return hashlib.sha256(x).hexdigest()

def rank(records):
    ranking=[]
    arrays={}
    banks={}
    for name, filename in FILES.items():
        path = ROOT/filename
        v = json.loads((records/(name+'_summary.json')).read_bytes())
        assert v['angle_width']==128 and v['transitions']==36570 and v['all_histories']
        assert v['specified_transitions_status']==v['default_status']==v['notebook_status']=='PASS'
        assert v['verified_shots_per_salt']==78016
        assert v['paid']==sum(v['paid_by_bank'])
        with zipfile.ZipFile(path) as z:
            required=[f'angle_k_{k}.kmb' for k in range(15)]+['submission.npz']
            assert sorted(z.namelist())==sorted(required)
            a=z.read('submission.npz')
            assert sha(a)==v['npz_sha256']
            arrays[name]=dict(np.load(io.BytesIO(a),allow_pickle=False))
            banks[name]=[sha(z.read(n)) for n in required[:-1]]
            exact=json.loads((records/(name+'_exact.json')).read_bytes())
            assert banks[name]==[b['sha256'] for b in exact['banks']]
        for salt in ('default','notebook'):
            m = json.loads((records/(name+'_'+salt+'.json')).read_bytes())
            assert m['status']=='PASS' and m['verified_shots']==78016
            assert m['score']==v['score'] and m['submission_sha256']==v['submission_sha256']
        entry=dict(name=name,file=filename,zip_sha256=sha(path.read_bytes()),
                   submission_sha256=v['submission_sha256'],score=v['score'],paid=v['paid'],
                   angle_width=v['angle_width'],specified_transitions=v['specified_transitions_status'],
                   arbitrary_35_bit_xor=v['arbitrary_35_bit_xor'])
        if name in ('W15R','A9R2'):
            p=name.split('R')[0]
            assert banks[p]==banks[name]
            assert arrays[p].keys()==arrays[name].keys()
            change={k:float(np.max(abs(arrays[p][k]-arrays[name][k]))) for k in arrays[p]
                    if not np.array_equal(arrays[p][k],arrays[name][k])}
            assert set(change)=={'W','H2_I'}
            entry.update(parent=p,max_absolute_change=change)
        ranking.append(entry)
    ranking.sort(key=lambda x:(x['score'],x['paid']))
    diff = arrays['W15']['angle_words']!=arrays['A9']['angle_words']
    changed = [k for k in range(15) if banks['W15'][k]!=banks['A9'][k]]
    assert changed==[14] and not diff[:,:70].any()
    def best(rows):
        return next((x['name'] for x in rows),None)
    return dict(scope='All four included submissions, prescribed forward and reverse transitions',
                order=['score','paid'],lowest_cost=best(ranking),
                lowest_cost_at_most_3012_paid=best(x for x in ranking if x['paid']<=3012),
                lowest_cost_with_arbitrary_xor=best(x for x in ranking if x['arbitrary_35_bit_xor']=='PASS'),
                W15_vs_A9=dict(changed_banks=changed,changed_words=int(diff.sum()),
                                changed_addresses=int(diff.any(axis=1).sum())),ranking=ranking)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(rank(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'records'),indent=2))
