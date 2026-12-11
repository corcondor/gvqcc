"""Manifest of gate-level comparisons. Failures retain the tested input and file SHA."""
import json
import csv
import math
from pathlib import Path
from hashlib import sha256

def read(name):
    return json.loads(Path(name).read_text())

def row(file):
    tag=file.stem
    parts=tag.split('_')
    model=parts[0]
    reserve=''
    dp=model in ('dp54','dp54raw','dp6')
    folded=parts[-1]=='fold' or tag in ('dp54','dp6')
    if dp:
        model='order'
        reserve='6' if tag=='dp6' else '5.4'
    elif len(parts)>1 and parts[1]!='fold':
        reserve=parts[1]
    plan=read('cache/'+model+'_'+reserve+'.plan.json') if reserve else None
    source=read('cache/'+model+'.build.json')
    rad,sk,edge,drop,mode=source['case']
    circuit=Path('cache/'+tag+'.kmb')
    sig=sha256(circuit.read_bytes()).hexdigest()
    receipt=read(file)
    ok=receipt['status']=='PASS'
    if ok:
        assert receipt['circuit_sha256']==sig
        assert receipt['verified_shots']==3133452
        assert receipt['num_qubits']==34
        assert receipt['t_count']==1
    if plan:
        assert plan['base_sha256']==source['sha256']
        assert abs(plan['summary']['max_ratio_after']-receipt['worst_error_over_tolerance'])<1e-14
    def num(k):
        return int(receipt[k]) if ok else ''
    return dict(trial=tag,radices=rad,skip=sk,edge=edge,drop=drop,fit_mode=mode,
                reserve_1e12=reserve,branch_charts=plan['summary']['chart_count'] if plan else 0,
                depth=plan['summary']['depth'] if plan else 0,
                folded=int(folded),reordered=int(dp),status=receipt['status'],
                rotations=num('rotation_count'),paid=num('toffoli_count'),
                score=receipt.get('score',''),worst_ratio=receipt.get('worst_error_over_tolerance',''),
                worst_x=receipt.get('worst_x',''),failure=receipt.get('error',''),sha256=sig)

if __name__=='__main__':
    rows=sorted([row(p) for p in Path('receipts').glob('*.json')],key=lambda r:r['score'] or math.inf)
    assert rows[0]['trial']=='dp54'
    assert len({r['sha256'] for r in rows})==len(rows)
    with open('results/circuits.csv','w') as out:
        writer=csv.DictWriter(out,rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(r['trial'],r['status'],r['score'],r['rotations'],r['paid'])
