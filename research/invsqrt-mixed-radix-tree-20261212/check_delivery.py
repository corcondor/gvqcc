"""Verify saved results without launching the expensive 64-shot rerun."""
from pathlib import Path
from hashlib import sha256
import math
import csv
import json

def read(f):
    return json.loads(Path(f).read_text())

def rows(name):
    with open('results/'+name+'.csv') as f:
        return list(csv.DictReader(f))

def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    raw=rows('circuits')
    assert len(raw)==len({r['sha256'] for r in raw})
    for r in raw:
        d=read('receipts/'+r['trial']+'.json')
        assert r['status']==d['status']
        if r['status']=='FAIL':
            assert r['failure']==d['error']
            continue
        assert d['circuit_sha256']==r['sha256'] and d['verified_shots']==3133452
        assert d['num_qubits']==34 and d['t_count']==1
        assert d['rotation_count']==int(r['rotations']) and d['toffoli_count']==int(r['paid'])
        price=34*(d['toffoli_count']+(1+d['rotation_count']*(.56*math.log2(1/d['rotation_eps'])+5.3))/4)
        assert abs(price-float(r['score']))<1e-8 and d['score']==float(r['score'])
    winner=read('receipts/dp54.json')
    assert winner['circuit_sha256']==sha256(Path('invsqrt.kmb').read_bytes()).hexdigest()
    assert min(float(r['score']) for r in raw if r['score'])==winner['score']
    audit=read('verification/audit.json')
    assert audit['sha256']==winner['circuit_sha256']
    assert audit['phase_sha256']==read('winner.plan.json')['summary']['expected_phase_sha256']
    assert audit['restored_inputs']==audit['zero_scratch']==3133452
    assert audit['worst_error_over_tolerance']==winner['worst_error_over_tolerance']
    assert math.isclose(math.pi*audit['min_margin_turns']/winner['rotation_count'],winner['rotation_eps'],rel_tol=1e-15)
    for salt in ('default','notebook'):
        result=read('verification/'+salt+'.json')
        assert result['verified_shots']==200540928
        assert result['status']=='PASS'
        for field in ('circuit_sha256','score','num_qubits','toffoli_count','rotation_count','worst_x','worst_error_over_tolerance','rotation_eps'):
            assert result[field]==winner[field]
    for family,total,correct in [('orders',220,81),('orders67',1716,891)]:
        pool=rows(family+'_exact')[:total]
        assert len({r['rad'] for r in pool})==total
        assert sum(int(r['violations'])==0 for r in pool)==correct
    print('OK',len(raw),'circuit reports, both 64-shot salts, all 1936 digit orders and the selected KMB.')
if __name__=='__main__':
    main()
