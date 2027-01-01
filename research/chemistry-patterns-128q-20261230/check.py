"""Check the 15 successful compilations, rejected points and the best ZIP."""
import json
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
from math import isclose

root = Path(__file__).resolve().parent


def read(path):
    return json.loads((root/path).read_text())


def report(key, tag):
    return read(f'records/{key}_{tag}.json')


if not __debug__:
    raise RuntimeError("Assertions are required")

keys = sorted(p.name[:-13] for p in (root/'records').glob('*_summary.json'))
assert len(keys)==15
for key in keys:
    r=report(key,'summary')
    assert r['specified_transitions_status']==r['arbitrary_35_bit_xor']=='PASS'
    assert r['default_status']==r['notebook_status']=='PASS'
    assert r['transitions']==36570 and r['all_histories'] and r['verified_shots_per_salt']==78016
    assert r['angle_width']==128 and r['num_qubits']==405 and r['hmr_per_pass']==1200
    assert r['paid']==sum(r['paid_by_bank']) and len(r['paid_by_bank'])==15
    m=r['metrics']
    assert m['error_1'] <= .02 and m['error_2'] <= .02
    assert m['Lambda']>49 and m['gap_in_domain'] and m['E_gap']>3.914898
    assert isclose(r['score'],405*(6341+2*r['paid'])*m['lambda_eff'],rel_tol=1e-13)
    print(key,r['paid'],r['score'])
    if key not in ('Main','BandsA','BridgeR3','Close','Deep2','Samebands','Samebridge'):
        continue
    a=report(key,'default')
    assert a==report(key,'notebook')
    e,d=report(key,'exact'),report(key,'domains')
    assert e['all_histories'] and d['all_histories'] and e['transitions']==36570
    assert e['status']==d['status']==a['status']=='PASS'
    assert all(v['submission_sha256']==r['submission_sha256'] for v in (a,d,e))
    assert a['verified_shots']==78016 and d['arbitrary_input_bits']==35
    assert len(d['banks'])==15 and all(b['valid_addresses_per_tag_shift']==[1219]*32 for b in d['banks'])
    plan=read('circuit/'+key+'.plan.json')
    assert [row['paid'] for row in plan]==r['paid_by_bank']
    assert r['paid']==a['resources']['angles_toffoli_per_pass']
    assert a['resources']['angles_qubits']==128 and a['num_qubits']==405
    assert a['score']==r['score']
    if key=='Main':
        assert r['paid']==4020 and r['paid_by_bank']==[268]*15
        cert=read('circuit/witnesses.json')
        for bank in plan:
            assert [j['pairs'] for j in bank['bands']]==[39,38,38,37,36]
            end=bank['bands'][-1]
            assert end['rank']==72 and cert[end['payload_sha256']][0]==end['step']
        with ZipFile(root/'Chemistry_C44_4020_128Q.zip') as z:
            assert len(z.namelist())==16
            assert sha256(z.read('submission.npz')).hexdigest()==r['npz_sha256']
            for k,b in enumerate(e['banks']):
                assert sha256(z.read(f'angle_k_{k}.kmb')).hexdigest()==b['sha256']==d['banks'][k]['sha256']
        series=sum((read('relax/'+s+'.json') for s in ('deeper','deep2','deep3')),[])
        selected=min((v for v in series if v['physical']),key=lambda v:v['metrics']['lambda_eff'])
        assert len(series)==62 and selected['sha256']==r['npz_sha256']
        for name,value in m.items():
            assert isclose(selected['metrics'][name],value,abs_tol=1e-10)
for key,runs in read('fit/pair.json').items():
    for j,run in enumerate(runs):
        assert run['salt']==('','notebook-verification')[j]
        copy=report(key[:-4],run['salt'] or 'default')
        assert isclose(copy.pop('diagnostic_cost_only'),run.pop('diagnostic_cost_only'),abs_tol=1e-7,rel_tol=0.)
        assert run==copy
        assert run['verified_shots']==78016 and run['status']=='REJECTED' and run['score'] is None
        assert run['metrics']['error_1']<.02<run['metrics']['error_2']
        assert run['resources']['angles_toffoli_per_pass']==3013
samples=[a for z in read('fit/samples.json') for a in z['data']]
samples.extend(v[2:] for v in read('fit/signs.json')['samples'])
assert len(samples)==1064 and all(v[1]>.02 for v in samples)
assert [sum(v[0]<=.02 and v[2]<cap for v in samples) for cap in (235e6,236e6)]==[214,711]
p=read('perm/summary.json')
assert p['total']==p['swaps']['count']+p['triangles']['count']==344708988
assert p['excluded']==p['swaps']['excluded']+p['triangles']['excluded']==163882360
for key,paid in [('Samebands',4125),('Samebridge',4035),('Main',4020)]:
    r=report(key,'summary')
    assert r['paid']==paid
    for field in ['npz_sha256','table_sha256','metrics']:
        assert r[field]==report('Main','summary')[field]
point=read('fit/free235.json')['free235.npz']
assert point['diagnostic_cost_only']<235e6 and point['score'] is None
assert point['metrics']['error_2']<read('fit/scores.json')['pick0.npz']['metrics']['error_2']
runs=read('fit/free_pair.json')
assert [r['salt'] for r in runs]==['','notebook-verification']
for r in runs:
    assert r['npz_sha256']==point['sha256'] and r['metrics']==point['metrics']
    assert r['resources']['angles_toffoli_per_pass']==3013 and r['verified_shots']==78016
    assert r['score'] is None and r['status']=='REJECTED'
    assert r['metrics']['error_1']<.02<r['metrics']['error_2']
print('OK')
