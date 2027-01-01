"""Cross-check the archived runs without requiring the physics package."""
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

with ZipFile(root/'inputs.zip') as z:
    for name in ['candidate', '4554']:
        assert sha256(z.read(name+'.npz')).hexdigest() == read(f'fit/{name}.json')['parent/submission.npz']['sha256']
for key in ['A', 'A3', 'B', 'B2']:
    r = report(key, 'summary')
    a = report(key, 'default')
    assert a == report(key, 'notebook')
    e, d = report(key, 'exact'), report(key, 'domains')
    assert r['specified_transitions_status'] == r['arbitrary_35_bit_xor'] == 'PASS'
    assert e['all_histories'] and d['all_histories'] and e['transitions'] == 36570
    assert e['status'] == d['status'] == a['status'] == 'PASS'
    assert all(v['submission_sha256'] == r['submission_sha256'] for v in [a, d, e])
    assert a['verified_shots'] == 78016 and d['arbitrary_input_bits'] == 35
    assert len(d['banks']) == 15 and all(b['valid_addresses_per_tag_shift'] == [1219]*32 for b in d['banks'])
    assert [row['paid'] for row in read('circuit/'+('B2' if key == 'B' else key)+'.json')] == r['paid_by_bank']
    assert r['paid'] == sum(r['paid_by_bank']) == a['resources']['angles_toffoli_per_pass']
    assert r['angle_width'] == a['resources']['angles_qubits'] == 128
    assert r['num_qubits'] == a['num_qubits'] == 405
    assert a['score'] == r['score']
    assert isclose(a['score'], 405*(6341+2*r['paid'])*a['lambda_eff'], rel_tol=1.e-13)
    if key in ('A3', 'B2'):
        with ZipFile(root/f'Chemistry_C44_{key}_128Q.zip') as z:
            assert len(z.namelist()) == 16
            assert sha256(z.read('submission.npz')).hexdigest() == r['npz_sha256']
            for k,b in enumerate(e['banks']):
                assert sha256(z.read(f'angle_k_{k}.kmb')).hexdigest() == b['sha256']
    print(key, r['paid'], a['score'])
assert report('A3','summary')['npz_sha256'] == report('A','summary')['npz_sha256']
assert report('B2','summary')['table_sha256'] == report('B','summary')['table_sha256']
for cap, key in [(235,'near235'), (235,'tight235'), (236,'near236')]:
    a, b = (report(key, tag) for tag in ('default', 'notebook-verification'))
    assert a.pop('salt') == '' and b.pop('salt') == 'notebook-verification'
    assert a == b and a['status'] == 'REJECTED' and a['score'] is None
    assert a['verified_shots'] == 78016 and a['metrics']['error_1'] <= .02 < a['metrics']['error_2']
    assert a['resources']['angles_qubits'] == 128 and a['resources']['angles_toffoli_per_pass'] == 3013
    if key.startswith('near'):
        assert a['npz_sha256'] == read('fit/frontier_check.json')[key+'.npz']['sha256']
    else:
        assert abs(a['metrics']['error_2'] - min(t['e2'] for t in read('fit/tight.json'))) < 1.e-10
    assert abs(405*12367*a['metrics']['lambda_eff']-(cap*10**6-1)) < .001
    print(key, a['status'], a['rejection'])
