"""Validate all circuit receipts. Run from this directory."""
import hashlib,json,ast,re
from pathlib import Path
def read(fn):
    return json.loads(Path(fn).read_text())
def sha(fn):
    return hashlib.sha256(Path(fn).read_bytes()).hexdigest()
results={}
for name in ['adaptive_tail36','linked1_36','linked2_36']:
    k=read(name+'.json')
    z=k['child']
    assert sha(name+'.kmb')==z['sha256'] and sha('early36.kmb')==k['parent']['sha256']
    assert not (k['phase_terms'] or k['live_bit_mismatches'] or k['qdiff'])
    assert z['mean_paid']==z['ccx']+z['ccz']+z['cswap']
    assert z['mean_rot']==33 and z['qubits']==36 and z['mean_T']==5.5
    assert k['after']-k['before']==k['delta_paid']
    checks={}
    for salt in ['default','notebook']:
        f=read('replay/'+name+'_'+salt+'.json')
        assert f['circuit_sha256']==z['sha256'] and f['status']=='PASS' and f['verified_shots']==3133452
        assert f['num_qubits']==36 and f['rotation_count']==33
        checks[salt]=[f['verified_shots'],f['toffoli_count'],f['worst_error_over_tolerance']]
    results[name]=dict(paid=z['mean_paid'],delta=k['delta_paid'],one_shot_per_input=checks)
def summarize(fn,extra):
    out={}
    for row in Path(fn).read_text().splitlines():
        n,V,c=re.match(r'^(\d+) (\(.*?\)) \(([.0-9]+),',row).groups()
        out.setdefault(n,[]).append([float(c)+extra,ast.literal_eval(V)])
    return {n:[len(x),min(x)[0],[v for c,v in x if c==min(x)[0]]]for n,x in out.items()}
codes=read('codes.json')['states']
first=[r for r in codes if len(r['V'])==6]
second=[r for r in codes if len(r['V'])==7]
def counts(xs):
    return [len(xs),sum(k['actual_generator'] for k in xs),sum(k['low_map_feasible'] for k in xs),sum(k['low_map_feasible'] and not k['contains_q9'] for k in xs)]
assert counts(first)==[22,22,1,0] and counts(second)==[149,146,21,6]
print(json.dumps(dict(circuits=results,first=counts(first),second=counts(second),relaxed22=summarize('families.log',0),relaxed6=summarize('linked.log',1)),indent=2))
