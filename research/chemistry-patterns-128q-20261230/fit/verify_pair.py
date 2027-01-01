"""Check the actual 15 KMBs at each budget under both official salts."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from dfthcsos import verify as v


def audit(base, folder, path, expected):
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != expected['sha256']:
        raise ValueError(f'Unexpected regenerated parameters for {path}')
    params=v.load_factorization(path)
    params.update(v.load_fixed_shifts())
    w, W, S, beta=v.native_inputs(params)
    inputs=v.SubmissionInputs(path,params,base.ref,w,W,S,beta,base.energy_upper)
    with np.load(path,allow_pickle=False) as arrays:
        table=arrays['angle_words']
        tree=arrays['tree_edges']
    runs=[]
    for salt in ('','notebook-verification'):
        result=v.evaluate_circuits(inputs,folder,tree,shots_per_address=64,salt=salt)
        np.testing.assert_array_equal(table,result.pop('angle_words'))
        r=result['resources']
        m=result['metrics']
        assert r['angles_qubits']==128 and r['angles_toffoli_per_pass']==3013
        assert r['qubits']==405 and r['toffoli']==12367
        assert result['verified_shots']==78016
        assert m==expected['metrics']
        result['rejection']=v.rejection_reason(m,r)
        assert result['rejection']==expected['rejection']
        result['status']='PASS' if np.isfinite(result['score']) else 'REJECTED'
        if result['status']=='REJECTED':
            result['score']=None
        result['diagnostic_cost_only']=r['toffoli']*r['qubits']*m['lambda_eff']
        result['npz_sha256']=digest
        if runs:
            assert result==runs[0]
        runs.append(result)
        print(path.name,repr(salt),result['status'],result['rejection'],flush=True)
    for run,salt in zip(runs,('','notebook-verification')):
        run['salt']=salt
    return runs


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    folder=Path(sys.argv[1])
    base=v.load_inputs(folder/'submission.npz')
    scores=json.loads(Path('scores.json').read_text())
    output={}
    for name in ['pick0.npz','newrm1_2.npz']:
        output[name]=audit(base,folder,Path(name),scores[name])
        Path('pair.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
