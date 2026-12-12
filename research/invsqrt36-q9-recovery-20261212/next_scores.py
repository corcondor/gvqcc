"""Verify stored public receipts and expectations. Run from the project root."""
from scores import count,rotation_t_count,summarize,kickmix,json,Path,hashlib,math
s=summarize()
ref=s['cases']['projection/early36.kmb']
res={}
for path,prefix,cert in [('adders/short.kmb','short_','short_equivalence.json'),
                         ('adders/shorter.kmb',None,'shorter_equivalence.json'),
                         ('direct/direct36.kmb','direct_','eq.json')]:
    folder=Path(path).parent
    k=count(path)
    assert k['sha256']==hashlib.sha256(Path(path).read_bytes()).hexdigest()
    k['reaction_depth']=kickmix.Circuit.from_file(path).reaction_depth()
    c=json.loads((folder/cert).read_text())
    assert all(c[t]==v for t,v in k.items())
    for eq in [c['equivalence']]+([c['first_stage']] if 'first_stage' in c else []):
        assert eq['status']=='PASS' and eq['inputs']==3133452
        assert eq['phase_polynomial_nonzero_coefficients']==0 and not eq['qubit_mismatches']
    assert (k['mean_paid'],k['mean_T'],k['mean_rot'],k['qubits'])==(1422.1875,5.5,33,36)
    k['expected_cost']=36*(k['paid_plus_T_over_4']+33*rotation_t_count(s['common_rotation_eps'])/4)
    assert k['expected_cost']==ref['expected_cost']
    k['deltas_vs_early36']={t:k[t]-ref[t] for t in ('mean_paid','expected_cost','mean_hmr','ccx','ccz','num_ops','reaction_depth')}
    k['public_verifier']=None
    if prefix:
        k['public_verifier']={}
        for salt in ['default','notebook']:
            r=json.loads((folder/(prefix+salt+'64.json')).read_text())
            assert r['circuit_sha256']==k['sha256'] and r['verified_shots']==3133452*64
            assert (r['status'],r['num_qubits'],r['rotation_count'])==('PASS',36,33)
            assert (r['num_ops'],r['reaction_depth'])==(k['num_ops'],k['reaction_depth'])
            assert (r['worst_x'],r['worst_error_over_tolerance'],r['rotation_eps'])==(s['common_worst_input'],s['common_error_ratio'],s['common_rotation_eps'])
            cost=(r['toffoli_count']+(r['t_count']+33*rotation_t_count(r['rotation_eps']))/4)*36
            assert math.isclose(cost,r['score'],rel_tol=1e-13)
            k['public_verifier'][salt]=r
    res[path]=k
print(json.dumps(dict(reference=ref,variants=res,additional_public_shots=4*3133452*64),indent=2))
