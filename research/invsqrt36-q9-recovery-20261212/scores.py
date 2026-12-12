"""BDD expectations and integrity checks against public InvSqrt verifier receipts."""
from pathlib import Path
import json,sys,hashlib,math
import kickmix
sys.path.insert(0,'base')
from verify_submission_invsqrt import rotation_t_count
from expected import count
CASES=[('compact36.kmb','compact_',1424.9375),('q9_36.kmb','',1422.9375),
       ('projection/d5_36.kmb','d5_',1422.6875),('projection/early36.kmb','early_',1422.1875)]
def summarize():
    out={};reference=None
    dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path('receipts')
    for f,p,value in CASES:
        k=count(f)
        k['reaction_depth']=kickmix.Circuit.from_file(f).reaction_depth()
        assert k['sha256']==hashlib.sha256(Path(f).read_bytes()).hexdigest()
        assert (k['mean_paid'],k['mean_T'],k['mean_rot'],k['qubits'])==(value,5.5,33,36)
        k['public_verifier']={}
        if p!='compact_':
            cert=json.loads((Path('receipts')/(p+'equivalence.json')).read_text())
            assert cert['status']=='PASS' and cert['circuit_sha256']==k['sha256'] and cert['inputs']==3133452
        for salt in ['default','notebook']:
            base=dest if p!='compact_' else Path('receipts')
            r=json.loads((base/(p+salt+'64.json')).read_text())
            assert r['circuit_sha256']==k['sha256'] and r['status']=='PASS'
            assert r['verified_shots']==3133452*64
            assert r['num_qubits']==36 and r['rotation_count']==33
            assert r['reaction_depth']==k['reaction_depth'] and r['num_ops']==k['num_ops']
            err=(r['rotation_eps'],r['worst_x'],r['worst_error_over_tolerance'])
            if reference is None:reference=err
            assert err==reference and err[2]<1
            cost=(r['toffoli_count']+(r['t_count']+33*rotation_t_count(err[0]))/4)*36
            assert math.isclose(r['score'],cost,rel_tol=1e-13)
            k['public_verifier'][salt]=dict(score=r['score'],paid=r['toffoli_count'],status=r['status'],shots=r['verified_shots'])
        k['expected_cost']=36*(k['paid_plus_T_over_4']+33*rotation_t_count(reference[0])/4)
        k['expected_cost_saving']=36*(1424.9375-value)
        out[f]=k
    return dict(cases=out,common_worst_input=reference[1],common_error_ratio=reference[2],
                common_rotation_eps=reference[0],shots_per_new_circuit=2*3133452*64,
                new_shots=3*2*3133452*64,parent_receipts='from original compact36 archive')
if __name__=='__main__':print(json.dumps(summarize(),indent=2))
