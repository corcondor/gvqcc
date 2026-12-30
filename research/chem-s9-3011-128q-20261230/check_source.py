"""Compare a fresh run with the recorded S9 identifiers and resources."""
from pathlib import Path
import sys,json,math
from fractions import Fraction
def read(path):
    return json.loads(Path(path).read_bytes())
def main(prefix):
    ref=read(Path(__file__).parent/'records'/'s9_source.json')
    ex=read(prefix+'_exact.json')
    assert [Fraction(bank['paid']) for bank in ex['banks']]==ref['paid_by_bank']
    assert sum(ref['paid_by_bank'])==ref['paid']==ex['decimal_paid']
    assert ex['transitions']==ref['specified_transitions'] and ex['all_histories']
    for k in ['npz_sha256','table_sha256','submission_sha256','num_ops','reaction_depth']:
        assert ex[k]==ref[k],k
    for salt in ['default','notebook']:
        result=read(prefix+'_'+salt+'.json')
        assert result['status']=='PASS'
        for k in ['submission_sha256','num_ops','reaction_depth','toffoli_count','num_qubits']:
            assert result[k]==ref[k],k
        assert result['verified_shots']==ref['verified_shots_per_salt']
        assert result['resources']['angles_qubits']==ref['angles_qubits']
        assert abs(result['score']-ref['score'])<1.e-3
        for k in ['error_1','error_2','Lambda','E_SOS','E_gap','lambda_eff']:
            assert math.isclose(result['metrics'][k],ref[k],abs_tol=2.e-10,rel_tol=0.),k
    print('S9 source checks passed')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Use Python without -O.')
    main(sys.argv[1])
