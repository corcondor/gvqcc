"""Verify the delivered SHA-256 list and compare local verifier receipts."""
from pathlib import Path
from hashlib import sha256
import json
import math

def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()
if not __debug__:
    raise RuntimeError('Use Python without -O')
for line in Path('SHA256SUMS').read_text().splitlines():
    h,name=line.split('  ',1)
    assert h==digest(name),name
def fetch(path):
    return json.loads(Path(path+'.json').read_text())
for suffix in ('default','notebook'):
    p=fetch('verification/parent_'+suffix)
    u=fetch('receipts/fused_64_'+suffix)
    b=fetch('verification/'+suffix)
    for rec,ref in [(p,'ref75'),(u,'fused_1'),(b,'best_1')]:
        assert rec['circuit_sha256']==fetch('receipts/'+ref)['circuit_sha256']
        assert rec['verified_shots']==3133452*64 and rec['status']=='PASS'
        assert rec['num_qubits']==36 and rec['worst_error_over_tolerance']<=1
        r=rec['rotation_count']
        assert r==(33 if ref=='ref75' else 32)
        tr=0.56*math.log2(1/rec['rotation_eps'])+5.3
        expected=36*(rec['toffoli_count']+(rec['t_count']+r*tr)/4)
        assert math.isclose(expected,rec['score'],abs_tol=1.e-7)
    assert b['circuit_sha256']==digest('invsqrt.kmb')==fetch('runs/audit')['circuit_sha256']
    assert fetch('runs/audit')['plan_sha256']==digest('runs/plan.json')
    assert math.isclose(b['rotation_eps']*32/math.pi,fetch('runs/exact')['corrected']['min_turns'],rel_tol=1e-12)
    assert p['score']<b['score']<u['score']
    print(suffix, 'parent / earlier 32 / new 32',p['score'],u['score'],b['score'])
