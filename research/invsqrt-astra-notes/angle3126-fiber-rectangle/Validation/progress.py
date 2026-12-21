"""Rebuild all three identifiers and match the exact and official receipts."""
from pathlib import Path
from fractions import Fraction
import hashlib, json, sys, zipfile
import numpy as np
from exact import PARENT, NPZ, WORDS, digest, sha
root=Path(__file__).resolve().parents[1]
if not __debug__: raise RuntimeError("Assertions required")
def read(p):return json.loads(p.read_text())
def identify(files,npz):
    h=hashlib.sha256()
    for name in files:h.update(name.read_bytes())
    with zipfile.ZipFile(npz) as z:
        for name in ('U','W','H2_I','H1_I','Hsym_lower','tree_edges'):h.update(z.read(name+'.npy'))
    return h.hexdigest()
before=Path(sys.argv[1])
after=root/'dfthcsos'
cert=read(root/'Build/Coefficients/coefficients.json')
assert sha(before/'submission.npz')==cert['parent']
assert sha(after/'submission.npz')==cert['child']==NPZ
table=root/'Validation/reference.u8'
assert sha(table)==WORDS
with np.load(before/'submission.npz') as x,np.load(after/'submission.npz') as y:
    assert set(x)==set(y)==set(cert['changed_entries'])
    assert y['angle_words'].shape==(1219,75) and np.array_equal(y['angle_words'].ravel(),np.frombuffer(table.read_bytes(),dtype='u1'))
    for k in x:
        a,b=x[k],y[k]
        assert a.dtype==b.dtype and a.shape==b.shape and np.count_nonzero(a!=b)==cert['changed_entries'][k]
        if k not in ('W','H2_I'):assert a.tobytes()==b.tobytes()
stages=[('parent',root/'History/Parent',before,before,3127,[]),
        ('coefficients',root/'History/Coefficients',before,after,3127,[]),
        ('adopted',root/'Proof',after,after,3126,[3])]
record=[]
for name,folder,circuit,coeff,expected,changes in stages:
    files=[circuit/f'angle_k_{j}.kmb'for j in range(15)]
    npz=coeff/'submission.npz'
    ident=identify(files,npz)
    x=read(folder/'exact.json')
    info=read(folder/'summary.json')
    if not record:
        base=x
        old=info
        assert ident==PARENT
    assert info['status']==x['status']=='PASS'
    assert x['all_histories'] and x['transitions']==36570 and x['max_angle_width']==128
    assert x['npz_sha256']==sha(npz) and x['table_sha256']==WORDS
    assert ident==x['submission_sha256']==info['submission_sha256']
    assert [sha(f)for f in files]==[b['sha256'] for b in x['banks']]
    assert [k for k,(a,b)in enumerate(zip(base['banks'],x['banks'])) if a['sha256']!=b['sha256']]==changes
    assert sum(Fraction(a['paid']) for a in x['banks'])==info['paid_expected']==expected
    for salt in ('default','notebook-verification'):
        q=read(folder/(salt+'.json'))
        assert q['status']=='PASS' and q['verified_shots']==78016 and q['score']==info['score'][salt]
        assert q['submission_sha256']==ident and q['resources']['angles_qubits']==128
        assert q['resources']['angles_toffoli_per_pass']==info['paid_observed'][salt]==expected
        assert q['num_ops']==x['num_ops'] and q['reaction_depth']==x['reaction_depth']
        if record: assert q['score']<record[-1]['score'][salt]
    record.append(dict(stage=name,submission_sha256=ident,replaced=changes,paid=expected,score=info['score'],ops=x['num_ops'],depth=x['reaction_depth'],hmr=x['hmr_per_pass'],cost_reduction={s:old['score'][s]-info['score'][s] for s in old['score']}))
assert digest(after)==read(root/'Proof/fixed.json')['submission_sha256']==ident
print(json.dumps(record,indent=2))
