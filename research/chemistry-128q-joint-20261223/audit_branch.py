"""Check the complete binary release, conditional correction and sample counts."""
import math,json,sys,zipfile,hashlib
from pathlib import Path
from collections import Counter
from fractions import Fraction
import kickmix as km
root=Path(__file__).resolve().parent
folder=Path(sys.argv[1])
expect={f'angle_k_{i}.kmb' for i in range(15)}|{'submission.npz'}
checks={v:k for k,v in [r.split()for r in (root/'results/circuits.sha256').read_text().splitlines()]}
assert set(checks)==expect
with zipfile.ZipFile(root/'chem_128q_3099_5.zip') as z:
    assert len(z.namelist())==len(expect) and set(z.namelist())==expect
    for f in expect:
        x=(folder/f).read_bytes()
        assert z.read(f)==x and hashlib.sha256(x).hexdigest()==checks[f]
fixed=0
for k in range(15):
    c=km.Circuit.from_file(folder/f'angle_k_{k}.kmb',format='kmb')
    assert c.num_qubits<=128
    l=[s for s in str(c).splitlines() if s.split()[0] not in ('REGISTER','APPEND_TO_REGISTER')]
    cc=[s for s in l if s.split()[0] in ('CCX','CCZ','CSWAP')]
    assert not any(s.startswith(('PUSH_CONDITION','POP_CONDITION'))for s in l)
    assert [s for s in cc if ' if ' in s]==(['CCZ q51 q5 q1 if b0'] if k==0 else [])
    fixed+=sum(' if ' not in s for s in cc)
    if k:continue
    assert len(cc)==232 and c.num_bits==1
    i=l.index('CCZ q51 q5 q1 if b0')
    seq=[f'CX q{a} q1'for a in (2,7,4,47)]
    assert l[i-4:i]==seq and l[i+1:i+5]==seq[::-1] and l[i-5].startswith('HMR ')
    print('Bank 0',l[i-5],i,l[i])
assert fixed==3099
p=Fraction(2*fixed+1,2)
R=root/'results'
cert=json.loads((R/'exact.json').read_text())
assert Fraction(cert['angles_toffoli_per_pass'])==p and cert['all_histories'] and cert['transitions']==36570
for label in ('default','notebook-verification'):
    test=json.loads((R/f'{label}.json').read_text())
    assert test['submission_sha256']==cert['submission_sha256'] and test['status']=='PASS'
    n=test['verified_shots']*2
    observed=test['resources']['angles_toffoli_per_pass']
    count=round((observed-fixed)*n)
    assert n==156032 and 0<count<n and abs(observed-fixed-count/n)<1e-10
    print(label,count,'of',n,'paid',observed)
