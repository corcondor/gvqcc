"""Evaluate sample changes with the reference and test terminal rank on fixed rows."""
from masks import W, E, f, masks
from pathlib import Path
from dfthcsos import verify
import numpy as np
import json
import sys
from hashlib import sha256

here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here/'terminal'))
from endproducts import parse,split,bitmap,basis
if not __debug__:
    raise RuntimeError('Assertions required')
record=json.loads((here/'records'/'S9R_exact.json').read_text())
assert sha256(f.read_bytes()).hexdigest()==record['npz_sha256']
base=json.loads((here/'records'/'S9R_default.json').read_text())
inputs=verify.load_inputs(f)
samples=[]
for indices, columns, m in [([760],[39],1),([0,22,40,62],[38],1),([18,34],[65,70],2)]:
    words=W.copy()
    words[np.ix_(indices,columns)]^=m
    d=verify.evaluate_words(inputs,words,E,7)
    samples.append(dict(rows=indices,columns=columns,xor=m,metrics=d,
                        accuracy=bool(verify.passes_accuracy(d)),
                        assumed_same_resources=d['lambda_eff']*base['toffoli_count']*base['num_qubits']))
    assert samples[-1]['accuracy']
Z,only,_=masks(W,E)
assert not only[:,1:].any() and only[:,0].all()
two=json.loads(Path('two.json').read_text())
one=json.loads(Path('one.json').read_text())
hits=json.loads(Path('hits.json').read_text())
H=Z.copy()
H[:76]=1
for i,j,m,e2,e1,q in two:
    H[i,j]=1
H[:,5:]|=H[:,:-5].copy()
def rank_check(k):
    p,F,G=parse(f.parent/f'angle_k_{k}.kmb',W,k)
    U,_=split(F)
    V=U+[x&y for x,y,s in G]
    assert len(V)==len(basis(V))
    # Each terminal must affect a low bit, even when all top bits are free.
    low=sum(63<<(11+7*j) for j in range(5))
    assert all(s&low for x,y,s in G)
    M=[]
    for j in range(5):
        mask=bitmap(~H[:,5*k+j])
        M.append([H[:,5*k+j].sum().item(),len(basis([v&mask for v in V]))])
        assert M[-1][1]==len(V)
    return dict(bank=k,dimension=len(V),terminal=len(G),suppressed_count_and_rank=M)
r=[rank_check(k)for k in range(15)]
doc=dict(zero_cells=int(Z.sum()),global_signs=int(only.sum()),free_bits=int(7*Z.sum()+only.sum()),
         one_body_under_limit=len(one),one_body_improved=sum(e<base['metrics']['error_1'] for i,j,k,e,a in one),
         two_body_under_limit=len(two),two_body_cells=len({(i,j) for i,j,*_ in two}),
         both=len(hits),gap_ok=sum(x['gap_ok'] for x in hits),
         positive_gain=sum(x['gap_ok'] and x['gain_lambda_eff']>0 for x in hits),
         samples=samples,banks=r)
print(json.dumps(doc,indent=2))
