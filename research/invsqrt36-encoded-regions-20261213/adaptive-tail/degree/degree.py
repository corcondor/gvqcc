"""Verify the late cleanup degree obstruction for the InvSqrt circuit by Syed Asad Ali.
Use python degree.py .. with early36.kmb and base/sym.py in parent.
"""
from pathlib import Path
import sys,itertools,json,kickmix,hashlib,numpy as np
root=Path(sys.argv[1] if len(sys.argv)>1 else '..')
sys.path.insert(0,str(root/'base'))
import sym
parent=root/'early36.kmb'
sha=hashlib.sha256(parent.read_bytes()).hexdigest()
assert sha=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
seq=str(kickmix.Circuit.from_file(str(parent))).splitlines()[23:]
B=[12,20,31,26,35,1,16,27,34,21]
H=[30,25,24,23,15,14]
A=[8,9,7,18]
W=B+A+H
assert sorted(set(W))==sorted({int(q[1:]) for row in seq[19307:19551] for q in row.split() if q.startswith('q')}|set(B))
s=sym.State();s.apply(seq[:19307]);v=np.zeros(sym.N,'u4')
for j,i in enumerate(W):
    col=s.q[i];assert not any(col)
    k=col.get(frozenset(),0)
    v|=np.unpackbits(np.frombuffer(k.to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N].astype('u4')<<j
z=np.unique(v);assert len(z)==len(np.unique(z&1023))==768
F=[int.from_bytes(np.packbits((z>>j)&1,bitorder='little'),'little')for j in range(20)]
o=(1<<len(z))-1
def ranklist(gens,targets):
    basis={}
    def add(x,k=0):
        while x:
            p=x.bit_length()
            if p not in basis:basis[p]=(x,k);return 0
            y,m=basis[p];x^=y;k^=m
        return k
    for x in gens:add(x)
    rank=len(basis);ker=[]
    for j,f in enumerate(targets):
        r=add(f,1<<j)
        if r:ker.append(r)
    return dict(rank=rank,rank_augmented=len(basis),relations=ker)
def mono(A,deg):
    for d in range(deg+1):
        for p in itertools.combinations(A,d):
            y=o
            for x in p:y&=x
            yield y
Q=F[:14];T=F[14:]
tab=[ranklist(mono(Q,d),T) for d in range(1,7)]
assert [q['relations'] for q in tab]==[[],[],[],[16],[16],[1,2,4,8,16,32]]
aux=[ranklist(mono(Q+[T[4]],d),T)for d in range(1,6)]
assert [q['relations'] for q in aux[:4]]==[[16]]*4
assert seq[19409]=='HMR q14 b2107'
assert seq[19410]=='PUSH_CONDITION if b2107' and seq[19510]=='POP_CONDITION'
assert sum(r.split()[0]in ['CCZ','CCX','CSWAP'] for r in seq[19307:19551])==4
assert all(' if ' not in r for r in seq[19411:19447])
ref=s.q.copy();s.apply(seq[19307:19551])
assert all(s.q[i]==ref[i] for i in B)
assert not any(s.q[i] for i in H+A)
print(json.dumps(dict(sha256=sha,inputs=sym.N,cut=[19307,19551],words=len(z),data=B,given_free=A,scratch=H,
     restricted_ranks_by_degree=tab,with_q15_free=aux,degree4_mask=16,degree6_masks=62,
     restricted_minimum_expected_paid=2,parent_expected_paid=2),indent=2))
