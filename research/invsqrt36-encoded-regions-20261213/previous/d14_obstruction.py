"""Exact phase obstruction of the d=14 q9 reconstruction. Python standard library.
Masks W,T are supplied by the q9 experiment, projection/b534.json.
For verification against early36.kmb set the first argument to the KMB path.
Requires the base/sym.py simulator and kickmix for that optional step.
See NOTICE for the original builder and Apache license.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json,sys
here=Path(__file__).resolve().parent
j=json.loads((here/'b534.json').read_text())
W=j['W']; T={int(k):{int(q):v for q,v in data.items()} for k,data in j['T'].items()}
assert len(W)==191
r=T[11034];A=[35,16,34,21,18,1,27]
assert all(sum(((r[q]>>i)&1)<<k for k,q in enumerate(A+[7]))==w for i,w in enumerate(W))
assert all(T[8735][q]==r[q] for q in A+[7,9])
ALL=(1<<191)-1
def mask(vals):return sum((v&1)<<i for i,v in enumerate(vals))
def project(w):
    u=(w^(w>>7))&127
    if u&8:u^=14
    return (u&7)|((u>>4)<<3)
def X(m):return mask((project(w)&m).bit_count() for w in W)
p1=(X(8)&X(52))^X(52)
p2=X(48)&(X(24)^p1)
p3=X(24)&(X(47)^p2)
h=p1^p3
p4=(X(34)^p1^p2)&(X(60)^h)
d=((X(24)^h^p2)&(X(57)^p4))^X(57)^p1^p2
out=p4^(d&(r[21]^X(44)^h^p2))^X(52)^p2
# live at this point: d, h, p2, out. HMR of d for reusing its wire.
p6=X(22)&(X(41)^h)
f=out^((X(62)^p2)&(X(59)^p6))
q9=f^(r[7]&(r[35]^r[7]))
assert q9==r[9]
def basis(rows):
    B={}
    for w in rows:
        while w and w.bit_length() in B:w^=B[w.bit_length()]
        if w:B[w.bit_length()]=w
    return B
def Q(rows):return [x&y for x,y in combinations_with_replacement([ALL]+list(rows),2)]
def check(rows,w):return len(basis(rows))==len(basis(rows+[w]))
def dual(rows,w):
    # Construct a dual vector from the first free coordinate of the reduced debt.
    B=basis(rows)
    for k in sorted(B,reverse=True):
        if w>>(k-1)&1:w^=B[k]
    assert w
    z=w&-w
    for k in sorted(B):
        if (z&B[k]).bit_count()%2:z^=1<<(k-1)
    return z
L=sum((Q(row.values()) for t,row in T.items() if 11034<=t<11978),[])
term=[check(L+Q(list(r.values())+[h,p2]),p6),check(L+Q(list(r.values())+[p2]),h),check(L,p2)]
assert all(term)
x=[r[q] for q in A+[7]]+[h,p2]
causal=L+sum((Q(x+extras) for extras in [[out],[out,p6],[f,p6],[q9,p6]]),[])
# Enlarge the true simultaneous spaces by even allowing products of out,f,q9,
# and grant arbitrary functions of (A,q9), regardless of implementation.
classes=[(w%128,(q9>>i)&1) for i,w in enumerate(W)]
saturated=Q(x+[out,p6,f,q9])+[mask(a==b for a in classes) for b in set(classes)]
z=dual(saturated,d)
assert (z&d).bit_count()&1
assert all(not (z&v).bit_count()%2 for v in saturated+causal)
receipt=dict(direction=14,words=len(W),products_before_phase_correction=9,
             q9_data_mismatches=(q9^r[9]).bit_count(),
             terminal_debts_p6_h_p2_solved=term,
             rank_late=len(basis(L)),rank_after_HMR_d=len(basis(causal)),
             rank_optimistic=len(basis(saturated)),
             rank_optimistic_with_d=len(basis(saturated+[d])),
             parity_witness_words=[w for i,w in enumerate(W) if z>>i&1],
             status='REJECTED: d measurement phase unresolved')
if len(sys.argv)>1:
    sys.path.insert(0,str(here/'base'))
    import sym,kickmix,numpy as np
    ops=str(kickmix.Circuit.from_file(sys.argv[1])).splitlines()[23:]
    cut=ops.index('HMR q9 b2710')
    state=sym.State();state.apply(ops[:cut])
    def unpack(q):
        y=state.q[q]
        assert not any(y)
        return np.unpackbits(np.frombuffer(y.get(frozenset(),0).to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
    labels=sum(unpack(q)<<j for j,q in enumerate(A+[7]))
    assert np.unique(labels).tolist()==W
    expected=np.zeros(256,dtype=np.uint8)
    for i,w in enumerate(W):expected[w]=(q9>>i)&1
    assert np.array_equal(expected[labels],unpack(9))
    receipt.update(early36_cut=cut,all_inputs_checked=sym.N)
print(json.dumps(receipt,indent=2))
