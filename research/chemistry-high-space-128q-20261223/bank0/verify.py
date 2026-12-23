"""Verify support and exact dimensions of the conditional P construction."""
import json,sys
from pathlib import Path
from inner import add, rank, bs, red, apply, addresses
from terminal8 import decompose
from terminal7 import decompose as previous
src=Path(__file__).resolve().parent
D=json.loads((src/'angle_k_0.json').read_text())
L,W,P,x,y,z=json.loads((src/'cut.json').read_text())
Y,_,start,_,flags=previous(L,P,x,y,z)
assert len(L)==94 and start==91
F=[apply(L,m)for m in Y[:start]]
R=[apply(L,m)for m in Y[start:]]
def lift(w):
    return sum(1<<a for r,row in enumerate(D['rows']) if w>>r&1 for a in row.values())
def low(z):
    return sum(1<<a for row in D['rows']for j,a in row.items() if z*2>>int(j)&1)
fix=list(map(lift,D['fix14_199']))+addresses[4:7]
A=[(lift(u)^low(t),lift(v)^low(w)) for u,v,(t,w,_)in zip(D['hu_199'],D['hv_199'],D['gates'])]
full=fix+[v for pair in A for v in pair]
assert rank(full)==141 and rank(full+[P])==142
desired=fix+[v for i in D['ord_full'][-D['n_tail_keep']:] for v in A[i]]
assert len(desired)==rank(desired)==93 and rank(desired+L)==94
BG=bs(desired)
Fp=[];seen={}
for v in F:
    if red(BG,v)[0]:v^=P
    assert not red(BG,v)[0]
    if add(seen,v)[0]:Fp.append(v)
assert len(Fp)==90 and rank(Fp+R)==rank(desired+R)==93
Q=bs([a&b for a in Fp for b in Fp])
assert len(Q)==560 and rank([v for v,_ in Q.values()]+R)==563
print('mixed',rank(full),'with P',rank(full+[P]),'tail',rank(desired),'F',len(Fp),'Q',len(Q))
hits=json.loads((src/'sol8.json').read_text())
for m in range(1,8):
    a,b=hits[str(m)]
    assert not red(seen,a)[0] and not red(seen,b)[0]
    assert not red(Q,apply(R,m)^(a&b&x))[0]
print('seven conditional CCZ corrections verified')
if len(sys.argv)>1:
    LL,WW,PP,*_=json.loads(Path(sys.argv[1]).read_text())
    assert PP==P and rank(desired+LL)==93
    Y2,_,start2,defects,_=decompose(LL,P,x,y,z)
    assert defects==[22,39,63] and start2==90
    assert all(not red(seen,apply(LL,m))[0]for m in Y2)
    print('conditional restoration',defects,'max rank',start2)
