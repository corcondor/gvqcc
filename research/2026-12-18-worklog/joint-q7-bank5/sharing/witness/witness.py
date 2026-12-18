"""Check one dual certificate using only NumPy and the shared input evaluator."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here),str(here.parent)]
from shared import D,Y,LAST,POST,evaluate,unpack

q,P=evaluate(Path(sys.argv[1]))
names=LAST+POST[:2]
v=[q[j] for j in D+Y]+[P[j] for j in names]
values=sum(unpack(t)<<j for j,t in enumerate(v))
master=np.unique(2*values+unpack(q[7]))
assert len(master)==38679 and len(np.unique(master>>1))==38679
idx=np.loadtxt(here/'rows.txt',dtype=int).ravel()
assert idx.min()>=0 and idx.max()<len(master) and len(idx)==len(set(idx))==448
x=master[idx]>>1
h=master[idx]&1
assert h.sum()%2==1
print('states, selected, target weight',len(master),len(x),h.sum())

# Superset zeta transform on 24-bit coordinates, all sums modulo 2.
z=np.zeros(1<<24,dtype=np.uint8)
z[x]=1
for j in range(24):
    w=z.reshape(-1,2,1<<j)
    w[:,0]^=w[:,1]
terms=[int(m) for m in np.flatnonzero(z) if int(m).bit_count()<=7]
assert len(terms)==581 and all(m.bit_count()==7 for m in terms)
print('odd monomials at degrees 0..7',[sum(m.bit_count()==j for m in terms)for j in range(8)])

columns={}
for m in terms:
    t=m>>14
    columns.setdefault(t,set()).add(m&16383)
    assert t&8 and t&(16+32+256+512)
print('necessary tap',names[3],'and at least one of',[names[j]for j in (4,5,8,9)])
print('tap masks and counts',[(k,len(columns[k]))for k in sorted(columns)])
assert set(k for k in columns if k.bit_count()==2)=={24,40,264,520}
assert columns[24]==columns[40]

# Two arbitrary linear mixtures. Only terms using both mixtures can be odd.
def wedge(a,b,i,j):
    return ((a>>i&1)&(b>>j&1))^((a>>j&1)&(b>>i&1))
def allowed(a,b):
    return (wedge(a,b,3,4)^wedge(a,b,3,5)) or wedge(a,b,3,8) or wedge(a,b,3,9)
for c in range(1,8):
    test=set()
    for j,m in enumerate((24,264,520)):
        if c>>j&1:test^=columns[m]
    assert test
planes=kept=0
for i in range(10):
    for j in range(i+1,10):
        for a,b in product(range(1<<i,2<<i),range(1<<j,2<<j)):
            if b>>i&1:continue
            planes+=1
            kept+=int(bool(allowed(a,b)))
assert planes==174251
print('linear planes, ruled out by parity, still open',planes,planes-kept,kept)
