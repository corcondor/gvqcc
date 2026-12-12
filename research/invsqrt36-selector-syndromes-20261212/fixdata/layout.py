"""Generate the 20-wire prefix of the triple rewrite. Original builder Syed Asad Ali.
Usage: set TRIPLE_HOME to a directory containing base/witness.json, joined_merged36.kmb, sym.py.
"""
from pathlib import Path
from itertools import combinations
from collections import Counter
from functools import reduce
from operator import xor
import os,sys,json
HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('TRIPLE_HOME',HERE.parent)).resolve()
if not (ROOT/'base/witness.json').exists() and (ROOT/'shared/base/witness.json').exists():
    ROOT=ROOT/'shared'
sys.path.insert(0,str(ROOT))

LO,HI=18961,19206
INPUT=[None,12,20,26,35,31,1,16,27,34,21,18]
SPARE=[7,8,9,14,15,23,24,25,30]
PHYS=INPUT[1:]+SPARE
EQ=json.loads((ROOT/'base/verify.mjs').read_text().split('const eqs=')[1].split(';')[0])
assert len(EQ)==11
data=json.loads((ROOT/'base/witness.json').read_text())
assert len(data)==768
ONE=(1<<768)-1
def bits(j):
    return [ONE]+[sum(((w[j]>>i)&1)<<k for k,w in enumerate(data)) for i in range(11)]
X,Y=bits(1),bits(2)
B=X[:11]
def lin(x,ids):return reduce(xor,(x[j] for j in ids),0)
for a,b,c in EQ:B.append((lin(B,a)&lin(B,b))^lin(B,c))
VAL=B.copy();VAL[2]=Y[2];VAL[5]=Y[1]
assert X[11]==X[5]^ONE and Y[5]==0
assert VAL[2]==ONE^B[1]^B[2] and VAL[5]==ONE^B[1]^B[5]
YID=[None,5,2,11,12,None,20,13,21,15,17,19]
for i,k in enumerate(YID):
    if k:assert VAL[k]==Y[i]
EXIT=[j for j in YID if j is not None]
NOMINAL=INPUT[:11]+[18]+SPARE+[27]
def solve(cols,u):
    d={}
    for i,x in enumerate(cols):
        m=1<<i
        while x:
            j=x.bit_length()
            if j not in d:d[j]=x,m;break
            v,t=d[j];x^=v;m^=t
    m=0
    while u:
        j=u.bit_length()
        if j not in d:return None
        v,t=d[j];u^=v;m^=t
    return m
def correct(reg,target):
    """Find free sign ops on remaining physical bits, or raise ValueError."""
    items=[(ONE,'NEG')]+[(a,f'Z q{j}')for j,a in reg.items()]
    items+=[(a&b,f'CZ q{i} q{j}') for (i,a),(j,b) in combinations(reg.items(),2)]
    z=solve([v for v,g in items],target)
    if z is None:raise ValueError('nonquadratic')
    return [v[1] for i,v in enumerate(items) if (z>>i)&1]
def pulse(ids,j):
    assert j not in ids
    return [f'CX q{h} q{j}' if h!=36 else f'X q{j}' for h in ids]
def xor_set(ids):
    a=set()
    for i in ids:a.symmetric_difference_update([i])
    return a
def controlled(factors,gate='CCX',dest=None):
    w=[];pre=[];tr=[]
    if gate=='CCX':assert dest is not None
    for ids in factors:
        a=xor_set(ids);assert dest not in a
        for j,d in tr:
            if j in a:a^=d
        piv=min(a.difference(w+[36]))
        delta=a-{piv}
        pre+=pulse(sorted(delta),piv)
        tr.append((piv,delta));w.append(piv)
    q=w if dest is None else w+[dest]
    return pre+[gate+' '+' '.join('q'+str(i) for i in q)]+pre[::-1]
def product(a,b,dest):return controlled([a,b],'CCX',dest)
def guard(j,s):return [f'PUSH_CONDITION if b{j}']+s+['POP_CONDITION']
def erase_sign(mapping,j,bit,values=VAL):
    t=mapping.pop(j);p={k:values[i]for i,k in mapping.items()}
    return [f'HMR q{t} b{bit}']+guard(bit,correct(p,values[j]))
def to20():
    m={i:NOMINAL[i] for i in range(1,21)}
    s=['CX q31 q18','X q18']
    for j,(a,b,c) in enumerate(EQ[:10],11):
        tr=lambda ids:[m[k] if k else 36 for k in ids]
        s+=product(tr(a),tr(b),m[j])+pulse(tr(c),m[j])
    s+=['CX q12 q20','X q20','CX q12 q31','X q31']
    return s,m
def take10(m):return erase_sign(m,10,2099)
def take21(m):
    t=m.pop(8);m[21]=t
    return product([m[6]],[m[20]],t)+pulse([m[6]],t)
def free(m):return sorted(set(PHYS)-set(m.values()))
def make(erase=(1,3,21,9)):
    """Emit through B21 and optional free erasures. Number 21 marks the overwrite.
    E.g. make(()) produces all nine remaining directions. Return ops, map, spare.
    """
    s,m=to20()
    s+=take10(m)
    bit=2100
    for j in (list(erase) if 21 in erase else [21,*erase]):
        if j==21:s+=take21(m)
        else:
            s+=erase_sign(m,j,bit)
            bit+=1
    return s,m,free(m)
def finish(mapping):
    assert set(mapping)==set(EXIT)
    m=mapping.copy();s=[]
    for i,key in enumerate(YID):
        if key is None:continue
        dest=INPUT[i];src=m[key]
        if src==dest:continue
        s.append(f'SWAP q{dest} q{src}')
        for k,v in m.items():
            if v==dest:m[k]=src
        m[key]=dest
    return s
