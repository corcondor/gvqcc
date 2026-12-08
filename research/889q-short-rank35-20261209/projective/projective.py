"""Finite completion of a projective row, with all auxiliary qubits returned at the seam."""
from functools import cache
from pathlib import Path
import hashlib
import json
import os
import sys
import kickmix as km

sys.path.insert(0, str(Path(__file__).resolve().parent / "vendor"))
from narrow_field130 import invert_twelve12
from tower_inverse import init_norm, erase_norm, quadratic_basis, apply_inplace_linear, rows_from_columns
from quantum_reciprocal import xor_linear
from rolling_tail import zero_xor

FIELD = km.GF2Field(12)
POINTS = (2220, 19)
FACTORS = ((3532, 3530, 3530, 3544, 3544, 3550, 3550, 3460, 3460, 3458, 3458, 3472, 3472, 3478, 3478, 3292, 3292, 3290, 3290, 3272, 3272, 3278, 3278, 3220, 3220, 2538, 2538, 3200, 3200, 2558, 2558, 2300, 2300), (2326, 2320, 2320, 2306, 2306, 2308, 2308, 2398, 2398, 2392, 2392, 2378, 2378, 2380, 2380, 2054, 2054, 2048, 2048, 2066, 2066, 2068, 2068, 2126, 2126, 3376, 3376, 2138, 2138, 3364, 3364, 3110, 3110))

def const_rows(c):
    return rows_from_columns([FIELD.mul(c,1<<j) for j in range(12)])

def add_scaled(b,source,target,c):
    xor_linear(b,source,target,[FIELD.mul(c,1<<j) for j in range(12)])

@cache
def scale_data():
    field=km.GF2Field(6)
    alpha=next(g for g in range(2,64) if len({field.pow(g,k) for k in range(63)})==63)
    pows=[field.pow(alpha,k) for k in range(63)]
    # 0 is the unique unused exponent and represents input zero. 63 acts as exponent zero.
    neglog=[0]+[(-pows.index(k))%63 or 63 for k in range(1,64)]
    expos=[0]+[pows[k%63] for k in range(1,64)]
    multipliers=[rows_from_columns([field.mul(1<<k,pows[1<<j]) for k in range(6)]) for j in range(6)]
    return neglog,expos,multipliers

@cache
def reversible_table(permutation):
    # Decompose into transpositions. The shared affine conjugation sends the
    # difference to a single bit, hence one multi-controlled X per transposition.
    known=set()
    swaps=[]
    for x in range(len(permutation)):
        if x in known:continue
        cycle=[x];known.add(x);y=permutation[x]
        while y!=x:
            assert y not in known
            cycle.append(y);known.add(y);y=permutation[y]
        swaps.extend((x,y) for y in cycle[1:])
    check=list(range(len(permutation)))
    for x,y in swaps:
        check=[y if z==x else x if z==y else z for z in check]
    assert check==list(permutation)
    return swaps

def table(b,word,permutation):
    for a,z in reversible_table(tuple(permutation)):
        delta=a^z
        pivot=(delta&-delta).bit_length()-1
        others=[i for i in range(6) if i!=pivot]
        mix=[i for i in others if delta>>i&1]
        for i in mix:b.cx(word[pivot],word[i])
        zero=a ^ (sum(1<<i for i in mix) if a>>pivot&1 else 0)
        flip=[i for i in others if zero>>i&1]
        for i in flip:b.x(word[i])
        zero_xor(b,km.array([word[i] for i in others]),word[pivot])
        for i in flip:b.x(word[i])
        for i in reversed(mix):b.cx(word[pivot],word[i])

class ControlledLinear:
    def __init__(self,b,c):
        self.b,self.c=b,c
    def cx(self,a,t):self.b.ccx(self.c,a,t)
    def swap(self,a,t):self.b.cswap(self.c,a,t)

def invert10(b,word,flag):
    info=quadratic_basis(12)
    apply_inplace_linear(b,word,info['to_tower'])
    l,r=word[:6],word[6:]
    n=init_norm(b,l,r,info['delta'])
    zero_xor(b,n,flag)
    negative_log,positive_exp,rows=scale_data()
    table(b,n,negative_log)
    for j,row in enumerate(rows):
        ctl=ControlledLinear(b,n[j])
        for half in (l,r):apply_inplace_linear(ctl,half,row)
    b.cx(r,l)
    table(b,n,positive_exp)
    erase_norm(b,l,r,n,info['delta'])
    b.free(n)
    apply_inplace_linear(b,word,info['from_tower'])

def row(b,heads,word,flag,axis,inverse,step_inverter):
    x=POINTS[axis]
    if inverse:step_inverter(b,word,flag)
    for i in (reversed(range(33)) if inverse else range(33)):
        head=heads[i];p,h=head[:12],head[12:]
        q=FACTORS[axis][i]
        if inverse:apply_inplace_linear(b,word,const_rows(q))
        else:step_inverter(b,word,flag)
        add_scaled(b,h,p,x)
        b.x(flag)
        for u,t in zip(p,word,strict=True):b.ccx(flag,u,t)
        b.x(flag)
        add_scaled(b,h,p,x)
        if inverse:step_inverter(b,word,flag)
        else:apply_inplace_linear(b,word,const_rows(FIELD.invert(q)))
    if not inverse:step_inverter(b,word,flag)

def complete(b,heads,word,axis,inverse):
    p=b.alloc_qubits(1);pole=p[0]
    row(b,heads,word,pole,axis,inverse,invert_twelve12)
    keep=b.alloc_qubits(13);hole=keep[:12];hole_pole=keep[12];b.x(hole_pole)
    row(b,heads,hole,hole_pole,axis,inverse,invert10)
    # T acts injectively on P1. A finite input never maps to T(infinity).
    for h,t in zip(hole,word,strict=True):b.ccx(pole,h,t)
    b.cx(hole,word)
    # Distinguish a finite zero from a reference infinity without an 11th spare qubit.
    work=b.alloc_qubits(2)
    zero_xor(b,word[:6],work[0])
    zero_xor(b,km.array([*word[6:],hole_pole]),work[1])
    b.ccx(work[0],work[1],pole)
    zero_xor(b,km.array([*word[6:],hole_pole]),work[1])
    zero_xor(b,word[:6],work[0])
    b.free(work)
    b.cx(hole,word)
    row(b,heads,hole,hole_pole,axis,not inverse,invert10)
    b.x(hole_pole);b.free(keep);b.free(p)

def build(out):
    b=km.CircuitBuilder();b.set_max_qubits(889);q=b.alloc_qubits(865)
    heads=[q[24*i:24*i+24] for i in range(33)]
    words=[q[816:828],q[828:840]]
    for a,w in enumerate(words):complete(b,heads,w,a,False)
    fw=b.finish_circuit()
    assert b.num_allocated_qubits==865
    print('forward',len(fw),fw.num_qubits,fw.operation_statistics().num_toffoli_like,flush=True)
    for a in [1,0]:complete(b,heads,words[a],a,True)
    c=b.finish_circuit()
    f=out/'projective-row-pair.kmb';c.to_file(f,format='kmb')
    meta=dict(split=len(fw),ops=len(c),qubits=c.num_qubits,bits=c.num_bits,
       paid=c.operation_statistics().num_toffoli_like,
       forward_paid=fw.operation_statistics().num_toffoli_like,
       sha256=hashlib.sha256(f.read_bytes()).hexdigest())
    (out/'projective-row.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(meta,flush=True)
if __name__=='__main__':build(Path(sys.argv[1]))
