#!/usr/bin/env python3
"""Independent cube-symbolic verification from actual canonical KMB bytes.
Not the official simulator. No compiler or TT coefficient imports.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
import io
import json
from math import isqrt
from pathlib import Path
import numpy as np
import kickmix as km

MAX=3_133_452; ALL=(1<<22)-1; U=(1<<64)-1
ONE=(0,0)

def conj(a,b):
    if a is None or b is None:return None
    p,n=a[0]|b[0],a[1]|b[1]
    return (p,n) if not p&n else None

def xor(a,b):
    if a is None:return b
    if b is None:return a
    if a==b:return None
    if a==ONE:a,b=b,a
    if b==ONE and (a[0]|a[1]).bit_count()==1:return a[1],a[0]
    raise AssertionError(f'Non-cube {a!r} XOR {b!r}')

def verify(path):
    c=km.Circuit.from_file(path,format='kmb')
    assert len(c.register_data)==1 and list(c.register_data['x'])==[km.q(j) for j in range(22)]
    b=io.BytesIO()
    c.to_file(b,format='kmx')
    q0=[(1<<i,0) for i in range(22)]+[None]*(c.num_qubits-22)
    q=q0.copy()
    blocks=defaultdict(Counter)
    ops=Counter()
    for ln in b.getvalue().decode().splitlines():
        kind,*ls=ln.split()
        if kind in ('REGISTER','APPEND_TO_REGISTER'):continue
        ops[kind]+=1
        if kind=='X':
            k=int(ls[0][1:])
            q[k]=xor(q[k],ONE)
        elif kind=='CX':
            j,k=(int(v[1:]) for v in ls)
            q[k]=xor(q[k],q[j])
        elif kind=='CCX':
            j,k,l=(int(v[1:]) for v in ls)
            q[l]=xor(q[l],conj(q[j],q[k]))
        elif kind=='Z_POW':
            r=int(ls[0][1:])
            p,n=q[r]
            bp,bn=q[22]
            hi=bp|bn
            lo=ALL^hi
            assert lo&(lo+1)==0 and not p&n
            assert (p & hi, n & hi)==(bp,bn) and not n & lo
            phase=Fraction(ls[1])*(1<<63)
            assert phase.denominator==1,phase
            blocks[bp,lo+1][p & lo]+=phase.numerator
        else:raise AssertionError(f'Unrecognized {kind}')
    assert q==q0
    assert sum(ops.values())==len(c)
    # Exact (mod 1 turn) enumeration over inferred predicate blocks, including
    # potentially uncovered inputs (validation of all gaps catches any bad gap).
    n=errmax=max_x=0
    min_margin=1<<64
    worst=-1.0; lo=1
    blocks[MAX+1,1]=Counter()
    for (L,w),cs in sorted(blocks.items()):
        assert L>=lo and w&(w-1)==0
        for i, j, d in ((lo,L,{}),(L,min(L+w,MAX+1),cs)):
            if i>=j:continue
            arr=np.zeros(w if d else j-i,dtype=np.uint64)
            for k,v in d.items():arr[k]=v&U
            if d:
                for a in range(w.bit_length()-1):
                    sub=arr.reshape(-1,2,1<<a);sub[:,1,:]+=sub[:,0,:]
            rs=[isqrt((1<<130)//x) for x in range(i,j)]
            r=np.array([((t+1)>>1)&U for t in rs],dtype=np.uint64)
            tol=np.array([t>>25 for t in rs],dtype=np.uint64)
            err=np.abs((arr[:j-i]-r).view(np.int64)).view(np.uint64)
            assert np.all(err<=tol),(i,j)
            n+=j-i; ix=int(np.argmax(err/tol))
            rat=float(err[ix]/tol[ix])
            if rat>worst:worst,max_x=rat,i+ix
            min_margin=min(min_margin,int((tol-err).min()))
            errmax=max(errmax,int(err.max()))
        lo=min(L+w,MAX+1)
    assert n==MAX,n
    return {'status':'PASS_INDEPENDENT_CUBE_SYMBOLIC','not_official':True,
            'kmb_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'qubits':c.num_qubits,
            'instruction_counts':dict(ops),'all_input_basis_values_and_ancillas_restored':True,
            'all_legal_phases_verified':n,'worst_error_over_tolerance':worst,'worst_x':max_x,
            'worst_absolute_uint64_turns':errmax,'min_margin_uint64_turns':min_margin}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kmb',type=Path)
    print(json.dumps(verify(p.parse_args().kmb),indent=2))
