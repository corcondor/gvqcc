"""Conjugate physical KMB banks by the involution i -> i XOR d*(parity(i&mask) XOR bias).

The input coefficient NPZ must already contain the permuted physical word table.
Use the repository's native_kmb and verify_native_extended modules on PYTHONPATH.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import numpy as np
from native_kmb import NativeKMB, Op
from verify_native_extended import parse

def address(i,d,mask,bias):
    return i ^ (d if ((i&mask).bit_count()&1)^bias else 0)

def network(d,mask,bias,nbits):
    if not (0 < d < 1<<nbits and 0 <= mask < 1<<nbits and bias in (0,1)):
        raise ValueError("out-of-range affine parameters")
    if (d&mask).bit_count() % 2:
        raise ValueError("the requested shear is not involutive")
    ds=[i for i in range(nbits) if (d>>i)&1]
    cs=[i for i in range(nbits) if (mask>>i)&1]
    pivot=ds[0]
    basis=[(pivot,i) for i in ds if i!=pivot]
    toggle=[(i,pivot) for i in cs if i!=pivot]+([(pivot,)] if bias else [])
    ops=basis+toggle+list(reversed(basis))
    if not(d & mask):
        direct=[(i,j) for i in cs for j in ds]+([(j,) for j in ds] if bias else [])
        if len(direct)<=len(ops):ops=direct
    for i in range(1<<nbits):
        j=i
        for wires in ops:
            if len(wires)==1 or ((j>>wires[0])&1):
                j ^= 1<<wires[-1]
        if j!=address(i,d,mask,bias):
            raise ValueError(f"synthesized affine map differs at {i}")
    return ops

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def build(source, fitted, out, d, mask, bias):
    out.mkdir(exist_ok=True,parents=True)
    with np.load(source/'submission.npz') as z,np.load(fitted) as new:
        words=z['angle_words']
        ids=np.array([address(i,d,mask,bias) for i in range(len(words))])
        if sorted(ids.tolist()) != list(range(len(words))):
            raise ValueError("the address permutation leaves the legal domain")
        np.testing.assert_array_equal(new['angle_words'],words[ids])
    program=network(d,mask,bias,11)
    results=[]
    for bank in range(15):
        filename=f'angle_k_{bank}.kmb'
        p=source/filename
        physical=NativeKMB.read(p)
        before=physical.stats()
        selects=parse(p)['registers']['selection']
        ops=[Op(17 if len(w)==1 else 33,tuple(selects[q] for q in w)) for w in program]
        physical.ops=ops+physical.ops+list(reversed(ops))
        (out/filename).write_bytes(physical.to_bytes())
        result=physical.stats()
        for k in ['hmr','toffoli','qubits']:
            if result[k]!=before[k]:
                raise ValueError(f"{filename}: {k} changed")
        results.append(dict(bank=bank,input_sha256=before['sha256'],**result))
    shutil.copyfile(fitted,out/'submission.npz')
    manifest=dict(d=d,mask=mask,bias=bias,network=program,rows=len(words),
                  parent_npz=digest(source/'submission.npz'),fitted_npz=digest(fitted),
                  banks=results)
    (out/'conjugation.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('conjugated',len(results),'banks with',len(program),'selection gates per endpoint')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ['source','fitted','destination']:p.add_argument(a,type=Path)
    for a in ['d','mask','bias']:p.add_argument(a,type=int)
    a=p.parse_args();build(a.source,a.fitted,a.destination,a.d,a.mask,a.bias)
