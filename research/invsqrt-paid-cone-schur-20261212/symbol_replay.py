#!/usr/bin/env python3
"""Prove independence from all measurement transcripts for phase-only feedforward."""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
import collections,json,math
import numpy as np
import kickmix as km
N=3133452;U=1<<64
def pack(x):return int.from_bytes(np.packbits(x,bitorder='little'),'little')
def unpack(i):return np.unpackbits(np.frombuffer(i.to_bytes((N+7)//8,'little'),np.uint8),count=N,bitorder='little')
def run(p):
    c=km.Circuit.from_file(str(p));L=str(c).splitlines()
    x=np.arange(1,N+1,dtype=np.uint32); input=[pack((x>>i)&1) for i in range(22)]
    q=input.copy()+[0]*(c.num_qubits-22); ones=(1<<N)-1
    branches={}; proof={}; stats=collections.Counter(); total=np.zeros(N,np.uint64)
    for i,l in enumerate(L):
        op,*a=l.split();w=[int(z[1:]) for z in a if z.startswith('q')]
        stats[op]+=1
        if 'if' in a:
            assert op=='CZ' and len(a)==4
            b=int(a[-1][1:]);assert b in branches
            branches[b]^=q[w[0]]&q[w[1]]
        elif op=='HMR':
            t=w[0];b=int(a[1][1:]);assert b not in branches
            branches[b]=q[t];proof[b]=i;q[t]=0
        elif op=='CX':q[w[1]]^=q[w[0]]
        elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
        elif op=='X':q[w[0]]^=ones
        elif op=='CSWAP':
            t=q[w[0]]&(q[w[1]]^q[w[2]])
            q[w[1]]^=t;q[w[2]]^=t
        elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        elif op=='Z_POW':
            a=Fraction(a[1])*(U//2);assert a.denominator==1
            np.add(total,np.uint64(int(a)%U),out=total,where=unpack(q[w[0]]).view(bool))
        elif op in ('CZ','Z','NEG'):
            sign=ones
            for v in w:sign&=q[v]
            np.add(total,np.uint64(U//2),out=total,where=unpack(sign).view(bool))
        else: assert op in ('APPEND_TO_REGISTER','REGISTER'),op
    bad={int(b):dict(at=proof[b],inputs=v.bit_count()) for b,v in branches.items() if v}
    roots=[math.isqrt((1<<130)//x) for x in range(1,N+1)]
    T=np.fromiter((((z+1)//2)%U for z in roots),np.uint64,count=N)
    tol=np.fromiter((z>>25 for z in roots),np.int64,count=N)
    g=tol-np.abs((total-T).view(np.int64))
    r=dict(file_sha256=sha256(p.read_bytes()).hexdigest(),inputs=N,coins=len(branches),nonzero_sign_coefficients=bad,
        independent_of_every_measurement_transcript=not bad,phase_margin_ticks=int(g.min()),phase_failures=int((g<0).sum()),
        input_restored=q[:22]==input,all_ancilla_clear=not any(q[22:]),stats=dict(stats))
    return r,total
def main(a):
    d,v=run(a.src);res=dict(replay=d)
    if a.compare:
        old,w=run(a.compare);res.update(reference=old,phase_mismatches=int(np.count_nonzero(v!=w)))
    a.out.write_text(json.dumps(res,indent=2)+'\n')
    print({k:v for k,v in res.items()},flush=True)
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('src',type=Path);p.add_argument('--compare',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
