#!/usr/bin/env python3
"""Circuit family: use one phase rotation for an XOR of clauses with a common factor."""
import argparse,json,hashlib
from fractions import Fraction
from pathlib import Path
import numpy as np
import kickmix as km

def emit(s,k,shared):
    # x holds s shared input literals and k distinct data-tail literals.
    # t holds the XOR of all clauses and is later restored.
    n=s+k;t=n;a=n+1
    reg=[f'APPEND_TO_REGISTER q{j} r0' for j in range(n)]+['REGISTER r0 "x"']
    prefix=[]
    if s>1:
        prefix=[f'CCX q0 q1 q{n+2}']+[f'CCX q{n+j} q{j} q{n+j+1}' for j in range(2,s)]
    p=0 if s==1 else n+s
    def contribute(q):
        return prefix+[f'CCX q{p} q{q} q{t}']+prefix[::-1]
    if shared:
        par=[f'CX q{j} q{a}' for j in range(s,n)]
        mid=par+contribute(a)+par[::-1]
    else:
        mid=[g for j in range(s,n) for g in contribute(j)]
    return km.Circuit('\n'.join(reg+mid+[f'Z_POW q{t} 0.125']+mid[::-1])+'\n')

def verify(c,s,k):
    n=s+k; size=2048;rng=np.random.default_rng(319)
    inv=km.Simulator(batch_size=size,debug_print=False,counting_operations=True,seed=1743)
    # Positive-prefix rows cannot be left to rare random hits.
    x=rng.integers(0,2,size=(size,n),dtype=np.uint8).astype(bool)
    x[:size//2,:s]=True;x[size//2:size*3//4,:s]=True
    x[np.arange(size//2,size*3//4),np.arange(size//4)%s]=False
    z=x[:,:s].all(axis=1)&np.logical_xor.reduce(x[:,s:],axis=1)
    inv.clear_for_shot()
    inv.write_across_shots([km.q(j) for j in range(n)],np.ascontiguousarray(x.T))
    inv.do(c)
    assert np.array_equal(inv.read_across_shots([km.q(j) for j in range(n)]),x.T)
    assert not inv.read_across_shots([km.q(j) for j in range(n,c.num_qubits)]).any()
    angle=[Fraction(str(inv.read_shot_phase(i))) for i in range(size)]
    assert all(float(v)==(0.125 if flag else 0) for v,flag in zip(angle,z))
    stat=inv.operation_statistics()
    return dict(paid=float(stat.num_toffoli_like)/size,shots=size,ones=int(z.sum()),width=c.num_qubits)

def main(out):
    out.mkdir(exist_ok=True,parents=True);rows=[]
    for s,k in [(2,2),(4,4),(8,8),(16,16),(32,32),(32,64),(64,128)]:
        d={}
        for shared in (False,True):
            c=emit(s,k,shared)
            p=out/f'prefix_{s}_tails_{k}_shared_{int(shared)}.kmb'
            c.to_file(p,format='kmb')
            dt=verify(km.Circuit.from_file(str(p)),s,k)
            dt.update(serialized_sha256=hashlib.sha256(p.read_bytes()).hexdigest())
            expect=2*(2*s-1)*(1 if shared else k)
            assert dt['paid']==expect
            d[str(shared)]=dt
        print(s,k,d,flush=True)
        rows.append(dict(prefix=s,tails=k,naive=d['False'],shared=d['True']))
    (out/'scaling.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('out',type=Path);a=p.parse_args();main(a.out)
