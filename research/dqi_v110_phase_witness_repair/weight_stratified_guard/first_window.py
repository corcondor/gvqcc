"""Continuity of native inverse and conservative exact pair cancellation."""
import json
import numpy as np
import kickmix as km
from pathlib import Path

def commute(cur,pending):
    op,a,b,t=cur
    _,x,y,z=pending
    dt=b if op==33 else t
    ctr=(a,) if op==33 else (a,b)
    return dt not in (x,y) and z not in ctr

def simplify(seq):
    keep=[]
    stack={}
    for j,g in enumerate(seq):
        op,a,b,t=g
        key=(49,min(a,b),max(a,b),t)
        if op==49 and key in stack:
            keep[stack.pop(key)]=None
            continue
        stack={k:i for k,i in stack.items() if commute(g,k)}
        if op==49:stack[key]=len(keep)
        keep.append(g)
    return [x for x in keep if x is not None]

def circuit(seq):
    ss=['APPEND_TO_REGISTER q899 r0','REGISTER r0']
    for op,a,b,t in seq:
        if op==49:ss.append(f"CCX q{a} q{b} q{t}")
        else:ss.append(f"CX q{a} q{b}")
    return km.Circuit('\n'.join(ss))

if __name__=='__main__':
    seq=[tuple(map(int,a.split())) for a in Path('first_window.ops').read_text().splitlines()]
    assert len(seq)==125000
    comp=simplify(seq)
    rng=np.random.default_rng(4309)
    z=rng.integers(2,size=(900,1024),dtype=np.uint8).astype(bool)
    qr=km.array([km.q(i) for i in range(900)])
    out=[]
    for gates in (seq, comp):
        fwd=circuit(gates);rev=circuit(gates[::-1])
        sim=km.Simulator(batch_size=1024,seed=66,counting_operations=True,debug_print=False)
        sim.use_same_registers_as(fwd);sim.write_across_shots(qr,z);sim.do(fwd)
        forward=sim.read_across_shots(qr)
        assert not sim.read_phase_flipped_across_shots().any()
        sim.do(rev);assert np.array_equal(sim.read_across_shots(qr),z)
        assert not sim.read_phase_flipped_across_shots().any()
        out.append(forward)
    assert np.array_equal(*out)
    print(json.dumps(dict(scope='unitary slice with the native frozen scope active, not a full splice',
        qubits=900,fixtures=1024,before_ops=len(seq),after_ops=len(comp),
        before_paid=sum(x[0]==49 for x in seq),after_paid=sum(x[0]==49 for x in comp),
        forward_mismatches=0,inverse_mismatches=0,phase_mismatches=0),indent=2))
