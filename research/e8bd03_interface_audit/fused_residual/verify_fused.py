"""Paired full-state/phase/next-coin verification of the standalone 900Q detector."""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import random
import time
import struct

import kickmix as km
import numpy as np
import donor_mixed as donor
from compile_fused import make
from primitives import bits, Q, R, W

ROOT=Path(__file__).resolve().parent
OUT=ROOT.parent/'artifacts'/'fused_residual'


def provenance():
    p=json.loads((ROOT/'provenance.json').read_text())
    for row in p['sources']:
        assert hashlib.sha256((ROOT/row['saved_as']).read_bytes()).hexdigest()==row['sha256']
    return p


def replay(c,shown,rows,res,seed,observer):
    """Independent bit-parallel gate semantics, including active paid counts."""
    n=len(rows);rng=random.Random(seed);mask=(1<<n)-1
    q=[0]*Q;b=[0]*c.B;stack=[mask];phase=0;paid=ccx=0
    for lane,row in enumerate(rows):
        for j,x in enumerate(row):
            for k in bits(x):q[12*j+k]|=1<<lane
    initial=q[:]
    for t,a,d,z,m,k in c.g:
        if t==129:stack.append(stack[-1]&b[k]);continue
        if t==1:stack.pop();continue
        act=stack[-1]&(b[k] if t&128 else mask);op=t&127
        if op in (48,49):paid+=act.bit_count()
        if op==49:ccx+=act.bit_count()
        if op==64:b[m]&=~act
        elif op==65:b[m]|=act
        elif op==66:b[m]^=act
        elif op==17:q[a]^=act
        elif op==33:q[d]^=q[a]&act
        elif op==49:q[z]^=q[a]&q[d]&act
        elif op==48:phase^=q[a]&q[d]&q[z]&act
        elif op==32:phase^=q[a]&q[d]&act
        elif op==80:
            coin=rng.getrandbits(n);phase^=q[a]&coin&act;q[a]&=~act
            b[m]=(b[m]&~act)|(coin&act)
        else:raise ValueError(op)
    assert len(stack)==1 and q==initial
    want=sum(donor.expected(r,b,shown,i)<<i for i,r in enumerate(res))
    assert phase==want
    keep={x for g in shown for x in g}
    if observer is not None:keep.add(observer)
    assert all(not x for i,x in enumerate(b) if i not in keep)
    if observer is not None:
        ones=b[observer].bit_count()
        assert paid==617*n+23*ones and ccx==616*n+22*ones
    else:assert paid==640*n and ccx==639*n
    return dict(seed=seed,shots=n,errors=0,paid=paid,ccx=ccx,
                collisions=sum(bool(phase>>i&1) and any(r) for i,r in enumerate(res)))


def native(c,shown,path,initial,res,seed,observer,*,probe=None):
    circ=km.Circuit.from_file(str(path))
    assert circ.num_qubits==900
    assert int(circ.operation_statistics().num_toffoli_like)==640
    n=initial.shape[1]
    sim=km.Simulator(batch_size=n,seed=seed,counting_operations=True)
    sim.use_same_registers_as(circ)
    qs=km.array([km.q(i) for i in range(Q)])
    sim.write_across_shots(qs,initial);sim.do(circ)
    state=sim.read_across_shots(qs)
    want_state=initial.copy()
    if probe is not None:want_state[899]=False
    assert np.array_equal(state,want_state)
    cl=sim.read_across_shots(km.array([km.b(i) for i in range(c.B)]))
    keep={x for g in shown for x in g}
    if observer is not None:keep.add(observer)
    if probe is not None:keep.add(probe)
    other=[i for i in range(c.B) if i not in keep]
    assert not cl[other].any()
    packed=[0]*c.B
    for i in keep:packed[i]=sum(int(x)<<j for j,x in enumerate(cl[i]))
    want=np.array([bool(donor.expected(r,packed,shown,i)) for i,r in enumerate(res)])
    if probe is not None:want^=cl[probe]
    phase=sim.read_phase_flipped_across_shots()
    assert np.array_equal(phase,want)
    paid=int(sim.operation_statistics().num_toffoli_like)
    ones=None if observer is None else int(cl[observer].sum())
    assert paid==(640*n if ones is None else 617*n+23*ones),(paid,ones,n)
    ccx=639*n if ones is None else 616*n+22*ones
    return dict(seed=seed,shots=n,errors=0,paid_total=paid,paid_mean=paid/n,
                executed_ccx_from_branch_counts=ccx,executed_ccx_mean=ccx/n,
                executed_instructions=int(sim.operation_statistics().num_instructions),
                conditional_coin_ones=ones,
                collisions=sum(bool(phase[i]) and any(r) for i,r in enumerate(res))),\
        (state,phase,[cl[g] for g in shown],None if probe is None else cl[probe])


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--shots',type=int,default=512)
    ap.add_argument('--out',type=Path,default=ROOT.parent/'fused_residual_receipt.json')
    args=ap.parse_args();start=time.time();OUT.mkdir(parents=True,exist_ok=True)
    p=provenance();rows,res=donor.fixtures(args.shots)
    initial=np.zeros((Q,args.shots),bool)
    for lane,row in enumerate(rows):
        for j,x in enumerate(row):
            for k in bits(x):initial[12*j+k,lane]=True
    variants=[]
    old,shown=donor.make(True)
    variants.append(('pr384',old,shown,dict(conditional_debt=False,root_coin_observer=None)))
    for name,conditional in [('fused_unconditional',False),('fused_conditional',True)]:
        c,shown,info=make(True,conditional_debt=conditional)
        variants.append((name,c,shown,info))
    results=[];snapshots={}
    for name,c,shown,info in variants:
        ct=Counter(t&127 for t,*_ in c.g)
        path=OUT/f'{name}.kmb';sha=c.write(path)
        data=dict(name=name,instructions=len(c.g),bits=c.B,static_ccx=ct[49],static_ccz=ct[48],
                  static_paid=ct[49]+ct[48],hmr=ct[80],sha256=sha,details=info,
                  replay=[],native=[],native_next_coin=[])
        for seed in (17,391,20261129):
            data['replay'].append(replay(c,shown,rows,res,seed,info['root_coin_observer']))
            row,snap=native(c,shown,path,initial,res,seed,info['root_coin_observer'])
            data['native'].append(row)
            if name=='pr384':snapshots[seed]=snap
            else:
                ref=snapshots[seed]
                assert np.array_equal(snap[0],ref[0]) and np.array_equal(snap[1],ref[1])
                assert all(np.array_equal(a,b) for a,b in zip(snap[2],ref[2]))
        # Append an observable quantum HMR, checking the RNG stream after component.
        probe=c.alloc(1)[0];c.qx(899);c.hmr(899,probe);probe_path=OUT/f'{name}.probe.kmb';c.write(probe_path)
        probe_input=initial
        for seed in (17,391,20261129):
            row,snap=native(c,shown,probe_path,probe_input,res,seed,info['root_coin_observer'],probe=probe)
            data['native_next_coin'].append(row)
            if name=='pr384':snapshots['probe',seed]=snap
            else:
                ref=snapshots['probe',seed]
                assert all(np.array_equal(snap[i],ref[i]) for i in (0,1,3))
        print(name,len(c.g)-2,'ops',data['native'],flush=True);results.append(data)
    # Clean public artifact retains no sampler bits, nor a diagnostic root coin.
    clean,unused,info=make(False);clean_path=OUT/'fused.clean.kmb';clean_sha=clean.write(clean_path)
    qs=km.array([km.q(i) for i in range(Q)])
    for seed in (17,391,20261129):
        circ=km.Circuit.from_file(str(clean_path));sim=km.Simulator(batch_size=args.shots,seed=seed,counting_operations=True)
        sim.use_same_registers_as(circ);sim.write_across_shots(qs,initial);sim.do(circ)
        assert np.array_equal(sim.read_across_shots(qs),initial)
        assert not sim.read_across_shots(km.array([km.b(i) for i in range(clean.B)])).any()
        assert np.array_equal(sim.read_phase_flipped_across_shots(),snapshots[seed][1])
    q=4096
    evaluation_bound=(1+Fraction(2,q))**2*Fraction(2**16,q**6)
    bound=Fraction(1,2**55)+evaluation_bound
    # Nonbase roots occur in conjugate pairs: x+l<=32 and x*l<=256.
    assert max(x*l for x in range(0,33,2) for l in range(33-x))==256
    receipt=dict(scope='Standalone 900Q AB+CD residual detector; no full decoder splice',
        baseline=p,variants=results,clean=dict(**info,sha256=clean_sha),
        fixtures=dict(shots=args.shots,seed=20261129,
            sha256=hashlib.sha256(b''.join(struct.pack('<H',v) for row in rows for v in row)).hexdigest(),
            types=['AB+AB','AB+BA','random AB+CD','32 distinct base roots']),
        paired_seeds=[17,391,20261129],same_sampled_parameters=True,full_quantum_state_errors=0,
        private_classical_errors=0,phase_errors=0,next_observable_hmr_errors=0,
        collision_bound=dict(numerator=bound.numerator,denominator=bound.denominator,upper=float(bound)),
        expected_executed_paid=628.5,expected_executed_ccx=627,
        full_decoder_verified=False,official_score_updated=False,seconds=time.time()-start)
    args.out.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print('wrote',args.out,'seconds',receipt['seconds'],flush=True)


if __name__=='__main__':main()
