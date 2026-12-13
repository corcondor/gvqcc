"""Resynthesize actual AND outputs only on the inputs and histories that observe them."""
import argparse
import json
from pathlib import Path

import kickmix
import numpy as np

from pullback_pairs import sample_trace
import sym
from temporal_scan import Gate,Tape
from expected import count


def affine_columns(state,gate,coin_depth):
    target=gate.wires[-1]
    columns=[((None,None),state.one)]+[((q,None),v) for q,v in enumerate(state.q) if q!=target]
    bits=[(b,v) for b,v in state.bits.items() if v and v!=state.one and b!=gate.guard][-coin_depth:] if coin_depth else []
    return columns+[((q,b),state.mul(v,en)) for b,en in bits for (q,_),v in columns]


def solve(columns,wanted,observed):
    rows={}
    tags=[]
    for tag,val in columns:
        vec=val&observed
        code=1<<len(tags)
        while vec:
            pivot=vec.bit_length()-1
            old=rows.get(pivot)
            if old is None:
                rows[pivot]=(vec,code)
                tags.append(tag)
                break
            v,c=old
            vec^=v
            code^=c
    val=wanted&observed
    code=0
    while val:
        old=rows.get(val.bit_length()-1)
        if old is None:
            return None
        v,c=old
        val^=v
        code^=c
    return [tag for i,tag in enumerate(tags) if code>>i&1]


def replay_candidates(gates, positions,n,seed,known_bits):
    original,coins,_=sample_trace(gates,n,seed)
    model=Tape(n)
    rng=np.random.default_rng(seed)
    xs=np.r_[np.arange(1,n//2+1,dtype=np.uint32),rng.integers(n//2+1,3133453,n-n//2,dtype=np.uint32)]
    model.q=[int.from_bytes(np.packbits(xs>>q&1,bitorder='little'),'little') for q in range(22)]+[0]*14
    reference={}
    positions=set(positions)
    for gate in gates:
        if gate.pos in positions:
            reference[gate.pos]=model.fork(),model.sign
        model.apply(gate,coins,True)
    assert model.q==original.q
    possible=[]
    for position,(prefix,prefix_sign) in reference.items():
        gate=gates[position]
        if gate.op!='CCX':
            continue
        trial=prefix.fork()
        enable=prefix.guard(gate)
        trial.apply(gate,coins,True)
        trial.q[gate.wires[-1]]^=enable
        for operation in gates[position+1:]:
            trial.apply(operation,coins,True)
        observed=trial.sign^model.sign^prefix_sign
        for x,y in zip(model.q,trial.q):
            observed|=x^y
        baseline_rotations=[(i,mask) for i,mask in model.rotations if i>position]
        assert len(baseline_rotations)==len(trial.rotations)
        for (_,a),(_,b) in zip(baseline_rotations,trial.rotations):
            observed|=a^b
        columns=affine_columns(prefix,gate,known_bits)
        want=prefix.q[gate.wires[0]]&prefix.q[gate.wires[1]]
        found=solve(columns,want,observed)
        possible.append(dict(position=position,observable_samples=observed.bit_count(),
                             total_samples=n,fitted=found))
    return possible


def replacements(gate,tags):
    target=f'q{gate.wires[-1]}'
    lines=[f'PUSH_CONDITION if {gate.guard}'] if gate.guard else []
    for q,b in tags:
        operation=f'CX q{q} {target}' if q is not None else f'X {target}'
        lines.append(operation+(f' if {b}' if b else ''))
    return lines+(['POP_CONDITION'] if gate.guard else [])


def test_exact(gates,edits,lo,hi):
    n=hi-lo
    sym.N=n
    sym.ALL=(1<<n)-1
    sym.ONE={frozenset():sym.ALL}
    old=Tape(0)
    xs=np.arange(lo,hi,dtype=np.uint32)
    old.q=[sym.scalar(int.from_bytes(np.packbits(xs>>q&1,bitorder='little'),'little'))
           for q in range(22)]+[{}]*14
    coins={gate.pos:old.coin(gate.pos) for gate in gates if gate.op=='HMR'}
    start=min(edits)
    for gate in gates[:start]:
        old.apply(gate,coins,False)
    new=old.fork()
    for gate in gates[start:]:
        old.apply(gate,coins,True)
        if gate.pos in edits:
            for row in edits[gate.pos]:
                new.apply(Gate.read(gate.pos,row),coins,True)
        else:
            new.apply(gate,coins,True)
        if (gate.pos>=max(edits) and gate.pos%32==31 and old.q==new.q and old.bits==new.bits
                and old.stack==new.stack):
            break
    return dict(data=old.q==new.q, phase=not sym.add(old.sign,new.sign),
                angle_observables=old.rotations==new.rotations, classical=old.bits==new.bits)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('prior',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    domain=3133452
    lines=str(kickmix.Circuit.from_file(str(args.parent))).splitlines()
    gates=[Gate.read(i,v) for i,v in enumerate(lines[23:])]
    source=json.loads(args.prior.read_text())
    positions=[r['removed'][0] for r in source['sampled_data_matches'] if len(r['removed'])==1]
    trials=replay_candidates(gates,positions,8192,619,16)
    finalists=[x for x in trials if x['fitted'] is not None]
    verified=[]
    edits={}
    print('masked affine solutions',len(finalists),flush=True)
    for trial in finalists:
        i=trial['position']
        rows=replacements(gates[i],trial['fitted'])
        candidate={**edits,i:rows}
        status=test_exact(gates,candidate,1<<20,(1<<20)+(1<<15))
        print('certification first independent block',i,status,flush=True)
        verified.append(dict(position=i,initial_block_checks=status,all_inputs=False))
        if all(status.values()):
            for lo in range(1,domain+1,1<<17):
                hi=min(lo+(1<<17),domain+1)
                status=test_exact(gates,candidate,lo,hi)
                if not all(status.values()):
                    verified[-1]['counterexample_block']=[lo,hi]
                    verified[-1]['checks']=status
                    break
            else:
                verified[-1]['all_inputs']=True
                verified[-1]['checks']=status
                edits=candidate
    result=dict(total_proposals=len(positions),trials=trials,full_domain_checks=verified,
                changed_positions=sorted(edits),final=None)
    if edits:
        target=args.output.with_suffix('.kmb')
        output=lines[:23]+[row for i,r in enumerate(lines[23:]) for row in edits.get(i,[r])]
        circuit=kickmix.Circuit('\n'.join(output)+'\n')
        circuit.to_file(str(target),format='kmb')
        assert str(kickmix.Circuit.from_file(str(target))).splitlines()==output
        result['final']=count(target)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='trials'},flush=True)


if __name__=='__main__':
    main()
