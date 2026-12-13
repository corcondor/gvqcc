"""Propose paid-gate pairs by the full data/readout differential; replay each proposal."""
import argparse
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path

import kickmix
import numpy as np

from temporal_scan import Gate, Tape


def sample_trace(gates,n,seed):
    trace=Tape(n)
    rng=np.random.default_rng(seed)
    if seed:
        xs=np.r_[np.arange(1,n//2+1,dtype=np.uint32),rng.integers(n//2+1,3133453,n-n//2,dtype=np.uint32)]
        trace.q=[int.from_bytes(np.packbits(xs>>q&1,bitorder='little'),'little') for q in range(22)]+[0]*14
    coins={gate.pos:rng.bytes((n+7)//8) for gate in gates if gate.op=='HMR'}
    coins={i:int.from_bytes(mask,'little')&trace.one for i,mask in coins.items()}
    masks={}
    for gate in gates:
        if gate.op in {'HMR','CCX','CSWAP','CX','SWAP','Z_POW'}:
            controls=tuple(trace.q[q] for q in gate.wires) if gate.op in {'CCX','CSWAP'} else ()
            masks[gate.pos]=(trace.guard(gate),controls)
        trace.apply(gate,coins,False)
    return trace,coins,masks


def differential(gates,masks,n,seed):
    rng=np.random.default_rng(seed)
    observers=rng.integers(0,2**64,(36,n),dtype=np.uint64)
    out={}

    def selection(mask):
        return np.unpackbits(np.frombuffer(mask.to_bytes((n+7)//8,'little'),dtype=np.uint8),
                             count=n,bitorder='little').astype(bool)

    def signature(v,delta):
        return int(np.bitwise_xor.reduce(v[selection(delta)],initial=np.uint64(0)))

    for gate in reversed(gates):
        op,w=gate.op,gate.wires
        if gate.pos not in masks:
            continue
        enabled,signals=masks[gate.pos]
        if op=='CCX':
            a,b,t=w
            out[gate.pos]=signature(observers[t],enabled&signals[0]&signals[1])
            where=selection(enabled&signals[1]); observers[a,where]^=observers[t,where]
            where=selection(enabled&signals[0]); observers[b,where]^=observers[t,where]
        elif op in ('CSWAP','SWAP'):
            a,b=w[-2:]
            if op=='CSWAP':
                out[gate.pos]=signature(observers[a]^observers[b],enabled&signals[0]&(signals[1]^signals[2]))
                where=selection(enabled&(signals[1]^signals[2])); observers[w[0],where]^=observers[a,where]^observers[b,where]
                enabled &= signals[0]
            where=selection(enabled)
            observers[[a,b],:]=np.where(where[None,:],observers[[b,a],:],observers[[a,b],:])
        elif op=='CX':
            a,b=w
            where=selection(enabled); observers[a,where]^=observers[b,where]
        elif op=='HMR':
            observers[w[0],selection(enabled)]=0
        elif op=='Z_POW':
            where=selection(enabled)
            labels=rng.integers(0,2**64,n,dtype=np.uint64)
            observers[w[0],where] ^= labels[where]
    return out


def replay_pairs(gates,n,seed,proposals):
    original,coins,_=sample_trace(gates,n,seed)
    model=Tape(n)
    rng=np.random.default_rng(seed)
    if seed:
        xs=np.r_[np.arange(1,n//2+1,dtype=np.uint32),rng.integers(n//2+1,3133453,n-n//2,dtype=np.uint32)]
        model.q=[int.from_bytes(np.packbits(xs>>q&1,bitorder='little'),'little') for q in range(22)]+[0]*14
    base_rot={}
    base_sign=0
    first=set(edit[0] for edit in proposals)
    start={}
    for gate in gates:
        if gate.pos in first:
            start[gate.pos]=model.fork()
        model.apply(gate,coins,True)
        if gate.op=='Z_POW':
            base_rot[gate.pos]=model.rotations[-1][1]
        base_sign ^= model.sign
        model.sign=0
    assert model.q==original.q
    surviving=[]
    for skip in proposals:
        test=start[skip[0]].fork()
        for gate in gates[skip[0]:]:
            if gate.pos in skip:
                continue
            test.apply(gate,coins,True)
            if gate.op=='Z_POW' and test.rotations[-1][1]!=base_rot[gate.pos]:
                break
        else:
            if test.q==original.q:
                output={'removed':skip}
                # Compare suffix only, from the same exact saved state.
                reference=start[skip[0]].fork()
                for gate in gates[skip[0]:]:
                    reference.apply(gate,coins,True)
                output['sample_phase_bad']=(test.sign^reference.sign).bit_count()
                surviving.append(output)
    return surviving


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('--samples',type=int,default=2048)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    lines=str(kickmix.Circuit.from_file(str(args.parent))).splitlines()[23:]
    gates=[Gate.read(i,line) for i,line in enumerate(lines)]
    first={}
    second={}
    for labels,seed in ((first,817),(second,211)):
        _,_,masks=sample_trace(gates,args.samples,seed)
        labels.update(differential(gates,masks,args.samples,seed+1))
    classes=defaultdict(list)
    for gate,id1 in first.items():
        classes[id1,second[gate]].append(gate)
    singles=[(i,) for i in classes[0,0]]
    pairs=[tuple(sorted(ij)) for key,values in classes.items() if key!=(0,0) for ij in combinations(values,2)]
    proposals=sorted(singles+pairs)
    print('tested paid',len(first),'zero linearized single',len(singles),'equal nonzero pairs',len(pairs),flush=True)
    replay=replay_pairs(gates,8192,591,proposals)
    for item in replay:
        item['instructions']=[lines[i] for i in item['removed']]
    receipt=dict(observed_paid_ops=len(first),linearized_samples_per_seed=args.samples,
                 potential_singles=len(singles),potential_pairs=len(pairs),sampled_data_matches=replay,
                 scope='First-order candidate generation; replay samples are not full-input or phase proofs.')
    args.output.write_text(json.dumps(receipt,indent=2)+'\n')
    print(receipt,flush=True)


if __name__=='__main__':
    main()
