#!/usr/bin/env python3
"""Native check of the emitted norm-class mask lift on independent rank-one inputs."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

import kickmix as km
import numpy as np

from cartier_raw_abi import moments
from norm_dual_trial import BATCH, CLASSICAL_BANK, CircuitImage, MASK, boundary


def main(args):
    sys.path[:0] = [str(args.folded),str(args.runtime)]
    import folded_runtime as folded
    import score_native256 as stats

    ids = list(map(int,args.wires.read_text().split()))
    if len(set(ids))!=840 or min(ids)<0 or max(ids)>=900:
        raise ValueError("expected 840 distinct syndrome wires")
    registers = {f"S{i}":[0x80000000+q for q in ids[12*i:12*(i+1)]] for i in range(70)}
    registers.update({f"E{i}":list(range(12*i,12*(i+1))) for i in range(4095)})
    rng = np.random.default_rng(76109)
    group = np.arange(args.klass,4095,63)
    others = np.flatnonzero(np.arange(4095)%63 != args.klass)
    positions = np.concatenate((np.resize(group,BATCH//2),rng.choice(others,BATCH//2,replace=False)))
    values = rng.integers(1,4096,BATCH,dtype=np.uint16)
    syndromes = np.asarray([moments([(int(i),int(e))],70)
                            for i,e in zip(positions,values,strict=True)],dtype=np.uint16)
    s0 = ((syndromes.T[:,None,:]>>np.arange(12,dtype=np.uint16)[None,:,None])&1).reshape(840,BATCH)
    mask = rng.integers(0,4096,(BATCH,4095),dtype=np.uint16)
    mb = folded.PackedMask(mask,12)
    initial_mask = mb.words.copy()
    mb.words = np.pad(mb.words,((0,CLASSICAL_BANK),(0,0)))
    q = km.array([km.q(i) for i in ids])
    b = km.array([km.b(i) for i in [*range(MASK),*range(317401,317401+CLASSICAL_BANK)]])
    setup,phase,evaluate,wipe = boundary(args.parts)

    def replay(slices):
        image = CircuitImage(slices,registers,900,317401+CLASSICAL_BANK,folded,stats)
        runtime = folded.FoldedRuntime(args.engine,image)
        sim = runtime.Simulator(batch_size=BATCH,debug_print=False,counting_operations=True,seed=417)
        sim.use_same_registers_as(image)
        sim.write_across_shots(q,s0.astype(bool))
        sim.write_across_shots(b,mb)
        sim.do(image)
        return sim

    first = replay([setup,phase,evaluate])
    result = np.unpackbits(first.b[:MASK],axis=1,bitorder="little").reshape(4095,12,BATCH)
    masked = (result.astype(np.uint16) << np.arange(12,dtype=np.uint16)[None,:,None]).sum(axis=1).T
    affected = (masked^mask)[np.arange(BATCH),positions]&values
    expected = np.asarray([int(x).bit_count()%2 for x in affected],dtype=bool)
    last = replay([setup,phase,evaluate,evaluate,wipe])
    report = dict(shots=BATCH,seed=76109,class_index=args.klass,phase_mismatches=int(
        (first.read_phase_flipped_across_shots()^expected).sum()),
        class_mask_nonzero=int((masked[:,group]!=0).any(axis=1).sum()),
        syndrome_roundtrip_failures=int((last.read_across_shots(q)^s0).any(axis=0).sum()),
        mask_roundtrip_failure=bool(np.any(last.b[:MASK]^initial_mask)),
        extra_bits_nonzero=bool(last.b[MASK:].any()),
        inverse_changed_phase=bool((last.read_phase_flipped_across_shots()^expected).any()),
        paid=last.operation_statistics().num_toffoli_like)
    args.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(report,flush=True)
    if any(value for key,value in report.items() if key not in ("shots","seed","class_index")):
        raise SystemExit(1)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("parts","wires","folded","runtime","engine","receipt"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--klass",type=int,default=7,choices=range(63))
    main(parser.parse_args())
