"""Find and merge identical rotation activation functions on the complete tape."""

from __future__ import annotations

from argparse import ArgumentParser
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

import kickmix as km
import numpy as np

from inv_gates import load,units,write_kmb


def decimal_angle(value):
    n,d = Fraction(value).as_integer_ratio()
    with localcontext() as ctx:
        ctx.prec = 160
        text = format(Decimal(n)/Decimal(d),"f")
    return text if "." in text else text+".0"


def with_angle(gate,angle):
    suffix = "" if gate.condition is None else f" if b{gate.condition}"
    return f"Z_POW q{gate.qubits[0]} {decimal_angle(Fraction(angle)%2)}{suffix}"


def probe(registers,gates,positions):
    lines = [g.source for g in gates]
    for index,pc in enumerate(positions):
        lines[pc] = with_angle(gates[pc],Fraction(1,1<<(63-index)))
    return km.Circuit("\n".join((*registers,*lines))+"\n")


def lane_phases(judge,circuit,selection,seed):
    x,work = judge.validate_registers(circuit,judge.ProblemSpecInvSqrt.for_n_p(10))
    s = km.Simulator(batch_size=len(selection),debug_print=False,counting_operations=True,seed=seed)
    s.use_same_registers_as(circuit)
    s.write_across_shots(x,judge.to_bits(selection,22))
    s.do(circuit)
    if not np.array_equal(judge.from_bits(s.read_across_shots(x)),selection) or s.read_across_shots(work).any():
        raise ValueError("Probe did not restore the x input and scratch")
    phase = np.fromiter((judge.half_turns_to_units(s.read_shot_phase(i))
                         for i in range(len(selection))),dtype=np.uint64,count=len(selection))
    stats = s.operation_statistics()
    return phase,(stats.num_toffoli_like,stats.num_t_like,stats.num_z_pow(min_clifford_hierarchy_level=4))


def matching_columns(judge,marker,positions):
    rng = np.random.default_rng(43837)
    cuts = [2**i for i in range(1,22)]
    boundary = [v+d for v in cuts for d in range(-3,4) if 1<=v+d<=3133452]
    x = np.asarray([*range(1,2049),*boundary,*rng.integers(1,3133453,8192)],dtype=np.uint64)
    phases = np.concatenate([lane_phases(judge,marker,x,s)[0] for s in (371,1379,91576)])
    bits = [np.packbits(((phases>>i)&1).astype(bool)).tobytes() for i in range(len(positions))]
    groups = defaultdict(list)
    for pc,mask in zip(positions,bits,strict=True):
        groups[mask].append(pc)
    return [group for group in groups.values() if len(group)>1],len(phases)


def main():
    parser = ArgumentParser()
    parser.add_argument("parent",type=Path)
    parser.add_argument("candidate",type=Path)
    parser.add_argument("verifier",type=Path)
    args=parser.parse_args()
    sys.path.insert(0,str(args.verifier.parent))
    import verify_submission_invsqrt as judge

    c,regs,gates = load(args.parent)
    positions = [i for i,g in enumerate(gates) if g.angle is not None]
    if len(positions)>=62:
        raise ValueError("The marker must fit below the sign bit")
    marker=probe(regs,gates,positions)
    matches,n=matching_columns(judge,marker,positions)
    dest = args.candidate
    lines = [g.source for g in gates]
    accepted=[]
    for group in matches:
        # Selection histories can make conditional gates execute at different
        # rates. Prefer an unconditional anchor only for unconditional groups.
        if any(gates[pc].condition is not None for pc in group):
            continue
        costs = [judge.z_pow_class(gates[pc].angle) for pc in group]
        if "rotation" not in costs and "t" not in costs:
            continue
        angle = sum((gates[i].angle for i in group),Fraction(0)) % 2
        if len(set(group))!=len(group):
            raise ValueError("Overlapping rotation groups")
        for i in group:
            lines[i] = ""
        if angle:
            lines[group[0]] = with_angle(gates[group[0]],angle)
        accepted.append(dict(operations=group,prior_classes=costs,combined_half_turns=str(angle)))
    record = dict(parent_sha256=hashlib.sha256(args.parent.read_bytes()).hexdigest(),
                  sampled_shots=n, matching_groups=matches, accepted_groups=accepted)
    if accepted:
        record["candidate_sha256"]=write_kmb(regs,[s for s in lines if s],dest)
    dest.with_suffix(".rotation-search.json").write_text(
        json.dumps(record,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(record),flush=True)


if __name__=="__main__":
    main()
