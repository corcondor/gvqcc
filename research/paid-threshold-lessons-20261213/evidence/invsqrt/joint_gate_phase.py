"""Search joint arithmetic-removal and phase-removal candidates on the changed tape."""
import argparse
import json
from pathlib import Path

import kickmix
import numpy as np

from pullback_pairs import sample_trace
from temporal_scan import Gate, Tape


def phase_scout(gates, n, seed, removed):
    reference, coins, _ = sample_trace(gates,n,seed)
    initial = Tape(n)
    rng=np.random.default_rng(seed)
    xs=np.r_[np.arange(1,n//2+1,dtype=np.uint32),rng.integers(n//2+1,3133453,n-n//2,dtype=np.uint32)]
    initial.q=[int.from_bytes(np.packbits(xs>>q&1,bitorder='little'),'little') for q in range(22)]+[0]*14
    sought=set(removed)
    baseline=initial.fork()
    state={}
    old={}
    for gate in gates:
        if gate.pos in sought:
            state[gate.pos]=(baseline.fork(),dict(old),baseline.sign)
        if gate.op=='CCZ':
            a,b,c=gate.wires
            old[gate.pos]=baseline.guard(gate)&baseline.q[a]&baseline.q[b]&baseline.q[c]
        baseline.apply(gate,coins,True)
    assert baseline.q==reference.q
    solutions=[]
    for position in removed:
        trial, terms, paid_prefix=state[position]
        for gate in gates[position+1:]:
            if gate.op=='CCZ':
                a,b,c=gate.wires
                terms[gate.pos]=trial.guard(gate)&trial.q[a]&trial.q[b]&trial.q[c]
            trial.apply(gate,coins,True)
        baseline_rotations=[(pos,v) for pos,v in baseline.rotations if pos>position]
        if trial.q!=baseline.q or trial.rotations!=baseline_rotations:
            continue
        desired=trial.sign^baseline.sign^paid_prefix
        lookup={}
        matches=[]
        for i,p in terms.items():
            if not p:
                continue
            if p==desired:
                matches.append((i,))
            if (desired^p) in lookup:
                matches.extend((j,i) for j in lookup[desired^p])
            lookup.setdefault(p,[]).append(i)
        if matches:
            solutions.append(dict(deleted_ccx=position, deleted_phase_choices=matches,
                                  sampled_debt_rows=desired.bit_count()))
    return solutions


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent',type=Path)
    parser.add_argument('prior',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    lines=str(kickmix.Circuit.from_file(str(args.parent))).splitlines()[23:]
    gates=[Gate.read(i,line) for i,line in enumerate(lines)]
    prior=json.loads(args.prior.read_text())
    removed=[record['removed'][0] for record in prior['sampled_data_matches'] if len(record['removed'])==1]
    solutions=phase_scout(gates,8192,877,removed)
    seed2=phase_scout(gates,8192,127,[r['deleted_ccx'] for r in solutions]) if solutions else []
    echoed={r['deleted_ccx']:{tuple(m) for m in r['deleted_phase_choices']} for r in seed2}
    survivors=[dict(arithmetic=r['deleted_ccx'],phase_gates=m) for r in solutions
               for m in r['deleted_phase_choices'] if tuple(m) in echoed.get(r['deleted_ccx'],set())]
    out=dict(parent=args.parent.name, arithmetics_screened=len(removed), first_seed=solutions,
             two_seed_candidates=survivors, scope='sampled joint gate-removal screen')
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)


if __name__=='__main__':
    main()
