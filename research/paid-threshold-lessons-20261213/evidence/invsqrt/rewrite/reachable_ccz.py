"""Remove phase products when the reachable guarded states admit a Clifford identity."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import kickmix
import sym
from expected import count
from inv_guard import audit
from native_kmb import NativeKMB
from temporal_scan import Gate, Tape


def search(tape, gate, local=False):
    active = tape.guard(gate)
    a,b,c = gate.wires
    goal = tape.q[a] & tape.q[b] & tape.q[c] & active
    if not goal:
        return []
    wires = list(gate.wires) if local else list(range(36))
    pool = [((),active)] + [((i,),tape.q[i]&active) for i in wires]
    pool += [((i,j),tape.q[i]&tape.q[j]&active) for i,j in combinations(wires,2)]
    basis = {}
    for pos, (_,column) in enumerate(pool):
        labels = 1 << pos
        while column:
            p = column.bit_length()
            if p not in basis:
                basis[p] = (column,labels)
                break
            row, mask = basis[p]
            column ^= row
            labels ^= mask
    recipe = 0
    while goal:
        match = basis.get(goal.bit_length())
        if match is None:
            return None
        goal ^= match[0]
        recipe ^= match[1]
    return [w for i,(w,_) in enumerate(pool) if recipe>>i&1]


def sample(gates, n):
    tape = Tape(n)
    coins = {g.pos:tape.coin(g.pos) for g in gates if g.op=='HMR'}
    output = {}
    for g in gates:
        if g.op == 'CCZ':
            result = search(tape,g,True)
            if result is None:
                result = search(tape,g)
            if result is not None:
                output[g.pos] = result
        tape.apply(g,coins,False)
    return output


def exact(gates, sampled):
    if not sampled:
        return {}
    t=Tape(0)
    coins={g.pos:t.coin(('HMR',g.pos)) for g in gates if g.op=='HMR'}
    accepted={}
    for g in gates[:max(sampled)+1]:
        if g.pos in sampled:
            old=sym.ONE
            for q in g.wires:
                old=sym.mul(old,t.q[q])
            new={}
            for term in sampled[g.pos]:
                signal=sym.ONE
                for q in term:
                    signal=sym.mul(signal,t.q[q])
                new=sym.add(new,signal)
            if not sym.mul(t.guard(g),sym.add(old,new)):
                accepted[g.pos]=sampled[g.pos]
        t.apply(g,coins,False)
    return accepted


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('parent',type=Path)
    args.add_argument('output',type=Path)
    args.add_argument('--sample',type=int,default=8192)
    a=args.parse_args()
    rows=str(kickmix.Circuit.from_file(str(a.parent))).splitlines()
    instructions=rows[23:]
    gs=[Gate.read(i,line) for i,line in enumerate(instructions)]
    candidates=sample(gs,a.sample)
    print('sampled',len(candidates),list(candidates),flush=True)
    accepted=exact(gs,candidates)
    b,guards,*_=audit(NativeKMB.read(a.parent))
    if accepted:
        result=[]
        for i,gate in enumerate(gs):
            if i not in accepted:
                result.append(instructions[i])
                continue
            suffix=f' if {gate.guard}' if gate.guard else ''
            for terms in accepted[i]:
                instructions_names={0:'NEG',1:'Z',2:'CZ'}
                result.append(' '.join([instructions_names[len(terms)],*[f'q{j}' for j in terms]])+suffix)
        kickmix.Circuit('\n'.join(rows[:23]+result)+'\n').to_file(str(a.output),format='kmb')
    report=dict(tested_ccz=sum(g.op=='CCZ' for g in gs),sampled=candidates,verified=accepted,
                old_paid_normalized_expected=sum(b.prob(guards[i]) for i in accepted),
                parent=count(str(a.parent)),
                candidate=count(str(a.output)) if accepted else None)
    a.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)


if __name__=='__main__':
    main()
