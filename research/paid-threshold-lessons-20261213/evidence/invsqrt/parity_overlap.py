"""Measure optimistic exact T-word cancellation across distant paid phase gates."""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import kickmix

import sym
from inv_guard import audit
from native_kmb import NativeKMB
from temporal_scan import Gate, Tape


def keys_tape(ops, n):
    tape = Tape(n)
    add = int.__xor__ if n else sym.add
    words = {}
    coins = {v.pos:tape.coin(v.pos) for v in ops if v.op=='HMR'}
    for gate in ops:
        if gate.op=='CCZ' or (gate.op=='Z_POW' and (Fraction(gate.other)*4).denominator==1
                               and int(Fraction(gate.other)*4)%2):
            spectrum=set()
            for degree in range(1, len(gate.wires)+1):
                for wires in combinations(gate.wires,degree):
                    value=tape.zero
                    for wire in wires:
                        value=add(value,tape.q[wire])
                    if value:
                        if n:
                            key=value
                        else:
                            # Tuple identity is the exact polynomial, including all HMR coefficients.
                            key=tuple(sorted((tuple(sorted(m)), mask) for m,mask in value.items()))
                        spectrum.symmetric_difference_update((key,))
            words[gate.pos]=spectrum
        tape.apply(gate,coins,False)
    return words


def score_group(words, group, guards, bdd, paid):
    terms={}
    paid_saving=old_t=0
    for pos in group:
        probability=bdd.prob(guards[pos])
        if pos in paid:
            paid_saving+=probability
        else:
            old_t+=probability
        for key in words[pos]:
            terms[key]=bdd.XOR(terms.get(key,0),guards[pos])
    new_t=sum(bdd.prob(condition) for condition in terms.values())
    return new_t-old_t, paid_saving


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    ops=[Gate.read(i,v) for i,v in enumerate(str(kickmix.Circuit.from_file(str(args.parent))).splitlines()[23:])]
    bdd,guards,*_=audit(NativeKMB.read(args.parent))
    paid={v.pos for v in ops if v.op=='CCZ'}
    sample=keys_tape(ops,8192)
    sample={key:tab for key,tab in sample.items() if guards[key]}
    overlap=defaultdict(set)
    for a,b in combinations(sample,2):
        if sample[a]&sample[b] and bdd.prob(bdd.AND(guards[a],guards[b])):
            overlap[a].add(b);overlap[b].add(a)
    groups={(min(a,b),max(a,b)) for a,others in overlap.items() for b in others}
    groups|={tuple(sorted((a,b,c))) for a,others in overlap.items() for b,c in combinations(others,2)}

    def eligible(words):
        ranked=[]
        for group in sorted(groups):
            cost,raw=score_group(words,group,guards,bdd,paid)
            if raw and cost < 7*raw:
                ranked.append(dict(positions=group,expected_paid_saved=raw,expected_T_change=cost,
                                   estimated_cost_delta=36*(cost/4-raw)))
        return sorted(ranked,key=lambda r:(r['estimated_cost_delta'],-r['expected_paid_saved']))

    ranked=eligible(sample)
    exact={}
    if ranked:
        print('fitting sampled overlap hypotheses',len(ranked),flush=True)
        exact=keys_tape(ops,0)
        ranked=eligible(exact)
    measurable={key for key,pos in enumerate(ops) if pos.op=='HMR'}
    out=dict(source=args.parent.name,paid_ccz_ops=len(paid),phase_sites=len(sample),
             groups_considered=len(groups),gates_with_active_overlap=len(overlap),
             exact_phase_spectra=bool(exact), positive_saving_groups=sum(r['estimated_cost_delta']<=0 for r in ranked),
             best=ranked[:25],scope='Optimistic guard/parity relocation; positive candidates still require causality and exact physical synthesis.')
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)


if __name__=='__main__':
    main()
