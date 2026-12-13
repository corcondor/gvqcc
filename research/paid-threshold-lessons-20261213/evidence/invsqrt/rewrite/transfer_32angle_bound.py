"""Transplant exact 168-row modular certificates by replaying the present tape."""
import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

import kickmix
from temporal_scan import Gate,Tape


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('prior_proof',type=Path)
    p.add_argument('receipt',type=Path)
    a=p.parse_args()
    old=json.loads((a.prior_proof/'relations.json').read_text())
    source=importlib.util.spec_from_file_location('prior_32angle_proof',a.prior_proof/'check_relations.py')
    prior=importlib.util.module_from_spec(source)
    source.loader.exec_module(prior)
    expected={int(k):v for k,v in old['mask_words'].items()}
    xs=sorted(expected)
    rows=str(kickmix.Circuit.from_file(str(a.parent))).splitlines()[23:]
    ops=[Gate.read(i,line) for i,line in enumerate(rows)]
    t=Tape(0)
    t.one=(1<<len(xs))-1
    t.zero=0
    t.stack=[t.one]
    t.q=[sum(((x>>j)&1)<<i for i,x in enumerate(xs)) for j in range(22)]+[0]*14
    t.add=int.__xor__
    t.mul=int.__and__
    features=[]
    positions=[]
    coins={g.pos:0 for g in ops if g.op=='HMR'}
    for g in ops:
        if g.op=='Z_POW' and (4*Fraction(g.other)).denominator!=1:
            features.append(t.q[g.wires[0]]&t.guard(g))
            positions.append(g.pos)
        t.apply(g,coins,False)
    assert len(features)==33
    actual={x:sum(((v>>i)&1)<<j for j,v in enumerate(features)) for i,x in enumerate(xs)}
    changed=[x for x in xs if actual[x]!=expected[x]]
    report=dict(parent_sha=sha256(a.parent.read_bytes()).hexdigest(),tested=len(xs),changed=changed,
                angle_operations=positions)
    if not changed:
        report['integer_certificate']=prior.check(old)
    a.receipt.write_text(json.dumps(report,indent=2)+'\n')
    print(dict(tested=len(xs),changed=len(changed),ruled_out=report.get('integer_certificate',{}).get('ruled_out',0)))


if __name__=='__main__':main()
