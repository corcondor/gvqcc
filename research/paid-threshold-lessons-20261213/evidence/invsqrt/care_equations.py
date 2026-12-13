"""Counterexample-guided affine resynthesis with exact formal HMR observables."""
import argparse
import json
from pathlib import Path

import kickmix
import numpy as np

import sym
from care_affine import affine_columns,replacements,test_exact
from expected import count
from temporal_scan import Gate,Tape


class LinearSystem:
    def __init__(self):
        self.rows={}

    def add(self,row,outcome):
        while row:
            pivot=row.bit_length()-1
            pair=self.rows.get(pivot)
            if pair is None:
                self.rows[pivot]=(row,outcome)
                return True
            old,b=pair
            row^=old
            outcome^=b
        return not outcome

    def solution(self):
        mask=0
        for pivot in sorted(self.rows):
            row,outcome=self.rows[pivot]
            if ((row&mask).bit_count()&1)^outcome:
                mask |= 1<<pivot
        return mask


def trace(gates,position,lo,hi,known):
    size=hi-lo
    sym.N=size
    sym.ALL=(1<<size)-1
    sym.ONE={frozenset():sym.ALL}
    old=Tape(0)
    xs=np.arange(lo,hi,dtype=np.uint32)
    old.q=[sym.scalar(int.from_bytes(np.packbits(xs>>q&1,bitorder='little'),'little')) for q in range(22)]+[{}]*14
    coins={operation.pos:old.coin(operation.pos) for operation in gates if operation.op=='HMR'}
    for operation in gates[:position]:
        old.apply(operation,coins,False)
    gate=gates[position]
    if known is None:
        names=[b for b,v in old.bits.items() if v and v!=old.one and b!=gate.guard][-16:]
    else:
        names=known
    columns=affine_columns(old,gate,0)
    columns+=[((q,b),sym.mul(v,old.bits[b])) for b in names for (q,_),v in columns[:36]]
    desired=sym.mul(old.q[gate.wires[0]],old.q[gate.wires[1]])
    guard=old.guard(gate)
    flipped=old.fork()
    for current in gates[position:]:
        old.apply(current,coins,True)
        flipped.apply(current,coins,True)
        if current.pos==position:
            wire=gate.wires[-1]
            flipped.q[wire]=sym.add(flipped.q[wire],guard)
        if current.pos%32==31 and old.q==flipped.q and old.bits==flipped.bits and old.stack==flipped.stack:
            break
    observations=[sym.add(old.sign,flipped.sign)]
    observations.extend(sym.add(a,b) for a,b in zip(old.q,flipped.q))
    observations.extend(sym.add(a,b) for (_,a),(_,b) in zip(old.rotations,flipped.rotations))
    assert old.bits==flipped.bits
    return names,columns,desired,[ob for ob in observations if ob]


def update_equations(system,columns,desired,observations,stats):
    masked=None
    while True:
        mask=system.solution()
        value=desired
        for index,(_,column) in enumerate(columns):
            if mask>>index&1:
                value=sym.add(value,column)
        for obs in observations:
            residual=sym.mul(obs,value)
            if not residual:
                continue
            if masked is None or obs is not masked[0]:
                masked=(obs,[sym.mul(obs,v) for _,v in columns],sym.mul(obs,desired))
            monomial,bitset=next(iter(residual.items()))
            point=bitset&-bitset
            row=sum(1<<i for i,c in enumerate(masked[1]) if c.get(monomial,0)&point)
            rhs=int(bool(masked[2].get(monomial,0)&point))
            stats.append(dict(monomial=sorted(monomial),relative_input=point.bit_length()-1,
                              equation_weight=row.bit_count()))
            if not system.add(row,rhs):
                return None
            break
        else:
            return mask


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('positions',nargs='+',type=int)
    args=p.parse_args()
    lines=str(kickmix.Circuit.from_file(str(args.parent))).splitlines()
    gates=[Gate.read(i,v) for i,v in enumerate(lines[23:])]
    domain=3133452
    out=[]
    edits={}
    for position in args.positions:
        system=LinearSystem()
        known=None
        stats=[]
        early=[(1,32769),(1048576,1081344),(2097152,2129920),(3100000,domain+1)]
        rest=[(lo,min(lo+(1<<17),domain+1)) for lo in range(1,domain+1,1<<17)]
        current=None
        for lo,hi in early+rest:
            known,columns,desired,observations=trace(gates,position,lo,hi,known)
            current=update_equations(system,columns,desired,observations,stats)
            if current is None:
                break
        tags=[tag for i,(tag,_) in enumerate(columns) if current is not None and current>>i&1]
        record=dict(position=position,rank=len(system.rows),last_domain_interval=[lo,hi],
                    exact_left_fits=tags if current is not None else None, witnesses=stats)
        if current is not None:
            # A change of coefficients later in the sweep can invalidate an
            # earlier block. This final pass is independent of basis fitting.
            rows=replacements(gates[position],tags)
            candidate={**edits,position:rows}
            for lo,hi in rest:
                checks=test_exact(gates,candidate,lo,hi)
                if not all(checks.values()):
                    record.update(full_equivalent=False,exact_recheck_failure=[lo,hi],checks=checks)
                    break
            else:
                edits=candidate
                record['full_equivalent']=True
        out.append(record)
        print({k:v for k,v in record.items() if k!='witnesses'},flush=True)
    result=dict(baseline=args.parent.name,records=out,certified_edits=sorted(edits),final=None)
    if edits:
        new_lines=lines[:23]+[v for i,row in enumerate(lines[23:]) for v in edits.get(i,[row])]
        candidate=args.output.with_suffix('.kmb')
        kickmix.Circuit('\n'.join(new_lines)+'\n').to_file(str(candidate),format='kmb')
        assert str(kickmix.Circuit.from_file(str(candidate))).splitlines()==new_lines
        result['final']=count(candidate)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print('final',result['final'],flush=True)


if __name__=='__main__':
    main()
