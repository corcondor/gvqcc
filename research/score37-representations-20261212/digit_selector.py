"""Reversible clipped prefix quotient for one radix-8 digit."""

from argparse import ArgumentParser
from pathlib import Path
import json
import sys

import kickmix as km
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"dqi889-loewner-chart-20261211"/"physical"))
import generate as gates

DIVISOR=list(range(7))
NUMERATOR=list(range(7,18))
QUOTIENT=list(range(18,21))
PAD=list(range(21,25))
CARRY=25
AND=26
PRODUCT=list(range(27,34))


def shifted(a,k):
    return PAD[:k]+a+PAD[k:]


def majority(a,b,c):
    return [("CX",a,b),("CX",a,c),("CCX",c,b,a)]


def adder(a,b):
    carries = [CARRY]+a[:-1]
    up = [g for x,y,z in zip(a,b,carries,strict=True) for g in majority(x,y,z)]
    down = [g for x,y,z in reversed(list(zip(a,b,carries,strict=True)))
            for g in (("CCX",z,y,x),("CX",x,z),("CX",z,y))]
    return up+down


def comparison(a,b,out):
    # Carry out of b + ~a + 1 equals the unsigned predicate b >= a.
    complement = [("X",q) for q in a+[CARRY]]
    up=[g for x,y,z in zip(a,b,[CARRY]+a[:-1],strict=True) for g in majority(x,y,z)]
    return complement+up+[("CX",a[-1],out)]+list(reversed(up))+list(reversed(complement))


def with_control(sequence,control):
    for kind,*bits in sequence:
        if kind=="CX":
            yield ("CCX",control,*bits)
        else:
            a,b,c=bits
            yield ("CCX",control,a,AND)
            yield ("CCX",AND,b,c)
            yield ("CCX",control,a,AND)


def make_tape(wide):
    gates0,steps=[],[]
    for k in reversed(range(3)):
        out=QUOTIENT[k]
        gates0.extend(comparison(shifted(DIVISOR,k),NUMERATOR,out))
        if wide:
            mask=[("CCX",out,p,q) for p,q in zip(DIVISOR,PRODUCT,strict=True)]
            sub=mask+list(reversed(adder(shifted(PRODUCT,k),NUMERATOR)))+list(reversed(mask))
        else:
            sub=list(with_control(reversed(adder(shifted(DIVISOR,k),NUMERATOR)),out))
        gates0.extend(sub)
        steps.append(sub)
    # Restore the numerator without erasing the three quotient bits.
    for sub in reversed(steps):
        gates0.extend(reversed(sub))
    return gates0


def run(path,tape,width):
    lines=[kind+" "+" ".join(f"q{q}" for q in bits)+"\n" for kind,*bits in tape]
    meta=gates.emit(path,lines,width,0)
    rev=path.with_name(path.stem+"_inverse.kmb")
    inv=gates.emit(rev,list(reversed(lines)),width,0)
    circuit=km.Circuit.from_file(path,format="kmb")
    inverse=km.Circuit.from_file(rev,format="kmb")
    divisors=np.repeat(np.arange(64,128,dtype=np.int32),2048)
    numerators=np.tile(np.arange(2048,dtype=np.int32),64)
    expect=np.minimum(numerators//divisors,7)
    sim=km.Simulator(len(expect),seed=37,counting_operations=True)
    sim.use_same_registers_as(circuit)
    q=km.array([km.q(i) for i in range(width)])
    input_bits=np.zeros((width,len(expect)),dtype=bool)
    input_bits[DIVISOR]=((divisors[None,:]>>np.arange(7)[:,None])&1).astype(bool)
    input_bits[NUMERATOR]=((numerators[None,:]>>np.arange(11)[:,None])&1).astype(bool)
    sim.write_across_shots(q,input_bits)
    sim.do(circuit)
    goal=input_bits.copy()
    goal[QUOTIENT]=((expect[None,:]>>np.arange(3)[:,None])&1).astype(bool)
    assert np.array_equal(sim.read_across_shots(q),goal)
    assert not np.any(sim.read_phase_flipped_across_shots())
    paid=sim.operation_statistics(0).num_toffoli_like
    assert paid==sim.operation_statistics(len(expect)-1).num_toffoli_like
    sim.do(inverse)
    assert np.array_equal(sim.read_across_shots(q),input_bits)
    assert not np.any(sim.read_phase_flipped_across_shots())
    return dict(forward=meta,reverse=inv,qubits=width,shots=len(expect),paid=paid,errors=0)


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("out",type=Path)
    a=cli.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    results={}
    for name,wide,width in (("prefix_27q",False,27),("prefix_34q",True,34)):
        results[name]=run(a.out/f"{name}.kmb",make_tape(wide),width)
        print(name,results[name],flush=True)
    (a.out/"receipt.json").write_text(json.dumps(results,indent=2)+"\n",encoding="ascii")


if __name__=="__main__":
    main()
