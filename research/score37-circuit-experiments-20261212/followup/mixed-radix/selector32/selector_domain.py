"""Extract two-angle phase constraints in bounded Native KickMix replays."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import kickmix as km
import numpy as np

from inv_gates import load
from rotate_equal import probe


PARENT = "b0be5e29e509ef3fdca1c406c3a96380d100991e428f612f15c35718abb9f6d1"
BATCH = 14308
NUM_INPUTS = 3133452
FIELDS = np.dtype([("error0","<i8"),("error1","<i8"),("tolerance","<i8"),
                   ("activated","u1"),("parent_error","<i8")])


def start_sim(judge, circuit, spec):
    x, scratch = judge.validate_registers(circuit, spec)
    sim = km.Simulator(batch_size=BATCH, debug_print=False, counting_operations=False, seed=3710287)
    sim.use_same_registers_as(circuit)
    return sim, x, scratch


def execute(judge, input_data, circuit, width, xs):
    sim, x, scratch = input_data
    sim.clear_for_shot()
    sim.write_across_shots(x, judge.to_bits(xs, width))
    sim.do(circuit)
    if not np.array_equal(judge.from_bits(sim.read_across_shots(x)), xs) or sim.read_across_shots(scratch).any():
        raise ValueError(f"Native failed restoration at x={xs[0]}")
    return sim


def replay(judge, parent, out, first, stop):
    circuit, registers, gates = load(parent)
    full_angles = [i for i,g in enumerate(gates) if g.angle is not None]
    rotations = [i for i in full_angles if judge.z_pow_class(gates[i].angle)=="rotation"]
    assert len(rotations) == 33
    positions = sorted(rotations,key=lambda i: abs((gates[i].angle+1)%2-1))[:2]
    index_a,index_b=(full_angles.index(i) for i in positions)
    a,b=(gates[i].angle for i in positions)
    a,b = (a+1)%2-1,(b+1)%2-1
    combined=a+b
    assert -4.14e-11<float(combined/2)<-4.12e-11
    marker=probe(registers,gates,full_angles)
    spec=judge.ProblemSpecInvSqrt.for_n_p(10)
    assert spec.max_x==NUM_INPUTS
    trace=np.load(out,mmap_mode="r+")
    for start in range(first,stop,BATCH):
        xs = np.arange(start+1,start+BATCH+1,dtype=np.uint64)
        marker_sim=execute(judge,start_sim(judge,marker,spec),marker,spec.width,xs)
        positions_bits=np.fromiter((judge.half_turns_to_units(marker_sim.read_shot_phase(i))
                                   for i in range(BATCH)),dtype=np.uint64,count=BATCH)
        del marker_sim
        acts=(((positions_bits >> np.uint64(index_a)) & 1) |
              (((positions_bits >> np.uint64(index_b)) & 1) << 1)).astype(np.uint8)
        original=execute(judge,start_sim(judge,circuit,spec),circuit,spec.width,xs)
        target,tol=judge.reference_values(spec,xs)
        phases = np.empty((3,BATCH),dtype=np.uint64)
        correction = (Fraction(0), a, b, combined)
        for i, mask in enumerate(acts):
            all_angles=original.read_shot_phase(i)
            remaining=all_angles-correction[mask]
            phases[:,i]=(judge.half_turns_to_units(remaining),judge.half_turns_to_units(remaining+combined),
                         judge.half_turns_to_units(all_angles))
        e0,e1,ep=(phases-target).view(np.int64)
        trace[start:start+BATCH]=(np.rec.fromarrays((e0,e1,tol,acts,ep),dtype=FIELDS))
        del original
    trace.flush()
    out.with_suffix(".angles.json").write_text(json.dumps(dict(rotation_pcs=positions,
                                        half_turn_angles=[str(a),str(b)],combined=str(combined)),indent=2)+"\n")
    print(json.dumps(dict(first_x=first+1,last_x=stop)),flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("verifier",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--segment",nargs=2,type=int)
    args=parser.parse_args()
    if sha256(args.parent.read_bytes()).hexdigest()!=PARENT:
        raise ValueError("The KMB differs from the accepted parent")
    sys.path.insert(0,str(args.verifier.parent))
    import verify_submission_invsqrt as judge
    if args.segment:
        replay(judge,args.parent,args.out,*args.segment)
        return

    shape=np.lib.format.open_memmap(args.out,mode="w+",dtype=FIELDS,shape=(NUM_INPUTS,))
    del shape
    chunk=16*BATCH
    for first in range(0,NUM_INPUTS,chunk):
        subprocess.run([sys.executable,__file__,str(args.parent),str(args.verifier),str(args.out),
                        "--segment",str(first),str(min(NUM_INPUTS,first+chunk))],check=True)
    t=np.load(args.out,mmap_mode="r")
    used=np.abs(t["parent_error"])
    parent_margin=int(np.min(t["tolerance"]-used))
    if parent_margin < 0:
        raise ValueError("Parent exceeded the official phase tolerance")
    ok0=np.abs(t["error0"])<=t["tolerance"]
    ok1=np.abs(t["error1"])<=t["tolerance"]
    info=dict(parent_sha256=PARENT,inputs=len(t),parent_min_margin_units2m64=parent_margin,
              both_legal=int(np.count_nonzero(ok0 & ok1)),must_zero=int(np.count_nonzero(ok0 & ~ok1)),
              must_one=int(np.count_nonzero(~ok0 & ok1)),neither=int(np.count_nonzero(~ok0 & ~ok1)))
    info.update(json.loads(args.out.with_suffix(".angles.json").read_text()))
    args.out.with_suffix(".json").write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info),flush=True)


if __name__=="__main__":
    main()
