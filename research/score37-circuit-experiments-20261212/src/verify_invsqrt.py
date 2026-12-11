"""Native full-circuit panels and full-domain arithmetic error for InvSqrt."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import kickmix as km
import numpy as np

from circuit import resources
from invsqrt import ANGLE_PRECISION, MAX_X, PRECISION, tensor_coefficients


def model_radix8(xs):
    phase_integer = np.asarray([math.isqrt((1 << (2*PRECISION))//int(x))
                                for x in xs], dtype=np.uint64)
    return phase_integer << (64-PRECISION)


def model_tensor_train(xs, leaves):
    estimates = np.zeros(len(xs),dtype=np.uint64)
    covered = 0
    for low, high, bits in leaves:
        left, right = low-1, min(high-1,len(xs))
        if left != covered or not left < right:
            raise AssertionError("Prefix leaves do not partition the legal domain")
        covered = right
        c0,c1,c2 = tensor_coefficients(low,high)
        value = np.full(right-left,round(math.ldexp(c0,ANGLE_PRECISION)),dtype=np.int64)
        little = np.arange(right-left,dtype=np.int64)
        for i in range(bits):
            w = 1<<i
            on = (little>>i)&1
            value += on * round(math.ldexp(c1*w+c2*w*w,ANGLE_PRECISION))
            for j in range(i):
                value += (on & ((little>>j)&1))*round(math.ldexp(2*c2*w*(1<<j),ANGLE_PRECISION))
        estimates[left:right] = value.astype(np.uint64) << (64-ANGLE_PRECISION)
    if covered != len(xs):
        raise AssertionError("A legal x is uncovered")
    return estimates


def errors(theta, target, allowed):
    used = np.abs((theta-target).view(np.int64)).view(np.uint64)
    ratio = used/allowed
    worst = int(ratio.argmax())
    valid = bool(np.all(used<=allowed))
    minimum = int((allowed-used).min()) if valid else None
    return dict(margin=minimum, worst_ratio=float(ratio[worst]),
                worst_index=worst, phase_errors=int(np.count_nonzero(used>allowed)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path",type=Path)
    parser.add_argument("official",type=Path)
    args = parser.parse_args()
    sys.path.insert(0,str(args.official.parent))
    import verify_submission_invsqrt as official

    tape = km.Circuit.from_file(str(args.path),format="kmb")
    build = json.loads(args.path.with_suffix(".build.json").read_text(encoding="utf-8"))
    assert official._circuit_sha256(tape) == build["sha256"]
    spec = official.ProblemSpecInvSqrt.for_n_p(10)
    x,scratch = official.validate_registers(tape,spec)
    xs = np.arange(1,MAX_X+1,dtype=np.uint64)
    target,tolerance = official.reference_values(spec,xs)
    radix = build["method"] == "radix8"
    theta = model_radix8(xs) if radix else model_tensor_train(xs,build["leaves"])
    full = errors(theta,target,tolerance)
    full["inputs"] = len(xs)
    full["worst_x"] = full.pop("worst_index")+1

    # Boundary values target digit changes, exponent changes, and bucket transitions.
    cases = list(range(1,257))
    cases += [v for bit in range(1,22) for v in ((1<<bit)-1,1<<bit,(1<<bit)+1) if v<=MAX_X]
    if not radix:
        cases += [v for leaf in build["leaves"][::33] for v in (leaf[0]-1,leaf[0],leaf[1]-1)
                  if 1<=v<=MAX_X]
    cases += [MAX_X-1,MAX_X]
    rnd = np.random.default_rng(370012)
    cases = list(dict.fromkeys(cases))
    needed = 1024-len(cases)
    rest = np.setdiff1d(xs,np.array(cases,dtype=np.uint64),assume_unique=True)
    cases = np.asarray(cases+rnd.choice(rest,needed,replace=False).tolist(),dtype=np.uint64)
    samples = []
    for start in range(0,len(cases),256):
        selection = cases[start:start+256]
        sim = km.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=370012+start)
        sim.use_same_registers_as(tape)
        sim.write_across_shots(x,official.to_bits(selection,22))
        sim.do(tape)
        restored = official.from_bits(sim.read_across_shots(x))
        dirty = sim.read_across_shots(scratch).any(axis=0)
        observed = np.asarray([official.half_turns_to_units(sim.read_shot_phase(i))
                               for i in range(len(selection))],dtype=np.uint64)
        selected = selection-1
        check = errors(observed,target[selected],tolerance[selected])
        check["worst_x"] = int(selection[check.pop("worst_index")])
        check["input_x"] = selection.tolist()
        check["shots"] = len(selection)
        check["restoration_errors"] = int(np.count_nonzero(restored!=selection))
        check["dirty_work_errors"] = int(np.count_nonzero(dirty))
        check["phase_model_mismatches"] = int(np.count_nonzero(observed!=theta[selected]))
        paid = int(sim.operation_statistics().num_toffoli_like)
        assert paid == len(selection)*build["toffoli_like"]
        assert all(check[k]==0 for k in ("phase_errors","restoration_errors",
                                          "dirty_work_errors","phase_model_mismatches"))
        samples.append(check)
    r = resources(tape,args.path)
    rot = r["non_clifford_rotations"]
    margin = full["margin"]
    if margin is not None and (margin > 0 or not rot):
        eps = math.pi*margin/(1<<64)/rot if rot else None
        rotation_t = rot*official.rotation_t_count(eps) if rot else 0
        r.update(cost_with_model_margin=r["qubits"]*(r["toffoli_like"]+(r["t_like"]+rotation_t)/4),
                 rotation_eps_with_model_margin=eps)
    r.update(method=build["method"],algorithmic_full_domain=full,native_batches=samples,
             native_shots=len(cases),official_exhaustive_shots=0)
    args.path.with_suffix(".verification.json").write_text(json.dumps(r,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in r.items() if k!="native_batches"}),flush=True)


if __name__ == "__main__":
    main()
