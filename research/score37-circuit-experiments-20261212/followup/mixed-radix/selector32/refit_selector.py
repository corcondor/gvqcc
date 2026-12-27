"""Fit the remaining InvSqrt rotation angles for a fixed Boolean selector."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


UNITS = 2**64/1e12


def residuals(encoded, bits, base, selector, coeff):
    result=base+coeff[-1]*selector
    mask=np.empty(len(base),dtype=np.uint64)
    term=np.empty(len(base),dtype=np.float64)
    for j,bit in enumerate(bits):
        np.right_shift(encoded,np.uint64(bit),out=mask)
        mask &= 1
        np.multiply(mask,coeff[j],out=term)
        result+=term
    return result


def columns(encoded,bits,selector,indices):
    raw=encoded[indices].astype(np.uint64)
    f=((raw[:,None] >> bits.astype(np.uint64))&1).astype(np.float64)
    return np.column_stack((f,selector[indices]))


def fit(encoded,bits,e0,theta,selector,tolerance,max_rounds=24):
    shift=float(theta/2)*1e12
    base=e0+shift*selector
    margin=tolerance-np.abs(base)
    rng=np.random.default_rng(68511362)
    anchor=np.unique(np.r_[np.argpartition(margin,1023)[:1024],np.arange(1024),
                         rng.integers(0,len(base),2048)])
    objective=np.zeros(len(bits)+2)
    objective[-1]=-1.0
    previous=None
    for i in range(max_rounds):
        g=columns(encoded,bits,selector,anchor)
        a=np.vstack((g,-g))
        rhs=np.r_[tolerance[anchor]-base[anchor],tolerance[anchor]+base[anchor]]
        result=linprog(objective,A_ub=np.column_stack((a,np.ones(len(a)))),b_ub=rhs,
                       bounds=[(-1500,1500)]*(len(bits)+1)+[(None,None)],method="highs",
                       options={"primal_feasibility_tolerance":1e-7,"dual_feasibility_tolerance":1e-7})
        if not result.success:
            raise RuntimeError(result.message)
        candidate=residuals(encoded,bits,base,selector,result.x[:-1])
        margin=tolerance-np.abs(candidate)
        worst=float(margin.min())
        print(json.dumps(dict(round=i+1,constraints=len(anchor),observed_margin=worst,
                              optimistic_margin=float(result.x[-1]),failures=int(np.count_nonzero(margin<0)))),flush=True)
        if result.x[-1]-worst<1e-6:
            return result.x[:-1],candidate
        low=np.argpartition(margin,511)[:512]
        updated=np.union1d(anchor,low)
        if len(updated)==len(anchor):
            if previous==worst:
                return result.x[:-1],candidate
            raise RuntimeError("Constraint update stalled")
        previous=worst
        anchor=updated
    return result.x[:-1],candidate


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("domain",type=Path)
    parser.add_argument("bits",type=Path)
    parser.add_argument("report",type=Path)
    parser.add_argument("--selector",type=Path)
    args=parser.parse_args()
    domain=np.load(args.domain,mmap_mode="r")
    encoded=np.memmap(args.bits,mode="r",dtype="<u8",shape=(len(domain),))
    all_pcs=json.loads(args.bits.with_suffix(".json").read_text())
    cuts=json.loads(args.domain.with_suffix(".json").read_text())
    removed=cuts["rotation_pcs"]
    theta=Fraction(cuts["half_turn_angles"][1])
    bit_positions=np.array([i for i,pc in enumerate(all_pcs) if pc not in removed],dtype=np.int64)
    for i,pc in enumerate(removed):
        if np.any(((encoded >> all_pcs.index(pc)) & 1) != ((domain["activated"] >> i) & 1)):
            raise ValueError("Packed features differed from Native at a removed rotation")
    selector=(domain["activated"]>>1) if args.selector is None else np.load(args.selector,mmap_mode="r")
    tolerance=domain["tolerance"]/UNITS
    e0=domain["error0"]/UNITS
    delta,result=fit(encoded,bit_positions,e0,theta,selector,tolerance)
    failures=np.flatnonzero(np.abs(result)>tolerance)
    report=dict(parent_sha256=cuts["parent_sha256"],original_rotation_count=len(all_pcs),
                new_rotation_count=len(delta),tested_inputs=len(domain),failures=len(failures),
                positive_failures=int(np.count_nonzero(result[failures]>0)),
                negative_failures=int(np.count_nonzero(result[failures]<0)),
                max_error_ratio=float(np.max(np.abs(result)/tolerance)),
                min_margin_1e12_turns=float(np.min(tolerance-np.abs(result))),
                coefficients_1e12_turns=delta.tolist(),removed_zero_based=removed)
    args.report.write_text(json.dumps(report,indent=2)+"\n")
    np.save(args.report.with_suffix(".residual.npy"),result)
    np.save(args.report.with_suffix(".failed_x.npy"),failures+1)
    print(json.dumps({k:v for k,v in report.items() if k!="coefficients_1e12_turns"}),flush=True)


if __name__=="__main__":
    main()
