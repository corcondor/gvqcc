"""Replay exact cut obstructions and finite degree-four separation witnesses."""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json

import numpy as np
import sym

from audit_joint import (
    EMPTY, TARGETS, add, canonical_reduce, discrete_witness, init, joint_degrees,
    make_basis, tape, values,
)


CUTS = (13231, 13242, 13246, 14001, 14009, 14011)


def snapshot(ops, sample):
    old = sym.N, sym.ALL, sym.ONE
    sym.N = len(sample)
    sym.ALL = (1 << sym.N) - 1
    sym.ONE = {EMPTY: sym.ALL}
    try:
        s = init(sample)
        lo = 0
        frames = {}
        for hi in CUTS:
            s.apply(ops[lo:hi])
            assert all(not (v.keys() - {EMPTY}) for v in s.q)
            frames[hi] = values(s)
            lo = hi
        return sym.ALL, frames
    finally:
        sym.N, sym.ALL, sym.ONE = old


def split(frames, one, xs):
    probes = []
    for early, late in zip(CUTS[:3], CUTS[3:]):
        X = [value for q, value in enumerate(frames[early]) if q not in TARGETS]
        Y = [value for q, value in enumerate(frames[late]) if q != TARGETS[1]]
        f = frames[early][24]
        g = frames[late][31]
        B = make_basis([one, *X, *Y])
        probes.append({
            "cuts": [early, late], "union_rank": len(B),
            "earlier_target_outside_early_affine": bool(canonical_reduce(make_basis([one, *X]), f)),
            "later_target_outside_late_affine": bool(canonical_reduce(make_basis([one, *Y]), g)),
            "required_xor_outside_combined_affine": bool(canonical_reduce(B, f ^ g)),
            "separating_xor": discrete_witness(B, f ^ g, xs),
        })
    return probes


def masked(frames, xs):
    probes = []
    for at, target, control in ((13246, 24, 15), (14011, 31, 26)):
        q = frames[at]
        mask = q[control]
        f = q[target] & mask
        B = {}
        add(B, mask)
        live = [v for i, v in enumerate(q) if v and i != target]
        tests = []
        for degree in range(1, 4):
            for inputs in combinations(live, degree):
                v = mask
                for value in inputs:
                    v &= value
                add(B, v)
            tests.append({"degree": degree, "rank": len(B),
                          "outside": bool(canonical_reduce(B, f)),
                          "separating_xor": discrete_witness(B, f, xs)})
        probes.append({"cut": at, "missing": target, "control": control,
                       "active_sample": mask.bit_count(), "tests": tests})
    return probes


def active_cut_certificate(ops, rng):
    initial = sym.State()
    initial.apply(ops[:13246])
    assert all(not (v.keys() - {EMPTY}) for v in initial.q)
    raw = initial.q[15][EMPTY]
    packed = np.frombuffer(raw.to_bytes((sym.N + 7) // 8, "little"), dtype=np.uint8)
    active = np.flatnonzero(np.unpackbits(packed, bitorder="little")[:sym.N]).astype(np.uint32) + 1
    xs = np.unique(np.r_[active[:512], rng.choice(active, 16384, replace=False)])
    _, frames = snapshot(ops, xs)
    earlier = masked(frames, xs)[0]
    assert earlier["tests"][-1]["outside"]
    return {"active_inputs": int(len(active)), "sample": int(len(xs)), "result": earlier}


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("circuit", type=Path)
    ap.add_argument("output", type=Path)
    a = ap.parse_args()
    ops = tape(a.circuit)
    rng = np.random.default_rng(214314)
    pool = np.arange(1, sym.N + 1, dtype=np.uint32)
    xs = np.unique(np.r_[pool[:512], rng.choice(pool, 32768, replace=False)])
    one, frames = snapshot(ops, xs)
    old_one = sym.ALL
    try:
        sym.ALL = one
        degrees = joint_degrees(frames[13231], TARGETS, xs, max_degree=4)
    finally:
        sym.ALL = old_one
    q4 = degrees[-1]
    assert all(q4["targets_outside"])
    ret = {
        "legal_input_panel_size": len(xs), "fixed_shared_cut": 13231,
        "common_cut_degree_tests": degrees,
        "joint_data_product_lower_bound": 5,
        "different_deadlines": split(frames, one, xs),
        "single_first_product_only": masked(frames, xs),
        "q24_active_support_recheck": active_cut_certificate(ops, rng),
    }
    a.output.write_text(json.dumps(ret, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("panel",len(xs),"degree ranks",[(v["rank"],v["targets_outside"]) for v in degrees], flush=True)
    print("split",
          [(x["cuts"],x["union_rank"],x["required_xor_outside_combined_affine"])
           for x in ret["different_deadlines"]],flush=True)
    print("masked",
          [(v["cut"],v["active_sample"],[(k["rank"],k["outside"]) for k in v["tests"]])
           for v in ret["single_first_product_only"]],flush=True)


if __name__ == "__main__":
    main()
