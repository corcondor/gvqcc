#!/usr/bin/env python3
"""Synthesize one replacement phase predicate from exact integer phase traces.

NPZ fields: residual[N] (target - phase with both old rotations removed,
canonical signed/modular residual in integer phase ticks), tolerance[N],
wires[N] (uint64 bitmask of simultaneously live, legally usable wires).
Optional x[N] labels. bit 0 and bit 1 must be old controls at the splice,
possibly after certified transport. All residuals/angles are signed integer ticks.
A trace is not a legal splice certificate. Revalidate emitted bytes.
"""
import argparse
import json
from pathlib import Path

import numpy as np


def constraints(r, t, theta, m=0):
    zero = np.abs(r) <= t - m
    one = np.abs(r - theta) <= t - m
    return zero, one


def scan(r, t, bits, theta, margin=0):
    zero, one = constraints(r, t, theta, margin)
    impossible = ~(zero | one)
    forced = zero ^ one
    d = {"inputs":len(r), "forced_0":int((zero & ~one).sum()),
         "forced_1":int((one & ~zero).sum()), "free":int((zero & one).sum()),
         "impossible":int(impossible.sum()), "base_margin":int(margin)}
    if impossible.any():
        d["impossible_examples"] = np.flatnonzero(impossible)[:16].tolist()
        return d
    z = (bits[forced] & np.uint64(3)).astype(np.intp)
    v = one[forced]
    code = np.unique(z + 4*v).tolist()
    d["allowed_truth_tables"] = [f for f in range(16)
                                  if all((f>>(c&3))&1 == c>>2 for c in code)]
    d["pair_conflicts"] = [i for i in range(4) if i in code and i+4 in code]
    if d["pair_conflicts"]:
        d["pair_conflict_examples"] = {str(i):[
            int(np.flatnonzero(forced & ((bits&3)==i) & (one==label))[0])
            for label in (False, True)] for i in d["pair_conflicts"]}
    return d


def solve_affine(bits, labels, n):
    # Each row packs n wire terms, constant term, and RHS.
    equation = bits | np.uint64(1<<n) | (labels.astype(np.uint64) << (n+1))
    known = {}
    for encoded in np.unique(equation).tolist():
        u = encoded
        while a := (u & ((1<<(n+1))-1)):
            bit = a.bit_length()-1
            if bit in known:
                u ^= known[bit]
            else:
                known[bit] = u
                break
        else:
            if u:
                return None, len(known)
    out = 0
    for bit, u in sorted(known.items()):
        b = ((u>>(n+1)) ^ ((out&u).bit_count())) & 1
        out |= b<<bit
    return out, len(known)


def parity(v):
    v = v.copy()
    for k in (32,16,8,4):
        v ^= v >> np.uint64(k)
    return ((np.uint64(0x6996) >> (v&15)) & 1).astype(bool)


def score(r,t,f,theta):
    e = np.abs(r - theta*f)
    sl = t-e
    return {"violations":int((sl<0).sum()), "min_margin_ticks":int(sl.min()),
            "first_failures":np.flatnonzero(sl<0)[:16].tolist(),
            "worst_row":int(np.argmin(sl))}


def interval(r,t,f,margin):
    """Feasible integer angle interval for one known predicate, no optimization oracle."""
    x = r[f]; tau=t[f]-margin
    if np.any(tau<0) or np.any(np.abs(r[~f])>t[~f]-margin):
        return None
    if not len(x):
        return [0,0]
    lo=int((x-tau).max()); hi=int((x+tau).min())
    return None if lo>hi else [lo,hi]


def run(r,t,bits,theta,n,margin):
    result=scan(r,t,bits,theta,margin)
    z=bits&3
    best=[]
    # Even when the specific sum angle is infeasible for a pair predicate,
    # re-fit its angle exactly using the interval intersection. Enumerate
    # ALL 16 predicates, not just OR, AND, XOR.
    for f in range(16):
        g = ((np.uint64(f) >> z)&1).astype(bool)
        feasible = interval(r,t,g,margin)
        if feasible is None: continue
        lo,hi = margin,int(t.max())
        while lo<hi:
            mid=(lo+hi+1)//2
            if interval(r,t,g,mid) is not None: lo=mid
            else: hi=mid-1
        a,b=interval(r,t,g,lo)
        c=max(a,min(theta,b))
        best.append(dict(truth_table=f, angle=c, **score(r,t,g,c)))
    result["refit_pair_predicates"]=sorted(best,key=lambda p:-p["min_margin_ticks"])
    a, b=constraints(r,t,theta,margin)
    if not result["impossible"]:
        m=a^b
        # Keep only simultaneously live data; caller must document wire lifetime.
        q,rank=solve_affine(bits[m],b[m],n)
        result["affine_rank"]=rank
        result["affine"]=None if q is None else {
              "wire_indices":[j for j in range(n) if q>>j&1], "constant":(q>>n)&1,
              **score(r,t, parity(bits & np.uint64(q & ((1<<n)-1))) ^ bool(q>>n),theta)}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("trace"); p.add_argument("--theta",type=int,required=True)
    p.add_argument("--wire-count",type=int,required=True)
    p.add_argument("--margin",type=int,default=0)
    p.add_argument("--out",required=True)
    cfg=p.parse_args()
    with np.load(cfg.trace,allow_pickle=False) as f:
        r,t,w=(np.array(f[name],dtype=d) for name,d in zip(("residual","tolerance","wires"),
                                                            (np.int64,np.int64,np.uint64)))
    n=cfg.wire_count
    if (r.ndim!=1 or t.shape!=r.shape or w.shape!=r.shape or not len(r)
        or not 2<=n<=62 or np.any(w>>n) or np.any(t<0) or cfg.margin<0):
        raise ValueError("invalid trace")
    out=run(r,t,w,cfg.theta,n,cfg.margin)
    Path(cfg.out).write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":
    main()

