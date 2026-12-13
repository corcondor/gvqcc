"""Search all arithmetic cuts for an affine function satisfying 32-angle care sets."""
import argparse
import gzip
import json
from pathlib import Path

import kickmix
import numpy as np
import sym
from margin_columns import fixed_prefix,synthesis_cost
from merge_accumulator import put,quotient
from temporal_scan import Tape

UNIT=1<<64
FIXED=UNIT/1e12
LOW=(16,27)


def sample_tape(indices,ops):
    n=len(indices)
    state=Tape(0)
    state.one=(1<<n)-1
    state.zero=0
    state.q=[pack((indices+1)>>i&1) for i in range(22)]+[0]*14
    state.add=int.__xor__
    state.mul=int.__and__
    state.stack=[state.one]
    coins={g.pos:0 for g in ops if g.op=='HMR'}
    return state,coins


def pack(bits):
    return int.from_bytes(np.packbits(np.asarray(bits,dtype=np.uint8),bitorder='little').tobytes(),'little')


def test_factors(ops,indices,expected):
    t,coins=sample_tape(indices,ops)
    solutions=[]
    need=pack(expected)
    for g in ops:
        if t.stack==[t.one]:
            basis={}
            remaining=need
            for i,v in enumerate(t.q+[t.one]):
                put(basis,v,1<<i)
            remaining,mask=quotient(basis,need)
            if not remaining:
                solutions.append((g.pos,mask))
        t.apply(g,coins,False)
    return solutions


def known_weights(path):
    with gzip.open(path,'rt') as f:
        all_trials=json.load(f)
    by_margin={}
    for trial in all_trials['sparse']:
        m=trial['m']
        if m not in by_margin or trial['n']<by_margin[m]['n']:
            by_margin[m]=trial
    return sorted(by_margin.values(),key=lambda t:-t['m'])


def care(base,bits,h,m,idle):
    err=base.copy()
    columns=[j for j in range(33) if j not in LOW]
    for j,coeff in zip(columns,h[:-1]):
        err[bits[j]]+=round(coeff*FIXED)
    offset=round(h[-1]*FIXED)
    okay0=np.abs(err)<=idle-m
    okay1=np.abs(err+offset)<=idle-m
    return okay0,okay1,err,offset


def signed_angle(power):
    return round((power-round(power/2)*2)*(UNIT//2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('trials',type=Path)
    p.add_argument('receipt',type=Path)
    a=p.parse_args()
    lines=str(kickmix.Circuit.from_file(str(a.parent))).splitlines()
    ops,features,angles,error,tol=fixed_prefix(lines[23:])
    base=error.copy()
    for i in LOW:
        base[features[i]]-=signed_angle(angles[i][1])
    original=int((tol-np.abs(error)).min())
    results=[]
    for trial in known_weights(a.trials):
        m=round((trial['m']-.0018)*FIXED)
        if synthesis_cost(m,32)-synthesis_cost(original,33)>=0:
            continue
        okay0,okay1,err,offset=care(base,features,trial['h'],m,tol)
        need0=np.flatnonzero(okay0&~okay1)
        need1=np.flatnonzero(okay1&~okay0)
        summary=dict(margin=trial['m'],source_seed=trial['seed'],source_violations=trial['n'],
                     required_zero=len(need0),required_one=len(need1),infeasible=int((~okay0&~okay1).sum()))
        if summary['infeasible']:
            results.append(summary)
            print(summary,flush=True)
            continue
        rng=np.random.default_rng(1237)
        # More than 36 independent samples generally give a certificate of
        # impossibility. Every live affine form, not only weight 1 or 2, is
        # included by Boolean elimination at each cut.
        forced=np.flatnonzero(np.where(features[27],~okay1,~okay0))
        cuts=np.unique(np.r_[forced,rng.choice(need0,min(1536,len(need0)),replace=False),
                                 rng.choice(need1,min(1536,len(need1)),replace=False)])
        solutions=test_factors(ops,cuts,okay1[cuts])
        summary.update(sample_rows=len(cuts),forced_flips_in_sample=len(forced),viable_affine_cuts=solutions)
        results.append(summary)
        print(summary,flush=True)
    a.receipt.write_text(json.dumps(dict(baseline_margin=original,results=results),indent=2)+'\n')


if __name__=='__main__':main()
