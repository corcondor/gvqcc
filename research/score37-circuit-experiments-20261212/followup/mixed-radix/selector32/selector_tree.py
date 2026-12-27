"""Search and refit small, physically available decision-tree leaves."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from refit_selector import UNITS,fit


def screen(state,base_margin,flip_margin,seed):
    active=(base_margin<1.3)|(flip_margin<1.3)
    x=state[active]
    gain=np.maximum(1.3-base_margin[active],0)-np.maximum(1.3-flip_margin[active],0)
    helpful=np.flatnonzero(gain>0.05)
    harmful=np.flatnonzero(gain<-0.05)
    rng=np.random.default_rng(seed)
    if len(harmful)>24000:
        harmful=rng.choice(harmful,24000,replace=False)
    live=[i for i in range(36) if i not in (18,19)]
    negative_bits=((x[harmful,None]>>np.array(live,dtype=np.uint64))&1).astype(np.uint8)
    weights=np.clip(-gain[harmful],1,24)
    positives=x[helpful]
    screens={}
    for item in positives[:192]:
        for first in (None, 25, 31):
            sub=np.ones(len(harmful),dtype=bool)
            mask=0
            used=[]
            for depth in range(4):
                truth=((item>>np.array(live,dtype=np.uint64))&1).astype(np.uint8)
                weighted=negative_bits[sub].T@weights[sub]
                aggregate=weights[sub].sum()
                objective=np.where(truth,weighted,aggregate-weighted)
                objective[used]=np.inf
                pick=live.index(first) if depth==0 and first is not None else int(np.argmin(objective))
                used.append(pick)
                sub &= negative_bits[:,pick] == truth[pick]
                mask |= 1<<live[pick]
                key=(mask,int(item)&mask)
                if key not in screens:
                    chosen=(x&key[0])==key[1]
                    benefit=np.sum(np.maximum(gain[chosen],0))
                    penalty=np.sum(np.maximum(-gain[chosen],0))
                    screens[key]=(float(benefit),float(penalty),int(np.count_nonzero(chosen & (gain>0.05))))
                if aggregate==0:
                    break
    order=sorted(screens,key=lambda key:(-screens[key][0]/(1+screens[key][1]),
                                         -screens[key][2], key[0].bit_count()))
    return order,screens


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--refits",type=int,default=5)
    args=parser.parse_args()
    p=args.directory
    domain=np.load(p/"selector-domain.npy",mmap_mode="r")
    n=len(domain)
    x=np.memmap(p/"selector-states.bin",mode="r",dtype="<u8",shape=(n,4))[:,2].copy()
    rt=np.memmap(p/"selector-rotation-bits.bin",mode="r",dtype="<u8",shape=(n,))
    rd=json.loads((p/"selector-domain.json").read_text())
    rc=json.loads((p/"selector-rotation-bits.json").read_text())
    parent=json.loads((p/"selector-refit-original-q31.json").read_text())
    phase=np.load(p/"selector-refit-original-q31.residual.npy",mmap_mode="r")
    bits=np.array([j for j,pc in enumerate(rc) if pc not in rd["rotation_pcs"]])
    q31=(domain["activated"]>>1).astype(np.uint8)
    assert np.array_equal((x>>31)&1,q31)
    theta=Fraction(rd["half_turn_angles"][1])
    fitted=float(theta/2)*1e12+parent["coefficients_1e12_turns"][-1]
    flipped=phase+np.where(q31,-fitted,fitted)
    tol=domain["tolerance"]/UNITS
    order,raw=screen(x,tol-np.abs(phase),tol-np.abs(flipped),76121)
    entries=[]
    print(json.dumps(dict(tested_conjunctions=len(order),top=[(z,raw[z]) for z in order[:5]])),flush=True)
    for mask,value in order[:args.refits]:
        selector=q31^((x&mask)==value).astype(np.uint8)
        delta,e=fit(rt,bits,domain["error0"]/UNITS,theta,selector,tol,max_rounds=25)
        entries.append(dict(controls=[(i,bool(value>>i&1)) for i in range(36) if mask>>i&1],
                            physical_cut=11362,screen_gain=raw[(mask,value)][0],
                            screen_penalty=raw[(mask,value)][1],flips=int((q31!=selector).sum()),
                            failures=int(np.count_nonzero(np.abs(e)>tol)),margin_1e12=float(np.min(tol-np.abs(e))),
                            worst_error_ratio=float(np.max(np.abs(e)/tol)),coefficients_1e12_turns=delta.tolist()))
        print(json.dumps({k:v for k,v in entries[-1].items() if k!="coefficients_1e12_turns"}),flush=True)
    result=dict(parent_sha256=rd["parent_sha256"],inputs=n,conjunctions_screened=len(order),refits=entries)
    (p/"selector-tree-search.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
