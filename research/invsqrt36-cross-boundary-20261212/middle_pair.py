"""Test conditional cubic sharing between two adjacent arithmetic rows."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

from common import PARENT, pinned, write_json
from borrow_schedule import audit, NativeKMB, ranges
from csa_search import basis, extend
from turn_pair import trajectory
from upper_strip import projector
from spectator import panel


def coefficient(rows, early, later, end):
    coin=int(rows[early].split()[-1][1:])
    _,a,b,target=rows[later].split()
    assert target=="q14"
    term=next(r for r in rows[later:end] if r.startswith("CZ q14 ") and r.endswith(f"if b{coin+1}"))
    return int(a[1:]),int(b[1:]),int(term.split()[2][1:])


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",type=Path,required=True)
    args=cli.parse_args()
    _,rows=pinned()
    B,g,*_=audit(NativeKMB.read(PARENT))
    plan=ranges(rows,g,B)
    extra=np.random.default_rng(63918).integers(1,3133453,5300,dtype=np.uint32)
    xs=np.unique(np.r_[panel(),extra])
    full=(1<<len(xs))-1
    # At the later cut the original correction block has finished. Only
    # standalone free Z/CZ terms at that cut are admitted in this screen.
    observations=[pc[1]-1 for pc in plan]+[pc[2]+1 for pc in plan]
    sample=trajectory(rows,xs,observations,set())
    debt=[]
    for early,recompute,end in plan:
        a,b,c=coefficient(rows,early,recompute,end)
        q=sample[recompute-1]
        debt.append(q[a]&q[b]&(full^q[c]))
    examined=[]
    for row,(_,_,end) in enumerate(plan[1:]):
        cut=end+1
        aff,_=basis([full,*sample[cut]])
        active=[v for v,_ in aff.values()]
        free,_=basis([a&b for j,a in enumerate(active) for b in active[j:]])
        cubic=free.copy()
        for a,b,c in combinations(active,3):
            extend(cubic,a&b&c,0)
        admit=projector(cubic)
        a,b=debt[row:row+2]
        yes=[admit(v)==0 for v in (a,b,a^b)]
        item={"rows":[row+1,row+2],"cut":cut,"degree_two_rank":len(free),
              "degree_three_rank":len(cubic),"solo_and_joint_possible":yes}
        examined.append(item)
        print(item,flush=True)
    write_json(args.receipt,{"inputs":len(xs),"pairs":examined,"max_pair_saving_if_all_factor":0.0625})


if __name__=="__main__":
    main()
