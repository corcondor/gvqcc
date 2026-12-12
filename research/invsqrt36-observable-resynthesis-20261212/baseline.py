"""Recount paid gates under the published classical-control model."""

import argparse
import json
from pathlib import Path
import sys

from affine_screen import PARENT, PARENT_SHA
from circuit import PAID, PATH_DIR, tape
from exit_span import space

WINDOWS = ((18961,19206), (13550,13567), (639,716), (7431,7437), (8298,8314), (19338,19522))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",type=Path,required=True)
    args=cli.parse_args()
    sys.path.insert(0,str(PATH_DIR))
    from expected import count
    from inv_guard import audit
    from native_kmb import NativeKMB
    from verify_submission_invsqrt import rotation_t_count
    _,rows=tape(PARENT,PARENT_SHA)
    bdd,guards,*_=audit(NativeKMB.read(str(PARENT)))
    stats=count(str(PARENT))
    official=json.loads((PARENT.parent/"receipts/default64.json").read_text(encoding="utf-8"))
    eps=official["rotation_eps"]
    stats["rotation_eps"]=eps
    stats["expected_cost"]=36*(stats["paid_plus_T_over_4"]+33*rotation_t_count(eps)/4)
    windows=[{"window":[a,b],"expected_paid":sum(bdd.prob(guards[i]) for i in range(a,b)
                                               if rows[i].split()[0] in PAID)}
             for a,b in WINDOWS]
    from sym import ALL, N, State
    ends={a for a,_ in WINDOWS}|{b for _,b in WINDOWS}|{13549}
    symbolic=State()
    at=0
    checkpoints={}
    for pc in sorted(ends):
        symbolic.apply(rows[at:pc])
        checkpoints[pc]=symbolic.q.copy()
        at=pc
    from sym import mul, add, ONE
    before=checkpoints[13549]
    product=mul(mul(mul(add(ONE,before[6]),add(ONE,before[5])),
                    add(ONE,before[10])),mul(before[26],add(ONE,before[24])))
    assert rows[13549]=="HMR q23 b1403" and before[23]==product
    assert set(product)=={frozenset()}
    support=product[frozenset()].bit_count()
    assert support==91894

    total_lower=0
    for entry in windows:
        a,b=entry["window"]
        if (a,b)==(13550,13567):
            entry["output_rank_lower_bound"]=0
            continue
        pins=checkpoints[a]+checkpoints[b]
        entry["inputs_and_outputs_coin_independent"]=all(not variables for wire in pins for variables in wire)
        assert entry["inputs_and_outputs_coin_independent"]
        columns=[wire.get(frozenset(),0) for wire in pins]
        rank=len(space(columns,ALL))-len(space(columns[:36],ALL))
        entry["output_rank_lower_bound"]=rank
        total_lower+=rank
    removable=sum(entry["expected_paid"] for entry in windows)-total_lower
    out=dict(baseline=stats,windows=windows,target_paid=1400,
             b1403_support=dict(history="all symbolic measurements",inputs=N,nonzero=support),
             selected_disjoint_windows_improvement_limit=removable,
             unchanged_rest_circuit_paid_lower_bound=stats["mean_paid"]-removable,
             expected_cost_at_1400=stats["expected_cost"]-36*(stats["mean_paid"]-1400))
    args.receipt.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8", newline="\n")
    print(stats)


if __name__ == "__main__":
    main()
