"""Check simultaneous forward/reverse product deletions across the CSA turnaround."""

import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path

from common import pinned, write_json
from csa_search import basis, span
from spectator import State, panel, parse
from upper_strip import projector, canonical_vectors


PAIRS=((16104,16449),(16133,16371),(16162,16305),(16191,16255))
CUTS=(16270,16323,16390,16474,16488,16602)


def trajectory(rows, xs, candidates, drop):
    s=State.initial(xs)
    full=(1<<len(xs))-1
    result={}
    for i,row in enumerate(rows[:max(candidates)+1]):
        if i in candidates:
            assert len(s.stack)==1
            result[i]=tuple(s.q)
        if i not in drop:
            s.step(parse(row),full,{},track_phase=False)
    return result


def aperture(actual, proposed, full, budget):
    """Relax the final data repair to arbitrary affine products and unlimited scratch."""
    live=[full,*proposed]
    P,_=basis(live)
    projection=projector(P)
    axes,_=basis([projection(x) for x in actual])
    n=len(axes)
    record={"rank":n,"budget":budget}
    if n>budget:
        record["bound"]="output_rank"
        return record
    if n==0:
        record["bound"]="affine_maybe"
        return record
    quadratic,_=basis([projection(x&y) for i,x in enumerate(live) for y in live[i:]])
    comb=canonical_vectors(axes)
    if n!=budget:
        record["bound"]="rank_slack"
    else:
        q=projector(quadratic)
        want=span(comb)[1:]
        record["first_quadratic_directions"]=sum(q(w)==0 for w in want)
        record["bound"]="no_first_product" if not record["first_quadratic_directions"] else "one_or_more_nonempty"
    return record


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    _,rows=pinned()
    for a,b in PAIRS:
        assert rows[a]==rows[b] and rows[a].startswith("CCX "), (a,b,rows[a],rows[b])
    xs=panel()
    full=(1<<len(xs))-1
    # Only a cut after the last deletion can be a repair site.
    old=trajectory(rows,xs,CUTS,set())
    report=[]
    for mode in ("forward_only","paired"):
        for n in range(1,len(PAIRS)+1):
            for group in combinations(range(len(PAIRS)),n):
                drop={p for j in group for p in (PAIRS[j][:1] if mode=="forward_only" else PAIRS[j])}
                available=[t for t in CUTS if t>max(drop)]
                altered=trajectory(rows,xs,available,drop)
                budget=len(drop)-1
                results=[]
                for pos in available:
                    result=aperture(old[pos],altered[pos],full,budget)
                    result["cut"]=pos
                    results.append(result)
                report.append({"mode":mode,"group":group,"removed_instructions":sorted(drop),
                               "repair_checks":results})
    counts=Counter(r["bound"] for record in report for r in record["repair_checks"])
    print(counts,flush=True)
    write_json(args.receipt,{"panel_inputs":len(xs),"pairs":PAIRS,"status":counts,"checks":report})


if __name__=="__main__":
    main()
