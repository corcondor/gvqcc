"""Check conditionally clean spectator directions for the observed second-carry mask."""

import argparse
from pathlib import Path

from common import PARENT, pinned, sym, write_json
from borrow_schedule import audit, NativeKMB, ranges
from csa_search import basis, lin, span


SPECTATORS=(13,17,28)


def verify():
    _,rows=pinned()
    bdd,guards,*_=audit(NativeKMB.read(PARENT))
    markers=ranges(rows,guards,bdd)
    state=sym.State()
    current=0
    result=[]
    for index,(early,late,last) in enumerate(markers,start=1):
        cut=late-1
        state.apply(rows[current:cut])
        current=cut
        assert rows[late-1].startswith("PUSH_CONDITION if ")
        stock=int(rows[early].split()[-1][1:])
        probe=next(row for row in rows[late+1:last] if row.startswith("CZ q14 ") and row.endswith(f"if b{stock+1}"))
        wire=int(probe.split()[2][1:])
        # From recomputation to the controlled-CZ all changes touch q14 or act
        # diagonally. The other factor is unchanged in this branch.
        where=rows.index(probe,late+1,last)
        assert all(
            r.split()[0] in ("Z","CZ") or
            r.split()[0]=="CX" and r.split()[2]=="q14" or
            r.split()[0]=="X" and r.split()[1]=="q14"
            for r in rows[late+1:where]
        )
        names=[state.q[w] for w in (*SPECTATORS,wire)]
        assert all(not d or d.keys()=={frozenset()} for d in names)
        vals=[sym.ALL,*[d.get(frozenset(),0) for d in names]]
        mask=vals[-1]^sym.ALL
        _,kernel=basis([v&mask for v in vals[:-1]])
        independent,_=basis(vals[:-1])
        valid=[h for h in span(kernel)[1:] if lin(vals[:-1],h)]
        result.append({"row":index,"cut":cut,"mask_negative_of_wire":wire,
                       "active_inputs":mask.bit_count(),"spectators_with_constant":len(independent),
                       "nullity_on_mask":len(kernel),"nonzero_clean_directions":valid})
        print(index,wire,"inputs",mask.bit_count(),"space kernel",len(kernel),
              "eligible directions",len(valid),flush=True)
    return {"all_inputs":sym.N,"measurement_independent":True,"rows":result}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    write_json(args.receipt,verify())


if __name__=="__main__":
    main()
