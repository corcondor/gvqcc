"""Track the original q9 function through both row-14 control cofactors."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

import numpy as np

from common import sym,tape,write_json
from rational_chart import extend
from loan13 import SHA

CUTS=(11034,11049,11061,11076,11079,11092,11108,11111,11156,11174,11187)


def scan(parent):
    _,rows=tape(parent,SHA)
    s=sym.State()
    s.apply(rows[:11034])
    f=s.q[9][frozenset()]
    true, no = s.fork(),s.fork()
    no.q[9]={}
    rng=np.random.default_rng(94911)
    test=np.unique(np.r_[np.arange(257),rng.choice(sym.N,16384,replace=False)])
    full=(1<<len(test))-1
    def project(mask):
        raw=np.unpackbits(np.frombuffer(mask.to_bytes((sym.N+7)//8,"little"),dtype=np.uint8),
                          bitorder="little")[test]
        return int.from_bytes(np.packbits(raw,bitorder="little").tobytes(),"little")
    f=project(f)
    prev=11034
    result=[]
    for cut in CUTS:
        true.apply(rows[prev:cut])
        no.apply(rows[prev:cut])
        prev=cut
        changes=[]
        for name,source in (("unchanged_arithmetic_control_zero",no),("true_arithmetic_without_q9_column",true)):
            live=[]
            for i,p in enumerate(source.q):
                if i!=9 and p and p.keys()=={frozenset()}:
                    live.append(project(p[frozenset()]))
            pivots={}
            v=f
            sizes=[]
            for d in range(4):
                def mono():
                    for choice in combinations(live,d):
                        w=full
                        for v in choice:
                            w &= v
                        yield w
                v=extend(mono(),pivots,v)
                sizes.append((len(pivots),len(pivots)+bool(v)))
                if not v:
                    break
            changes.append({"input":name,"ranks_with_and_without_q9":sizes})
        print(cut,changes,flush=True)
        result.append({"cut":cut,"charts":changes})
    return {"counterexample_panel":len(test),"cutpoints":result}


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("receipt",type=Path)
    args=cli.parse_args()
    write_json(args.receipt,scan(args.parent))
