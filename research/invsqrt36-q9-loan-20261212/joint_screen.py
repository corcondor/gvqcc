"""Compare the row-14 cofactors with q9 kept latent through the arithmetic."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np

from common import sym,tape,write_json
from csa_search import basis,extend as add_column,solve
from rational_chart import extend
from loan13 import SHA

CUTS=(11043,11053,11061,11079,11092,11108,11111,11156,11165,11174,11187,11195,11206)


def fit_residuals(live, tests):
    a,_=basis(live)
    leftovers=[solve(a,f) is None for f in tests]
    old=len(a)
    cols=[(v & w) for i,v in enumerate(live) for w in live[i:]]
    image=a.copy()
    for f in tests:
        add_column(image,f,0)
    d=len(image)-old
    degree2={p:v for p,(v,_) in a.items()}
    extend(cols,degree2,0)
    # Membership in Gauss column basis.
    def reduced(f):
        while f and f.bit_length() in degree2:
            f ^= degree2[f.bit_length()]
        return f
    return {"source_affine_rank":old,"target_directions_mod_affine":d,
            "unknown_linear_count":sum(leftovers),"outside_quadratic_count":sum(map(lambda x:bool(reduced(x)),tests)),
            "rank_with_quadratic":len(degree2)}


def verify(parent):
    _,rows=tape(parent,SHA)
    s=sym.State()
    s.apply(rows[:11034])
    q9=s.q[9][frozenset()]
    old,trial=s.fork(),s.fork()
    trial.q[9]={}
    rng=np.random.default_rng(94053)
    selected=np.unique(np.r_[np.arange(513),rng.choice(sym.N,16384,replace=False)])
    full=(1<<len(selected))-1
    def project(mask):
        bits=np.unpackbits(np.frombuffer(mask.to_bytes((sym.N+7)//8,"little"),dtype=np.uint8),
                           bitorder="little")
        return int.from_bytes(np.packbits(bits[selected],bitorder="little").tobytes(),"little")
    prev=11034
    items=[]
    for cut in CUTS:
        old.apply(rows[prev:cut],edited=True)
        trial.apply(rows[prev:cut],edited=True)
        prev=cut
        assert old.rot==trial.rot==[]
        names=[f"q{i}" for i in range(36)]
        phase=sym.add(old.sign,trial.sign)
        # Add the still-owed phase of the originally measured q9.
        phase=sym.add(phase,sym.mul(sym.unknown("coin_loan"),sym.scalar(q9)))
        live=[]
        seen=set()
        nonlinear_data={}
        for name, f in zip(names,trial.q):
            if set(f)-{frozenset()}:
                nonlinear_data[name]=len(f)
                continue
            c=project(f.get(frozenset(),0))
            if c and c not in seen:
                live.append(c)
                seen.add(c)
        data=[]
        for name,a,b in zip(names,old.q,trial.q):
            r=sym.add(a,b)
            if r:
                data.append((name,r))
        labels=list(phase)
        p=[project(phase[m]) for m in labels]
        d=[project(poly.get(frozenset(),0)) for _,poly in data]
        phase_evidence=[[sorted(m),phase[m].bit_count()] for m in labels]
        data_evidence=[[name,{",".join(sorted(m)):v.bit_count() for m,v in poly.items()}]
                       for name,poly in data]
        out={"cut":cut,"nonlinear_data":nonlinear_data,"data":data_evidence,"phase":phase_evidence,
             "data_affine_projection":fit_residuals([full,*live],d),
             "joint_affine_projection":fit_residuals([full,*live],d+p)}
        print(cut,"data",[t[0] for t in data],"phase coefficients",len(p),out["joint_affine_projection"],flush=True)
        items.append(out)
    return {"all_inputs":sym.N,"rank_panel":len(selected),"cuts":items,
            "interpretation":"keep the existing row-14 gates, substitute zero for q9 at entry, then repair the cut"}


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("receipt",type=Path)
    args=cli.parse_args()
    write_json(args.receipt,verify(args.parent))
