"""Screen a dirty q9 register that accumulates stored carry products by XOR."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np

from common import sym,tape,write_json
from borrow_schedule import ranges
from csa_search import basis,solve
from inv_guard import audit
from loan13 import SHA, FIRST_USE
from native_kmb import NativeKMB
from upper_strip import projector


def scan(path):
    _,rows=tape(path,SHA)
    bdd, guards, *_=audit(NativeKMB.read(path))
    marks=ranges(rows,guards,bdd)[:13]
    rng=np.random.default_rng(94913)
    xs=np.unique(np.r_[np.arange(256),rng.choice(sym.N,6144,replace=False)])
    one=(1<<len(xs))-1
    def project(mask):
        bits=np.unpackbits(np.frombuffer(mask.to_bytes((sym.N+7)//8,"little"),dtype=np.uint8),
                           bitorder="little")[xs]
        return int.from_bytes(np.packbits(bits,bitorder="little").tobytes(),"little")
    s=sym.State()
    f=0
    products=[]
    for first,repeat,last in marks:
        s.apply(rows[f:first])
        f=first
        # At the original HMR boundary the target stores the genuine product.
        _,wire,_=rows[first].split()
        z=s.q[int(wire[1:])]
        assert z.keys()=={frozenset()}
        products.append(project(z[frozenset()]))
    s.apply(rows[f:FIRST_USE])
    common=[one]
    active=[None]
    for j,q in enumerate(s.q):
        if j!=9 and q:
            v=project(q[frozenset()])
            if v and v not in common:
                common.append(v)
                active.append(j)
    dirty=project(s.q[9][frozenset()])
    q6,q7,q11,q35=[s.q[i][frozenset()] for i in (6,7,11,35)]
    exact_p13=(q35^q11^q7^sym.ALL)&(q6^q7^q35)
    assert exact_p13==z[frozenset()]
    pairs=[common[i]&common[j] for i in range(1,len(common)) for j in range(i+1,len(common))]
    quadratic,_=basis(common+pairs)
    residue=projector(quadratic)
    carry_residues=[residue(v) for v in products]
    mixed=[[residue(t&v) for v in common] for t in [dirty,*products]]
    curr=mixed[0].copy()
    count_by_rows=[0]*14
    sat=[]
    selected=0
    target=0
    for t in range(1,1<<len(products)):
        delta=t&-t
        selected^=delta
        index=delta.bit_length()-1
        target^=carry_residues[index]
        curr=[a^b for a,b in zip(curr,mixed[index+1])]
        count_by_rows[selected.bit_count()]+=1
        m,_=basis(curr)
        k=solve(m,target)
        if k is not None:
            sat.append({"subset":[j+1 for j in range(13) if selected>>j&1],
                        "mixed_factor_mask":k,"on_panel_rank":len(m)})
    return {"parent_sha256":SHA,"observed_inputs":len(xs),"active_wires":[j for j in active if j is not None],
        "tested_subsets":sum(count_by_rows),"tested_by_rows":count_by_rows,
        "carry_residue_rank":len(basis(carry_residues)[0]),"quadratic_solutions":sat,
        "row13_full_inputs":sym.N,"row13_quadratic":"(q35+q11+q7+1)*(q6+q7+q35)",
        "bound":"For the specified XOR of saved products, test S in D2(U)+{(old_q9+S)*v : v in U}."}


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("receipt",type=Path)
    args=cli.parse_args()
    evidence=scan(args.parent)
    write_json(args.receipt,evidence)
    print("tested",evidence["tested_subsets"],"quadratic solutions",len(evidence["quadratic_solutions"]),flush=True)
