"""Search width-three affine-AND blocks on the q9 recovery chart."""
from argparse import ArgumentParser
from functools import reduce
from pathlib import Path
import operator
import time

import numpy as np
import z3

from common import write_json
from rational_chart import A_WIRES, COARSE, columns


def xor_all(values, zero):
    return reduce(operator.xor,values,zero)


def bit(base, mask):
    out=0
    for i,value in enumerate(base):
        if mask>>i&1:
            out ^= value
    return out


def search(vals, coords, groups, timeout):
    base=columns(vals,coords)
    target=columns(vals,[9])[0]
    n=len(vals)
    full=(1<<n)-1
    solver=z3.SolverFor("QF_BV")
    solver.set("timeout",timeout)
    els=[z3.BitVecVal(v,n) for v in base]
    terms=[z3.BitVecVal(full,n),*els]
    zero=z3.BitVecVal(0,n)
    groups_bits=[]
    root_terms=[]
    gate=0
    def affine(factors,m):
        return xor_all((z3.If(z3.Extract(i,i,m)==1,x,zero) for i,x in enumerate(factors)),zero)
    for group in groups:
        computed=[]
        this_bits=[]
        for j in range(group):
            degree=len(base)+j
            a,b=[z3.BitVec(f"{name}{gate}",degree) for name in "ab"]
            solver.add(a!=0,z3.ULT(a,b),z3.ULT(b,a^b))
            # A root can be affine after substitution, but both its physical
            # controls still belong to the independent basis. Products that
            # add an affine on the chart are allowed.
            w=[*els,*computed]
            ab=z3.BitVec(f"p{gate}",n)
            solver.add(ab==affine(w,a)&affine(w,b))
            computed.append(ab)
            this_bits.append((a,b))
            gate+=1
        terms.extend(computed[:-1])
        root_terms.append(computed[-1])
        groups_bits.append(this_bits)
    o=z3.BitVec("out",len(terms))
    want=affine(terms,o)^xor_all(root_terms,zero)
    # Incremental rows based on a deterministic permutation of complete cases.
    rng=np.random.default_rng(20261212)
    order=rng.permutation(n)
    group_masks=[]
    used=0
    iterations=[]
    started=time.monotonic()
    example=list(map(int,order[:40]))
    for attempt in range(50):
        for i in example:
            assert not (used>>i&1)
            used|=1<<i
            solver.add(z3.Extract(i,i,want)==((target>>i)&1))
        result=solver.check()
        item={"rows":used.bit_count(),"result":str(result),"seconds":round(time.monotonic()-started,2)}
        iterations.append(item)
        print("groups",groups,"width",len(coords),item,flush=True)
        if result!=z3.sat:
            if result==z3.unknown:
                item["reason"]=solver.reason_unknown()
            break
        model=solver.model()
        ans=[[(model.eval(a,model_completion=True).as_long(),model.eval(b,model_completion=True).as_long()) for a,b in group]
             for group in groups_bits]
        mask=model.eval(o,model_completion=True).as_long()
        result=(full if mask&1 else 0)^bit(base,mask>>1)
        passed=len(base)+1
        for group in ans:
            local=base.copy()
            for a,b in group:
                local.append(bit(local,a)&bit(local,b))
            result^=local[-1]
            for v in local[len(base):-1]:
                if mask>>passed&1:
                    result^=v
                passed+=1
        wrong=result^target
        assert not (wrong&used)
        if not wrong:
            group_masks={"factors":ans,"out":mask}
            break
        example=[int(i) for i in order if wrong>>int(i)&1][:12]
        item["remaining_wrong"]=wrong.bit_count()
    return {"wires":coords,"legal_words":n,"groups":groups,"iterations":iterations,"answer":group_masks}


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("array",type=Path)
    cli.add_argument("--wires",type=int,required=True)
    cli.add_argument("--groups",type=int,nargs="+",required=True)
    cli.add_argument("--timeout",type=int,default=17000)
    args=cli.parse_args()
    coords=COARSE[:args.wires]
    mask=sum(1<<q for q in (9,*coords))
    vals=np.unique(np.load(args.array)&mask)
    evidence=search(vals,coords,args.groups,args.timeout)
    label="_".join(map(str,args.groups))
    write_json(args.array.with_suffix(f".sat{args.wires}_{label}.json"),evidence)


if __name__=="__main__":
    main()
