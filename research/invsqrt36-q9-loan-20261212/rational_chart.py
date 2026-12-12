"""Exact q9 charts and a degree-filtration test on counterexample subsets."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

from common import write_json


A_WIRES = (35, 16, 34, 21, 18, 1, 27)
COARSE = [7, 1, 16, 18, 21, 27, 34, 35, 23, 26, 8, 20, 13, 17, 28]


def columns(words, coords):
    return [int.from_bytes(np.packbits(words >> q & 1, bitorder="little").tobytes(), "little")
            for q in coords]


def extend(columns, pivots, target):
    for col in columns:
        while col and col.bit_length() in pivots:
            col ^= pivots[col.bit_length()]
        if col:
            i=col.bit_length()
            pivots[i]=col
            if target.bit_length() == i:
                while target and target.bit_length() in pivots:
                    target ^= pivots[target.bit_length()]
    return target


def filtration(words, coords, cap, source=9):
    dense = np.unique(words & sum(1 << q for q in [*coords,source]))
    c=columns(dense,coords)
    a=columns(dense,[source])[0]
    full=(1 << len(dense))-1
    def monomials(degree):
        for combo in combinations(c,degree):
            val=full
            for v in combo:
                val &= v
            yield val
    p={}
    ranks=[]
    for degree in range(cap+1):
        a=extend(monomials(degree),p,a)
        ranks.append({"degree":degree,"rank":len(p),"rank_with_target":len(p)+bool(a)})
        if not a:
            break
    return {"inputs_or_words":len(dense), "coordinates":coords,"ranks":ranks}


def exact(words):
    a=sum(((words>>q)&1)<<i for i,q in enumerate(A_WIRES))
    b=(words>>7)&1
    f=(words>>9)&1
    k=(128*a)//(128+a)
    c=k+(b^(k&1))
    x=np.arange(1,len(words)+1,dtype=np.int64)
    e=(np.frexp(x.astype(np.float64))[1]-1)//2
    scale=np.left_shift(np.int64(1),2*e)
    d=(128+a).astype(np.int64)
    ce=(128-c).astype(np.int64)
    floor_a=(d*d*scale<=x*128*128)&(x*128*128<(d+1)*(d+1)*scale)
    floor_c=(ce*ce*x>=scale*128*128) & ((ce-1)*(ce-1)*x<scale*128*128)
    bad=np.flatnonzero((c>>1&1)!=f)
    bad_a=np.flatnonzero(~floor_a)
    bad_c=np.flatnonzero(~floor_c)
    return {"inputs":len(words),"coordinates_low_first":A_WIRES,"k0_formula":"floor(128*A/(128+A))",
            "k_formula":"k0 + (q7 XOR (k0 & 1))", "f_formula":"(k>>1) & 1",
            "bad_a_count":len(bad_a),"bad_a_first":(bad_a[:10]+1).tolist(),
            "bad_k_count":len(bad_c),"bad_k_first":(bad_c[:10]+1).tolist(),
            "decode_mismatches":len(bad), "decode_first":(bad[:10]+1).tolist()}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path",type=Path)
    cli.add_argument("--lo",type=int,default=8)
    cli.add_argument("--hi",type=int,default=13)
    cli.add_argument("--full-degree-three",action="store_true")
    args=cli.parse_args()
    w=np.load(args.path)
    packed=[exact(w)]
    print(packed[0],flush=True)
    for n in range(args.lo,args.hi+1):
        out=filtration(w,COARSE[:n],min(7,4+(n==8 or n==9)))
        print(out,flush=True)
        packed.append(out)
    if args.full_degree_three:
        # All directions, on a reproducible panel larger than D3.
        rng=np.random.default_rng(94035)
        picks=np.unique(np.r_[np.arange(512), rng.choice(len(w),19968,replace=False)])
        coords=[q for q in range(36) if q!=9 and any(w>>q&1)]
        out=filtration(w[picks],coords,3)
        print(out,flush=True)
        packed.append(out)
    write_json(args.path.with_suffix(".filtration.json"),packed)


if __name__=="__main__":
    main()
