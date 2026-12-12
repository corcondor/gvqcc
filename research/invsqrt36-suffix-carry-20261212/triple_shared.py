"""Relax the shared-product phase cleanup for the published fixed eleven-product tail."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

from circuit import PATH_DIR, add, column, parents, solve, unpack
from window_bounds import remainder

START, END = 21272, 21505
WIRES = (12,20,26,35,31,1,16,27,34,21,18)
PUBLISHED_TERMS = (
    ((1,2),(1,5),(0,3,5)),
    ((2,3),(2,5,11),(0,3,4,5,6,11)),
    ((4,6),(4,5,12),(4,6,7,8)),
    ((4,5),(4,7),(0,7)),
    ((4,5,7,8),(4,7,13),(0,6,9,14)),
    ((5,6,8),(9,),(5,6,8)),
    ((5,6,8,9,14),(6,8,9,15),(5,8,9,10,15,16)),
    ((6,),(17,),(9,15,16,17)),
    ((5,6,8,9,10,16),(5,6,10,17),(0,5,6,8,9,15,16,18)),
    ((6,8,9,15,16,18),(8,19),(0,6,8)),
    ((6,),(20,),(6,8)),
)


def linear(rows, selection):
    v = 0
    for i in selection:
        v ^= rows[i]
    return v


def basis(columns):
    rows = {}
    return [v for v in columns if add(rows,v)]


def quadratic_span(columns):
    return basis([*columns, *(a & b for a,b in combinations(columns,2))])


def reachable():
    sys.path.insert(0, str(PATH_DIR))
    from sym import N, State

    _, ops, _, _ = parents()
    st = State()
    st.apply(ops[:START])
    out = st.fork()
    out.apply(ops[START:END], edited=True)
    assert not out.sign and not out.rot
    assert all(not m for data in (st.q,out.q) for q in data for m in q)
    assert all(st.q[i] == out.q[i] for i in range(36) if i not in WIRES)

    def words(state):
        data = np.zeros(N, dtype=np.uint32)
        for j,i in enumerate(WIRES):
            packed = state.q[i].get(frozenset(),0).to_bytes((N+7)//8,"little")
            x = np.unpackbits(np.frombuffer(packed,dtype=np.uint8),count=N,bitorder="little")
            data |= x.astype(np.uint32) << j
        return data

    before, after = words(st), words(out)
    names, ix = np.unique(before,return_index=True)
    assert len(names) == len(np.unique(before | (after << 11))) == len(np.unique(after)) == 768
    one = (1 << len(names)) - 1
    return [one, *[column((names >> j)&1) for j in range(11)]], \
           [one, *[column((after[ix] >> j)&1) for j in range(11)]]


def intersection(old_basis, candidate):
    rows = {}
    for v in candidate:
        add(rows,v)
    return intersection_matrix(old_basis, rows)


def intersection_matrix(old_basis, rows):
    residual = {}
    keep = []
    for i,v in enumerate(old_basis):
        r = remainder(rows,v)
        relation = solve(residual,r)
        if relation is None:
            add(residual,r,1 << i)
        else:
            keep.append(v ^ linear(old_basis,unpack(relation)))
    return keep


def closure(B,Y,cached=(),pair_cache=False):
    U = basis(Y)
    degrees = [len(U)]
    while len(U)<len(B):
        allowed = [*quadratic_span(U),*(p & v for p in cached for v in U)]
        if pair_cache:
            allowed.extend(p & q for p,q in combinations(cached,2))
        following = intersection(B,allowed)
        assert len(following) >= len(U)
        if len(following)==len(U):
            break
        U = following
        degrees.append(len(U))
    return U,degrees


def one_inherited_direction(B, Y, saved, minimum):
    """Give the cached product one more affine direction at its creation."""
    y = basis(Y)
    quotient = basis([*y, *B])[len(y):]
    values = [0]
    for axis in quotient:
        values += [v ^ axis for v in values]
    cache = {}
    count = Counter()
    best = []
    reachable = []
    maximum = 0
    for code, extra in enumerate(values[1:], start=1):
        u = y
        while len(u) < len(B):
            key = tuple(u)
            if key not in cache:
                A = {}
                for v in quadratic_span(u):
                    add(A, v)
                for v in u:
                    for p in saved:
                        add(A, v & p)
                linear_axes = basis(v & w for v in u for w in y)
                cache[key] = A, linear_axes
            old, constraints = cache[key]
            A = old.copy()
            for v in constraints:
                add(A, extra & v)
            nxt = intersection_matrix(B, A)
            if len(nxt) == len(u):
                break
            u = nxt
        rank = len(u)
        count[rank] += 1
        if rank >= minimum:
            reachable.append(code)
        if rank > maximum:
            maximum, best = rank, [code]
        elif rank == maximum:
            best.append(code)
    return dict(directions=len(values) - 1, max_rank=maximum, rank_histogram=dict(sorted(count.items())),
                best_masks=best, masks_at_required_rank=reachable)


def cache_erasure(B, Y, free, scan, minimum):
    """Include the cached value among the garbage that must itself be erased."""
    y = basis(Y)
    quotient = basis([*y, *B])[len(y):]
    span = {}
    for v in B:
        add(span,v)
    first_new = basis(remainder(span,v) for v in quadratic_span(free))
    widths = []
    results = {}
    for mask in scan["masks_at_required_rank"]:
        inherited = linear(quotient,unpack(mask))
        can_create = [remainder(span,v) for v in quadratic_span([*y,inherited])]
        possible = intersection(first_new,can_create)
        widths.append(len(possible))
        # Relax one cache to the entire space of eligible cosets. This both
        # avoids enumerating its vectors and includes the erasure of them.
        reached, _ = closure([*B,*possible],Y)
        results[mask] = len(intersection(B,reached))
    return dict(required_original_rank=minimum, borrowed_directions=len(results),
                prefilter_dimension_histogram=dict(sorted(Counter(widths).items())),
                rank_histogram=dict(sorted(Counter(results.values()).items())),
                max_original_rank=max(results.values(), default=len(free)),
                ranks_by_borrowed_mask=results)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipt",type=Path)
    cli.add_argument("--scan-borrowed", action="store_true")
    cli.add_argument("--prior-scan", type=Path)
    args = cli.parse_args()
    X,Y = reachable()
    assert X[11] == X[0]^X[5]
    B = basis(X)
    assert len(B)==11
    for (a,b,c), target in zip(PUBLISHED_TERMS,(3,4,7,None,9,None,10,None,11,6,8),strict=True):
        product = (linear(B,a) & linear(B,b)) ^ linear(B,c)
        if target is not None:
            assert product == Y[target]
        B.append(product)
    assert len(basis(B))==len(B)==22 and len(basis(B+Y))==len(B)

    U,free = closure(B,Y)
    final = quadratic_span(basis(Y))
    early = quadratic_span(U)
    _, one_final = closure(B,Y,final)
    _, one_early = closure(B,Y,early)
    _, two_final = closure(B,Y,final,pair_cache=True)
    out = dict(cuts=[START,END],words=768,data_products=11,trace_rank_including_constant=22,
               available_wires=20,target_rank_after_losing_one_direction=21,
               free_closure=free,one_cache_from_output_relaxed=one_final,
               one_cache_from_free_closure_relaxed=one_early,
               two_caches_from_output_relaxed=two_final,quadratic_output_span=len(final))
    if args.scan_borrowed or args.prior_scan:
        if args.prior_scan:
            earlier = json.loads(args.prior_scan.read_text())
            assert earlier["cuts"] == [START,END] and earlier["words"] == 768
            scan = earlier["one_inherited_direction"]
            if "masks_at_required_rank" not in scan:
                assert all(int(rank) < 21 or int(rank) == scan["max_rank"]
                           for rank in scan["rank_histogram"])
                scan["masks_at_required_rank"] = scan["best_masks"]
        else:
            scan = one_inherited_direction(B,Y,final,21)
        out["one_inherited_direction"] = scan
        out["including_cache_erasure"] = cache_erasure(B,Y,U,out["one_inherited_direction"],21)
    args.receipt.write_bytes((json.dumps(out,indent=2)+"\n").encode("utf-8"))
    if args.scan_borrowed or args.prior_scan:
        found = out["one_inherited_direction"]["best_masks"]
        out["one_inherited_direction"]["best_masks"] = len(found)
        out["one_inherited_direction"]["masks_at_required_rank"] = len(out["one_inherited_direction"]["masks_at_required_rank"])
    print(json.dumps(out))


if __name__ == "__main__":
    main()
