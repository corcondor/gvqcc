"""CEGIS for a direct carry port with the preceding product removed."""

import argparse
from itertools import combinations, islice
import json
from operator import or_
from functools import reduce
from pathlib import Path
import sys

import numpy as np

from circuit import PATH_DIR, DOMAIN, add, affine_basis, column, parents, parse, solve, tape, unpack
from integrate import JOINED_SHA
from observability import ROW_ENDS
from tail import quadratic


def difference(a, b):
    return reduce(or_, (a.get(m, 0) ^ b.get(m, 0) for m in a.keys() | b.keys()), 0)


def verify_words(rows, lo, hi, end):
    sys.path.insert(0, str(PATH_DIR))
    from sym import N, State

    gates = list(map(parse, rows))
    assert gates[lo].op == gates[hi].op == "CCX"
    state = State()
    state.apply(rows[:lo])
    orig = state.fork()
    orig.apply(rows[lo:end], edited=True)
    assert not orig.rot
    later = set(" ".join(rows[end:]).split())
    wires = None
    all_data = []
    all_signed = []
    full = (1 << N) - 1
    for first in (0, 1):
        low = [f"X q{gates[lo].wires[-1]}"] if first else []
        mid = state.fork()
        mid.apply(low + rows[lo + 1:hi], edited=True)
        if not first:
            assert all(not m for q in mid.q for m in q)
            wires = [q.get(frozenset(), 0) for q in mid.q]
            wires[gates[hi].wires[-1]] = 0
        for second in (0, 1):
            high = [f"X q{gates[hi].wires[-1]}"] if second else []
            candidate = mid.fork()
            candidate.apply(high + rows[hi + 1:end], edited=True)
            assert candidate.stack == orig.stack and not candidate.rot
            data = 0
            for q, r in zip(orig.q, candidate.q, strict=True):
                data |= difference(q, r)
            for key in (orig.bits.keys() | candidate.bits.keys()) & later:
                data |= difference(orig.bits.get(key, {}), candidate.bits.get(key, {}))
            all_data.append(full ^ data)
            all_signed.append(full ^ (data | difference(orig.sign, candidate.sign)))
    return all_data, all_signed, wires, full


def bits_at(bit_column, points, n):
    raw = np.frombuffer(bit_column.to_bytes((n + 7) // 8, "little"), dtype=np.uint8)
    return ((raw[points >> 3] >> (points & 7)) & 1).astype(np.uint8)


def source_words(wires, care, want, n):
    raw = np.frombuffer(care.to_bytes((n + 7) // 8, "little"), dtype=np.uint8)
    points = np.flatnonzero(np.unpackbits(raw, bitorder="little"))
    packed = np.zeros(len(points), dtype=np.uint64)
    for i, w in enumerate(wires):
        if w:
            packed |= bits_at(w, points, n).astype(np.uint64) << i
    packed |= bits_at(want, points, n).astype(np.uint64) << 36
    unique, chosen = np.unique(packed, return_index=True)
    q = [column((unique >> i) & 1) for i in range(36)]
    t = column((unique >> 36) & 1)
    return q, t, points[chosen]


def parity(q, form, one):
    v = one if form & 1 else 0
    for j in unpack(form >> 1):
        v ^= q[j]
    return v


def fit_factors(q, target, points):
    n = len(points)
    full = (1 << n) - 1
    Q = quadratic(q, full)
    # On the exact reachable support this is a necessary condition for any
    # affine factors, without limiting the size of the left factor.
    if solve(Q, target) is None:
        return dict(unique_words=n, quadratic_rank=len(Q), target_quadratic=False)
    # Use the original wires for bit masks and avoid equivalent sparse directions.
    nonzero = [i for i,w in enumerate(q) if w]
    forms = [(1 << (i+1)) for i in nonzero]
    forms += [(2 << i) | (2 << j) for i, j in combinations(nonzero,2)]
    affine_mask = (1 << 37) - 1
    selected = np.linspace(0,n-1,num=min(n,16),dtype=np.int64)
    sample = set(map(int,selected))
    rounds = []
    trials = 0
    def bits_to_sample(v, idx):
        return column(bits_at(v, idx, n))

    for form in forms:
        left = parity(q, form, full)
        if not left or left == full:
            continue
        trials += 1
        while True:
            idx = np.array(sorted(sample), dtype=np.int64)
            data = [bits_to_sample(v, idx) for v in q]
            one = (1 << len(idx)) - 1
            fixed_left = bits_to_sample(left, idx)
            system = affine_basis(data, one)
            for i, v in enumerate(data):
                add(system, fixed_left & v, 1 << (37 + i))
            coeffs = solve(system, bits_to_sample(target, idx))
            if coeffs is None:
                break
            right = (coeffs >> 37) << 1
            linear = coeffs & affine_mask
            candidate = (left & parity(q, right, full)) ^ parity(q, linear, full)
            error = target ^ candidate
            if not error:
                return dict(unique_words=n, quadratic_rank=len(Q), target_quadratic=True,
                            tried_left=trials, left_choices=len(forms), rounds=rounds,
                            solution=dict(left=form, right=right, linear=linear))
            old = len(sample)
            bad = list(islice(unpack(error), 12))
            sample.update(bad)
            assert len(sample) > old
            rounds.append(dict(tested_rows=old, added_rows=len(sample)-old,
                               counterexample_x=[int(points[i])+1 for i in bad],
                               wrong_care_words=error.bit_count()))
    return dict(unique_words=n, quadratic_rank=len(Q), target_quadratic=True,
                tried_left=trials, left_choices=len(forms), rounds=rounds, solution=None)


def evaluate(masks, wires, full, n):
    any_value = masks[0] | masks[1]
    care = masks[0] ^ masks[1]
    absent = full ^ any_value
    res = dict(feasible=any_value.bit_count(), care_words_before_deduplication=care.bit_count())
    if absent:
        res["exit_counterexamples"] = [x+1 for _,x in zip(range(24),unpack(absent))]
    elif care:
        q, t, words = source_words(wires, care, full ^ masks[0], n)
        res["synthesis"] = fit_factors(q,t,words)
    else:
        res["synthesis"] = dict(solution={"left":0, "right":0, "linear":0})
    return res


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--ports", type=int, nargs=2, default=(19419,19438))
    cli.add_argument("--end", type=int)
    cli.add_argument("--joined", type=Path)
    args = cli.parse_args()
    _, rows, _, _ = parents()
    end = ROW_ENDS[-1] if args.end is None else args.end
    if args.joined is not None:
        _, other = tape(args.joined, JOINED_SHA)
        assert rows[:19596] == other[:19596]
        assert args.ports[1] < 19596
        rows = other
        if args.end is None:
            end += 208
    d,p,q,full = verify_words(rows, *args.ports, end)
    res = dict(ports=args.ports, end=end, inputs=DOMAIN,
               data=evaluate(d, q, full, DOMAIN), data_and_phase=evaluate(p, q, full, DOMAIN))
    args.receipt.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    for key in ("data", "data_and_phase"):
        if "rounds" in res[key].get("synthesis", {}):
            rounds = res[key]["synthesis"].pop("rounds")
            res[key]["synthesis"]["rounds"] = len(rounds)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
