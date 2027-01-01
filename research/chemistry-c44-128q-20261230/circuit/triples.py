"""Three simultaneous rank drops by changing the output basis."""
from compiler import (add, bits, contract, factors, groups, inverse, planes, subtract)
from pathlib import Path
import numpy as np
import sys
import json


def plan3(w, k):
    pl, _, _ = planes(w, k)
    basis, active, pure = {}, [], []
    for d in range(35):
        col = sum((x[d] << (i*76)) for i, x in enumerate(pl))
        e = add(basis, col, 1 << d)
        (active if e is None else pure).append(d if e is None else e)
    assert len(active) == 30
    pivots = [(i, (i+1) % 15, (i+2) % 15) for i in range(15)]
    for piv in pivots:
        base, rel = {}, []
        for j, r in enumerate(piv):
            for d in active:
                v = add(base, pl[r][d], 1 << (35*j+d))
                if v is not None:
                    rel.append(v)
        masks = pure[:]
        chosen = {}
        rng = np.random.default_rng(477+k)
        for _ in range(512):
            trial = chosen.copy()
            t = 0
            for i in bits(int(rng.integers(1, 1 << len(rel)))):
                t ^= rel[i]
            abc = [(t >> (35*j)) & ((1 << 35)-1) for j in range(3)]
            if all(add(trial, a) is None for a in abc):
                chosen = trial
                masks.extend(abc)
            if len(masks) == 35:
                inverse(masks)
                row = dict(k=k, masks=masks, pivots=piv, kernel=len(rel))
                terms, ranks, shared = groups3(pl, row)
                row.update(ranks=ranks, shared=shared, paid=80+len(terms))
                return row
    raise ValueError('could not find ten independent triples')


def groups3(pl, row):
    M = [contract(pl, m) for m in row['masks']]
    backup = [m[:] for m in M]
    r, s, u = row['pivots']
    terms = []
    for j in range(5, 35, 3):
        a, b = M[j][r], M[j+1][s]
        assert M[j+2][u] == a ^ b
        X = [(a, (1 << r) | (1 << u)), (b, (1 << s) | (1 << u))]
        ids = [j, j+1, j+2]
        for i, v in zip(ids, (r, s, u)):
            subtract(M[i], X)
            assert M[i][v] == 0
        terms.append((X, ids))
    rest, ranks, shared = groups(M)
    terms += rest
    for X, J in terms:
        for d in J:
            subtract(backup[d], X)
    assert not any(map(any, backup))
    return terms, ranks, 10+shared


if __name__ == '__main__':
    parent, dest = sys.argv[1:]
    w = np.load(parent)['angle_words']
    rows = [plan3(w, k) for k in range(15)]
    print('paid', sum(r['paid'] for r in rows))
    Path(dest).write_text(json.dumps(rows, indent=1)+'\n')
