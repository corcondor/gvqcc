"""Rank and shared-rectangle planner for 1219 x 35 binary tables."""
import json
import sys
from functools import reduce
from operator import xor
from pathlib import Path
import numpy as np


def bits(a):
    while a:
        yield (a & -a).bit_length()-1
        a &= a-1


def pack(v):
    return int.from_bytes(np.packbits(v, bitorder='little').tobytes(), 'little')


def planes(w, k):
    v = w[:, 5*k:5*k+5].astype(int)
    if k:
        v ^= w[:, 5*k-5:5*k]
    arr = ((v[:, :, None] >> np.arange(7)) & 1).reshape(1219, 35)
    left = arr[::16].copy()
    low = arr[:16] ^ arr[0]
    m = np.zeros((77, 16, 35), dtype=int)
    m.reshape(-1, 35)[:1219] = arr ^ left[np.arange(1219)//16] ^ low[np.arange(1219)%16]
    return [[pack(v) for v in x.T] for x in m[1:, 1:].transpose(1, 0, 2)], left, low


def add(basis, v, t=0):
    while v:
        i = v.bit_length()-1
        if i not in basis:
            basis[i] = (v, t)
            return None
        a, b = basis[i]
        v ^= a
        t ^= b
    return t


def contract(pl, mask):
    return [reduce(xor, (x[d] for d in bits(mask)), 0) for x in pl]


def factors(M):
    basis = {}
    for j, a in enumerate(M):
        add(basis, a)
    pairs = [[a, 0] for a, _ in basis.values()]
    ids = {i:j for j, i in enumerate(basis)}
    for j, a in enumerate(M):
        while a:
            i = a.bit_length()-1
            pairs[ids[i]][1] |= 1 << j
            a ^= basis[i][0]
    return pairs


def equations(pl, active):
    # Enumerate low kernel witnesses on the complete 75 rows, before padding.
    v = [0]*len(active)
    out = set()
    mask = (1 << 75)-1
    for j in range(1, 1 << 15):
        x = pl[(j & -j).bit_length()-1]
        basis = {}
        deps = [0]
        for i, d in enumerate(active):
            v[i] ^= x[d] & mask
            e = add(basis, v[i], 1 << d)
            if e is not None:
                deps += [a ^ e for a in deps]
        out.update(deps[1:])
    return out


def complete(M):
    basis = {}
    for a, p in factors([v & ((1 << 75)-1) for v in M]):
        add(basis, p & 3, p)
    v = (M[0] >> 75) | ((M[1] >> 75) << 1)
    t = 0
    while v and v.bit_length()-1 in basis:
        a, p = basis[v.bit_length()-1]
        t ^= p
        v ^= a
    if v:
        t = (M[0] >> 75) | ((M[1] >> 75) << 1)
    return [(a & ((1 << 75)-1)) | (((t >> i) & 1) << 75) for i,a in enumerate(M)]


def inverse(masks):
    assert len(masks) == 35
    inv = {}
    for i, m in enumerate(masks):
        assert add(inv, m, 1 << i) is None
    dirs = [0]*35
    for i in range(35):
        for j in bits(add(inv, 1 << i)):
            dirs[j] |= 1 << i
    return dirs


def basis_masks(pl):
    independent, pure, active = {}, [], []
    for d in range(35):
        col = sum((x[d] << (i*76)) for i, x in enumerate(pl))
        e = add(independent, col, 1 << d)
        if e is None:
            active.append(d)
        else:
            pure.append(e)
    choices = equations(pl, active) | {1 << d for d in active}
    lb = lambda m: (len(factors(complete(contract(pl, m)))), m.bit_count(), m)
    masks = pure[:]
    chosen = {}
    for m in sorted(choices, key=lb):
        if add(chosen, m) is None:
            masks.append(m)
    inverse(masks)
    return masks, len(choices)


def intersection(P, Q):
    basis, share = {}, []
    for _, p in P:
        add(basis, p, p)
    for _, q in Q:
        e = add(basis, q)
        if e:
            share.append(e)
    return share


def subtract(M, X):
    for a, p in X:
        for j in bits(p):
            M[j] ^= a


def groups(M):
    terms = []
    F = [factors(m) for m in M]
    ranks = list(map(len, F))
    odd = [i for i, r in enumerate(ranks) if r % 2]
    shared = 0
    while odd:
        i = odd.pop(0)
        for j in odd:
            space = intersection(F[i], F[j])
            if len(space) < 2:
                continue
            p, q = space[:2]
            r = next(bits(p))
            if (q >> r) & 1:
                q ^= p
            s = next(bits(q))
            if (p >> s) & 1:
                p ^= q
            X = [(M[i][r], p), (M[j][s], q)]
            terms.append((X, [i, j]))
            for d in [i, j]:
                subtract(M[d], X)
                F[d] = factors(M[d])
                assert len(F[d]) == ranks[d]-1
            odd.remove(j)
            shared += 1
            break
    for i, f in enumerate(F):
        for j in range(0, len(f), 2):
            terms.append((f[j:j+2], [i]))
    return terms, ranks, shared


def plan(w, k):
    pl, left, low = planes(w, k)
    masks, choices = basis_masks(pl)
    M = [complete(contract(pl, m)) for m in masks]
    terms, ranks, shared = groups([m[:] for m in M])
    for X, J in terms:
        for d in J:
            subtract(M[d], X)
    assert not any(map(any, M))
    return dict(k=k, choices=choices, masks=masks, ranks=ranks, shared=shared,
                paid=80+len(terms))


if __name__ == '__main__':
    parent, dst = sys.argv[1:]
    w = np.load(parent)['angle_words']
    rows = []
    for k in range(15):
        row = plan(w, k)
        rows.append(row)
        print(k, row['choices'], row['ranks'], row['shared'], row['paid'], flush=True)
    print('paid', sum(x['paid'] for x in rows))
    Path(dst).write_text(json.dumps(rows, indent=1)+'\n')
