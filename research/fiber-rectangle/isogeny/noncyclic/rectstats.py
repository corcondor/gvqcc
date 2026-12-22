import itertools, ast
from clgrp import compose, reduce, identity, factorint
def pf(l, D):
    b = next(b for b in range(-l + 1, l + 1) if (b * b - D) % (4 * l) == 0)
    return reduce((l, b, (b * b - D) // (4 * l)))
def cyc(f, D):
    e = identity(D); S = [e]; g = f
    while g != e: S.append(g); g = compose(g, f, D)
    return S
rows = [ast.literal_eval(l) for l in open('search_20000.txt')]
tot = {True: 0, False: 0}; rect = {True: 0, False: 0}; ex = {True: [], False: []}
for p, h, inv, h0, inv0 in rows:
    ells = [l for l in factorint(p + 1) if l > 2 and l < 60]
    nc = len(inv) >= 2
    if len(ells) < 2: continue
    tot[nc] += 1
    D = -4 * p
    found = None
    for l1, l2 in itertools.combinations(ells, 2):
        S1 = cyc(pf(l1, D), D); S2 = cyc(pf(l2, D), D)
        if len(set(S1) & set(S2)) == 1 and len(S1) * len(S2) == h:
            found = (l1, l2, len(S1), len(S2)); break
    if found:
        rect[nc] += 1
        if len(ex[nc]) < 12: ex[nc].append((p, inv, found))
for nc in (True, False):
    print("noncyclic" if nc else "cyclic", ": p with >=2 odd l<60 dividing p+1:", tot[nc], "; with a pair giving <l1>x<l2> = whole group:", rect[nc])
    print("   examples (p, cl, (l1,l2,|l1|,|l2|)):", ex[nc])
