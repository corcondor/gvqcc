"""Test direction-dependent quadratic forms before and at the 17th CCX.

Run with the same extracted A9G3 folder as audit.py. The cumulative relaxation
ignores wire availability and keeps every previous product. The live test
only uses the actual wire values at the 17th CCX. This is a data-path test.
"""
from audit import NEED, MASK, N, basis, parse, put, recover, split
from bank import ops
from pathlib import Path
from hashlib import sha256
import numpy as np
import sys, json


def main(folder):
    path = folder / 'angle_k_11.kmb'
    src = folder / 'submission.npz'
    assert sha256(path.read_bytes()).hexdigest() == 'f98f9119c848599ca8a3bac265d5be5c2d98570a7d228077162600ab77d10eaa'
    assert sha256(src.read_bytes()).hexdigest() == '2c2875a85a34faa86163d8ae5ecb4a6ead6704f7e3f9412c416cc71f1e58194b'
    w = np.load(src, allow_pickle=False)['angle_words']
    _, F, G, cut = parse(path, w, 11)
    U = split(F[:47])[0]
    T = basis(U+[v for p in G for v in p[:2]])
    full,pairs = recover(T)
    edges = pairs + [(r[0],j) for r in full for j in r[1:]]
    target = 1 << pairs.index(NEED)
    flag = (1 << 1053) | (1 << 1085)
    both = flag | (flag << N)

    def project(v):
        f, g = v & MASK, v >> N
        delta = sum((((f >> x) ^ (f >> y)) & 1) << j for j,(x,y) in enumerate(edges))
        return delta | ((f ^ g) << len(edges))

    assert project(both) == target

    def scan(inputs, indices):
        raw, projected = {}, {}
        out = []
        for j,v in enumerate(inputs,1):
            for u in inputs[:j]:
                value = u & v
                put(raw, value)
                put(projected, project(value))
            if j in indices:
                out.append(dict(n=j, dim=len(basis(inputs[:j])),
                                rank=len(projected), augmented=len(projected)+int(put(projected.copy(),target)[0]),
                                exact=len(raw), exact_augmented=len(raw)+int(put(raw.copy(),both)[0])))
        return out

    # Verify that the first 39 CCX really precede the first terminal product.
    wire = F[1:47]+[0]*82
    count = 0
    for op,qs in ops(path):
        if op == 'X':
            wire[qs[0]] ^= F[0]
        elif op == 'CX':
            wire[qs[1]] ^= wire[qs[0]]
        elif op == 'CCX':
            x,y,z = qs
            count += 1
            value = wire[x] & wire[y]
            assert value == F[46+count]
            wire[z] ^= value
            if count == 39:
                break
        elif op == 'HMR':
            wire[qs[0]] = 0
    assert count == 39
    points = [0,17,36,37,38,39]
    cumulative = scan(F[:86], [47+k for k in points])
    for row,k in zip(cumulative,points):
        row['ccx'] = k
        assert row['augmented']-row['rank'] == int(k < 37)
        assert row['exact_augmented']-row['exact'] == int(k < 39)
    live = basis([F[0], *cut])
    current = scan(live,[len(live)])[0]
    assert current['dim'] == 64 and current['augmented'] == current['rank'] + 1
    print(json.dumps(dict(live17=current, cumulative=cumulative),indent=2))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main(Path(sys.argv[1]))

