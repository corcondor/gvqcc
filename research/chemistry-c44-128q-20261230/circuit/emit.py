"""Compile a shared-rectangle plan into 15 clean-workspace XOR circuits."""
import shutil
import kickmix as km
from compiler import bits, pack, planes, contract, complete, groups, inverse
from functools import reduce
from operator import xor
import json
import sys
from pathlib import Path
import numpy as np


def anf(t, n):
    # The valid input indices form a down-set.
    for j in range((n-1).bit_length()):
        bit = 1 << j
        for i in range(n):
            if i & bit:
                t ^= ((t >> (i ^ bit)) & 1) << i
    return list(bits(t))


def emit(w, row):
    pl, left, low = planes(w, row['k'])
    masks = row['masks']
    dirs = inverse(masks)
    if "pivots" in row:
        from triples import groups3
        terms, ranks, shared = groups3(pl, row)
    else:
        terms, ranks, shared = groups([complete(contract(pl, m)) for m in masks])
    assert ranks == row['ranks'] and shared == row['shared']
    ops = []
    made = []
    regs = [('selection', range(11))]
    regs += [(f'word_{i}', range(11+7*i, 18+7*i)) for i in range(5)]
    for r, (name, qs) in enumerate(regs):
        ops.extend(f'APPEND_TO_REGISTER q{i} r{r}' for i in qs)
        ops.append(f'REGISTER r{r} "{name}"')

    def cache(n, offset):
        wires = {}
        for m in range(1, n):
            j = m.bit_length()-1
            if m == 1 << j:
                wires[m] = offset+j
            else:
                p, q, r = wires[m ^ (1 << j)], offset+j, 46+len(made)
                ops.append(f'CCX q{p} q{q} q{r}')
                made.append((p, q, r))
                wires[m] = r
        return wires

    L, H = cache(16, 0), cache(77, 4)
    assert len(made) == 80

    def parity(a, p, dst):
        return ([f'CX q{H[i]} q{dst}' for i in anf(a << 1, 77)] +
                [f'CX q{L[i]} q{dst}' for i in anf(p << 1, 16)])

    hi = [pack(v) for v in left.T]
    lo = [pack(v) for v in low.T]
    for X, ids in terms:
        (a, p), (b, q) = (X+[(0, 0)])[:2]
        targets = list(bits(reduce(xor, (dirs[i] for i in ids))))
        z = 11+targets[0]
        buf = parity(a, q, 126) + parity(b, p, 127)
        buf += [f'CX q{z} q{11+t}' for t in targets[1:]]
        ops.extend(buf)
        ops.append(f'CCX q126 q127 q{z}')
        ops.extend(reversed(buf))
        for t in targets:
            hi[t] ^= (a & b) << 1
            lo[t] ^= (p & q) << 1
    for t, (a, p) in enumerate(zip(hi, lo)):
        if a & 1:
            ops.append(f'X q{11+t}')
            a ^= (1 << 77)-1
        ops.extend(parity(a >> 1, p >> 1, 11+t))
    for p, q, r in reversed(made):
        ops += [f'HMR q{r} b0', f'CZ q{p} q{q} if b0']
    assert len(made)+len(terms) == row['paid']
    return km.Circuit('\n'.join(ops)+'\n')


if __name__ == '__main__':
    src, plan, dest = sys.argv[1:]
    folder = Path(dest)
    folder.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(src, folder/'submission.npz')
    w = np.load(src)['angle_words']
    rows = json.loads(Path(plan).read_text())
    assert [r['k'] for r in rows] == list(range(15))
    for row in rows:
        c = emit(w, row)
        c.to_file(str(folder/f"angle_k_{row['k']}.kmb"), format='kmb')
    print('paid', sum(r['paid'] for r in rows))
