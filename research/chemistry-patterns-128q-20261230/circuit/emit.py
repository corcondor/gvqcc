"""Compile a shared-rectangle plan into 15 clean-workspace XOR circuits."""
import shutil
import kickmix as km
from compiler import bits, pack, planes
from bands import plan as band_plan
from bridge import plan as bridge_plan
from gauge import dec, retag, h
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


def emit(w, row, terms):
    pl, left, low = planes(w, row['k'])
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
    for X, target in terms:
        (a, p), (b, q) = (X+[(0, 0)])[:2]
        targets = list(bits(target))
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


def build(src, folder, method="bands"):
    plan={"seek":lambda w,k:bridge_plan(w,k,True), "bridge":bridge_plan, "bands":band_plan}[method]
    if not __debug__:
        raise RuntimeError('Assertions are required')
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=False)
    data = dict(np.load(src, allow_pickle=False))
    w = data['angle_words']
    e = data['tree_edges']
    if np.any(h(w)):
        v=retag(w,np.zeros_like(w,dtype=int),e).astype(w.dtype)
        error=np.max(abs(abs((dec(w/64,e)*dec(v/64,e)).sum(1))-1))
        assert error<1e-12 and not np.any(h(v))
        w=v
        data['angle_words']=w
        np.savez_compressed(folder/'submission.npz',**data)
    else:
        shutil.copyfile(src, folder/'submission.npz')
    rows=[]
    for k in range(15):
        terms,row=plan(w,k)
        c=emit(w,row,terms)
        c.to_file(str(folder/f"angle_k_{k}.kmb"),format='kmb')
        rows.append(row)
    folder.with_suffix('.plan.json' if not folder.suffix else folder.suffix+'.plan.json').write_text(json.dumps(rows,indent=1)+'\n')
    print(folder.name,'paid',sum(r['paid'] for r in rows))


if __name__=='__main__':
    build(*sys.argv[1:])
