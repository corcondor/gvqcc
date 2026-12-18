"""Exact tests in the one-layer GF(2) separation model. No KMB is emitted."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from functools import reduce
import operator
import hashlib
import sys
import kickmix
import numpy as np


def xor(items):
    return reduce(operator.xor, items, 0)


def reduce_on(basis, x):
    for p in sorted(basis, reverse=True):
        if (x >> p) & 1:
            x ^= basis[p]
    return x


def eliminate(items):
    # Produce a basis of the span and of its linear relations.
    basis, rep, kernel = {}, {}, []
    for j, v in enumerate(items):
        x, m = int(v), 1 << j
        while x:
            p = x.bit_length() - 1
            if p not in basis:
                basis[p], rep[p] = x, m
                break
            x ^= basis[p]
            m ^= rep[p]
        if not x:
            kernel.append(m)
    return basis, kernel


def rank(items):
    return len(eliminate(items)[0])


def span(basis):
    out = [0]
    for v in basis:
        out += [u ^ v for u in out]
    return out


# Same extraction as the D1560 carry audit. Use the trajectory with raw
# measurement results zero. Only basis values, no phase claims.
def states():
    path = Path(sys.argv[1])
    assert hashlib.sha256(path.read_bytes()).hexdigest() in (
        '5b16f31a32f9e3d1272e9c76d3a7c321c5cc90ca4b5549471baf299c9d480efa',
    )
    lines = str(kickmix.Circuit.from_file(str(path))).splitlines()
    x = np.arange(1,3133453,dtype=np.uint32)
    one = (1 << len(x)) - 1
    q = [
        int.from_bytes(np.packbits((x >> i) & 1, bitorder='little'), 'little')
        for i in range(22)
    ] + [0] * 14
    # All HMR outcomes zero. Signs and Z rotations leave the data unchanged.
    bit = [False] * 6112
    stack = [True]
    snapshots = {}
    for i, line in enumerate(lines, 1):
        if i in [18220,21034]:
            snapshots[i] = q.copy()
        if i == 21034:
            break
        op, *a = line.split()
        enabled = stack[-1]
        if 'if' in a:
            enabled = enabled and bit[int(a[-1][1:])]
            a = a[:-2]
        if op == 'PUSH_CONDITION':
            stack.append(enabled)
        elif op == 'POP_CONDITION':
            stack.pop()
        elif enabled and op in ['X', 'CX', 'CCX', 'CSWAP', 'SWAP', 'HMR', 'BIT_INVERT']:
            args = [int(v[1:]) for v in a]
            target = args[-1]
            if op == 'HMR':
                q[args[0]] = 0
                bit[target] = False
            elif op == 'BIT_INVERT':
                bit[target] = not bit[target]
            elif op in ['CSWAP', 'SWAP']:
                j, k = args[-2:]
                v = q[j] ^ q[k]
                if op == 'CSWAP':
                    v &= q[args[0]]
                q[j] ^= v
                q[k] ^= v
            else:
                v = one
                for j in args[:-1]:
                    v &= q[j]
                q[target] ^= v
    return snapshots, one


def q7(q, at, rows, cuts):
    n = 3133452
    def read(i):
        packed = q[i].to_bytes((n+7)//8, 'little')
        return np.unpackbits(np.frombuffer(packed, np.uint8), bitorder='little')[:n]
    s = sum(read(w) << i for i, w in enumerate((35,16,34,21,18,1,27)))
    y = [read(w) for w in (23,26,8,20,12,33,10)]
    if at == 18220:
        y = y[:6]
    else:
        p = y[0] ^ y[1]
        y = [1 ^ y[0], 1 ^ p ^ y[2]] + [p ^ v for v in y[3:]]
    z = sum(r << (5-i) for i, r in enumerate(y))
    h = read(7)
    table = np.full((128,64), -1, dtype=np.int8)
    table[s,z] = h
    assert np.all(table[s,z] == h)
    assert np.all(table[0] == 0)
    print('L', at, 'observed', (table >= 0).sum(), 'rows', rows, 'cuts', cuts)

    # Upper bound. On every row pick one allowed breakpoint or a constant.
    extension = []
    for row in table:
        for c in [0] + cuts:
            for m in (0,1):
                f = m ^ ((np.arange(64) >= c) if c else np.zeros(64,np.int8))
                if np.all((row < 0) | (row == f)):
                    extension.append(f)
                    break
            else:
                continue
            break
        else:
            raise AssertionError('no consistent completion')
    E = np.stack(extension)
    assert (E[s,z] == h).all()

    # Lower bound. The rows use adjacent pairs of selected columns.
    # The single incomplete row is kept until the last pivot.
    sub = table[rows][:,[0]+cuts]
    bad = np.where(np.any(sub < 0, axis=1))[0]
    assert len(bad) <= 1
    d = len(cuts)
    assert len(rows) == d
    for j, row in enumerate(sub):
        if j in bad:
            assert sorted(row[j:j+2].tolist()) == [0,1]
        else:
            assert np.array_equal(row[1:] ^ row[:-1], np.eye(d,dtype=np.int8)[j])
    print('exact mixed rank over all completions', d, 'incomplete row indices',bad.tolist())


def bank(npz):
    assert hashlib.sha256(Path(npz).read_bytes()).hexdigest() == (
        "b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0")
    words = np.load(npz, allow_pickle=False)['angle_words'].astype(np.uint64)
    assert len(words) == 1219
    old = words[:,20:25]
    delta = old ^ words[:,25:30]
    assert np.all(((delta>>5) ^ (delta>>6)) & 1 == 0)
    out = sum((delta[:,k] & 63) << (6*k) for k in range(5))
    tags = sum((((old[:,k]>>5) ^ (old[:,k]>>6)) & 1) << k for k in range(5))
    y = np.arange(144)[None,:]
    address = 16*np.arange(8)[:,None] + (y % 16) + 128*(y//16)
    def cross(T):
        return T ^ T[:1,:] ^ T[:,:1] ^ T[0,0]
    assert not np.any(cross(tags[address]))
    for drop in [None,*range(8)]:
        X = address if drop is None else np.delete(address, drop, axis=0)
        T = cross(out[X])[1:,1:]
        # Each nonzero high coordinate contributes a low x output matrix.
        basis = eliminate(sum(int(w) << (30*j) for j,w in enumerate(row))
                          for row in T.T)[0]
        assert len(basis) == 143
        groups = []
        for u in range(1, 1 << len(T)):
            uv = sum(1 << (30*j) for j in range(len(T)) if (u>>j)&1)
            groups.append([reduce_on(basis, uv << j) for j in range(30)])
        found = {i:K for i,Q in enumerate(groups,1) if (K:=eliminate(Q)[1])}
        print('drop',drop,'rank',len(basis),'rank-one masks',
              {i:[hex(m) for m in K] for i,K in found.items()})
        assert found == ({55:[0x195ff38a,0x28a2e491]} if drop == 5 else {})
        if drop is not None:
            continue
        # All quotient collisions of rank-one matrices across pairs of u.
        counts, witnesses = Counter(), []
        for left,right in combinations(groups,2):
            _, K = eliminate(left+right)
            counts[len(K)] += 1
            for coeff in span(K)[1:]:
                a = xor(v for j,v in enumerate(left) if (coeff>>j)&1)
                b = xor(v for j,v in enumerate(right,30) if (coeff>>j)&1)
                assert a == b != 0
                witnesses.append(a)
        print('intersection dimensions',sorted(counts.items()),
              'collision count',len(witnesses),'collision rank',rank(witnesses))
        assert counts == {0:7935,1:63,2:3}
        assert (len(witnesses),rank(witnesses)) == (72,67)
        for k in range(8):
            assert 2**k - 1 + k + (len(witnesses)-rank(witnesses)) < len(basis)+k
        print('one-layer separated lower bound',len(basis)+8)


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('python hayashi_cuts.py strict_d1560.kmb dfthcsos/submission.npz')
    q,_ = states()
    q7(q[18220],18220,list(range(1,11)),[1,4,7,12,17,23,30,37,46,55])
    q7(q[21034],21034,[1,2,3,5,6,7,124,9,10],[1,3,7,16,22,30,32,47,57])
    bank(sys.argv[2])
