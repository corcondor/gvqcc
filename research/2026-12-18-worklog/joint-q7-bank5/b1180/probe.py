"""KMB phase quotient on one fixed HMR branch. Run on the 1,386.140625 child."""
from functools import reduce
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys
import kickmix
import numpy as np

N = 3_133_452
M = (1 << N) - 1
def read(path):
    if sha256(Path(path).read_bytes()).hexdigest() != '5fcdab1568a4a20df307a9ccc4f45e0f4b7c691abe1058a4d0f3c850cef7c313':
        raise ValueError('Expected the canonical 1,386.140625 circuit')
    return str(kickmix.Circuit.from_file(path)).splitlines()

def extract(lines):
    x = np.arange(1, N + 1, dtype='u4')
    q = [int.from_bytes(np.packbits((x >> k) & 1, bitorder='little'), 'little')
         for k in range(22)] + [0] * 14
    b = [False] * 6112
    g, stack, sign, late = True, [], 0, []
    for i, line in enumerate(lines, 1):
        # Rows after the replacement are 75 lines earlier than in the parent.
        j = i + 75
        if j == 22705:
            W = [q[k] for k in (1,5,14,16,18,21,23,27,30,34)]
            W[1] ^= q[14] ^ q[35]
        if j in (23604,25258):
            late.append([q[k] for k in (1,5,14,16,18,21,23,27,30,34,35,7,9,15) if q[k]])
        if j == 25258:
            break
        op, *pars = line.split()
        if op in ('REGISTER','APPEND_TO_REGISTER'):
            continue
        if op == 'POP_CONDITION':
            g = stack.pop()
            continue
        on = g
        if 'if' in pars:
            on = g and b[int(pars[-1][1:])]
            pars = pars[:-2]
        if op == 'PUSH_CONDITION':
            stack.append(g)
            g = on
            continue
        if not on or op == 'Z_POW':
            continue
        args = [int(k[1:]) for k in pars]
        if op == 'HMR':
            q[args[0]] = 0
            b[args[1]] = args[1] == 1180
        elif op == 'BIT_INVERT':
            b[args[0]] ^= True
        elif op in ('X','CX','CCX'):
            q[args[-1]] ^= reduce(int.__and__, [q[k] for k in args[:-1]], M)
        elif op in ('SWAP','CSWAP'):
            r, t = args[-2:]
            z = q[r] ^ q[t]
            if op == 'CSWAP':
                z &= q[args[0]]
            q[r] ^= z
            q[t] ^= z
        elif op in ('Z','CZ','CCZ','NEG'):
            if 22705 <= j < 22890:
                sign ^= reduce(int.__and__, [q[k] for k in args], M)
        else:
            raise ValueError(op)
    return W, sign, late

def compress(W, sign, late):
    v = np.zeros(N, dtype='u8')
    for j, u in enumerate(W + [sign] + sum(late, [])):
        a = np.unpackbits(np.frombuffer(u.to_bytes((N+7)//8, 'little'), dtype='u1'),
                          bitorder='little')[:N]
        v |= a.astype('u8') << j
    def unpack(v, j):
        return int.from_bytes(np.packbits((v >> j) & 1, bitorder='little'), 'little')
    z = np.unique(v)
    y = np.unique(v & 2047)
    a = np.unique(v & 1023)
    assert len(a) == len(y) == 233
    print('inputs', N, 'joint points', len(z), 'control points', len(a))
    W = [unpack(z, j) for j in range(10)]
    sign = unpack(z, 10)
    t = 11
    V = []
    for row in late:
        V.append([(1 << len(z)) - 1] + [unpack(z, k) for k in range(t, t + len(row))])
        t += len(row)
    return W, sign, V, (1 << len(z)) - 1, set(map(int,a))

def quotient(W, sign, V, M, domain, filename):
    # A 5-flat supporting the unique parity check of the fourth-degree evaluations.
    axes = [72, 152, 374, 10, 881]
    flat = {0}
    for y in axes:
        flat |= {x ^ y for x in flat}
    assert len(flat) == 32 and flat <= domain
    rep = {}
    for j in range(M.bit_length()):
        rep[sum(((x >> j) & 1) << i for i, x in enumerate(W))] = j
    flat_mask = sum(1 << rep[i] for i in flat)
    assert (flat_mask & sign).bit_count() % 2 == 1
    print('5-flat basis', axes, 'phase parity', 1)
    basis = {}
    def pivot(x, tag=0):
        while x:
            j = x.bit_length()
            if j not in basis:
                return x,tag
            v,u = basis[j]
            x ^= v
            tag ^= u
        return x,tag
    def insert(x, tag=0):
        v,u = pivot(x,tag)
        if v:
            basis[v.bit_length()] = v,u
    def masks(d):
        for c in combinations(range(10), d):
            m = sum(1 << i for i in c)
            v = reduce(int.__and__, (W[i] for i in c), M)
            yield m,v
    for d in range(5):
        for m,v in masks(d):
            assert (v & flat_mask).bit_count() % 2 == 0
            insert(v)
    assert len(basis) == 232 and pivot(sign)[0]
    print('degree <= 4 rank', len(basis), 'outside', True)
    basis.clear()
    for row in V:
        for x,y in combinations(row,2):
            insert(x & y)
    for d in range(4):
        for m,v in masks(d):
            insert(v)
    n0 = len(basis)
    table = {}
    for d in (4,5):
        for m,v in masks(d):
            insert(v,1 << (len(basis) - n0))
            table[m] = pivot(v)[1]
        print('late + degree <=', d, 'rank', len(basis), 'outside', bool(pivot(sign)[0]))
        assert bool(pivot(sign)[0]) == (d == 4)
    h = pivot(sign)[1]
    n = len(basis)-n0
    print('late + degree <= 3 rank', n0, 'quotient', n)
    assert n == 71
    if filename:
        with open(filename,'x') as f:
            print(n,h,file=f)
            for m,v in table.items():
                print(m,v,file=f)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    quotient(*compress(*extract(read(sys.argv[1]))), sys.argv[2] if len(sys.argv)>2 else None)
