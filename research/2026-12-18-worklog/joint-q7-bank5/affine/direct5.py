"""Independent truth-table checks of q7 for a fixed four-row prefix.

python3 direct5.py /path/to/InvSqrt36_1386_140625.kmb
Uses KickMix and NumPy. No intermediate files from the search are read.
"""
from hashlib import sha256
from itertools import combinations
from functools import reduce
from operator import xor, and_
from pathlib import Path
import sys

import kickmix
import numpy as np

PREFIX = (223, 328, 547, 1149)
DIGEST = "5fcdab1568a4a20df307a9ccc4f45e0f4b7c691abe1058a4d0f3c850cef7c313"


def states(path):
    assert path.is_file() and sha256(path.read_bytes()).hexdigest() == DIGEST
    lines = str(kickmix.Circuit.from_file(str(path))).splitlines()
    assert lines[21090] == "CX q7 q26"
    n = 3_133_452
    v = np.arange(1, n+1, dtype=np.uint32)
    q = [np.packbits((v >> j) & 1, bitorder='little') for j in range(22)]
    q.extend(np.zeros_like(q[0]) for _ in range(14))
    bits = set()
    cond = []
    for line in lines[:21090]:
        op, *terms = line.split()
        active = all(cond) and ('if' not in terms or terms[-1] in bits)
        if op == 'PUSH_CONDITION':
            cond.append(active)
            continue
        if op == 'POP_CONDITION':
            cond.pop()
            continue
        if not active:
            continue
        a = [int(x[1:]) for x in terms if x.startswith('q')]
        if op == 'BIT_INVERT':
            bits ^= {terms[0]}
        elif op == 'HMR':
            q[a[0]].fill(0)
            bits.discard(terms[1])
        elif op == 'CCX':
            q[a[2]] ^= q[a[0]] & q[a[1]]
        elif op == 'CX':
            q[a[1]] ^= q[a[0]]
        elif op == 'X':
            q[a[0]] ^= 255
        elif op == 'SWAP':
            q[a[0]], q[a[1]] = q[a[1]], q[a[0]]
        elif op == 'CSWAP':
            diff = q[a[0]] & (q[a[1]] ^ q[a[2]])
            q[a[1]] ^= diff
            q[a[2]] ^= diff
        else:
            assert op in {'APPEND_TO_REGISTER', 'REGISTER', 'CCZ', 'CZ', 'NEG', 'Z', 'Z_POW'}, op

    def value(i):
        return np.unpackbits(q[i], bitorder='little')[:n].astype(np.uint32)

    labels = [35, 16, 34, 21, 18, 1, 27, 23, 26, 8, 20, 12, 33, 10]
    x = sum(value(i) << j for j, i in enumerate(labels))
    x |= (value(28) ^ value(7)) << 14
    both = np.unique((x + (value(7) << 15))[(value(13) | value(17)) == 0])
    assert len(both) == len(np.unique(both % 32768)) == 10418
    return both % 32768, both >> 15


def add(basis, x):
    while x:
        j = x.bit_length()
        if j not in basis:
            basis[j] = x
            return True
        x ^= basis[j]
    return False


def packed(v):
    return int.from_bytes(np.packbits(v, bitorder='big'), 'big')


def products(vectors, size):
    return [reduce(and_, v) for v in combinations(vectors, size)]


def run(path):
    x, y = states(path)
    v = [packed((x >> i) & 1) for i in range(15)]
    target = packed(y)

    def form(mask):
        return reduce(xor, [z for i,z in enumerate(v) if mask >> i & 1])

    pivots = [m.bit_length()-1 for m in PREFIX]
    assert pivots == [7, 8, 9, 10]
    assert all(sum((m >> i) & 1 for i in pivots) == 1 for m in PREFIX)
    p = [form(m) for m in PREFIX]
    u = [z for i,z in enumerate(v) if i not in pivots]
    # u spans the complement to p. The fifth pivot must be index 11.
    r = [z for i,z in enumerate(v) if i not in pivots + [11]]
    r3 = products(r, 3)
    r4 = products(r, 4)
    small = {}
    add(small, packed(x >= 0))
    for k in range(1,7):
        for z in products(v,k):
            add(small,z)
    full7 = small.copy()
    for z in products(v,7):
        add(full7,z)
    assert len(small) == 7909 and len(full7) == 9825
    assert add(full7.copy(),target)
    print('states',len(x),'rank6',len(small),'rank7',len(full7))
    # Degree seven terms with at least three occurrences from the first four
    # are permitted for every fifth row. Factor them out once.
    common = small.copy()
    for i in [3,4]:
        for a in products(p,i):
            for b in products(u,7-i):
                add(common,a&b)
    check4 = common.copy()
    for a in products(p,2):
        for b in products(u,5):
            add(check4,a&b)
    p4 = reduce(and_,p)
    for z in products(u,4):
        add(check4,p4&z)
    assert not add(check4.copy(),target)
    print('prefix',PREFIX,'rank4rows',len(check4),'target_in_span',True)
    kept = []
    survivors = []
    for w in range(2048,2176):
        f = form(w)
        high = [p4 & f & z for z in r3]
        unrestricted = full7.copy()
        for z in high:
            add(unrestricted,z)
        if add(unrestricted,target):
            continue
        kept.append(w)
        constrained = common.copy()
        for a in products(p,2):
            for z in r4:
                add(constrained,a&f&z)
        for z in high:
            add(constrained,z)
        rank = len(constrained)
        if not add(constrained,target):
            survivors.append(w)
        print('row5',w,'rank',rank,'augmented',len(constrained),flush=True)
    print('examined',128,'after_degree8',len(kept),'after_degree7_and_8',len(survivors))
    assert len(kept) == 16 and not survivors


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run(Path(sys.argv[1]))
