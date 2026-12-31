"""Exact algebraic separator tests on the released A9G3 Bank 11, not on u92."""
from collections import Counter, defaultdict
from functools import reduce
from hashlib import sha256
from itertools import combinations
from operator import and_, xor
from pathlib import Path
import json
import sys

import numpy as np

from bank import MASK, N, basis, bits, parse, put, rows, split


if not __debug__:
    raise RuntimeError("Run without -O to enable exact checks.")

NEED = (1069, 1085)
Q = 103


def residual(table, x):
    for i in sorted(table, reverse=True):
        if x >> i & 1:
            x ^= table[i][0]
    return x


def null_on(vectors, mask):
    table, out = {}, []
    for v in vectors:
        new, w = put(table, v & mask, v)
        if not new:
            out.append(w)
    return out


def project(vectors, pairs, side):
    return [sum(((v >> pair[side]) & 1) << i for i, pair in enumerate(pairs))
            for v in vectors]


def recover(T):
    labels = rows(T, N)
    offsets = [0, 16, 32, 48, 192, 208, 224, 240]
    kernel = {}
    for j in offsets:
        put(kernel, labels[0] ^ labels[j])
    assert len(kernel) == 7
    groups = defaultdict(list)
    for i, label in enumerate(labels):
        groups[residual(kernel, label)].append(i)
    assert Counter(map(len, groups.values())) == {8:123, 2:103, 1:29}
    full = [r for r in groups.values() if len(r) == 8]
    pairs = [tuple(r) for r in groups.values() if len(r) == 2]
    assert NEED in pairs
    low = [labels[0] ^ labels[j] for j in offsets]
    for r in full:
        possible = [i for i in r if {labels[i] ^ labels[j] for j in r} == set(low)]
        assert len(possible) == 1
        adjusted = {labels[possible[0]] ^ labels[j]:j for j in r}
        r[:] = [adjusted[d] for d in low]
    for x, y in pairs:
        assert labels[x] != labels[y]
    return full, pairs


def projected_code(syndromes, omit):
    # A short-pair pattern is allowed iff its syndrome can be canceled
    # using the seven differences of the removed fiber (if any).
    table = {}
    if omit is not None:
        start = Q + 7*omit
        for s in syndromes[start:start+7]:
            put(table, s)
    out = {}
    for i, s in enumerate(syndromes[:Q]):
        new, v = put(table, s, 1 << i)
        if not new:
            put(out, v)
    for i in sorted(out):
        for j in list(out):
            if j > i and out[j][0] >> i & 1:
                out[j] = (out[j][0] ^ out[i][0], 0)
    return tuple(sorted(v for v, _ in out.values()))


def minimum(code, target, upper):
    # The supplied witness using all full rows provides an upper bound.
    first = next((v for v in code if v & target), None)
    if first is None:
        return None
    if upper is not None and upper <= 3:
        b = {}
        for v in code:
            put(b, v)
        if not residual(b, target):
            return 1
        if upper == 3:
            for j in range(Q):
                if 1 << j != target and not residual(b, target ^ (1 << j)):
                    return 2
        return upper
    # Exhaust the affine subspace with the prescribed pair difference.
    generators = [v ^ (first if v & target else 0) for v in code if v != first]
    best = first.bit_count()
    value = first
    for j in range(1, 1 << len(generators)):
        value ^= generators[(j & -j).bit_length() - 1]
        best = min(best, value.bit_count())
    return best


def degree_scan(U, full, pairs):
    edges = pairs + [(r[0], j) for r in full for j in r[1:]]
    target = 1 << pairs.index(NEED)
    left, right = [project(U[1:], edges, j) for j in range(2)]
    table = {}
    records = []
    for deg in range(1, 6):
        for term in combinations(range(len(left)), deg):
            a = reduce(and_, (left[i] for i in term))
            b = reduce(and_, (right[i] for i in term))
            put(table, a ^ b)
        syndromes = [residual(table, 1 << i) for i in range(len(edges))]
        codes = [projected_code(syndromes, i) for i in [None, *range(123)]]
        bound = [None, None, None, 12, 3, 1][deg]
        values = {c:minimum(c, target, bound) for c in set(codes)}
        result = [values[c] for c in codes]
        assert result[0] == bound
        assert result[1:123] == [bound]*122
        assert result[123] == [None, None, 46, 10, 3, 1][deg]
        records.append(dict(degree=deg, difference_rank=len(table),
                            dim_all=len(codes[0]), min_all=result[0],
                            dim_omit_122=len(codes[-1]), min_omit_122=result[-1],
                            other_omissions=len(result[1:123])))
    return records


def one_gate(T, full, pairs):
    # Test any f*g + c with f,g,c in T. The first full row determines
    # the low part, and the first cell in each full row its high part.
    reps = sum(1 << r[0] for r in full)
    first = sum(1 << j for j in full[0])
    B, R = {}, []
    for v in T:
        low = (v ^ (MASK if v & 1 else 0)) & first
        new, w = put(B, low, v)
        if not new:
            R.append(w)
    assert len(R) == 125
    L, H = [project(T, pairs, i) for i in range(2)]
    def evaluate(v):
        return sum(((v >> x) & 1) << i for i,(x,y) in enumerate(pairs)), \
               sum(((v >> y) & 1) << i for i,(x,y) in enumerate(pairs))
    def product(x,y):
        return (x[0] & y[0]) ^ (x[1] & y[1])
    assert all(a == b for a,b in map(evaluate, R))
    counts = Counter()
    for dropped in [None, *full]:
        mask = reps if dropped is None else reps ^ (1 << dropped[0])
        A = list(map(evaluate, null_on(T, mask)))
        K = list(map(evaluate, null_on(R, mask)))
        projected = [l ^ h for l,h in zip(L,H)]
        projected.extend(product(x,y) for x,y in combinations(A,2))
        projected.extend(product(x,y) for x in K for y in zip(L,H))
        rank = len(basis(projected))
        extended = len(basis(projected + [1 << pairs.index(NEED)]))
        assert extended == rank + 1
        counts[('all' if dropped is None else 'one_removed', rank, extended)] += 1
    return [dict(mode=mode, rank=r, with_target=t, count=n)
            for (mode,r,t),n in sorted(counts.items())]


def witnesses(U, full, pairs):
    a, g = U[1:12], U[12:]
    p2 = (a[4] ^ a[6]) & a[10]
    p3 = p2 & g[1]
    p4 = p3 & (a[3] ^ g[4])
    p5 = p4 & (MASK ^ a[6] ^ a[7])
    traces = {}
    for name, v, count, n in [('p2', p2, 46, 1), ('p3', p3, 10, 1),
                               ('p3_all', p2 & (a[0] ^ g[0]), 12, 0),
                               ('p4', p4, 3, 0), ('p5', p5, 1, 0)]:
        cut = [r for r in full if len({(v >> j) & 1 for j in r}) > 1]
        split_pairs = [(x,y) for x,y in pairs if ((v >> x) ^ (v >> y)) & 1]
        assert cut == full[123-n:] and NEED in split_pairs and len(split_pairs) == count
        traces[name] = dict(split_pairs=split_pairs, cut_full=len(cut))
    assert list(bits(p5)) == [1053,1085]
    return traces, p5


def use_prefix(cut, F, T, full, pairs, signal):
    assert cut[:11] == F[1:12] and not any(cut[63:67])
    q = cut.copy()
    parity = [0,3,17,24,47,48,49,50,51,52,55,56,57,59,61,62]
    for j in parity:
        q[63] ^= q[j]
    h = q[63] & MASK
    assert q[63] >> N == h and len(basis(T + [h])) == len(T)
    assert all(len({h >> x & 1 for x in r}) == 1 for r in full + pairs)
    q[64] ^= q[4] ^ q[6]
    q[65] ^= q[63] & q[10]
    q[66] ^= q[65] & q[64]
    assert q[66] == signal | (signal << N)
    assert q[:63] == cut[:63] and q[67:] == cut[67:]
    return dict(after_ccx=17, source_wires=parity, flag=66, support=list(bits(signal)),
                new_ccx=2, checked_directions=2, num_addresses=N, temporary=[63,64,65])


def main(folder):
    path = folder/'angle_k_11.kmb'
    src = folder/'submission.npz'
    kh = sha256(path.read_bytes()).hexdigest()
    nh = sha256(src.read_bytes()).hexdigest()
    assert kh == 'f98f9119c848599ca8a3bac265d5be5c2d98570a7d228077162600ab77d10eaa'
    assert nh == '2c2875a85a34faa86163d8ae5ecb4a6ead6704f7e3f9412c416cc71f1e58194b'
    w = np.load(src, allow_pickle=False)['angle_words']
    count, F, G, cut = parse(path, w, 11)
    U = split(F[:47])[0]
    T = basis(U + [v for p in G for v in p[:2]])
    assert (count,len(G),len(U),len(T)) == (209,93,17,132)
    for j in range(5):
        for c in (50+j,55+j):
            assert U[12+j] == sum(int((x >> 5 ^ x >> 6) & 1) << i
                                  for i,x in enumerate(w[:,c]))
    full,pairs = recover(T)
    trace, signal = witnesses(U, full, pairs)
    report = dict(kmb_sha256=kh, npz_sha256=nh, full=len(full), pairs=len(pairs),
                  singletons=N-8*len(full)-2*len(pairs), exceptional=full[-1],
                  target=NEED, degree=degree_scan(U, full, pairs),
                  one_product=one_gate(T, full, pairs), witnesses=trace,
                  reused=use_prefix(cut,F,T,full,pairs,signal))
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main(Path(sys.argv[1]))

