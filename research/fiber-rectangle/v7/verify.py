"""Part VII: finite identities only. Python 3 standard library, no sampling."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import perm
import json


def bits(n):
    return {e: 1 << i for i, e in enumerate(combinations(range(n), 2))}


def path(edges, word):
    return sum(edges[tuple(sorted(e))] for e in zip(word, word[1:]))


def cycles(n, edges, j):
    for vertices in combinations(range(n), j):
        x, *rest = vertices
        for tail in permutations(rest):
            if tail[0] < tail[-1]:
                w = (x, *tail, x)
                yield w, path(edges, w)


def chi(x, c):
    return (-1)**((x & c).bit_count() % 2)


def transform(values):
    v = values[:]
    step = 1
    while step < len(v):
        for start in range(0, len(v), 2*step):
            for k in range(start, start+step):
                v[k], v[k+step] = v[k]+v[k+step], v[k]-v[k+step]
        step *= 2
    return v


def k6():
    n, e = 6, bits(6)
    size = 1 << len(e)
    masks = (e[0, 1], e[0, 2], e[1, 2])
    tri = sum(masks)
    wedge = sum(masks[:2])
    kernels, res = {}, {}
    for j in range(3, n+1):
        cs = list(cycles(n, e, j))
        assert len(cs) == perm(n, j)//(2*j)
        raw = [0]*size
        for w, c in cs:
            raw[c] += 1
            fan = [path(e, (w[0], a, b, w[0])) for a, b in zip(w[1:-2], w[2:-1])]
            z = 0
            for i in range(0, len(fan)-1, 2):
                rect = fan[i] ^ fan[i+1]
                assert rect.bit_count() == 4
                z ^= rect
            if len(fan) % 2:
                z ^= fan[-1]
            assert z == c
        assert max(raw) == 1
        k = kernels[j] = transform(raw)
        assert transform(k) == [v*size for v in raw]
        # Counts are evaluated at translated addresses, separately from the path split.
        b = [(len(cs)-x)//2 for x in k]
        out = {}
        for edit, name in [(tri, 'triangle'), (wedge, 'two_edges')]:
            direct = [b[x ^ edit]-b[x] for x in range(size)]
            rem = [c for w, c in cs if set(w) >= {0, 1, 2} and chi(edit, c) == -1]
            leading = []
            for (a, z), mask in e.items():
                if mask & edit:
                    for word in permutations(range(3, n), j-2):
                        leading.append(path(e, (a, *word, z, a)))
            assert all(y == sum(chi(x, c) for c in leading+rem)
                       for x, y in enumerate(direct))
            var = Fraction(sum(y*y for y in direct), size)
            assert var == len(leading)+len(rem)
            out[name] = dict(leading=len(leading), remainder=len(rem),
                             normalized_variance=str(var/n**(j-2)))
        res[j] = out
    # Kernels depend only on XOR. Direct averaging verifies convolution
    # and rectangular covariance on nontrivial shifts, including mixed lengths.
    a, b, c, d = tri, wedge, e[0, 1]+e[3, 4], e[1, 2]+e[2, 5]
    for l, L in kernels.items():
        for j, J in kernels.items():
            assert sum(L[x ^ a]*J[x ^ c] for x in range(size)) == size*(l == j)*J[a ^ c]
            four = J[a ^ c]-J[a ^ d]-J[b ^ c]+J[b ^ d]
            assert sum((L[x ^ a]-L[x ^ b])*(J[x ^ c]-J[x ^ d])
                       for x in range(size)) == size*(l == j)*four
    assert [res[j]['triangle']['normalized_variance'] for j in (3, 4)] == ['5/3', '1/2']
    return dict(signings=size, ordered_length_pairs=len(kernels)**2, by_length=res)


def cubes():
    # Overlapping directions; the fourth repeats the first. Nonconstant weights.
    n, e = 5, bits(5)
    a, b, c = e[0, 1], e[0, 2], e[1, 2]
    masks = [a+b, b+c, b+e[3, 4], a+b]
    size = 1 << len(e)
    answer = {}
    for j in range(3, n+1):
        cs = [(word, (-1)**k * (1+k % 5)) for k, (_, word) in enumerate(cycles(n, e, j))]
        y = [sum(w for word, w in cs if chi(x, word) == -1) for x in range(size)]
        values = []
        for order, mask in enumerate(masks, 1):
            y = [y[x ^ mask]-y[x] for x in range(size)]
            cs = [(word, w) for word, w in cs if chi(mask, word) == -1]
            assert y == [(-2)**(order-1)*sum(w*chi(x, word) for word, w in cs) for x in range(size)]
            assert sum(t*t for t in y) == size * 4**(order-1)*sum(w*w for _, w in cs)
            values.append(sum(t*t for t in y)//size)
        answer[j] = values
    assert any(row[-1] for row in answer.values())
    return dict(signings=size, weighted_mean_squares_by_order=answer)


def matrix_check():
    n = 5
    e, vertices = bits(n), range(n)
    def mul(a, b):
        return [[sum(a[i][k]*b[k][j] for k in vertices) for j in vertices] for i in vertices]
    for x in range(1 << len(e)):
        w = [[chi(x, e[tuple(sorted((i, j)))]) if i != j else 0 for i in vertices] for j in vertices]
        w2 = mul(w, w)
        w3 = mul(w2, w)
        for i, j in product(vertices, repeat=2):
            rest = set(vertices)-{i, j}
            p2 = sum(w[i][k]*w[k][j] for k in rest) if i != j else 0
            p3 = sum(w[i][k]*w[k][l]*w[l][j] for k, l in permutations(rest, 2)) if i != j else 0
            assert p2 == w2[i][j]-(n-1)*(i == j)
            assert p3 == w3[i][j]-(2*n-3)*w[i][j]-(i == j)*w3[i][i]
    return dict(signings=1 << len(e), entries_per_signing=2*n*n)


def frame():
    # Enumerate every random sign in the outside matrix and both terminal stars.
    outside, terminals = range(4), (4, 5)
    e = bits(6)
    assert e.pop((4, 5)) == 1 << len(e)
    words = {(b, m): [[path(e, (i, *u, b)) for u in permutations(set(outside)-{i}, m-1)]
                       for i in outside] for b in terminals for m in range(1, 5)}
    pairs = list(combinations(words, 2))+[(k, k) for k in words]
    totals, spread = Counter(), Counter()
    size = 1 << len(e)
    for x in range(size):
        v = {k: [sum(chi(x, w) for w in group) for group in rows] for k, rows in words.items()}
        for k, l in pairs:
            y = sum(a*b for a, b in zip(v[k], v[l]))
            totals[k, l] += y
            spread[k, l] += (y-(k == l)*perm(4, k[1]))**2
    for k, l in pairs:
        assert totals[k, l] == size*(k == l)*perm(4, k[1])
    return dict(signings=size, gram_entries=len(pairs), raw_mean=[perm(4, m) for m in range(1, 5)],
                raw_diagonal_variance=[str(Fraction(spread[(4, m), (4, m)], size)) for m in range(1, 5)])


def diagrams():
    # Fourth moments of centered entries: join two pairs of pairs by XOR,
    # testing every ordered tuple that survives parity (not just samples).
    e = bits(5)
    hist = Counter()
    count = slots = runs_checked = 0
    for m, l, c in product(range(1, 4), range(1, 4), [3, 4]):
        pairs = [(a+(3,), b+(c,)) for a in permutations(range(3), m)
                 for b in permutations(range(3), l) if a[0] == b[0] and a+(3,) != b+(c,)]
        count += len(pairs)**4
        groups = defaultdict(list)
        for a, b in product(pairs, repeat=2):
            x = 0
            for w in a+b:
                x ^= path(e, w)
            groups[x].append((a, b))
        for group in groups.values():
            for h, k in product(group, repeat=2):
                words = [w for pair in h+k for w in pair]
                r = Counter(i for w in words for i in w[:-1])
                d = sum(r.values())-2*len(r)
                assert min(r.values()) >= 2 and d >= 4
                charge = Counter()
                for a, b in h+k:
                    t = next(i for i in range(min(len(a), len(b))) if a[i] != b[i])
                    assert t > 0
                    charge[a[t-1]] += 1
                assert all(y <= r[x]-2 for x, y in charge.items())
                marked = {w[0] for w in words} | {x for x in r if r[x] >= 3} | {3, 4}
                runs = Counter()
                for w in words:
                    last = 0
                    for i, x in enumerate(w[1:], 1):
                        if x in marked:
                            u = w[last+1:i]
                            if u:
                                runs[min(u, u[::-1])] += 1
                            last = i
                assert all(t == 2 for t in runs.values())
                runs_checked += len(runs)
                slots += sum(y for y in r.values() if y >= 3)
                hist[d] += 1
    assert runs_checked > 0
    return dict(candidate_tuples=count, parity_survivors=sum(hist.values()),
                by_defect=dict(sorted(hist.items())), paired_runs=runs_checked, high_slots=slots)


def one_cut():
    # Gaussian integers of norm one. For |U|=|V|=2 the squared LHS is an
    # integer; RHS = 8 + 4*sqrt(k). Compare by squaring the positive part.
    phases = (1, -1, 1j, -1j)
    total = tight = 0
    for a, b, c, d, f, g, s, t in product(phases, repeat=8):
        z = f*(a*s+b*t)+g*(c*s+d*t)
        x = int((z*z.conjugate()).real)
        cross = a*b.conjugate()+c*d.conjugate()
        k = int((cross*cross.conjugate()).real)
        assert max(x-8, 0)**2 <= 16*k
        tight += (x >= 8 and (x-8)**2 == 16*k)
        total += 1
    return dict(phase_tables=total, tight=tight)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required: do not use -O')
    print(json.dumps(dict(K6=k6(), cubes=cubes(), matrix=matrix_check(), frame=frame(),
                          diagrams=diagrams(), one_cut=one_cut()), indent=2))
