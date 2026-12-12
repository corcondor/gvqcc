"""Exact common-control Boolean sign repair. Matrices use little-endian row masks.
Run python solver.py for exhaustive small tests and an exact path dynamic program.
"""
from functools import lru_cache
from fractions import Fraction
from itertools import combinations
import json


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def dot(x, y):
    return (x & y).bit_count() & 1


def rank(rows):
    pivots = {}
    for r in rows:
        while r:
            p = r.bit_length() - 1
            if p not in pivots:
                pivots[p] = r
                break
            r ^= pivots[p]
    return len(pivots)


def alt(n, edges):
    a = [0] * n
    for i, j in edges:
        assert i != j
        a[i] ^= 1 << j
        a[j] ^= 1 << i
    return tuple(a)


def quadratic(a, x):
    return sum(dot(a[i] & ~((2 << i)-1), x) for i in bits(x)) & 1


def factor(a):
    """Return parity pairs and a linear tail for a zero-diagonal quadratic."""
    rows = list(a)
    assert all(dot(1 << i, r) == 0 and all(rows[j] >> i & 1 for j in bits(r))
               for i, r in enumerate(rows))
    pairs = []
    tail = 0
    while any(rows):
        i = next(k for k, r in enumerate(rows) if r)
        j = next(bits(rows[i]))
        u, v = rows[i], rows[j]
        pairs.append((u, v))
        tail ^= u & v
        for k in bits(u):
            rows[k] ^= v
        for k in bits(v):
            rows[k] ^= u
    assert 2 * len(pairs) == rank(a)
    return pairs, tail


def restrict(a, columns):
    """N^T A N with N specified by its columns."""
    out = []
    for v in columns:
        av = 0
        for i in bits(v):
            av ^= a[i]
        out.append(sum(dot(av, w) << j for j, w in enumerate(columns)))
    return tuple(out)


def synthesize(a, keep):
    """Lift a rank-optimal leaf to original coordinates, allowing linear retention.
    Each kept row u labels a wire a0*(u.x), where a0 is the common control.
    Return CCZ parity pairs, the free CZ terms (kept wire index, parity of x),
    and a parity on x coupled to a0 via CZ. All temporary parities are restored.
    """
    n=len(a)
    rows=list(keep)
    k=len(rows)
    assert rank(rows)==k and all(0<r<(1<<n) for r in rows)
    for i in range(n):
        if rank(rows+[1<<i])>len(rows):
            rows.append(1<<i)
    # Binary inverse, arranged as columns in the original x coordinates.
    L=rows.copy()
    R=[1<<j for j in range(n)]
    for j in range(n):
        i=next(i for i in range(j,n) if (L[i]>>j)&1)
        L[j],L[i]=L[i],L[j]
        R[j],R[i]=R[i],R[j]
        for i in range(n):
            if i!=j and (L[i]>>j)&1:
                L[i]^=L[j]
                R[i]^=R[j]
    inv=[sum(((r>>i)&1)<<j for j,r in enumerate(R)) for i in range(n)]
    def lift(mask):
        p=0
        for i in bits(mask):
            p^=rows[i]
        return p
    # Pure squares from substitution are linear over Boolean variables.
    linear=sum(quadratic(a,v)<<j for j,v in enumerate(inv))
    reduced=restrict(a,inv)
    free=[(i,lift(reduced[i]&~((2<<i)-1))) for i in range(k)]
    pairs,tail=factor(tuple(r>>k for r in reduced[k:]))
    return ([(lift(u<<k),lift(v<<k)) for u,v in pairs],
            [(i,v) for i,v in free if v],lift(linear^(tail<<k)))


def all_spaces(n):
    """Canonical RREF bases of all subspaces, for independent cross-checks."""
    for d in range(n+1):
        for p in combinations(range(n), d):
            free = [(i, j) for i, x in enumerate(p) for j in range(x+1, n) if j not in p]
            for s in range(1 << len(free)):
                r = [1 << x for x in p]
                for b in bits(s):
                    i, j = free[b]
                    r[i] ^= 1 << j
                yield tuple(r)


def matrices(n, edges):
    for s in range(1 << len(edges)):
        yield alt(n, (edges[i] for i in bits(s)))


def best(n, edges, k, all_linear=False):
    """Optimal static retention for independent uniform edge bits."""
    assert 0 <= k <= n
    if all_linear:
        choices = (w for w in all_spaces(n) if len(w) == n-k)
    else:
        choices = (tuple(1 << i for i in c) for c in combinations(range(n), n-k))
    costs = list(matrices(n, edges))
    return min((Fraction(sum(rank(restrict(a, w)) for a in costs), 2*len(costs)), w)
               for w in choices)


@lru_cache(None)
def path(m):
    if m < 2:
        return Fraction(0)
    return (path(m-1) + 1 + path(m-2))/2


def path_dp(n, k):
    """Choose k retained vertices on a path. Return expectation and gap lengths."""
    assert 0 <= k <= n
    dp = [(path(m), (m,)) for m in range(n-k+1)]
    for _ in range(k):
        dp = [min((dp[m-j][0]+path(j), dp[m-j][1]+(j,)) for j in range(m+1))
              for m in range(n-k+1)]
    return dp[-1]


def test():
    edges = list(combinations(range(4), 2))
    count = 0
    for a in matrices(4, edges):
        pairs, tail = factor(a)
        for x in range(16):
            value = sum(dot(u, x)*dot(v, x) for u, v in pairs) & 1
            assert value ^ dot(tail, x) == quadratic(a, x)
            count += 1
    spaces = list(all_spaces(4))
    assert len(spaces) == 67
    lifted=0
    for a in matrices(4,edges):
        for keep in spaces:
            pairs,free,tail=synthesize(a,keep)
            for x in range(16):
                value=dot(tail,x)
                for i,v in free:
                    value^=dot(keep[i],x)&dot(v,x)
                for u,v in pairs:
                    value^=dot(u,x)&dot(v,x)
                assert value==quadratic(a,x)
                lifted+=1
    # Correlated uniform all-zero/all-one edge masks need not have a coordinate optimum.
    full=alt(4,[(0,2),(0,3),(1,2),(1,3)])
    assert not synthesize(full,[3])[0]
    assert all(len(synthesize(full,[1<<i])[0])==1 for i in range(4))
    # Check the coordinate reduction against ALL retention spaces, per graph.
    for g in range(64):
        e = [edges[i] for i in bits(g)]
        for k in range(5):
            assert best(4,e,k)[0] == best(4,e,k,True)[0]
    for n in range(1,7):
        for k in range(n+1):
            assert path_dp(n,k)[0] == best(n,[(i,i+1) for i in range(n-1)],k)[0]
    assert best(4,[(0,2),(0,3),(1,2),(1,3)],0)[0] == Fraction(21,16)
    return dict(graphs=64, budgets_per_graph=5, subspaces_per_graph=len(spaces),
                truth_table_checks=count, lifted_checks=lifted,
                path5={k:str(path_dp(5,k)[0]) for k in range(3)},
                path32={k:str(path_dp(32,k)[0]) for k in (0,1,4,8,16)})


if __name__ == '__main__':
    print(json.dumps(test(),indent=2))
