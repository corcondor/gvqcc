"""Finite deterministic checks; never substitutes for the proofs in the two papers."""
import json
from itertools import product
from math import prod, factorial, comb
import gates
import rings


def constant_column(r):
    return [[1+((i+1) if i == j and i < r-1 else 0) for j in range(r)] for i in range(r)]


def targets():
    loop = [[0, 1, 2], [1, 0, 3], [2, 3, 0]]
    values = [rings.gap(constant_column(i)) for i in (2, 3)]
    assert values == [-36, 10809428797440]
    assert rings.gap(loop) == -23290137722880
    assert rings.gap([[0, 7], [7, 0]]) == 0
    out = {}
    for r in (4, 5, 6):
        a = constant_column(r)
        b = [[0 if i == j else 1+min(i, j)+max(i, j)**2 for j in range(r)] for i in range(r)]
        vals = [rings.gap(x) % 1000000007 for x in (a, b)]
        assert all(vals)
        out[r] = vals
    return dict(loopless_r3=rings.gap(loop), column_r2_r3=values,
                column_then_loopless_mod_1000000007=out)


def direct(n, edges, h, A, pinned=False):
    s = len(A)
    values = [[0]*s for _ in range(s)]
    for z in product(range(s), repeat=n):
        values[z[0]][z[1]] += (prod(h[i] for i in z[2 if pinned else 0:])*
                               prod(A[z[i]][z[j]] for i, j in edges))
    return values if pinned else sum(map(sum, values))


def check_rings():
    for h in ([1, 1], [2, 5]):
        A = constant_column(2)
        mats = rings.kernels(2, h, A)
        for letter in mats:
            assert direct(*rings.block(2, letter), h, A, True) == mats[letter]
    assert rings.kernels(2, [1, 1], A)['X'] == [[152**2, 57**2], [93**2, 35**2]]
    graph = rings.necklace(2, 'XT')
    diag = [[2, 0], [0, 5]]
    x = rings.mul(mats['X'], diag)
    y = rings.mul(mats['T'], diag)
    assert direct(graph['n'], graph['edges'], h, A) == rings.trace(rings.mul(x, y))
    out = {}
    for r in (2, 3, 4):
        for s in (r-1, r+1):
            if s < r:
                h, A = list(range(1, s+1)), constant_column(s)
            else:
                h = [1]*s
                A = [[1+2*(i == j) for i in range(s)] for j in range(s)]
            mats = rings.kernels(r, h, A)
            assert mats['X'] == mats['T'] == mats['Y']
        A = constant_column(r)
        mats = rings.kernels(r, [1]*r, A)
        delta = factorial(r-2)*rings.gap(A)**2
        for i, j in product(range(r), repeat=2):
            assert mats['X'][i][j]+mats['T'][i][j]-2*mats['Y'][i][j] == delta*(i != j)
        if r == 3:
            words = [mats['X'], mats['Y']]
            for k in range(2, 11):
                words = [rings.mul(w, mats[z]) for w in words for z in 'XY']
                n = rings.necklace(r, 'X'*k)['n']
                out[k] = dict(vertices=n, words=len(words), values=len(set(map(rings.trace, words))))
                orbits = {min(w[i:]+w[:i] for i in range(k)) for w in product('XY', repeat=k)}
                assert len(orbits) == out[k]['values']
    return dict(r2_block_colorings=2**10, r2_ring_colorings=2**graph['n'],
                r3_unsubdivided_XY_at_fixed_target=out)


def check_gates():
    sizes = {}
    for r in range(4, 41):
        p = gates.pair(r)
        if r <= 8:
            sizes[r] = [p['even']['n'], len(p['even']['edges']), r+factorial(r)*(1+comb(r+1, 2))]
    p = gates.pair(4)
    def evaluate(h, a):
        return [gates.contract(p[k], 4, h, a) for k in ('even', 'odd')]
    lower = evaluate([2, 3, 5], [[1, 2, 4], [2, 7, 5], [4, 5, 3]])
    assert lower[0] == lower[1]
    potts = evaluate([1]*4, [[1+2*(i == j) for i in range(4)] for j in range(4)])
    assert potts[0] == potts[1]
    d = u = list(range(1, 5))
    def rank_two(t):
        return [[i*j*(1+t*i*j) for i in d] for j in d]
    vals = evaluate([1]*4, rank_two(1))
    assert vals[0] != vals[1]
    lead = gates.coefficient(p['even'], 4, d, u)
    # Integer evaluation at t=101 checks the leading coefficient modulo 101.
    # With no divisibility assumption this test does not prove order of vanishing.
    a, b = evaluate([1]*4, rank_two(101))
    assert (a-b) % 101**13 == (lead*101**12) % 101**13 != 0
    return dict(sizes_vertices_edges_reference_order=sizes, built_both_through_r=40,
                common_three_state_value=lower[0], common_potts_value=potts[0],
                rank_two_even_odd=vals, t12_coefficient=lead, residue_101=lead % 101)


def half_edges():
    # Fourier inversion over a finite field containing the needed roots of unity.
    p = 241
    n, edges = 4, [(0, 1), (1, 2), (2, 0)]  # also test the isolated vertex
    vals = {}
    for s in range(2, 6):
        w = next(a for a in range(2, p) if pow(a, s, p) == 1 and
                 all(pow(a, i, p) != 1 for i in range(1, s)))
        h = [i*i+3 for i in range(s)]
        A = [[1+2*(i+j)+i*j+(i == j) for i in range(s)] for j in range(s)]
        x = [sum(t*pow(w, i*k, p) for i, t in enumerate(h)) % p for k in range(s)]
        y = [[sum(A[i][j]*pow(w, -i*k-j*l, p) for i, j in product(range(s), repeat=2))*pow(s, -2, p) % p
              for k in range(s)] for l in range(s)]
        for i, j in product(range(s), repeat=2):
            assert sum(y[k][l]*pow(w, i*k+j*l, p) for k, l in product(range(s), repeat=2)) % p == A[i][j]
        total = 0
        for a, b, c, d, e, f in product(range(s), repeat=6):
            total += y[a][b]*y[c][d]*y[e][f]*x[(a+f)%s]*x[(b+c)%s]*x[(d+e)%s]*x[0]
        assert total % p == direct(n, edges, h, A) % p
        vals[s] = total % p
    return vals


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required: do not use -O')
    print(json.dumps(dict(targets=targets(), rings=check_rings(), gates=check_gates(),
                          half_edge_mod_241=half_edges()), indent=2))
