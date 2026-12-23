"""Can the old retained functions extend a new ordinary decomposition?"""
import json
from inner import add, apply, bs, ids, null, orth, red
from ordinary_bound import cases, column, trace

C = (1 << 76)-1


def check_column(x, B, kernel, triples, exclusive, special, defect, equations):
    # Differences of two parent lifts of exactly the same ordinary control.
    K = [v for v, _ in bs([column(apply(B, m), x) & C for m in kernel]).values()]
    assert not red(bs(K), C)[0]
    free = bs([a & b for a in K for b in K]+[column(v, x) & C for v in exclusive])
    pivots = sorted(free, reverse=True)

    def quotient(v):
        for j in pivots:
            if (v >> j) & 1:
                v ^= free[j][0]
        return v

    # Permit K times each individual control independently. All products
    # of two elements of K and all old column terms have free outputs.
    linear = []
    for f, g, s in triples:
        if s == special:
            continue
        u, v = column(f, x), column(g, x)
        terms = [quotient(t & w) for t in K for w in (u, v)]
        linear.append((s, [a for a in terms if a]))
    need = quotient(column(defect, x) & C)
    assert need
    for eq in equations:
        def project(s):
            return sum(((s & v).bit_count() & 1) << i for i, v in enumerate(eq))

        def tensor(s, v):
            return sum(v << (76*i) for i in ids(s))

        F = {}
        for s, terms in linear:
            d = project(s)
            if d:
                for t in terms:
                    add(F, tensor(d, t))
        assert red(F, tensor(project(special), need))[0]
    return dict(column=x, kernel=len(K), free_rank=len(free), surviving=0)


def obstruction(k):
    normal, W, S, special, B, triples, exclusive = trace(k, wires=True)
    _, _, _, _, affected, extra = cases(W, S)
    equations = {tuple(orth(affected | change, 30)) for change in [set()]+extra}
    # Use all 76 rows on the ordinary columns, never row 76.
    def restriction(v):
        return sum((column(v, x) & C) << (76*j) for j, x in enumerate(normal))

    ordinary = [restriction(v) for v in B]
    kernel = null(ordinary)
    f, g, _ = triples[S.index(special)]
    r, m = red(bs(ordinary), restriction(f & g))
    assert not r
    defect = (f & g) ^ apply(B, m)
    assert not restriction(defect)
    columns = [check_column(x, B, kernel, triples, exclusive, special, defect, equations)
               for x in range(16) if x not in normal]
    return dict(bank=k, distinct_cases=len(equations), columns=columns)


if __name__ == "__main__":
    print(json.dumps([obstruction(k) for k in (2, 3, 4, 6, 8, 9, 10, 12, 13, 14)], indent=2))
