"""A graph-code certificate for unit-spaced orders of sixteen Boolean products."""
from collections import Counter
from functools import lru_cache
from check_bridge import (audit, sequence, controls, basis, span, T, ALL, rank,
                          linear, solve, output, inputs, TEMPLATE, ONES, charts, chart)


def edges(s):
    for j, (u, v) in enumerate(controls):
        z = 1 << (j + 6)
        if not (s & z or (u | v) & ~s):
            yield j, s | z


def layers():
    levels = [{63: 1}]
    while ALL not in levels[-1]:
        layer = Counter()
        for s, count in levels[-1].items():
            for j, t in edges(s):
                layer[t] += count
        assert layer
        levels.append(layer)
    return levels


def table(A):
    order = [linear(A, i) for i in range(64)]
    v = [sum(((f >> x) & 1) << i for i, x in enumerate(order)) for f in inputs + TEMPLATE]
    r = basis(v + [ONES])
    assert len(r) == 23
    return [solve(r, x) & ALL for x in output]


def result(outs, check=False):
    @lru_cache(None)
    def required(s):
        late = [v for j, ab in enumerate(controls) if not s >> (j + 6) & 1 for v in ab]
        rows = span([v & s for v in outs + late])
        if check:
            # Code variables are the six inputs and sixteen *formal* products.
            # Copy each variable to its birth site. Record controls at the same
            # site as their product, then put the output rows at the far end.
            left = [1 << i for i in range(22) if s >> i & 1]
            right = [1 << i for i in range(22) if not s >> i & 1] + outs
            for j, ab in enumerate(controls):
                (left if s >> (j+6) & 1 else right).extend(ab)
            assert rank(left) + rank(right) - rank(left + right) == len(rows)
        return rows

    @lru_cache(None)
    def height(s, j):
        z = 1 << (j + 6)
        final = required(s | z)
        f = next(x for x in final if x & z)
        through = [x ^ f if x & z else x for x in final if x != f]
        keep = [*through, *controls[j]]
        assert rank(keep + [f ^ z]) == len(required(s))
        return 1 + rank(keep)

    @lru_cache(None)
    def optimum(s, criterion, limit):
        if s == ALL:
            return (len(required(s)), ())
        options = []
        for j, t in edges(s):
            h = height(s, j)
            if h > limit:
                continue
            rest, order = optimum(t, criterion, limit)
            if rest == 10000:
                continue
            k = len(required(s))
            value = max(h, rest) if criterion == 'peak' else max(k, rest) if criterion == 'cut' else k + rest
            options.append((value, (j,) + order))
        return min(options, default=(10000, ()))

    def record(order):
        s = 63
        cuts = [len(required(s))]
        gates = []
        for j in order:
            gates.append(height(s, j))
            s = dict(edges(s))[j]
            cuts.append(len(required(s)))
        assert s == ALL
        return dict(order=list(order), cuts=cuts, gates=gates, peak=max(gates), integral=sum(cuts))

    h, route = optimum(63, 'peak', 23)
    mincut, _ = optimum(63, 'cut', 23)
    total, best = optimum(63, 'integral', 23)
    tied, chosen = optimum(63, 'integral', h)
    assert optimum(63, 'peak', h - 1)[0] == 10000
    answer = dict(mincut=mincut, minpeak=h, min_integral=total, integral_at_peak=tied)
    if check:
        answer.update(numeric=record(range(16)), integral=record(best), width=record(chosen), actual=record(sequence))
        plan, measurements = audit()
        answer['physical'] = [len(row[2]) for row in plan]
        assert max(answer['physical']) >= h
    return answer


if __name__ == '__main__':
    import json
    dag = layers()
    assert table(chart) == T
    summary = dict(orders=dag[-1][ALL], states=sum(map(len, dag)),
                   transitions=sum(1 for level in dag for s in level for j,t in edges(s)),
                   layer_sizes=list(map(len, dag)), selected=result(T, True))
    counts = Counter()
    for a in charts():
        o = result(table(a))
        counts[tuple(o.values())] += 1
    summary['all_charts_cut_peak_integral_joint'] = [[*k, v] for k,v in sorted(counts.items())]
    proof = summary['selected']
    assert proof['minpeak'] == max(proof['physical']) == 14
    assert proof['min_integral'] == proof['integral_at_peak'] == proof['actual']['integral'] == 181
    assert sum(counts.values()) == 378 and sum(v for (k,h,a,b),v in counts.items() if h == 14) == 42
    assert (summary['orders'], summary['states'], summary['transitions']) == (8664536,221,657)
    print(json.dumps(summary, ensure_ascii=False))
