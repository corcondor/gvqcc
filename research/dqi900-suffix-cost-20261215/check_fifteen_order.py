"""Second graph code. It has 21 formal bits and fifteen product vertices."""
from functools import lru_cache
from collections import Counter
from check_ten import T, U, rank, plus, sequence, audit
ALL = (1 << 21) - 1


@lru_cache(None)
def live(s):
    old = [1 << i for i in range(21) if s >> i & 1]
    new = [1 << i for i in range(21) if not s >> i & 1] + T
    for j, ab in enumerate(U):
        (old if s >> (j + 6) & 1 else new).extend(ab)
    result = plus([v & s for v in new])
    assert rank(old) + rank(new) - rank(old + new) == len(result)
    return result


def step(s, j):
    u, v = U[j]
    z = 1 << (j + 6)
    assert not (s & z or (u | v) & ~s)
    t = s | z
    f = next(v for v in live(t) if v & z)
    keep = [x ^ f if x & z else x for x in live(t) if x != f] + [u, v]
    assert rank(keep + [f ^ z]) == len(live(s))
    return t, 1 + rank(keep)


@lru_cache(None)
def summary(s):
    if s == ALL:
        return {(len(live(s)), 0, 0): 1}
    result = Counter()
    for j, (a, b) in enumerate(U):
        if s >> (j + 6) & 1 or (a | b) & ~s:
            continue
        t, h = step(s, j)
        for (area, peak, births), count in summary(t).items():
            result[area + len(live(s)), max(peak, h), births + h - len(live(s))] += count
    return result


def run(order):
    s = 63
    cuts = [len(live(s))]
    heights = []
    for j in order:
        s, h = step(s, j)
        cuts.append(len(live(s)))
        heights.append(h)
    assert s == ALL
    return sum(cuts), max(heights), sum(heights) - sum(cuts[:-1])


if __name__ == '__main__':
    counts = summary(63)
    rows, events = audit()
    assert sum(counts.values()) == 1294024 and live.cache_info().currsize == 180
    assert run(sequence) == min(counts) == (170,14,9)
    assert min(p for a,p,n in counts) == max(len(e[2]) for e in rows) == 14
    assert len(events) == len(audit(True)[1]) == 8
    print("Orders", sum(counts.values()), "ideals", live.cache_info().currsize)
    print("Numeric, implemented, minimal", run(range(15)), run(sequence), min(counts))
    print("Minimum height", min(p for a,p,n in counts), "actual", max(len(e[2]) for e in rows))
    print("Area, height, rank increases at <=14 height and <=10 rank increases", sorted(
        (a, p, n, v) for (a,p,n),v in counts.items() if p <= 14 and n <= 10))
