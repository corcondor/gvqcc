from fractions import Fraction


def constant(g, out, places):
    """Shift three coefficient bits in two parity classes, using five scratch."""
    assert len(out) == 3
    idx = places[0]
    pools = [i for i in range(26, 34) if i not in out]
    assert len(pools) >= 5
    vec = list(out) + pools[:1]
    top, p, r, u = pools[1:5]

    def phase(q, i, *extra):
        for w in extra:
            g.cx(w, q)
        g.z(q, Fraction(1, 1 << (idx + 10 - i)))
        for w in reversed(extra):
            g.cx(w, q)

    # Shift by 1 into four slots, then keep each parity class independent.
    g.ccx(22, vec[2], vec[3])
    g.cx(vec[3], vec[2])
    g.cswap(22, vec[1], vec[2])
    g.cswap(22, vec[0], vec[1])
    for i in (0, 1):
        a, b, c = vec[i], vec[i + 2], top
        g.ccx(23, b, c)
        g.cx(c, b)
        g.cswap(23, a, b)
        # Slots i and i+4 converge on the middle two shifted outputs.
        # Read mutually exclusive Boolean sums directly as parities.
        g.ccx(24, a, p)
        g.ccx(25, a, r)
        phase(a, i, p, r)
        g.ccx(24, c, u)
        phase(u, i + 8, r)
        g.erase(25, a, r)
        if i == 0:
            g.ccx(25, c, r)
            phase(r, 12)
            phase(c, 4, u, p, r)
            g.erase(25, c, r)
        else:
            # s<=10 excludes slot 5 in the high branch.
            phase(c, 5, u, p)
        g.erase(24, c, u)
        g.erase(24, a, p)
        g.ccx(24, b, p)
        g.ccx(25, b, r)
        phase(b, i + 2, p, r)
        phase(p, i + 6)
        phase(r, i + 10)
        g.erase(25, b, r)
        g.erase(24, b, p)
        g.cswap(23, a, b)
        g.cx(c, b)
        g.erase(23, b, c)
    g.cswap(22, vec[0], vec[1])
    g.cswap(22, vec[1], vec[2])
    g.cx(vec[3], vec[2])
    g.erase(22, vec[2], vec[3])
