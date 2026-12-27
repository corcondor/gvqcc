from fractions import Fraction


def constant(g, out, places):
    # 0<=s<=10. If bit 3 is set, bits 0..1 select 0..2 and bit 2 is zero.
    idx = places[0]
    vec = list(out) + [26, 27, 28, 29, 30, 31, 32]
    assert len(out) == 3
    swaps = []

    def move(ctl, i, h, clean):
        a, b = vec[i], vec[i + h]
        swaps.append((ctl, a, b, clean))
        if clean:
            g.ccx(ctl, a, b)
            g.cx(b, a)
        else:
            g.cswap(ctl, a, b)

    for k, ctl in enumerate((22, 23)):
        h = 1 << k
        for i in range(1 + h, -1, -1):
            move(ctl, i, h, i >= 2)

    # The last three shifts separate by parity. Process slots 1,5,9
    # first, then reclaim slot 9 as clean scratch for slots 2..4.
    def unmove():
        ctl, a, b, clean = swaps.pop()
        if clean:
            g.cx(b, a)
            g.erase(ctl, a, b)
        else:
            g.cswap(ctl, a, b)

    for i in (4, 2, 0, 3):
        move(24, i, 4, i >= 2)
    move(25, 0, 8, False)
    move(24, 5, 4, True)
    move(24, 1, 4, False)
    move(25, 1, 8, False)
    for i in (1, 5, 9):
        g.z(vec[i], Fraction(1, 1 << (idx + 10 - i)))
    unmove()
    unmove()
    unmove()
    for i in (0, 6, 7, 8):
        g.z(vec[i], Fraction(1, 1 << (idx + 10 - i)))
    for i in (2, 3, 4):
        # s>=8 has at most 5 nonzero slots before moving 0,1.
        # The q25 branch now remains only on these three positions.
        a, b = vec[i], vec[9]
        g.ccx(25, a, b)
        g.cx(b, a)
        g.z(a, Fraction(1, 1 << (idx + 10 - i)))
        g.z(b, Fraction(1, 1 << (idx + 2 - i)))
        g.cx(b, a)
        g.erase(25, a, b)
    while swaps:
        unmove()
