"""Forward memory crosses 6 controlled swaps and 10 CCXs.
At the late cut, hold the 25,31 controlled writes until after the selector.
A live q32 and q25+q31 repair the delayed sign with Clifford gates.
"""


def transform(w):
    z = w ^ (1 << 31)
    for a, b, c, d in (
        (25, 31, 0, 1),
        (2, 3, 4, 5),
        (6, 7, 8, 9),
        (10, 11, 12, 13),
        (14, 26, 23, 30),
        (35, 34, 22, 27),
    ):
        delta = (z >> 32) & ((z >> a) ^ (z >> b)) & 1
        z ^= (delta << a) | (delta << b)
        if a != 25:
            z ^= ((z >> c) & (z >> 33) & 1) << a
            z ^= ((z >> d) & ((z >> 32) ^ (z >> 33)) & 1) << b
    z ^= 1 << 31
    assert (
        (((z >> 31) ^ ((z >> 32) & ((z >> 25) ^ (z >> 31) ^ 1)) ^ (w >> 31)) & 1) == 0
    ).all()
    return z
