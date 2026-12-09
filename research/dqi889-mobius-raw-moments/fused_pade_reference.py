"""Packed Laurent continued fractions and the cyclic adjoint of the mask."""
from cartier_raw_abi import inverse_series
from streamed_cyclic_phase import N, W, advance, dot, inv, mul, polyprod, tr


def extract(raw):
    """Store each positive-degree quotient as zeros, pivot, and quotient coefficients."""
    remaining = raw[:]
    header = []
    degrees = []
    while any(remaining):
        valuation = next(i for i, v in enumerate(remaining) if v)
        k = valuation + 1
        if 2*k > len(remaining):
            raise ValueError("moments outside the bounded Padé chart")
        lead = remaining[valuation]
        unit = [mul(x, inv(lead)) for x in remaining[valuation:]]
        reciprocal = inverse_series(unit, len(unit))
        header.extend([0]*valuation + [lead] + reciprocal[1:k+1])
        degrees.append(k)
        remaining = reciprocal[k+1:]
    return header + remaining, degrees


def expand(packed):
    """Decode rational coordinates from a packed quotient list; pad with (1+z)."""
    cursor = 0
    quotients = []
    while any(packed[cursor:]):
        valuation = next(i for i, x in enumerate(packed[cursor:]) if x)
        k = valuation + 1
        pivot = packed[cursor+valuation]
        end = cursor+2*k
        quotients.append((pivot, [1]+packed[cursor+k:end]))
        cursor = end
    remaining = (len(packed)-cursor)//2
    d = [1]
    for _ in range(remaining):
        d = polyprod(d, [1, 1])
    p = [0] * remaining
    for pivot, q in reversed(quotients):
        k = len(q)-1
        p_next = [0]*(k-1)+[mul(pivot,x) for x in d]
        d_next = polyprod(q,d)
        for i,x in enumerate(p):
            d_next[k+1+i] ^= x
        p,d = p_next,d_next
    assert len(d) == W+1 and len(p) == W
    return p,d


def series(d, p, length):
    s = []
    for i in range(length):
        s.append((p[i] if i < len(p) else 0) ^ dot(d[1:i+1], s[::-1]))
    return s


def phase(d, p, spectrum):
    """Evaluate <s,A^T gamma> by cyclic transport without the Cartier numerator bank."""
    s = series(d,p,W)
    original = s
    parity = 0
    for i in range(0,N,W):
        parity ^= tr(dot(s,spectrum[i:i+W]))
        s = advance(d,s)
    assert s == original
    return parity
