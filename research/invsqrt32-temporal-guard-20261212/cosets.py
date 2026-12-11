"""Syndrome compression under separately translated exponent classes."""

import numpy as np


def space(p):
    b = int(p[0])
    vv = [int(q) ^ b for q in p[1:]]
    basis = [1 << i for i in range(36) if i not in [18, 19, 20, 28, 32, 33]]
    for v in vv:
        acc = [q for q in basis if (q & v).bit_count() & 1]
        if not acc:
            continue
        pivot = acc[0]
        basis = [q if q not in acc else q ^ pivot for q in basis if q != pivot]
    return basis


def shrink(pos, ban):
    b = int(pos[0])
    av = space(pos)
    ts = sum(
        (np.bitwise_count((ban ^ b) & v) & 1).astype(np.int32) << j
        for j, v in enumerate(av)
    )
    nsf = (ban >> 28 & 1) | (ban >> 31 & 6)
    k = len(av)
    size = 1 << k
    occ = np.zeros((8, size), np.uint8)
    occ[nsf, ts] = 1
    assert not np.any(occ[0, 0])
    zz = np.arange(size)
    empty = zz[occ[0] == 0]
    best = []

    def dfs(space, dirs, opts):
        nonlocal best
        if len(dirs) > len(best):
            best = dirs
            if len(best) >= k - 9:
                return
        for i, off in enumerate(opts):
            if len(best) >= k - 9:
                break
            new = space ^ off
            more = opts[i + 1 :]
            # Only canonical representatives. Each linear extension is searched once.
            higher = more[more >= (1 << int(off).bit_length())]
            higher = higher[((higher >> int(off).bit_length() - 1) & 1) == 0]
            if len(higher):
                for u in new:
                    higher = higher[occ[0, higher ^ u] == 0]
                    if not len(higher):
                        break
            dfs(np.r_[space, new], dirs + [int(off)], higher)

    dfs(np.array([0]), [], empty[1:])
    for l in range(len(best), -1, -1):
        d = best[:l]
        values = zz.copy()
        forms = av.copy()
        for off in reversed(d):
            bit = off.bit_length() - 1
            assert off == d[-1] or not any(t >> bit & 1 for t in d[d.index(off) + 1 :])
            for j in range(bit):
                if (off >> j) & 1:
                    forms[j] ^= forms[bit]
            forms.pop(bit)
            values ^= (values >> bit & 1) * off
            values = (values & ((1 << bit) - 1)) | ((values >> (bit + 1)) << bit)
        occ2 = np.zeros((8, 1 << len(forms)), np.uint8)
        occ2[nsf, values[ts]] = 1
        assert not occ2[0, 0]
        for shift in np.flatnonzero(occ2[2] == 0):
            if any(
                occ2[bit, (int(shift) if bit & 2 else 0)] for bit in [1, 3, 4, 5, 6, 7]
            ):
                continue
            r = [
                (u | ((int(shift) >> j & 1) << 32), 1 ^ ((u & b).bit_count() & 1))
                for j, u in enumerate(forms)
            ]
            return r
    raise RuntimeError
