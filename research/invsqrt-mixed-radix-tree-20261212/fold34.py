"""Exact finite-domain simplification for 34Q oracles, after serialization.

We replay each Boolean wire on all legal inputs as one packed Python integer.
Every HMR is checked with its fresh-coin CZ correction (also on all inputs).
Use the parent's audit34.py or official verifier afterwards as a separate check.
"""
from collections import Counter, deque
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import kickmix as km
import numpy as np
from oracle import Gates

N = 3_133_452


def fold(src, dest):
    c = km.Circuit.from_file(str(src))
    assert c.num_qubits == 34
    tape = deque(str(c).splitlines())
    for j in range(22):
        assert tape.popleft() == f'APPEND_TO_REGISTER q{j} r0'
    assert tape.popleft() == 'REGISTER r0 "x"'
    x = np.arange(1, N + 1, dtype=np.uint32)
    words = [int.from_bytes(np.packbits((x >> j) & 1, bitorder='little'), 'little')
             for j in range(22)]
    full = (1 << N) - 1
    q = words + [0]*12
    masks = {}
    g = Gates()
    stats = Counter()
    bit = 0
    def wire(t):
        assert t.startswith('q')
        return int(t[1:])

    def record_zero(a, pairs):
        g.rows.append(f'HMR q{a} b{g.bit}')
        for b, d in pairs:
            g.rows.append(f'CZ q{b} q{d} if b{g.bit}')
        g.bit += 1

    while tape:
        gate, *args = tape.popleft().split()
        if gate == 'HMR':
            a = wire(args[0])
            assert args[1:] == [f'b{bit}']
            bit += 1
            sign = 0
            pairs = []
            while tape and tape[0].startswith('CZ '):
                z = tape.popleft().split()
                assert z[3:] == ['if', args[1]]
                b, d = map(wire, z[1:3])
                assert len({a,b,d}) == 3
                m = q[b] & q[d]
                if m:
                    sign ^= m
                    pairs.append((b,d))
            assert q[a] == sign
            if sign:
                record_zero(a, pairs)
                q[a] = 0
            else:
                stats['empty_hmr'] += 1
        elif gate == 'Z_POW':
            a = wire(args[0])
            f = Fraction(args[1])/2
            assert (f * 2**64).denominator == 1
            m = q[a]
            if not m:
                stats['empty_phase'] += 1
            elif m in masks:
                masks[m][2] += f
                stats['merged_phase'] += 1
            else:
                masks[m] = [len(g.rows), a, f]
                g.rows.append('')
        elif gate == 'X':
            a = wire(args[0])
            q[a] ^= full
            g.x(a)
        elif gate == 'CX':
            a, b = map(wire,args)
            q[b] ^= q[a]
            if q[a]:
                g.cx(a,b)
        elif gate == 'CCX':
            a,b,d = map(wire,args)
            m = q[a] & q[b]
            if not m:
                stats['empty_ccx'] += 1
            elif m == q[a] or m == q[b]:
                g.cx(a if m == q[a] else b, d)
                stats['linear_ccx'] += 1
            elif m == q[d]:
                # Clearing a wire equal to an AND can be done by measuring it
                # and cancelling its sign. Both controls remain live.
                record_zero(d,[(a,b)])
                stats['erase_ccx'] += 1
            else:
                g.ccx(a,b,d)
            q[d] ^= m
        elif gate == 'CSWAP':
            a,b,d = map(wire,args)
            v = q[b]^q[d]
            m = q[a]&v
            if not m:
                stats['empty_swap'] += 1
            elif m == v:
                g.cx(b,d)
                g.cx(d,b)
                g.cx(b,d)
                stats['linear_swap'] += 1
            elif m == q[b] or m == q[d]:
                # Preserve b xor d at u. The other input can be erased
                # because its value on the domain is precisely a AND u.
                t,u = (b,d) if m == q[b] else (d,b)
                g.cx(t,u)
                record_zero(t,[(a,u)])
                stats['erase_swap'] += 1
            else:
                g.cswap(a,b,d)
            q[b] ^= m
            q[d] ^= m
        else:
            raise ValueError(gate)
    assert words == q[:22] and not any(q[22:])
    # Tiny high-exponent supports for x=1,2,3 often contain an exact
    # disjoint union 111 = 101 + 010. A shift of the two weights
    # preserves the phase without invoking another rotation.
    def weight(v):
        f = v % 1
        return 0 if (4*f).denominator == 1 else 1 if (8*f).denominator == 1 else 30
    for a in range(1,8):
        for b in range(a+1,8):
            d = a|b
            if a&b or not all(m in masks for m in (a,b,d)):
                continue
            x,y,z = (masks[m][2] for m in (a,b,d))
            def cost(t):
                return weight(x+t)+weight(y+t)+weight(z-t)
            t = min([0,-x,-y,z],key=cost)
            if t:
                masks[a][2] += t
                masks[b][2] += t
                masks[d][2] -= t
                stats['union_rewrites'] += 1
    for i,a,f in masks.values():
        if f%1:
            g.z(a,f)
            g.rows[i] = g.rows.pop()
    g.rows = [op for op in g.rows if op]
    out = km.Circuit('\n'.join(g.rows)+'\n')
    out.to_file(str(dest), format='kmb')
    h = Counter(op.split()[0] for op in g.rows)
    return {'sha256':hashlib.sha256(Path(dest).read_bytes()).hexdigest(),
            'inputs':N, 'passes':stats, 'paid':h['CCX']+h['CSWAP'],
            'z_pow':h['Z_POW'], 'ops':len(out)}


if __name__ == '__main__':
    import sys
    print(json.dumps(fold(*sys.argv[1:]),indent=2))
