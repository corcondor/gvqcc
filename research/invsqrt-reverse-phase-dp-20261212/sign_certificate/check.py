"""Dual parity certificate for the read-only b1403 phase-repair problem.
Original InvSqrt circuit builder Syed Asad Ali. See NOTICE and LICENSE.txt.
"""
import hashlib
import json
from itertools import combinations
from pathlib import Path
import sys

import kickmix
import sym


HERE = Path(__file__).resolve().parent
PIN = '117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613'
START, END = 16002, 16255


def path_default():
    for p in [HERE.parent / 'small.kmb', HERE.parents[1] / 'project' / 'small.kmb',
              HERE.parents[1] / 'invsqrt-hmr-isotropic-20261212' / 'small.kmb']:
        if p.exists():
            return p
    raise FileNotFoundError('Pass the path to small.kmb')


def constant(poly):
    assert all(not m for m in poly), 'unexpected dependence on measurement history'
    return poly.get(frozenset(), 0)


def basis_add(basis, z):
    for pivot in basis:
        z = min(z, z ^ pivot)
    if z:
        basis.append(z)


def monomials(basis):
    for degree in range(5):
        for terms in combinations(basis[1:], degree):
            v = basis[0]
            for t in terms:
                v &= t
            yield v


def compute(path, xs, slots=None):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == PIN
    assert len(set(xs)) == len(xs) and all(0 < x <= 3133452 for x in xs)
    # Replay only the actual witness inputs, keeping prefix measurement outcomes
    # symbolic as Boolean polynomial indeterminates.
    sym.N = len(xs)
    sym.ALL = (1 << sym.N) - 1
    sym.ONE = {frozenset(): sym.ALL}
    s = sym.State()
    s.q = [sym.scalar(sum(((x >> j) & 1) << i for i, x in enumerate(xs)))
           for j in range(22)] + [{} for _ in range(14)]
    r = str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
    assert r[15984] == 'HMR q23 b1403'
    assert not any({'b1403','b1405','b1406'}.intersection(z.split()) for z in r[START:])
    s.apply(r[:15984])
    f = constant(s.q[23])
    q = list(map(constant,s.q))
    assert f == ((sym.ALL ^ q[6]) & (sym.ALL ^ q[5]) & (sym.ALL ^ q[10]) &
                 (sym.ALL ^ q[24]) & q[26])
    assert not q[7]
    s.apply(r[15984:15985])
    before=s.q.copy()
    s.apply(r[15985:START])
    assert s.q == before and s.stack == [sym.ONE]
    basis = [sym.ALL]
    for t in range(START, END+1):
        if slots is not None:
            if t==START:
                slots.extend(map(constant,s.q))
            elif r[t-1].startswith('CCX '):
                slots.append(constant(s.q[int(r[t-1].split()[3][1:])]))
        for p in s.q:
            basis_add(basis,constant(p))
        if t < END:
            s.apply(r[t:t+1])
    return f, basis, sum(z.startswith('CCX ') for z in r[START:END])


def main(path):
    xs = json.loads((HERE / 'witness.json').read_text())
    f, basis, ccx = compute(path,xs)
    assert f.bit_count() % 2 == 1
    counts = list(v.bit_count() % 2 for v in monomials(basis))
    assert not any(counts)
    return dict(parent=PIN, input_count=len(xs), measurement='b1403', target_weight=f.bit_count(),
                interval=[START, END], cuts=END-START+1, later_ccx=ccx, wires_per_cut=36,
                linear_dimensions_excluding_constant=len(basis)-1, tested_monomials=len(counts),
                odd_degree_le_four_columns=sum(counts), min_extra_paid_if_active=3,
                optimum_mean_paid_for_fixed_read_only_repair='3/2')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions')
    print(json.dumps(main(Path(sys.argv[1]) if len(sys.argv)>1 else path_default()),indent=2))
