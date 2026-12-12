"""Recompute restricted two-paid phase obstructions from early36.kmb."""
from pathlib import Path
from itertools import combinations
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import kickmix
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in (HERE.parent, HERE.parent.parent / 'result')
            if (p / 'base' / 'sym.py').exists())
sys.path.insert(0, str(ROOT / 'base'))
import sym

KMB = ROOT / 'projection' / 'early36.kmb'
SHA = '49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
WIRES = [35, 16, 34, 21, 18, 1, 27, 7, 9, 14, 15, 30, 23, 26]
CUTS = [12148,12149,12229,12542,12553,12565,12566,12661,12887,12890,12891,
        12927,13135,13136,13155,13190,13214,13243,13746,13777,13800,13900,14000]
CASES = [(12148,14,1262,WIRES[:9],[12149,12553,12565]),
         (12565,9,1315,WIRES[:8]+[15],[12566]),
         (12890,15,1354,WIRES[:9],[12891]),
         (13135,9,1380,WIRES[:7]+[23],[13136])]


class Span(dict):
    def remainder(self, x):
        result = 0
        while x:
            k = x.bit_length()-1
            if k in self:
                x ^= self[k]
            else:
                result |= 1 << k
                x ^= 1 << k
        return result

    def add(self, x):
        x = self.remainder(x)
        if x:
            self[x.bit_length()-1] = x
        return bool(x)


def collect():
    assert hashlib.sha256(KMB.read_bytes()).hexdigest() == SHA
    lines = str(kickmix.Circuit.from_file(str(KMB))).splitlines()[23:]
    for m,q,b,_,_ in CASES:
        assert lines[m] == f'HMR q{q} b{b}'
    a = sym.State()
    snapshots = {}
    for t in CUTS:
        a.apply(lines[a.clock:t])
        snapshots[t] = {q:a.q[q][frozenset()] for q in WIRES
                        if a.q[q] and not any(a.q[q])}
    return snapshots


def unpack(x):
    u = np.frombuffer(x.to_bytes((sym.N+7)//8, 'little'), dtype=np.uint8)
    return np.unpackbits(u, bitorder='little', count=sym.N)


def project(snapshots, m, inputs):
    keys = sum(unpack(snapshots[m][q]).astype('u2') << j for j,q in enumerate(inputs))
    words, first, inv = np.unique(keys, return_index=True, return_inverse=True)
    columns = {}
    cache = {}
    for t, rows in snapshots.items():
        if t < m:
            continue
        columns[t] = {}
        for q,x in rows.items():
            if x not in cache:
                truth = unpack(x)
                col = truth[first]
                cache[x] = (int.from_bytes(np.packbits(col, bitorder='little'), 'little')
                            if np.array_equal(col[inv], truth) else None)
            if cache[x] is not None:
                columns[t][q] = cache[x]
    return len(words), columns


def enumerate_spaces(exe, n, basis, cubic, d):
    k = len(basis)
    assert 4 <= k <= 10 and n <= 256
    linear = [0]
    for x in basis:
        linear.extend([x ^ v for v in linear])
    vectors = [cubic.remainder(d)] + linear + [cubic.remainder(1<<i) for i in range(n)]
    rows = [' '.join(str((x >> shift) & ((1<<64)-1)) for shift in range(0,256,64))
            for x in vectors]
    data = f'{k} {n}\n' + '\n'.join(rows) + '\n'
    count,hits = map(int,subprocess.check_output([str(exe)], input=data, text=True).split())
    assert count == math.prod(2**k-2**i for i in range(4)) // math.prod(16-2**i for i in range(4))
    return count,hits


def case(exe, snapshots, m, q, b, inputs, times):
    n, cols = project(snapshots, m, inputs)
    d = cols[m][q]
    free = Span()
    one = (1<<n)-1
    free.add(one)
    for t, rows in cols.items():
        if t == m:
            continue
        for x in rows.values():
            free.add(x)
        for x,y in combinations(rows.values(),2):
            free.add(x & y)
    tests = []
    for t in times:
        local = Span()
        local.add(one)
        wires = [wire for wire,x in cols[t].items() if local.add(x)]
        basis = [cols[t][wire] for wire in wires]
        cubic = Span(free)
        for a,c,e in combinations(basis,3):
            cubic.add(a&c&e)
        assert cubic.remainder(d)
        quartic = Span(cubic)
        for a,c,e,h in combinations(basis,4):
            quartic.add(a&c&e&h)
        passes = not quartic.remainder(d)
        total,hits = enumerate_spaces(exe,n,basis,cubic,d) if passes else (0,0)
        assert not hits
        tests.append(dict(cut=t, basis_mod_constant=wires, rank3=len(cubic),
                          rank4=len(quartic), in_degree4=passes,
                          rank4_spaces_tested=total, hits=hits))
    return dict(hmr=m, wire=q, bit=b, projection=inputs, words=n,
                free_rank=len(free), free_wires={t:list(rows) for t,rows in cols.items() if t>m},
                tests=tests)


if __name__ == '__main__':
    snapshots = collect()
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/'enumerate'
        subprocess.run(['g++','-O3','-std=c++17',str(HERE/'enumerate.cpp'),'-o',str(exe)],check=True)
        results = [case(exe,snapshots,*args) for args in CASES]
    print(json.dumps(dict(circuit_sha256=SHA, inputs=sym.N, candidates=WIRES, cases=results),indent=2))
