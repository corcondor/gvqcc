"""Find coincident guarded parities in distant exact cubic-phase expansions."""

from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
import random
import sys

import kickmix
import numpy as np
import sym
from inv_guard import audit
from native_kmb import NativeKMB
from temporal_scan import Gate, Tape


def terms(gate):
    if gate.op == 'CCZ':
        for n in (1, 2, 3):
            for ws in combinations(gate.wires, n):
                yield ws, -1 if n == 2 else 1
    if gate.op == 'Z_POW' and gate.other in ('0.25', '1.75', '1.25', '0.75'):
        yield gate.wires, round(4 * float(gate.other)) % 8


def truth(tape, gate, ws):
    val = tape.zero
    for i in ws:
        val = tape.add(val, tape.q[i])
    return tape.mul(val, tape.guard(gate))


def main():
    path = Path(sys.argv[1])
    gates = [Gate.read(i, row) for i, row in enumerate(str(kickmix.Circuit.from_file(path)).splitlines()[23:])]
    rng = np.random.default_rng(147294)
    xs = np.r_[np.arange(1, 8193), rng.choice(sym.N - 8192, 8192, replace=False) + 8193]
    tape = Tape(len(xs))
    tape.q = [int.from_bytes(np.packbits((xs >> j) & 1, bitorder='little').tobytes(), 'little')
              for j in range(22)] + [0] * 14
    rand = random.Random(607614)
    coins = {g.pos: rand.getrandbits(len(xs)) for g in gates if g.op == 'HMR'}
    groups = defaultdict(list)
    for gate in gates:
        for ws, sign in terms(gate):
            groups[truth(tape, gate, ws)].append((gate.pos, ws, sign))
        tape.apply(gate, coins, False)
    nontrivial = {signature: members for signature, members in groups.items() if signature and len(members) > 1}
    print('sample parity groups', len(nontrivial), 'sample zero count', len(groups[0]), flush=True)
    required = defaultdict(list)
    for entries in list(nontrivial.values()) + ([groups[0]] if groups[0] else []):
        for item in entries:
            required[item[0]].append(item)
    tape = Tape(0)
    coins = {gate.pos: tape.coin(('historic', gate.pos)) for gate in gates if gate.op == 'HMR'}
    _, conditions, *_ = audit(NativeKMB.read(path))
    actual = defaultdict(list)
    for gate in gates:
        for item in required.get(gate.pos, []):
            actual[frozenset(truth(tape, gate, item[1]).items())].append(item)
        tape.apply(gate, coins, False)
    match = [v for q, v in actual.items() if q and len(v) > 1]
    zero = actual.get(frozenset(), [])
    overlap = Counter(tuple(sorted([a[0], b[0]])) for g in match for a, b in combinations(g, 2))
    report = dict(total_gates=len(gates), total_parities=sum(map(len, groups.values())), symbolic_matching_groups=match,
                  symbolic_zero_parities=zero, exact_pair_counts=[(a,b,h) for (a,b),h in overlap.most_common()])
    Path(sys.argv[2]).write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('exact parity groups', len(match), 'exact zero count', len(zero), 'best pairs:', overlap.most_common(12))


if __name__ == '__main__':
    main()
