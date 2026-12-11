"""Exact modular refit obstruction for the 33 fixed arbitrary-angle masks.

python check_relations.py                 # pure integer verification
python check_relations.py /path/to/parent.kmb   # also derive masks from KMB
"""
import json
import sys
from hashlib import sha256
from math import isqrt
from fractions import Fraction
from pathlib import Path

U = 1 << 64
P = U // 8


def replay(parent, samples, digest):
    """Bit-sliced Boolean replay on the all-zero HMR branch, one bit per sample."""
    import kickmix as km

    assert sha256(parent.read_bytes()).hexdigest() == digest
    c = km.Circuit.from_file(str(parent))
    assert c.num_qubits == 36
    tape = str(c).splitlines()
    assert tape[:22] == [f'APPEND_TO_REGISTER q{j} r0' for j in range(22)]
    assert tape[22] == 'REGISTER r0 "x"'
    full = (1 << len(samples)) - 1
    q = [sum(((x >> j) & 1) << i for i, x in enumerate(samples))
         for j in range(22)] + [0] * 14
    expected = q.copy()
    stack, bset, controls, events = [True], set(), [], []
    for line, row in enumerate(tape[23:], 24):
        op, *args = row.split()
        enabled = stack[-1] and ('if' not in args or args[-1] in bset)
        if op == 'PUSH_CONDITION':
            stack.append(enabled)
            continue
        if op == 'POP_CONDITION':
            stack.pop()
            continue
        if not enabled:
            continue
        if op == 'BIT_INVERT':
            bset.symmetric_difference_update([args[0]])
            continue
        wires = [int(arg[1:]) for arg in args if arg.startswith('q')]
        if op == 'Z_POW':
            if (4 * Fraction(args[1])).denominator != 1:
                controls.append(q[wires[0]])
                events.append(line)
        elif op == 'X':
            q[wires[0]] ^= full
        elif op in ('CX', 'CCX'):
            mask = full
            for source in wires[:-1]:
                mask &= q[source]
            q[wires[-1]] ^= mask
        elif op in ('SWAP', 'CSWAP'):
            a, b = wires[-2:]
            flag = full if op == 'SWAP' else q[wires[0]]
            change = (q[a] ^ q[b]) & flag
            q[a] ^= change
            q[b] ^= change
        elif op == 'HMR':
            q[wires[0]] = 0
            bset.discard(args[1])
        elif op not in ('NEG', 'Z', 'CZ', 'CCZ'):
            raise ValueError(row)
    assert stack == [True] and q == expected
    assert len(controls) == 33 and events[16] == 10984
    return {x: sum(((mask >> i) & 1) << k for k, mask in enumerate(controls))
            for i, x in enumerate(samples)}, events


def check(doc, parent=None):
    words = {int(k): v for k, v in doc['mask_words'].items()}
    assert all(1 <= x <= 3133452 and 0 <= w < 2**33 for x, w in words.items())
    events = None
    if parent is not None:
        values, events = replay(parent, sorted(words), doc['parent_sha256'])
        assert words == values
    results = []
    assert len(doc['integer_weights_by_deletion']) == 33
    for k, coeffs in enumerate(doc['integer_weights_by_deletion']):
        w = {int(x): v for x, v in coeffs.items()}
        assert sum(w.values()) == 0 and all(type(v) is int and v for v in w.values())
        coeff = [sum(v * ((words[x] >> j) & 1) for x, v in w.items()) for j in range(33)]
        assert [j for j, c in enumerate(coeff) if c] == [k]
        phase, radius = 0, 0
        for x, v in w.items():
            root = isqrt((1 << 130) // x)
            phase += v * ((root + 1) // 2)
            radius += abs(v) * (root >> 25)
        norm = sum(abs(v) for v in w.values())
        distance = min(phase % P, (-phase) % P)
        # Each real phase may move by <=1/2 integer unit when rounded.
        gap2 = 2 * (distance - radius) - norm
        assert gap2 > 0
        results.append(dict(drop=k, rows=len(w), line=events[k] if events else None,
                            remaining_dot_products_nonzero=0,
                            deleted_dot=coeff[k], l1=norm, distance=distance,
                            radius=radius, gap_twice=gap2,
                            min_max_excess_turns=gap2 / (2 * norm * U)))
    return dict(parent_sha256=doc['parent_sha256'], replayed=events is not None,
                num_inputs=len(words), modulus=P, ruled_out=len(results),
                overall_floor_turns=min(r['min_max_excess_turns'] for r in results),
                cases=results)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    payload = json.loads(Path(__file__).with_name('relations.json').read_text())
    report = check(payload, Path(sys.argv[1]) if len(sys.argv)>1 else None)
    print(json.dumps(report, indent=2))
