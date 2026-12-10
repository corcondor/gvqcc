"""Reuse the four published temporal-product rewrites from corcondor/gvqcc #659/#660.

Physical transport is checked against the scored KMB. The original rewrite's
endpoint equalities remain assumptions and are checked by paired full-tape runs.
Original decoder: Syed Asad Ali, Apache-2.0.
"""

import argparse
from itertools import chain
import json
from pathlib import Path
import sys

from find_ledger import SITES


ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'pr680'))
from measure_port import Gate, decode, encode, panel, replay, stream


# All four exact endpoints are 2,872 instructions earlier in submission 59633099.
SHIFT = -2872
# Source HMR location and its measurement bit, followed by the disturbed wire.
HMR = ((138914862, 49187, 532), (139436773, 49519, 532), (139989110, 49187, 532))


def propagate(operations, cache, start, measurement):
    """Track the one added Boolean product through its actual operation interval."""
    delta = {cache}
    depth = 0
    resets = 0
    phase_and_reset = {0x10, 0x12, 0x20, 0x30}
    for offset, gate in enumerate(operations, start+1):
        code = gate.op & 127
        q = gate.q
        guarded = bool(depth or gate.guard is not None)
        if code == 1:
            depth += 1 if gate.guard is not None else -1
            assert depth >= 0, ('block exits the scope of the source gate', offset)
        elif code == 0x21 and q[0] in delta:
            assert not guarded, ('conditional propagation', offset)
            delta.symmetric_difference_update((q[1],))
        elif code == 0x22 and ((q[0] in delta) != (q[1] in delta)):
            assert not guarded, ('conditional swap', offset)
            delta.symmetric_difference_update(q)
        elif code == 0x31:
            assert not delta.intersection(q[:2]), ('changed nonlinear input', offset)
        elif code == 0x32:
            assert q[0] not in delta and (q[1] in delta) == (q[2] in delta), ('changed controlled swap', offset)
        elif code in phase_and_reset:
            assert not delta.intersection(q), ('changed phase or reset input', offset)
        elif code == 0x50 and q[0] in delta:
            assert measurement is not None and not guarded
            pc, bit, wire = measurement
            assert (offset, gate.target, q[0]) == (pc + SHIFT, bit, wire)
            delta.remove(q[0])
            resets += 1
        else:
            assert code in (0, 0x11, 0x21, 0x22, 0x40, 0x41, 0x42, 0x50), ('unsupported opcode', offset, code)
        if measurement and offset > measurement[0] + SHIFT:
            assert gate.target != measurement[1], ('overwritten measurement bit', offset)
    assert depth == 0 and resets == int(measurement is not None)
    return delta


def endpoints(region):
    start, stop = region['start'], region['stop']
    site = next(i for i, row in enumerate(SITES) if row[0] + SHIFT == start)
    _, initial, end, terminal = SITES[site]
    assert stop == end + SHIFT + 1
    gates = list(decode(region['data']))
    assert gates[0] == Gate(0x31, initial) and gates[-1] == Gate(0x31, terminal)
    if site < len(HMR):
        measurement = HMR[site]
        cache = measurement[2]
        terminal_gates = [Gate(0xa0, terminal[:2], guard=measurement[1])]
        required_delta = {terminal[-1]}
    else:
        measurement, cache = None, 298
        terminal_gates = [Gate(0x21, (378, 530)), Gate(0x21, (530, 298)), Gate(0x21, (530, 378))]
        required_delta = {298, 378}
    assert propagate(gates[1:-1], cache, start, measurement) == required_delta
    copy = Gate(0x21, (initial[-1], cache))
    return (copy, gates[0], copy), gates[1:-1], terminal_gates, gates[-1]


def rewrite(region):
    first, between, last, _ = endpoints(region)
    region['replacement'] = encode(chain(first, between, last))
    region['saved'] = {'CCX': 1, 'CCZ': 0, 'CSWAP': 0}


def emit(parent, manifest, sink):
    return stream.emit(parent, manifest, sink, rewrite)


def comparisons():
    yield from panel()
    for i in range(2):
        sy, mask, phase, _ = stream.measure.forced(i)
        yield dict(panel='forced stress', batch=i), (sy, mask, phase), 8110357 + 8191*i


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('check', 'pipe', 'replay'))
    parser.add_argument('parent', type=Path)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('output', nargs='?')
    args = parser.parse_args()
    if args.mode == 'pipe':
        stream.trial.emit_tape = emit
        stream.trial.serve_pipe(args.output, args.parent, args.manifest)
    elif args.mode == 'check':
        print(json.dumps(emit(args.parent, args.manifest, lambda _: None)))
    else:
        replay(args.parent, args.manifest, Path(args.output), emitter=emit, panel_source=comparisons, script=__file__)
