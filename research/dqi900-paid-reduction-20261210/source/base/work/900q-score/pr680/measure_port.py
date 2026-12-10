"""Apply the #663 HMR transport at its matched 900Q site and replay it locally."""

import argparse
from collections import Counter
from dataclasses import dataclass
import gc
import json
from pathlib import Path
import struct
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import exact_phase_fold as stream


PARENT = stream.PIN
OLD_PAIRS = (HERE.parents[3] / 'referenced-chatgpt-conversation-this-is-an' / 'work' /
             'dqi-315072' / 'rebase' / 'native-result' / 'official-error-pairs.json')
FIRST_TO_SECOND = 179502
FIRST_TO_HMR = 180185
WIDTH = 12


@dataclass(frozen=True)
class Gate:
    op: int
    q: tuple = ()
    target: int | None = None
    guard: int | None = None

    def operands(self):
        return (*self.q, *((self.target,) if self.op & 64 else ()),
                *((self.guard,) if self.op & 128 else ()))


def decode(data):
    readers = {k: iter(x[0] for x in struct.iter_unpack('<I', data[k])) for k in range(2, 10)}
    for raw in data[1]:
        yield Gate(raw, tuple(next(readers[k]) for k in stream.SHAPE[(raw >> 4) & 3]),
                   next(readers[8]) if raw & 64 else None, next(readers[9]) if raw & 128 else None)
    assert all(next(reader, None) is None for reader in readers.values())


def encode(gates):
    columns = {k: bytearray() for k in range(1, 10)}
    for gate in gates:
        columns[1].append(gate.op)
        for col, value in zip(stream.planes(gate.op)[1:], gate.operands(), strict=True):
            columns[col].extend(struct.pack('<I', value))
    return {k: bytes(c) for k, c in columns.items()}


def replace_window(region):
    ops = list(decode(region['data']))
    assert len(ops) == FIRST_TO_HMR + 7*WIDTH
    flag = ops[0].q[0]
    x, y, z = [], [], []
    edits = {}
    for j in range(WIDTH):
        a = ops[j]
        b = ops[FIRST_TO_SECOND+j]
        assert a.op == b.op == 0x31 and a.q[0] == b.q[0] == flag and a.q[2] == b.q[1]
        y.append(a.q[1]); x.append(a.q[2]); z.append(b.q[2])
        edits[j] = []
        edits[FIRST_TO_SECOND+j] = [Gate(0x21, (x[j], z[j]))]
    assert len(set([flag, *x, *y, *z])) == 1+3*WIDTH
    protected = set(x)
    phases = 0
    for i in range(WIDTH, FIRST_TO_SECOND):
        op = ops[i]
        if not protected.intersection(op.q):
            continue
        assert op.op == 0xa0 and op.q[0] == flag and op.q[1] in protected
        assert i == 40679 + 4*phases
        edits[i] = [Gate(0x90, (op.q[1],), guard=op.guard)]
        phases += 1
    assert phases == WIDTH
    restore = FIRST_TO_SECOND + WIDTH + 1
    assert not protected.intersection(ops[restore-1].q)
    for j in range(WIDTH):
        pc = restore + 2*j
        assert ops[pc:pc+2] == [Gate(0x21, (z[j], x[j])), Gate(0x21, (y[j], x[j]))]
        edits[pc+1] = []
    protected.add(flag)
    middle = ops[restore+2*WIDTH:FIRST_TO_HMR]
    assert len(middle) == 646 and not any(protected.intersection(op.q) for op in middle)
    bit = ops[FIRST_TO_HMR].target
    for i, j in enumerate(reversed(range(WIDTH))):
        pc = FIRST_TO_HMR + 5*i
        cx = Gate(0x21, (z[j], x[j]))
        assert ops[pc:pc+5] == [Gate(0x50, (y[j],), target=bit), Gate(0x90, (x[j],), guard=bit),
                               cx, Gate(0xa0, (flag, x[j]), guard=bit), cx]
        edits[pc] = [Gate(0x50, (x[j],), target=bit), Gate(0xa0, (flag, z[j]), guard=bit)]
        for k in range(1, 5):
            edits[pc+k] = []
    for j in range(WIDTH):
        pc = FIRST_TO_HMR + 5*WIDTH + 2*j
        assert ops[pc:pc+2] == [Gate(0x21, (x[j], y[j])), Gate(0x21, (y[j], x[j]))]
        edits[pc] = edits[pc+1] = []
    assert len(edits) == 132

    scope = []
    for i, op in enumerate(ops):
        if op.op == 0x81:
            scope.append(i)
        if op.op == 1:
            assert scope
            scope.pop()
        if i in edits:
            assert not scope
    assert not scope

    updated = [g for i, original in enumerate(ops) for g in edits.get(i, [original])]
    differences = Counter(g.op & 127 for g in ops)
    differences.subtract(g.op & 127 for g in updated)
    assert len(ops)-len(updated) == 84 and differences[0x50] == 0
    saved = {name: differences[op] for name, op in (('CCX', 0x31), ('CCZ', 0x30), ('CSWAP', 0x32))}
    assert saved == {'CCX': 24, 'CCZ': 0, 'CSWAP': 0}
    region['replacement'] = encode(updated)
    region['saved'] = saved
    region['transport'] = dict(flag=flag, x=x, y=y, z=z, measurement_bit=bit)


def emit(parent, manifest, sink):
    return stream.emit(parent, manifest, sink, replace_window)


def panel():
    m = stream.measure
    for salt in m.SALTS:
        for _, sample, coin in m.seed_pairs(PARENT, salt, 1):
            yield dict(panel='ordinary', salt=salt or 'default'), m.ordinary(sample), coin

    historical = json.loads(OLD_PAIRS.read_text(encoding='utf-8'))
    syndrome, masks, expected = m.ordinary(202612100680)
    lane = 0
    for row in historical:
        old_inputs = m.ordinary(int(row['sample_seed']))
        old_lanes = row['introduced_value']
        for destination, source in zip((syndrome, masks, expected), old_inputs, strict=True):
            destination[lane:lane+len(old_lanes)] = source[old_lanes]
        lane += len(old_lanes)
    assert lane == 40
    for coin in (98231, 673921):
        yield dict(panel='40 historical counterexample inputs', targeted_lanes=lane), (syndrome, masks, expected), coin

    for salt in ('default', 'notebook'):
        row = next(row for row in historical if row['salt'] == salt)
        label = dict(panel='historical exact-seed batch', salt=salt, batch_start=row['start'],
                     targeted_lanes=row['introduced_value'])
        yield label, m.ordinary(int(row['sample_seed'])), int(row['measurement_seed'])


def replay(parent, manifest, report, *, emitter=emit, panel_source=panel, script=__file__, parent_pin=PARENT):
    m = stream.measure
    engine = m.HERE / 'score_native256.dll'
    assert m.sha(engine) == m.ENGINE_SHA
    build = emitter(parent, manifest, lambda _: None)
    print('Candidate', build, flush=True)
    shape = stream.TapeShape(parent, 'dqi.kmb')
    syndrome, masks, scratch = m.official.validate_registers(shape, m.SPEC)
    wires = m.km.array(syndrome), m.km.array(masks), scratch
    inputs = list(panel_source())

    def evaluate(runtime, stage):
        results = []
        for label, shot, coin in inputs:
            result = m.raw_batch(runtime, shape, wires, *shot, coin, capture_state=True)
            results.append(result)
            print(stage, label, result['paid'], result['value'], result['phase'], flush=True)
        return results

    with stream.Runtime(engine, parent, shape, parent_pin, 'dqi.kmb') as runtime:
        before = evaluate(runtime, 'parent')
    gc.collect()
    shape.num_ops = build['instructions']
    with stream.candidate_pipe(parent, manifest, script) as (address, worker):
        with stream.Runtime(engine, address, shape, build['sha256']) as runtime:
            receipt, _ = worker.communicate()
            assert worker.returncode == 0 and json.loads(receipt) == build
            after = evaluate(runtime, 'candidate')
    comparison = []
    for (label, _, coin), old, new in zip(inputs, before, after, strict=True):
        assert old['input_sha256'] == new['input_sha256']
        old_errors, new_errors = (m.unpack_hex(item['error_bits']) for item in (old, new))
        old_value, new_value = (m.unpack_hex(item['value_bits']) for item in (old, new))
        old_phase, new_phase = (m.unpack_hex(item['raw_phase_bits']) for item in (old, new))
        comparison.append(label | dict(mean_paid_saved=(old['paid']-new['paid'])/m.LANES,
                                       new_error_lanes=np.flatnonzero(new_errors & ~old_errors).tolist(),
                                       new_value_error_lanes=np.flatnonzero(new_value & ~old_value).tolist(),
                                       raw_phase_changes=np.flatnonzero(old_phase != new_phase).tolist(),
                                       parent=old, candidate=new, measurement_seed=str(coin)))
    m.json_write(report, dict(build=build, shots=len(inputs)*m.LANES, results=comparison))
    print(json.dumps([{k: v for k, v in r.items() if k not in ('parent', 'candidate')} for r in comparison]),
          flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('inspect', 'pipe', 'replay'))
    parser.add_argument('parent', type=Path)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('output', nargs='?')
    args = parser.parse_args()
    if args.mode == 'pipe':
        stream.trial.emit_tape = emit
        stream.trial.serve_pipe(args.output, args.parent, args.manifest)
    elif args.mode == 'inspect':
        _, regions = stream.inspect_windows(args.parent, args.manifest)
        for region in regions:
            replace_window(region)
            print(region['transport'], region['saved'])
    else:
        replay(args.parent, args.manifest, Path(args.output))


if __name__ == '__main__':
    main()
