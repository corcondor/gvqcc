"""Verify the 900Q scan exit state with phase operations factored out."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json

import numpy as np

from compact_charts import Circuit, FoldedRuntime, Piece, ROOT, Tape, measure
from phase_connector_audit import ENGINE, POSITIONS, SHA, SOURCE, build
from phase_projection import read_rows


REMOVE = (0, 16, 32, 48, 49)
PAID = ('CCX', 'CCZ', 'CSWAP')


def prove_state_motion(planes):
    """Show every removed CCX target is reset before it can affect live data."""
    tape = Tape.__new__(Tape)
    tape.planes = {i: col for i, col in enumerate(planes, 1)}
    tape.ops = np.frombuffer(planes[0], dtype=np.uint8)
    tape.operands = {i: np.frombuffer(col, dtype='<u4') for i, col in enumerate(planes[1:], 2)}
    geometry = tape.geometry((len(tape.ops),))
    pending = {}
    scopes = []
    removed = Counter()
    for pc, (op, a, b, third, _, _) in enumerate(read_rows(tape, 0, len(tape.ops), geometry)):
        base = op & 127
        if base in REMOVE:
            removed[op] += 1
            if base == 49:
                pending.setdefault(third, set()).add(tuple(scopes))
        elif op == 129:
            scopes.append(pc)
        elif op == 1:
            if not scopes:
                raise ValueError(f'Left the phase interval outer scope at {pc}')
            scopes.pop()
        elif base in (18, 80):
            affected = pending.get(a)
            if affected and op == base:
                current = tuple(scopes)
                affected.difference_update(write for write in tuple(affected) if write[:len(current)] == current)
                if not affected:
                    del pending[a]
        elif base == 33:
            if a in pending:
                raise ValueError(f'A removed product reaches live CX control q{a} at {pc}')
        elif base == 34:
            if a in pending or b in pending:
                raise ValueError(f'A removed product reaches a live SWAP at {pc}')
        elif base not in (17, 64, 65, 66):
            raise ValueError(f'Unaccounted opcode {op:#04x} at {pc}')
    if pending or scopes:
        raise ValueError(f'Unrestored products or open local scopes: {pending}, {scopes}')
    return dict(removed={f'{op:#04x}': count for op, count in sorted(removed.items())}, exit_values_preserved=True)


def phase_free_motion(planes):
    ops = np.frombuffer(planes[0], dtype=np.uint8)
    keep = ~np.isin(ops & 127, REMOVE)
    arity = (ops >> 4) & 3
    q1, q2, q3 = (keep[arity == n] for n in (1, 2, 3))
    select = (q3, q3, q3, q2, q2, q1, keep[(ops & 64) != 0], keep[(ops & 128) != 0])
    out = [memoryview(ops[keep])]
    out.extend(memoryview(np.frombuffer(source, dtype='<u4')[mask]).cast('B')
               for source, mask in zip(planes[1:], select, strict=True))
    return Piece('phase-independent scan exit state', tuple(out), False)


def native_state(engine, circuit, interface, data, seed):
    s, m, _ = interface
    syndromes, masks, _ = data
    sim = engine.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=seed)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(s, measure.bits_low_memory(syndromes, 12))
    sim.write_across_shots(m, measure.bits_low_memory(masks, 12))
    public, values = sim.inputs[measure.km.b]
    bits = np.zeros((circuit.num_bits, 32), dtype=np.uint8)
    bits[public] = values
    sim.inputs[measure.km.b] = np.arange(circuit.num_bits, dtype=np.uint32), bits
    sim.do(circuit)
    counts = sim.operation_statistics()
    return sim.q, sim.b, sim.phase, sum(counts.get(op, 0) for op in PAID)


def lane_mismatches(before, after):
    return int(np.count_nonzero(np.unpackbits(np.bitwise_or.reduce(before ^ after, axis=0))))


def run():
    full, prefixes, cuts, static = build({name: POSITIONS[name] for name in ('scan_start', 'scan_end')})
    before, after = prefixes['scan_start'], prefixes['scan_end']
    source = full.pieces[len(before.pieces)-1]
    lo, hi = before.pieces[-1].sizes, after.pieces[-1].sizes
    planes = tuple(p[a:b] for p, a, b in zip(source.planes, lo, hi, strict=True))
    proof = prove_state_motion(planes)
    motion = phase_free_motion(planes)
    tail = Piece('decoder return', tuple(p[b:] for p, b in zip(source.planes, hi, strict=True)), False)
    alias = alias_for(full)
    after_motion = Circuit(alias, [*before.pieces, motion], {}, full.num_bits)
    full_motion = Circuit(alias, [*after_motion.pieces, tail, *full.pieces[len(before.pieces):]], {}, full.num_bits)
    s, m, a = measure.official.validate_registers(full, measure.SPEC)
    interface = measure.km.array(s), measure.km.array(m), a
    circuits = {'original': after, 'motion': after_motion, 'full': full, 'full_motion': full_motion}
    runtimes = {name: FoldedRuntime(ENGINE, c, scored_only=True, fuse_gray=True, extra_seams=True)
                for name, c in circuits.items()}

    def evaluate(job):
        salt, original = job
        sample, seed = int(original['sample_seed']), int(original['measurement_seed'])
        data = measure.ordinary(sample)
        q, b, p, paid = native_state(runtimes['original'], after, interface, data, seed)
        u, v, w, clipped = native_state(runtimes['motion'], after_motion, interface, data, seed)
        q_mismatches = lane_mismatches(q, u)
        b_mismatches = lane_mismatches(b, v)
        if q_mismatches or b_mismatches:
            raise ValueError('The scan replacement changed the quantum or classical exit state')
        phase_delta = p ^ w
        del q, b, u, v
        old_q, old_b, old_phase, old_full = native_state(runtimes['full'], full, interface, data, seed)
        new_q, new_b, new_phase, new_full = native_state(runtimes['full_motion'], full_motion, interface, data, seed)
        full_q = lane_mismatches(old_q, new_q)
        full_b = lane_mismatches(old_b, new_b)
        residual_phase = int(np.count_nonzero(np.unpackbits(old_phase ^ new_phase ^ phase_delta)))
        if full_q or full_b or residual_phase or old_full != original['paid'] or old_full-new_full != paid-clipped:
            raise ValueError('The full-tape comparison changed more than the detached phase')
        return dict(salt=salt, start=original['start'], shots=256, quantum_mismatches=q_mismatches,
                    classical_mismatches=b_mismatches, phase_bits_removed=int(np.count_nonzero(np.unpackbits(phase_delta))),
                    old_prefix_paid=paid, phase_free_prefix_paid=clipped, removed_paid_per_shot=(paid-clipped)/256,
                    full_quantum_mismatches=full_q, full_classical_mismatches=full_b,
                    full_residual_phase_mismatches=residual_phase, baseline_full_paid=old_full)

    jobs = [(salt, measure.read_lines(SOURCE / f'{label}.jsonl')[0])
            for salt, label in zip(measure.SALTS, ('default', 'notebook'), strict=True)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(evaluate, jobs))
    out = ROOT/'outputs/GVQCC_900Q_56db8889_scan_exit.json'
    measure.json_write(out, dict(sha256=SHA, scope='Scan exit state only. The phase is supplied by the replacement stage.',
                                 cuts=cuts, static=static, phase_free_instructions=motion.sizes[0],
                                 phase_free_static_paid=0, structural=proof, panels=rows))
    print(json.dumps(rows, indent=2), flush=True)


def alias_for(circuit):
    from types import SimpleNamespace

    return SimpleNamespace(h=(2, circuit.num_qubits, circuit.num_bits, circuit.num_registers),
                           reg={name: [(ref.id | 0x80000000) if type(ref) is measure.km.q else ref.id
                                       for ref in wires] for name, wires in circuit.register_data.items()})


if __name__ == '__main__':
    run()
