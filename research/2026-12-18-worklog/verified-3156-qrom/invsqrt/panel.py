"""Independent 65,536-shot panel. This is separate from an official verifier run."""
import math
import sys
import numpy as np
import kickmix as km

def phase_units(angle):
    numerator, denominator = angle.as_integer_ratio()
    return (((numerator << 63) + denominator // 2) // denominator) % (1 << 64)

def main():
    rng = np.random.default_rng(3841)
    random_part = rng.integers(1, 3133453, 61440, dtype=np.uint32)
    xs = np.concatenate([np.arange(1, 4097, dtype=np.uint64), random_part])
    raw = [math.isqrt((1 << 130) // int(x)) for x in xs]
    target = np.array([((r + 1) >> 1) % (1 << 64) for r in raw], dtype=np.uint64)
    tolerance = np.array([r >> 25 for r in raw], dtype=np.int64)
    bits = np.array([(xs >> j) & 1 for j in range(22)], dtype=bool)
    phases = []
    for filename in sys.argv[1:]:
        circuit = km.Circuit.from_file(filename)
        assert circuit.num_qubits == 36
        assert list(circuit.register_data['x']) == [km.q(i) for i in range(22)]
        reg = circuit.register_data['x']
        aux = km.array([km.q(i) for i in range(22, 36)])
        sm = km.Simulator(batch_size=len(xs), counting_operations=True, seed=175, debug_print=False)
        sm.clear_for_shot()
        sm.write_across_shots(reg, bits)
        sm.do(circuit)
        assert np.array_equal(sm.read_across_shots(reg), bits)
        assert not sm.read_across_shots(aux).any()
        theta = np.array([phase_units(sm.read_shot_phase(j)) for j in range(len(xs))], dtype=np.uint64)
        err = (theta - target).view(np.int64)
        assert np.all(np.abs(err) < tolerance)
        phases.append(theta)
        print('q=36', 'shots', len(xs), 'paid', sm.operation_statistics().num_toffoli_like / len(xs),
              'worst_ratio', np.max(np.abs(err) / tolerance))
        print('first three signed errors in 2^-64 turns', err[:3].tolist())
        print('first three margins', (tolerance[:3] - np.abs(err[:3])).tolist())
    changed = xs[phases[0] != phases[1]]
    assert set(changed.tolist()) == {1, 2, 3}
    print('PASS changed inputs', changed.tolist())

if __name__ == '__main__':
    main()
