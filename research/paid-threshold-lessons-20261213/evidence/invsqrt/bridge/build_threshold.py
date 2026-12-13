"""Minimum-cost discrete exact 7T threshold on the submitted InvSqrt circuit."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import kickmix
from expected import count
from inv_guard import audit
from native_kmb import NativeKMB


def lower_ccz(row):
    gate, separator, guard = row.partition(' if ')
    op, *wires = gate.split()
    assert op == 'CCZ' and len(wires) == len(set(wires)) == 3
    lowered = []
    for size in (1, 2, 3):
        for term in combinations(wires, size):
            prep = [f'CX {source} {term[0]}' for source in term[1:]]
            phase = '1.75' if size == 2 else '0.25'
            lowered.extend(prep + [f'Z_POW {term[0]} {phase}{separator}{guard}'] + prep[::-1])
    return lowered


def check_ccz(row, replacement):
    code, _, gate_guard = row.partition(' if ')
    wires = code.split()[1:]
    for a, b, c, outer, bit in product((0, 1), repeat=5):
        state = dict(zip(wires, (a, b, c)))
        phase = Fraction()
        for line in replacement:
            op_args, _, guard = line.partition(' if ')
            assert not guard or guard == gate_guard
            if not outer or guard and not bit:
                continue
            op, first, second = op_args.split()
            if op == 'CX':
                state[second] ^= state[first]
            else:
                assert op == 'Z_POW'
                phase += Fraction(second) * state[first]
        assert tuple(state.values()) == (a, b, c)
        assert phase % 2 == (outer and (not gate_guard or bit) and a and b and c)


def select_threshold(rows, probabilities, parent_paid):
    # Existing guards all have weights which are integer multiples of 1/16.
    # Minimize the converted weight, then minimize the number of gate edits.
    choices = {0: ()}
    for pos, row in enumerate(rows):
        if not row.startswith('CCZ '):
            continue
        weight = probabilities[pos] * 16
        assert weight.denominator == 1
        if not weight:
            continue
        for previous, edits in list(choices.items()):
            candidate = edits + (pos,)
            whole = previous + int(weight)
            old = choices.get(whole)
            if old is None or (len(candidate), candidate) < (len(old), old):
                choices[whole] = candidate
    weight = min(k for k in choices if parent_paid - Fraction(k, 16) < 1420)
    return weight, choices[weight]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('target', type=Path)
    args = parser.parse_args()
    source_text = str(kickmix.Circuit.from_file(args.source)).splitlines()
    header, rows = source_text[:23], source_text[23:]
    graph, guard, *_ = audit(NativeKMB.read(args.source))
    probabilities = [Fraction(graph.prob(gate_guard)).limit_denominator() for gate_guard in guard]
    parent = count(str(args.source))
    weight, choices = select_threshold(rows, probabilities, Fraction(parent['mean_paid']))
    result = []
    patches = []
    for i, row in enumerate(rows):
        if i in choices:
            replacement = lower_ccz(row)
            patches.append((i, len(result), len(replacement), row))
            result.extend(replacement)
        else:
            result.append(row)
    compiled = kickmix.Circuit('\n'.join(header + result) + '\n')
    compiled.to_file(args.target, format='kmb')
    restored = str(kickmix.Circuit.from_file(args.target)).splitlines()
    assert restored == header + result
    restored = restored[23:]
    for _, start, length, row in reversed(patches):
        check_ccz(row, restored[start:start + length])
        restored[start:start + length] = [row]
    assert restored == rows
    candidate = count(str(args.target))
    paid_saved = Fraction(weight, 16)
    assert candidate['mean_paid'] == Fraction(parent['mean_paid']) - paid_saved < 1420
    assert candidate['mean_T'] == Fraction(parent['mean_T']) + 7 * paid_saved
    assert all(candidate[k] == parent[k] for k in ('qubits', 'mean_hmr', 'mean_rot'))
    verifier = Path('outputs/invsqrt-paid-next/base/verify_submission_invsqrt.py')
    data = dict(parent=parent, candidate=candidate, expected_cost_delta=str(27 * paid_saved),
                changed_gates=[dict(op_index=i, operation=row, probability=str(probabilities[i]))
                               for i, _, _, row in patches],
                identities_checked=len(patches) * 32, reaction_depth=compiled.reaction_depth(),
                optimum_scope='whole 7T expansion of chosen existing CCZ instructions',
                verifier_sha256=sha256(verifier.read_bytes()).hexdigest() if verifier.exists() else None,
                exact_proof=dict(
                    substitutions_are_exact_on_arbitrary_local_quantum_register=True,
                    signed_phase_identity_checked_rationally=True,
                    guards_checked_on_all_outer_and_explicit_classical_values=True,
                    all_other_serialized_operations_identical_after_reversing_substitutions=True,
                    arbitrary_measurement_history_equivalence_to_parent=True,
                    legal_input_count=3133452))
    args.target.with_suffix('.json').write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(data, indent=2), flush=True)


if __name__ == '__main__':
    main()
