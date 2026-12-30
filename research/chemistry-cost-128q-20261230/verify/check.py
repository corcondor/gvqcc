"""Cross-check the local family, two official receipts, and two exact domains."""
import json
import math
import sys
from pathlib import Path

import kickmix as km
import numpy as np
from angle_audit import N, read, require


def replay(c, case):
    """Probe the input independently without assuming a particular HMR history."""
    shots = 64
    sim = km.Simulator(batch_size=shots, seed=0, counting_operations=True, debug_print=False)
    sim.use_same_registers_as(c)
    regs = c.register_data
    for reg, val in [('selection', case['address'])] + [
            (f'word_{i}', x) for i, x in enumerate(case['initial'])]:
        bits = ((val >> np.arange(len(regs[reg]))) & 1).astype(bool)
        sim.write_across_shots(regs[reg], np.repeat(bits[:, None], shots, axis=1))
    sim.do(c)
    words = np.stack([(1 << np.arange(7)) @ sim.read_across_shots(regs[f'word_{i}']).astype('int64')
                      for i in range(5)])
    wrong = np.any(words != np.array(case['expected'])[:, None], axis=0)
    return dict(shots=shots, first_output=words[:, 0].tolist(), wrong_word_shots=int(wrong.sum()))


def check(folder, prefix):
    circuits, _, ids = read(folder)
    hashes = ids.pop('bank_hashes')
    e, d, a, b = [json.loads(Path(f'{prefix}_{s}.json').read_bytes())
                  for s in ('exact', 'domains', 'default', 'notebook')]
    for report in (e, d):
        require(report['all_histories'] and len(report['banks']) == 15, 'bank coverage')
        require(all(report[k] == val for k, val in ids.items()), 'exact digest')
        for k, (row, h) in enumerate(zip(report['banks'], hashes)):
            require(row['bank'] == k and row['sha256'] == h, f'bank digest {k}')
            for key in ('hmr', 'paid'):
                require(row[key] == e['banks'][k][key], key)
    paid = sum(int(r['paid']) for r in e['banks'])
    width = max(c.num_qubits for c in circuits)
    require(width == e['max_angle_width'] <= 128, 'ANGLE width')
    require(paid == e['decimal_paid'], 'expected cost')
    require(e['status'] == 'PASS' and e['transitions'] == 2*15*N, 'specified transitions')
    require(d['arbitrary_input_bits'] == 35, 'arbitrary word width')
    witnesses = []
    for r in d['banks']:
        coverage = r['valid_addresses_per_tag_shift']
        require(len(coverage) == 32 and all(0 <= n <= N for n in coverage), 'tag coverage')
        case = r['example']
        require(bool(case) == (sum(coverage) != 32*N), 'witness consistency')
        if case:
            witnesses.append(dict(bank=r['bank'], **case))
    require(d['status'] == ('FAIL' if witnesses else 'PASS'), 'XOR status')
    for v in (a, b):
        require(v['status'] == 'PASS' and v['verified_shots'] == N*64, 'official shots')
        require(v['submission_sha256'] == ids['submission_sha256'], 'official digest')
        require(v['brot'] == 7 and v['batch_size'] == 5 and v['num_circuits'] == 15, 'layout')
        require(v['reaction_depth'] == e['reaction_depth'] and v['num_ops'] == e['num_ops'], 'depth')
        res = v['resources']
        require(res['angles_qubits'] == width and res['angles_toffoli_per_pass'] == paid, 'paid')
        require(v['toffoli_count'] == 2*paid+res['heuristic_toffoli'], 'total Toffoli')
        require(v['num_qubits'] == res['qubits'], 'total qubits')
        gap = v['metrics']['E_gap']
        eff = math.sqrt(gap*(2*v['metrics']['Lambda']-gap))
        require(math.isclose(v['lambda_eff'], eff, rel_tol=2.e-13), 'effective normalization')
        require(math.isclose(eff*v['toffoli_count']*v['num_qubits'], v['score'], rel_tol=2.e-13),
                'score formula')
    require(a == b, 'salt results disagree')
    example = next((r for r in witnesses if r['actual'] != r['expected']), None)
    if example is not None:
        example['independent_kickmix_probe'] = replay(circuits[example['bank']], example)
    return dict(**ids, specified_transitions_status=e['status'], transitions=e['transitions'],
                all_histories=e['all_histories'], arbitrary_35_bit_xor=d['status'],
                xor_counterexample_banks=[r['bank'] for r in witnesses], word_example=example,
                default_status=a['status'], notebook_status=b['status'],
                verified_shots_per_salt=a['verified_shots'], score=a['score'],
                paid=paid, paid_by_bank=[int(row['paid']) for row in e['banks']],
                angle_width=width, num_qubits=a['num_qubits'], toffoli_count=a['toffoli_count'],
                num_ops=e['num_ops'], reaction_depth=e['reaction_depth'],
                hmr_per_pass=e['hmr_per_pass'], metrics=a['metrics'])


if __name__ == '__main__':
    print(json.dumps(check(Path(sys.argv[1]), sys.argv[2]), indent=2))
