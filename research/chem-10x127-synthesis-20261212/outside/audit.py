"""Reproduce the external experiment summaries. No verifier or quantum circuit runs here."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter
from functools import lru_cache
from pathlib import Path
from urllib.request import urlopen


NOTES = 'forgottenl5/vqcc-notes/59c6316831e96e6824d7bba6575139495886c0d3/results/'
ACCEL = 'Acceleratorer/quantum-circuit-compilation-clean/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/evals/'
INPUTS = {
    'map': (NOTES + 'femoco_map.csv', '77447be88aeb7dfe1263e322e687383644cdee0dfe64184f99bfc675d9467d4f'),
    'salts': (NOTES + 'salt_sweep_public_3362.jsonl', '844c5ae0f4a55a82aeeb2bd53969e22a5a4f064caca6ae167707c596786e96eb'),
    'receipt': (ACCEL + '2026-12-10-exp163-hybrid-chemistry.json', '795c743b6e2d4041ab8746c5ce5052491ff7c8ef5cfb5ffbabad62544f203681'),
}


def fetch(key, source_dir):
    path, expected = INPUTS[key]
    if source_dir:
        body = (source_dir / Path(path).name).read_bytes()
    else:
        with urlopen('https://raw.githubusercontent.com/' + path, timeout=45) as response:
            body = response.read()
    if hashlib.sha256(body).hexdigest() != expected:
        raise ValueError(f'{key} SHA-256 mismatch. Use the original binary export, preserving newlines.')
    return body.decode('utf8')


@lru_cache(None)
def count(n, pristine, optimized):
    """Acceleratorer D-004 count model. A sum for a fixed accounting model, not a circuit lower bound."""
    if n <= 1:
        return 0, 0
    splits = range(1, n) if optimized else (1 << ((n - 1).bit_length() - 1),)
    choices = []
    for left in splits:
        right = n - left
        a = count(left, pristine, optimized)[0]
        b = count(right, False, optimized)[0]
        choices.append((a + b + (2 if pristine else 4) * right + 7 * (n + 1), left))
    return min(choices)


def counts():
    result = {'FDMA': 3 * (70 * 69 // 2) - 69 + 3 * 36 * 69 + 36}
    for optimized in [False, True]:
        n_ops, root = count(70, True, optimized)
        result['FMA_dp' if optimized else 'FMA_pow2'] = {
            'products': n_ops,
            'split': [root, 70 - root],
            'single_pass_42': n_ops * 42,
            'two_passes_42': n_ops * 84,
            'one_pass_plus_190871': n_ops * 42 + 190871,
        }
    assert result['FDMA'] == 14664
    assert result['FMA_dp']['products'] == 4166
    assert result['FMA_pow2']['products'] == 4455
    return result


def chemistry_limits():
    # From official dfthcsos.verify.load_inputs on the fixed FeMoCo system.
    core, eta, beta1, energy_upper = -21021.2140122, 113, 4.955104996915907, -22140.27335
    gap_floor = 3.914898
    baseline_lambda, baseline_T, baseline_Q = 46.86152787070732, 12792, 405
    K = core - eta * beta1 - energy_upper
    lam_floor = math.sqrt(K * gap_floor)
    cost = baseline_lambda * baseline_T * baseline_Q

    def max_angle(H, lam, Q=405):
        return math.ceil((cost/(Q * lam) - H)/2) - 1

    rows = [((10,127,38),6200), ((9,111,45),5985), ((12,95,34),5567), ((12,95,32),5403)]
    return {
        'K': K, 'strict_lower_bound_lambda': lam_floor,
        'strict_upper_bound_relative_reduction': 1 - lam_floor / baseline_lambda,
        'ref_cost_3185': cost,
        'Q405_caps': [
            {'shape': shape, 'H': H,
             'max_if_lambda_unchanged': max_angle(H, baseline_lambda),
             'max_not_excluded_by_bound': max_angle(H, lam_floor)}
            for shape, H in rows
        ],
    }


def summarize(source_dir):
    chem = list(csv.DictReader(io.StringIO(fetch('map', source_dir))))
    keys = ('R', 'B', 'C', 'brot')
    dims = lambda x: tuple(int(x[k]) for k in keys)
    total = Counter(map(dims, chem))
    passed = Counter(dims(x) for x in chem if x['passes'].lower() == 'true')
    targets = [(12, 95, 34), (12, 95, 32), (9, 111, 45), (10, 127, 38)]
    summary = {
        'count': len(chem),
        'passing': sum(passed.values()),
        'shape_count': len(total),
        'seven_bit': [{'shape': s[:3], 'all': n, 'passing': passed[s]} for s, n in sorted(total.items()) if s[3] == 7],
        'searched': [{'shape': shape, 'all_precisions': sum(n for s, n in total.items() if s[:3] == shape)} for shape in targets],
    }
    salts = [json.loads(x) for x in fetch('salts', source_dir).splitlines() if x.strip()]
    dqi = [x for x in salts if x['task'] == 'dqi']
    inv = [x for x in salts if x['task'] == 'invsqrt']
    for task in [dqi, inv]:
        assert len(set(x['salt'] for x in task)) == len(task)
    rx = json.loads(fetch('receipt', source_dir))
    assert set(x['circuit_sha256'] for x in inv) == {rx['components']['invsqrt']['sha256']}
    assert all('circuit_sha256' not in x for x in dqi)
    return {
        'source_sha256': {k: v[1] for k, v in INPUTS.items()},
        'public_atlas': summary,
        'salt_tests': {
            'invsqrt': {'n': len(inv), 'worst_x': sorted({x['worst_x'] for x in inv}),
                        'max_error_fraction': max(x['worst_error_over_tolerance'] for x in inv)},
            'dqi': {'n': len(dqi), 'value_error_hist': dict(Counter(x['value_errors'] for x in dqi)),
                    'phase_error_sum': sum(x['phase_errors'] for x in dqi),
                    'cost_ratio_max_min': max(x['score'] for x in dqi) / min(x['score'] for x in dqi),
                    'hash_unknown': True},
        },
        'accelra_exp_163': {
            'date': rx['date'], 'source_owned': rx['provenance']['source_owned'],
            'score': rx['submission']['public_score'],
            'tasks': {k: {field: t[field] for field in ('qubits', 'score', 'sha256', 'npz_sha256', 'toffoli_count', 'verified_shots', 'value_errors', 'phase_errors') if field in t}
                      for k, t in rx['components'].items()},
        },
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--source-dir', type=Path, help='Directory with the three original CSV, JSONL and JSON files')
    parser.add_argument('--counts-only', action='store_true', help='Skip all data access')
    args = parser.parse_args()
    output = {'D004_cost_model': counts(), 'chemistry_bounds': chemistry_limits()}
    if not args.counts_only:
        output.update(summarize(args.source_dir))
    print(json.dumps(output, indent=2, sort_keys=True))
