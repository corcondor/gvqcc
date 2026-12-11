"""Regenerate ordinary 61c77130 official batches and pin the saved Native receipts."""

import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import sqlite3
import struct
import sys
import zlib

import kickmix as km
import numpy as np


PARENT = '61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85'
VERIFIER = 'f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'
SALTS = (('default', ''), ('notebook', 'notebook-verification'))


def load_verifier(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != VERIFIER:
        raise ValueError('unexpected verifier digest')
    module = importlib.util.spec_from_file_location('verify_submission_dqi', path)
    verifier = importlib.util.module_from_spec(module)
    sys.modules[module.name] = verifier
    module.loader.exec_module(verifier)
    return verifier


def write_panel(verifier, archive, out, selected_batches, include_saved_failures):
    out.mkdir(parents=True, exist_ok=True)
    identity = json.loads((archive / 'identity.json').read_bytes())
    if (identity['sha256'], identity['official_sha256']) != (PARENT, VERIFIER):
        raise ValueError('saved receipts are for a different tape or verifier')
    spec = verifier.ProblemSpecDQI.benchmark_instance()
    field = verifier.FieldTables(km.GF2Field(12))
    weights_prob = verifier.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r)**2
    summary = {'parent_raw_sha256': PARENT, 'verifier_sha256': VERIFIER,
               'source_kind': 'historical Native receipts, with independently regenerated inputs',
               'salts': {}}
    with sqlite3.connect((archive/'batches.sqlite').resolve().as_uri()+'?mode=ro', uri=True) as db:
        for label, salt in SALTS:
            seed = verifier._initial_seed(PARENT, salt)
            tasks = np.random.SeedSequence(seed, pool_size=8).generate_state(3200, np.uint64).reshape(400, 2, 4)
            ledger = {'short': Counter(), 'ordinary_w35': Counter(), 'other': Counter()}
            phase_panel_shots = 0
            ordered = list(db.execute('select idx,data from batches where tag=? order by idx', (label,)))
            if [ix for ix, _ in ordered] != list(range(0, 102400, 256)):
                raise ValueError(f'{label}: incomplete or differently indexed receipts')
            input_file = out/f'{label}-moments.bin'
            mask_file = out/f'{label}-phase.bin'
            with input_file.open('wb') as moments, mask_file.open('wb') as panel:
                for ix, blob in ordered:
                    row = json.loads(zlib.decompress(blob))
                    data, coin = (int.from_bytes(w, 'little') for w in tasks[ix//256])
                    if row['task'] != [ix, data, coin]:
                        raise ValueError(f'{label}: incorrect official source/coin at {ix}')
                    generated = verifier.sample_shots(spec, field, np.random.default_rng(data), 256, weights_prob)
                    digest = hashlib.sha256()
                    for array in generated:
                        digest.update(memoryview(np.ascontiguousarray(array)).cast('B'))
                    if digest.hexdigest() != row['input_phase_sha256']:
                        raise ValueError(f'{label}: regenerated input differs at {ix}')
                    weight = np.random.default_rng(data).choice(len(weights_prob), 256, p=weights_prob)
                    if weight.tolist() != row['weights']:
                        raise ValueError(f'{label}: weight sequence differs at {ix}')
                    s, masks, phases = generated
                    phase_errors = set(row['errors']['raw_phase'])
                    restoration = set(row['errors']['value'])
                    mask_errors = set(row['errors']['mask'])
                    for lane, (paid, d) in enumerate(zip(row['paid'], weight, strict=True)):
                        tier = 'short' if paid == 5176 else 'ordinary_w35' if d == 35 else 'other'
                        ledger[tier].update(shots=1, paid=paid, phase_errors=int(lane in phase_errors),
                                            restoration_errors=int(lane in restoration), mask_errors=int(lane in mask_errors))
                        header = struct.pack('<IBBB', ix+lane, d, list(ledger).index(tier), int(lane in phase_errors))
                        words = s[lane].astype('<u2').tobytes()
                        moments.write(header + words)
                        if ix//256 < selected_batches or (include_saved_failures and lane in phase_errors):
                            panel.write(header+words+masks[lane].astype('<u2').tobytes()+bytes([int(phases[lane])]))
                            phase_panel_shots += 1
            total_paid = sum(x['paid'] for x in ledger.values())
            s = ledger['short']
            ordinary_paid = total_paid - s['paid']
            summary['salts'][label] = {'parent_mean_paid': total_paid/102400,
                                        'by_path_and_weight': ledger,
                                        'phase_panel_shots': phase_panel_shots,
                                        'unselected_phase_failures': 0 if include_saved_failures else None,
                                        'regenerated_batches': 400,
                                        'short_cap_before_ordinary_repairs': {
                                            str(cap): (cap*102400-ordinary_paid)/s['shots']
                                            for cap in (315000, 290000, 285000)},
                                        'moments_sha256': hashlib.sha256(input_file.read_bytes()).hexdigest(),
                                        'phase_panel_sha256': hashlib.sha256(mask_file.read_bytes()).hexdigest()}
            print(label, total_paid/102400, dict(ledger), flush=True)
    (out/'parent-ledger.json').write_text(json.dumps(summary, indent=2)+'\n', encoding='utf-8')

    with (out/'all-weights-phase.bin').open('wb') as panel:
        for weight in range(36):
            distribution = np.zeros(36)
            distribution[weight] = 1
            s, masks, phases = verifier.sample_shots(spec, field, np.random.default_rng(2026121201+weight),
                                                     8, distribution)
            for lane in range(len(s)):
                header = struct.pack('<IBBB', 8*weight+lane, weight, 2, 0)
                panel.write(header+s[lane].astype('<u2').tobytes()+masks[lane].astype('<u2').tobytes()+bytes([int(phases[lane])]))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('verifier', type=Path)
    p.add_argument('archive', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--phase-batches', type=int, choices=range(1, 401), default=4, metavar='1..400')
    p.add_argument('--include-saved-phase-failures', action='store_true')
    a = p.parse_args()
    write_panel(load_verifier(a.verifier), a.archive, a.out, a.phase_batches, a.include_saved_phase_failures)
