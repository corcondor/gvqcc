"""Summarize matched complete-circuit Native KickMix runs."""

import argparse
import json
from pathlib import Path


LANES = 256
METRICS = ('paid', 'value', 'syndrome', 'ancilla', 'phase', 'mask')


def rows(path):
    return [json.loads(line) for line in path.read_text(encoding='utf-8').splitlines()]


def paired(parent, new, label):
    a, b = (rows(run/(label+'.jsonl')) for run in (parent, new))
    expected_batches = {'paired': 100, 'forced': 8}[label]
    if len(a) != expected_batches or len(b) != expected_batches:
        raise ValueError(f'incomplete {label} panel')
    keys = ('start', 'batch', 'repetition', 'sample_seed', 'measurement_seed', 'input_sha256')
    differences = 0
    for x, y in zip(a, b, strict=True):
        if any(x.get(key) != y.get(key) for key in keys):
            raise ValueError(f'unmatched input or measurement seed in {label}')
        differences += (int(x['raw_phase_bits'],16) ^ int(y['raw_phase_bits'],16)).bit_count()
    count = expected_batches * LANES
    parent_total, new_total = ({key: sum(row[key] for row in r) for key in METRICS} for r in (a, b))
    saved = parent_total['paid'] - new_total['paid']
    return dict(shots=count, parent=parent_total, new=new_total, raw_phase_differences=differences,
                mean_parent=parent_total['paid']/count, mean_new=new_total['paid']/count,
                mean_saved=saved/count, reduction_percent=100*saved/parent_total['paid'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent', type=Path)
    p.add_argument('new', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    identity = lambda path: json.loads((path/'run.json').read_text(encoding='utf-8'))['sha256']
    report = dict(parent_sha256=identity(a.parent), new_sha256=identity(a.new))
    report.update({label: paired(a.parent, a.new, label) for label in ('paired', 'forced')})
    a.output.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
