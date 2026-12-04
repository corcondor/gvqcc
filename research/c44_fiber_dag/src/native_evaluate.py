"""Measure the serialized family, including full metrics for a rejected result."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
from dfthcsos.verify import load_inputs, evaluate_circuits, load_tree_edges, rejection_reason

if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('family', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--salt', default='')
    args = parser.parse_args()
    npz = args.family / 'submission.npz'
    result = evaluate_circuits(load_inputs(npz), args.family, load_tree_edges(None, args.family),
                               shots_per_address=64, salt=args.salt)
    reason = rejection_reason(result['metrics'], result['resources'])
    with np.load(npz) as data:
        differences = int(np.count_nonzero(result['angle_words'] != data['angle_words']))
    record = dict(status='FAIL' if reason else 'PASS', reason=reason, salt=args.salt,
                  verified_shots=result['verified_shots'], score=result['score'] if not reason else None,
                  metrics=result['metrics'], resources=result['resources'], word_differences=differences,
                  submission_sha256=result['submission_sha256'])
    args.output.write_text(json.dumps(record, indent=2, default=lambda a:a.item()))
    print(record['status'], differences, result['metrics'], flush=True)
