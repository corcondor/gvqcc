"""Evaluate the actual A9G3 KMBs for a C44 trial, including rejected runs."""
import json
import sys
import hashlib
from pathlib import Path
import numpy as np
from dfthcsos import verify as v

circuits, path, salt = sys.argv[1:]
data = np.load(path, allow_pickle=False)
inp = v.load_inputs(path)
r = v.evaluate_circuits(inp, circuits, data['tree_edges'], shots_per_address=64, salt=salt)
np.testing.assert_array_equal(r.pop('angle_words'), data['angle_words'])
res, met = r['resources'], r['metrics']
r['rejection'] = v.rejection_reason(met, res)
r['status'] = 'PASS' if np.isfinite(r['score']) else 'REJECTED'
if r['status'] == 'REJECTED':
    r['score'] = None
r['npz_sha256'] = hashlib.sha256(Path(path).read_bytes()).hexdigest()
r['salt'] = salt
r['diagnostic_cost_only'] = met['lambda_eff'] * res['toffoli'] * res['qubits']
print(json.dumps(r, indent=2, allow_nan=False))
