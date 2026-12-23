"""Independent check of the official physical metrics for a fixed tree and angle words."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from dfthcsos.verify import evaluate_words, load_inputs, passes_accuracy

def inspect(path):
    with np.load(path,allow_pickle=False) as z:
        a = dict(z)
    ref = load_inputs(path)
    result = evaluate_words(ref, a['angle_words'], a['tree_edges'], 7)
    assert passes_accuracy(result), result
    return a, {'sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest(),
               'metrics': result}

parent, child = sys.argv[1:]
p, old = inspect(parent)
c, new = inspect(child)
assert p.keys() == c.keys()
for k,v in p.items():
    assert v.shape == c[k].shape and v.dtype == c[k].dtype
    if k not in ('W','H2_I'):
        assert v.tobytes() == c[k].tobytes()
for key in ('error_1', 'error_2', 'lambda_eff'):
    assert new['metrics'][key] < old['metrics'][key]
assert new['metrics']['E_gap'] >= old['metrics']['E_gap']
print(json.dumps(dict(parent=old, child=new), indent=2))
