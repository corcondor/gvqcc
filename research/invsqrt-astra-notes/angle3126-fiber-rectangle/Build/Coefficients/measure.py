"""Evaluate all coefficient files directly with the competition's word evaluator."""
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
import json
import sys
import numpy as np
from dfthcsos.verify import load_inputs, evaluate_words

base_path = Path(sys.argv[1])
m = load_inputs(base_path)
base = dict(np.load(base_path, allow_pickle=False))
rows = []
for arg in sys.argv[1:]:
    path = Path(arg)
    f = dict(np.load(path, allow_pickle=False))
    assert set(f) == set(base)
    assert all(np.isfinite(arr).all() for arr in f.values())
    assert all(np.array_equal(f[k], base[k]) for k in base if k not in ("W", "H2_I"))
    w = f["W"]
    candidate = replace(m, w=w, W=f["H2_I"] - w.sum(axis=1))
    metrics = evaluate_words(candidate, f["angle_words"], f["tree_edges"], 7)
    assert metrics["error_1"] <= .02 and metrics["error_2"] <= .02
    assert metrics["E_gap"] > 3.914898 and metrics["Lambda"] > 49.0
    assert metrics["gap_in_domain"]
    rows.append(dict(name=path.name, sha256=sha256(path.read_bytes()).hexdigest(),
                     metrics=metrics, cost_at_parent_3127=metrics["lambda_eff"]*12676*405))
print(json.dumps(rows, indent=2))
