"""Compare the compressed physical calculation against the word evaluator."""
import sys
import json
from pathlib import Path

from fit import np, state

measurements = json.loads(Path(sys.argv[2]).read_text())
assert len(measurements) == len(sys.argv[3:]) + 1
reports = []
for arg, reference in zip([sys.argv[1], *sys.argv[3:]], measurements):
    with np.load(arg, allow_pickle=False) as source:
        d = np.concatenate([source["W"], source["H2_I"][:, None, :]], axis=1)
    values = state(d)[0]
    lm, e1, gap, eigenvalue, e2 = values
    lm += abs(eigenvalue)
    gap += abs(eigenvalue)
    compressed = dict(Lambda=lm, error_1=(2*e1)**.5, E_gap=gap, error_2=(4*e2)**.5)
    residual = {k: val-reference["metrics"][k] for k, val in compressed.items()}
    assert abs(residual["E_gap"]) < 1e-11
    assert abs(residual["Lambda"]) < 1e-10
    assert abs(residual["error_1"]) < 1e-12
    assert abs(residual["error_2"]) < 1e-12
    reports.append(dict(source=reference["sha256"], delta=residual,
                        eigenvalue_62=eigenvalue))
print(json.dumps(reports, indent=2))
