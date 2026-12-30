"""Independent check of the minimum average exchange cost on the 76-row matching."""
from pathlib import Path
import json

import numpy as np
from scipy.optimize import linear_sum_assignment
from search import V, T0, baseH, assign, ho, order0, unpack


def average_cost(A):
    # A has its candidate matching on the diagonal. Exclude self loops.
    c = np.diag(A)[:, None] - A
    n = len(c)
    np.fill_diagonal(c, np.inf)
    f = np.zeros((n + 1, n))
    for k in range(n):
        f[k + 1] = np.min(f[k, :, None] + c, axis=0)
    ratio = (f[n] - f[:n]) / np.arange(n, 0, -1)[:, None]
    return float(np.min(np.max(ratio, axis=0)))


def audit(x):
    H = ho(x)
    e, T, observed = assign(H)
    A = np.abs(V @ T)[:, order0]
    margin = average_cost(A)
    ids = np.arange(len(A))
    for eps, expected in [(-1e-8, True), (1e-8, False)]:
        test = A.copy()
        test[ids, ids] -= margin + eps
        _, chosen = linear_sum_assignment(-test)
        assert np.array_equal(chosen, ids) == expected
    drift = np.linalg.norm((H - baseH) @ T0, axis=0)
    return {
        'min_mean_exchange': margin,
        'changed_rows': ids[order0 != observed].tolist(),
        'fixed_assignment_error': np.linalg.norm(V.T * e[order0] @ V - H),
        'actual_assignment_error': np.linalg.norm(V.T * e[observed] @ V - H),
        'eigenvectors_below_1e-10': ids[drift < 1e-10].tolist(),
    }


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    keys = json.loads(Path('scores.json').read_text())
    data = {key: audit(unpack(key)) for key in keys}
    for key, obj in data.items():
        assert abs(obj['actual_assignment_error'] - keys[key]['metrics']['error_1']) < 1e-12
        assert obj['changed_rows'] == keys[key]['changes']
    Path('cycles.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
