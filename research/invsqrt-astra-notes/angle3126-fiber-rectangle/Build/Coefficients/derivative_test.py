"""Central-difference check on the fixed smooth face of the parent."""
import json
from fit import D, F, state, np, hess, norm

rng = np.random.default_rng(95)
v, derivatives, s = state(D)
m = np.array([5.e2, .2, -.1, 4.4e4])
H = hess(s, m)
results = []
for i in range(3):
    direction = rng.normal(size=D.shape)
    direction[np.abs(D) < 1.e-4] = 0
    direction /= norm(direction)
    h = 1.e-6
    plus, gp, _ = state(D+h*direction)
    minus, gm, _ = state(D-h*direction)
    fd1 = (plus-minus)/(2*h)
    predicted = np.sum(direction*derivatives, axis=(1, 2, 3))
    fd2 = np.tensordot(np.r_[1., m], (gp-gm)/(2*h), axes=1)
    hv = H(direction)
    diff = norm(fd2-hv) / norm(hv)
    assert diff < 1.e-6
    assert np.max(np.abs(fd1-predicted)) < 1.e-6
    results.append(dict(first_delta=(fd1-predicted).tolist(), relative_hessian_delta=diff))
print(json.dumps(results, indent=2))
