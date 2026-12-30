"""Recover multipliers for the nine active constraints by a thin QR decomposition."""
from physics import *
f, t, c, J, info = evaluate(x0)
sc, sg = side(x0)
g = proj(t)[0]
M = proj(np.concatenate((J, sg)))
d = norm(M, axis=1)
q, r = np.linalg.qr((M / d[:, None]).T)
mu = np.linalg.solve(r, q.T @ -g) / d
tau = info['gap'] / f * 0.5 * (np.sum(abs(x0[:, :127]), 1) + abs(x0.sum(1)))
A = t + np.einsum('i,ijkl->jkl', mu, np.concatenate((J, sg)))
a = A[:, :127] - A[:, 127:]
b = A[:, 127]
print('dual', mu, 'KKT', norm(g + mu @ M))
print('lower bounds stationary', np.quantile(abs(a / tau[:, None, :])[~free[:, :127]], [0, 0.25, 0.5, 0.9, 0.98, 0.99, 0.995, 1]))
print('maxstationary', np.max(abs(a / tau[:, None, :])[free[:, :127]]))
print('offset', np.quantile(abs(b / tau)[flat], [0, 0.25, 0.5, 0.9, 0.98, 0.99, 0.995, 1]), 'off', np.max(abs(b / tau)[~flat]))
print('w', np.min(tau), np.max(tau))
print('violate', np.sum(abs(a / tau[:, None, :])[~free[:, :127]] > 1), np.sum(abs(b / tau)[flat] > 1))
