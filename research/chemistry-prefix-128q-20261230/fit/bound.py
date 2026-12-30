"""Numerical lower bound for fixed A9G2 angle words via spectral identities.

Run in the output directory of cache.py. No optimizer history is needed.
"""
import json
import numpy as np
from scipy.linalg import cho_factor, cho_solve

a = np.load('cache.npz')
D, M, V, off = [a[k] for k in ('D', 'M0', 'V', 'off')]
S = (V[:, :, None] * V[:, None, :]).reshape(76, -1)
B = np.vstack([D, S])
L = np.linalg.cholesky(B @ B.T)
c = np.r_[D.reshape(-1, 76, 76).trace(axis1=1, axis2=2), np.ones(76)]
Z = np.linalg.solve(L, np.eye(len(L)))
n = Z @ c
n /= np.linalg.norm(n)
Q = Z - np.outer(n, n @ Z)
z = cho_solve((L, True), B @ M.ravel())
b = cho_solve((L, True), c)
z += b * ((np.trace(M) - z @ c) / (c @ b))
eps2 = .02**2 - np.linalg.norm(M.ravel() - z @ B)**2
P = M - (z[:-76] @ D).reshape(76, 76)
v = z[-76:]
U = Q[:, -76:]
R = Q[:, :-76] @ D
I = np.eye(len(L))
# H=P-reshape(R.T@t), assigned spectrum e=v+U.T@t, ||t||^2<=eps2.
A = R @ R.T - U @ U.T
g = -R @ P.ravel() - U @ v
h = (P * P).sum() - v @ v


def certify(mu, beta, w, extra=None):
    assert mu >= 0 and np.all((0 <= w) & (w <= 1))
    K = mu * I + beta * A
    u = .5 * (U @ w) + beta * g
    base = v @ w - mu * eps2 + beta * h
    if extra is not None:
        K += extra[0]
        u += extra[1]
        base += extra[2]
    K = .5 * (K + K.T)
    t = -cho_solve(cho_factor(K), u)
    return float(base + u @ t), t, K


def cuts(t, radius):
    H = P - (R.T @ t).reshape(76, 76)
    l, W = np.linalg.eigh(H)
    e = v + U.T @ t
    delta = radius * np.linalg.norm(U, axis=0)
    kl = np.zeros_like(e)
    jr = np.zeros_like(l)
    b = np.zeros_like(t)
    base = 0.
    for lo, hi, weight in [(-.10,.08,2.296), (-.065,.05,2.544), (-.045,.023,2.536),
                            (-.035,.005,2.076), (-.018,.018,1.650)]:
        assert weight > 0
        width = hi-lo
        def f(x):
            return np.maximum(x-lo,0)**2 - np.maximum(x-hi,0)**2
        def derivative_half(x):
            return (x-lo).clip(0,width)
        dist = np.minimum(e-lo,hi-e)
        kl += weight * (1-(1-(dist/delta).clip(0,1))**2)
        jr += weight * width/(width+2*np.maximum(np.maximum(lo-l,l-hi),0))
        b += weight * (U @ derivative_half(e) +
                       R @ (W * derivative_half(l) @ W.T).ravel())
        base += weight * (f(e).sum()-f(l).sum())
    J = W * jr @ W.T
    C = ((U*kl) @ U.T -
         (R.reshape(-1,76,76) @ J).reshape(len(R),-1) @ R.T)
    C = .5 * (C+C.T)
    return C, b-C@t, base-t@(2*b-C@t)


w = np.zeros(76)
w[[6,10,14,20,30,35,38,42,46,52,55,62,63,69]]=1.
w[39] = .36594347
b0, t0, K0 = certify(535.41383,.93809418,w)
floor0 = float(np.linalg.eigvalsh(K0)[0])
radius = .00485
cut = cuts(t0, radius)
w[39], w[55] = 0., .33956
b1, t1, K1 = certify(568., 2.238, w, cut)
floor1 = float(np.linalg.eigvalsh(K1)[0])
outer = b0 + floor0 * radius**2
claim = .7613
assert eps2 > 0 and floor0 > 520 and floor1 > 2
assert min(outer, b1) > claim
# Constants for A9G2, R=9, B=127, C=45, brot=7, J=5.
from dfthcsos.verify import heuristic_costs
resource = heuristic_costs(76,9,127,45,7)
assert resource['toffoli'] == 6422
assert resource['persistent_qubits'] + resource['temporary_qubits'] + 35 == 405
assert abs(float(off)+559.1324731485038) < 1e-8
gap = 3.914898
le_min = float(np.sqrt(gap * (2*claim-float(off))))
scores = {paid:405*(6422+2*paid)*le_min for paid in [3007,3008,3013]}
assert scores[3007] < 236000000 < scores[3008]
result = dict(
    eps2=eps2, outside_min_eigenvalue=floor0, inside_min_eigenvalue=floor1,
    first_bound=b0, radius=radius, outside_bound=outer, inside_bound=b1,
    positive_trace_floor=claim, off=float(off), lambda_eff_floor=le_min,
    paid_score_floors=scores,
    numerical_scope='Real-arithmetic relaxation evaluated in binary64; not interval-certified.'
)
print(json.dumps(result, indent=2, sort_keys=True))
