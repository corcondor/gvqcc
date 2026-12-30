"""Check the unconstrained inverse against the original coupled operator."""
from physics import *
import hessian as F

rng = np.random.default_rng(3011)
w = x0[:, :127]
G = F.G + .0004 * np.eye(127)
B = w.transpose(0, 2, 1) @ G @ w
Binv = np.linalg.inv(B)
P = w @ Binv
d = 1.002
mu = F.mu[1]
E = (np.linalg.inv(G) + P @ w.transpose(0, 2, 1) / (d*d - 1)) / d
worst = 0.
for _ in range(5):
    Z = rng.standard_normal(w.shape)
    X = E @ Z @ (Binv / mu) - (P @ Z.transpose(0, 2, 1) @ P) / (mu * (d*d - 1))
    back = mu * G @ (d * X @ B + w @ X.transpose(0, 2, 1) @ G @ w)
    err = norm(back-Z, axis=(1,2)) / norm(Z, axis=(1,2))
    worst = max(worst, err.max())
print('maximum relative residual, 45 block tests', worst)
if worst >= 1.e-8:
    raise ArithmeticError('check failed')
