"""Apply the Lagrangian Hessian in the projected space, without storing its dense matrix."""
from dual import *
x = x0
w = x[:, :127]
a0 = x[:, 127]
H = np.load('spectral.npy')
alpha = (info['Lambda'] - info['gap']) / f - mu[2]
beta = info['gap'] / f
P0 = T0 * np.sign(E0) @ T0.T
O = V[np.argsort(order0)]
y = O.T * E0 @ O - ho(x0)
v = np.sum(O @ y * O, axis=1)
C = alpha * (P0 - np.eye(76)) + beta * P0 + mu[0] * (T0 * v @ T0.T - y)
U = V @ T0
for i, (I, a, b, gap) in enumerate(cycles()):
    Q = np.zeros_like(V)
    Q[:, b] = V[I].T * np.sign(U[I, b])
    Q[:, a] -= V[I].T * np.sign(U[I, a])
    z = T0.T @ Q / (E0[None, :] - E0[:, None] + np.eye(76))
    np.fill_diagonal(z, 0)
    t = T0 @ z @ T0.T
    C += mu[i + 3] * (t + t.T) * 0.5
C += T0[:, 60:62] * mu[-2:] @ T0[:, 60:62].T
dz = -(D @ C.ravel()).reshape(9, 127, 1)
Y = np.sign(w) + np.sign(a0)[:, None, :]
A = proj(np.concatenate((J, sg)))
A = np.vstack((A, proj(matgrad(np.outer(T0[:, 60], T0[:, 61]), x0))[0]))
R = np.linalg.qr((A / norm(A, axis=1)[:, None]).T)[0]

def p(v):
    """Project to the nullspace of the normalized constraint rows."""
    y = proj(v)[0]
    return (y - R @ (R.T @ y)).reshape(x0.shape)

def lin(v):
    """Apply the projected spectral, two-body, and one-norm Hessian terms."""
    u = p(v)
    u1 = u[:, :127]
    u2 = u[:, 127]
    V1 = (u1 @ a0[:, :, None] + w @ u2[:, :, None]).ravel()
    H1 = (H @ V1).reshape(9, 127, 1)
    Dt = u1 @ w.transpose(0, 2, 1)
    Dt = Dt + Dt.transpose(0, 2, 1)
    B1 = JJ @ u1 + (blocks @ Dt[None] @ KK).sum(1) @ w
    t = beta * 0.5 * (np.sign(a0) * u2 + (Y * u1).sum(1))
    out = np.empty_like(x0)
    out[:, :127] = H1 * a0[:, None, :] + dz * u2[:, None, :] + mu[1] * B1 + t[:, None, :] * Y
    out[:, 127] = (H1 * w + dz * u1).sum(1) + alpha * u2 + np.sign(a0) * t
    return p(out).ravel()
G = np.stack([h[j] for j, h in enumerate(blocks)])
Ga = w.transpose(0, 2, 1) @ G @ w
