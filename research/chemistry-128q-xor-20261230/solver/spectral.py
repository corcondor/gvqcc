"""Form the 1,143-dimensional spectral curvature. The 60/61 mixing entry is separately constrained."""
from dual import *
print('coeff', mu)
X = x0[:, :127]
a0 = x0[:, 127]
P = free[:, :127] * a0[:, None, :]
P = P / np.sum(P ** 2, axis=2)[:, :, None]
G = (V @ V.T) ** 2
ia = np.argsort(order0)
R = V[ia] @ T0
E = E0
Y = R.T * E @ R - np.diag(E)
alpha = (info['Lambda'] - info['gap']) / f - mu[2]
beta = info['gap'] / f
dtau = mu[0] * np.sum(R @ Y * R, axis=1) + (alpha + beta) * np.sign(E) - alpha
dtau[60:62] += mu[-2:]
T4 = np.linalg.eigh(D.reshape(-1, 76, 76))[1][:, :, -1] @ T0
Z = -T4[:, :, None] * T4[:, None, :]
de = Z.diagonal(axis1=1, axis2=2)
H = mu[0] * (K + de @ G[ia][:, ia] @ de.T + de @ ((T4 @ R.T) ** 2).T + (T4 @ R.T) ** 2 @ de.T)
L = E[None, :] - E[:, None] + np.eye(76)
I = 1 / L
np.fill_diagonal(I, 0)
I[60, 61] = I[61, 60] = 0.0
Z2 = Z.reshape(len(D), -1)
H += 2 * Z2 @ (Z * (I * dtau)).reshape(len(D), -1).T
Q = np.zeros_like(R)
for j, (ind, aa, bb, margin) in enumerate(cycles()):
    Q[:, aa] -= mu[j + 3] * V[ind].T * np.sign((V @ T0)[ind, aa])
    Q[:, bb] += mu[j + 3] * V[ind].T * np.sign((V @ T0)[ind, bb])
Q = T0.T @ Q
for i in np.where(np.any(Q, axis=0))[0]:
    S = Z[:, :, i] * I[None, :, i]
    b = Q[:, i] * I[:, i]
    if i in (60, 61):
        k = 121 - i
        b[k] = (Q[k, i] - Q[i, k]) / L[k, i] if k > i else 0.0
    H += 2 * (Z @ b - de[:, i, None] * b) @ S.T - Q[i, i] * (S @ S.T)
print('spectral curvature', np.linalg.eigvalsh(H)[:8], flush=True)
np.save('spectral.npy', (H + H.T) * 0.5)
