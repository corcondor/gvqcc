"""Build the fixed-angle FeMoCo expansion from the official reference."""
import numpy as np, sys, time
from pathlib import Path
sys.path.insert(0, 'official_verifiers')
from dfthcsos.scoreinfra import dfthc_math as m
from dfthcsos import verify
z = np.load('parent/submission.npz')
a = verify.load_inputs('parent/submission.npz')
v = m.reconstruct_u_vectors(z['angle_words'] / 64, z['tree_edges'])
v /= np.linalg.norm(v, axis=1, keepdims=True)
u = v[76:].reshape(9, 127, 76)
u /= np.linalg.norm(u, axis=2, keepdims=True)
X = m.reconstruct_x(u, a.w)
h1 = a.ref['oei'] - 0.5 * np.einsum('prrq->pq', a.ref['tei'])
M0 = h1 - 0.5 * a.ref['electrons'] * a.S + a.beta_1 * np.eye(76)
p = M0 - np.einsum('rc,rcpq->pq', a.W, X, optimize=True)
e, V = np.linalg.eigh(p)
print(e[:8], e[-8:], min(abs(e)), min(np.diff(e)), flush=True)
print('overlap', np.quantile(abs(v[:76] @ V).max(1), [0, 0.05, 0.25, 0.5, 1]))
print('X', a.W.min(), a.W.max(), np.linalg.norm(a.W))
Z = m.reconstruct_h2(X)
Z -= a.ref['tei']
i = np.arange(76)
Z[:, :, i, i] -= a.S[:, :, None] * 0.5
Z[i, i, :, :] -= a.S[None, :, :] * 0.5
z2 = np.linalg.norm(Z) ** 2
print(z2 ** 0.5, flush=True)
D = (u[:, :, :, None] * u[:, :, None, :]).reshape(1143, -1)
J = D @ Z.reshape(76 ** 2, -1) @ D.T
K = D @ D.T
np.savez('cache.npz', M0=M0, V=v[:76], D=D, K=K, J=J, w=a.w, W=a.W, off=a.energy_upper - a.ref['ecore'] + a.ref['electrons'] * a.beta_1, e2sq=z2)
