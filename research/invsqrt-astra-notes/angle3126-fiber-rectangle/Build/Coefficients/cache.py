"""Build the constant one-body and two-body contractions."""
import sys, numpy as np
from pathlib import Path
from dfthcsos.verify import load_inputs, evaluate_words
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
inp = sys.argv[1]
f = dict(np.load(inp))
m = load_inputs(inp)
print(evaluate_words(m, f['angle_words'], f['tree_edges'], 7), flush=True)
u = reconstruct_u_vectors(f['angle_words'] / 64.0, f['tree_edges'])
u /= np.linalg.norm(u, axis=1)[:, None]
u1 = u[:76]
u2 = u[76:]
u2 /= np.linalg.norm(u2, axis=1)[:, None]
n = 76
ref = m.ref
base = ref['oei'] - 0.5 * np.einsum('prrq->pq', ref['tei']) - 0.5 * ref['electrons'] * m.S + m.beta_1 * np.eye(n)
e0 = m.energy_upper - ref['ecore'] + ref['electrons'] * m.beta_1
x = (u2[:, :, None] * u2[:, None, :]).reshape(9, 127, n * n)
v = m.w.transpose(0, 2, 1) @ x
Q = v.reshape(-1, n * n).T @ v.reshape(-1, n * n) - ref['tei'].reshape(n * n, n * n)
eye = np.eye(n).ravel()
Q -= 0.5 * (eye[:, None] * m.S.ravel()[None, :] + m.S.ravel()[:, None] * eye[None, :])
print(np.linalg.norm(Q), flush=True)
T = x @ Q @ x.transpose(0, 2, 1)
np.savez('base.npz', base=base, e0=e0, u1=u1, u2=u2, T=T, q0=np.linalg.norm(Q) ** 2)
