"""Floating point exclusion test for A9R2 ANGLE 14 control edits.

Usage: python selector_bound.py /path/to/A9R2 > observed.json
Requires kickmix, official dfthcsos, numpy, scipy. No circuit edits are written.
"""
import hashlib
import json
import sys
from pathlib import Path

import kickmix
import numpy as np
from scipy.optimize import linear_sum_assignment
from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m


def packed(values):
    return int.from_bytes(np.packbits(values, bitorder="little"), "little")


def variants(path, words):
    """Replay data bits with all 32 independent masks in parallel."""
    n = len(words)
    address = np.arange(n)
    prev = words[:, 65:70]
    bits = [packed((address >> j) & 1) for j in range(11)]
    bits += [packed((prev[:, j // 7] >> (j % 7)) & 1) for j in range(35)]
    mask = (1 << n) - 1
    full = (1 << (32 * n)) - 1
    qubits = [v * (full // mask) for v in bits] + [0] * 82
    flips = [sum(mask << (t * n) for t in range(32) if (t >> i) & 1)
             for i in range(5)]
    count = 0
    graph = []
    for line in str(kickmix.Circuit.from_file(str(path))).splitlines():
        op, *args = line.split()
        if op in ("Z", "CZ", "REGISTER", "APPEND_TO_REGISTER"):
            continue
        if op == "HMR":
            qubits[int(args[0][1:])] = 0
            continue
        assert op in ("X", "CX", "CCX")
        indices = [int(x[1:]) for x in args]
        value = full
        for j in indices[:-1]:
            value &= qubits[j]
        if op == "CCX":
            if 74 <= count < 79:
                addresses = [a for a in range(n) if (value >> a) & 1]
                assert all(a % 16 in (5, 11) and a < 1216 for a in addresses)
                sets = [{a // 16 for a in addresses if a % 16 == x} for x in (5, 11)]
                common = len(sets[0] & sets[1])
                graph.append(dict(ccx=count, edges=len(addresses),
                                  degrees_5_11=list(map(len, sets)),
                                  complete_2_by_2=common * (common - 1) // 2))
                value ^= flips[count - 74]
            count += 1
        qubits[indices[-1]] ^= value
    assert count == 193
    bits = np.stack([np.unpackbits(np.frombuffer(v.to_bytes(4 * n, "little"),
                                                np.uint8), bitorder="little")
                     for v in qubits[11:46]], axis=1)
    choices = bits.reshape(32, n, 5, 7) @ (1 << np.arange(7))
    assert np.array_equal(choices[0], words[:, 70:])
    rows = np.flatnonzero(np.isin(address % 16, [5, 11]))
    assert len(rows) == 152
    assert all(len(np.unique(choices[:, a], axis=0)) == 32 for a in rows)
    selected = np.repeat(rows, 31)
    changed = words[selected].copy()
    changed[:, 70:] = choices[1:, rows].transpose(1, 0, 2).reshape(-1, 5)
    return selected, changed, graph


def vectors(words, edges):
    u = m.reconstruct_u_vectors(words / 64, edges)
    return u / np.linalg.norm(u, axis=1, keepdims=True)


def worst(index, penalties):
    out = np.full(index.max() + 1, -np.inf)
    np.maximum.at(out, index, penalties)
    return out


def one_body(M, v, ids, u, keep):
    eigenvalues, T = np.linalg.eigh(M)
    perm = linear_sum_assignment(-abs(v @ T))[1]
    T, weights = T[:, perm], eigenvalues[perm]
    residual = v.T * weights @ v - M
    gains = abs(v @ T)
    gains -= gains.diagonal()[:, None]
    changed = abs(u @ T)
    changed -= changed[np.arange(len(u)), ids, None]
    np.maximum.at(gains, ids, changed)
    np.fill_diagonal(gains, -np.inf)
    for j in range(len(gains)):
        gains = np.maximum(gains, gains[:, j, None] + gains[None, j])
    cycle = gains.diagonal().max()
    assert cycle < -1e-9
    R, ix = np.unique(ids, return_inverse=True)
    D = weights[ids, None, None] * (u[:, :, None] * u[:, None, :]
                                   - v[ids, :, None] * v[ids, None, :])
    norm = np.sum((u[:, ~keep] - v[ids][:, ~keep]) ** 2, axis=1) * weights[ids] ** 2
    assert norm.min() > 0
    penalty = worst(ix, -2 * (residual[None] * D).sum((1, 2)) / norm)
    b = v[R][:, keep]
    eig = np.linalg.eigvalsh(2 * (b @ b.T) - np.diag(penalty))[0]
    return dict(rows=len(R), max_cycle_gain=cycle, min_eigenvalue=eig,
                min_weighted_step=norm.min(), error=np.linalg.norm(residual),
                min_squared_error_increase=eig * norm.min())


def two_body(S, v, ids, u, keep, X, w):
    R, ix = np.unique(ids, return_inverse=True)
    blocks, entries = np.divmod(R, w.shape[1])
    factors = w[blocks, entries]
    B = (factors @ factors.T) * (blocks[:, None] == blocks[None, :])
    L = (w @ X.reshape(*w.shape[::2], -1))[blocks, entries]
    F = L.reshape(-1, 76, 76)[:, keep][:, :, keep].reshape(len(R), -1)
    G = F @ F.T
    scale = G.diagonal()
    normalizer = np.sqrt(scale[:, None] * scale[None, :])
    b = v[R][:, keep]
    gram = b @ b.T
    # Orthonormal coordinates of symmetric matrices supported on edited rows/columns.
    p, q = np.where(np.tri(76, dtype=bool) & ~(keep[:, None] & keep[None, :]))
    gather = p * 76 + q
    weight = np.sqrt(np.where(p == q, 1, 2))
    Z = S[gather[:, None], gather] * np.outer(weight, weight)
    assert np.max(abs(Z - Z.T)) < 1e-12
    nu = 0.001
    rho = abs(np.linalg.eigvalsh(Z)).max()
    assert rho < nu
    delta = (u[:, p] * u[:, q] - v[ids[:, None], p] * v[ids[:, None], q]) * weight
    A = (L @ S[:, gather]) * weight
    g = (A[ix] * delta).sum(1)
    internal = ~keep[p] & ~keep[q]
    n = (delta[:, internal] ** 2).sum(1)
    t = ((u[:, ~keep] - v[ids][:, ~keep]) ** 2).sum(1)
    assert t.min() > 0
    H = (G - nu * B) / normalizer
    alpha = 0.001
    mineig = np.linalg.eigvalsh(H)[0]
    assert mineig > -alpha
    r = worst(ix, (-2 * g / scale[ix] + alpha * n) / t)
    eig = np.linalg.eigvalsh(2 * gram * H - np.diag(r))[0]
    step = (scale[ix] * t).min()
    return dict(rows=len(R), restricted_dimension=len(p), restricted_spectral_radius=rho,
                nu=nu, alpha=alpha, min_normalized_H=mineig, min_eigenvalue=eig,
                min_weighted_step=step, error=np.linalg.norm(S),
                min_squared_error_increase=2 * eig * step)


def main(folder):
    path = folder / "submission.npz"
    bank = folder / "angle_k_14.kmb"
    inputs = verify.load_inputs(path)
    with np.load(path) as data:
        words, edges = data["angle_words"], data["tree_edges"]
    assert words.shape == (1219, 75) and inputs.w.shape == (9, 127, 45)
    ids, candidates, graph = variants(bank, words)
    v, u = vectors(words, edges), vectors(candidates, edges)
    keep = np.ones(76, dtype=bool)
    keep[edges[70:].ravel()] = False
    assert keep.sum() == 66 and abs(v[ids][:, keep] - u[:, keep]).max() < 1e-14
    X = m.reconstruct_x(v[76:].reshape(9, 127, 76), inputs.w)
    X = np.tril(X) + np.swapaxes(np.tril(X, k=-1), -1, -2)
    h = inputs.ref["oei"] - .5 * np.einsum("prrq->pq", inputs.ref["tei"])
    M = m.build_h1_prime(h, inputs.S, inputs.beta_1, inputs.ref["electrons"], inputs.W, X)
    S = m.reconstruct_h2(X) - inputs.ref["tei"]
    diag = np.arange(76)
    S[:, :, diag, diag] -= .5 * inputs.S[:, :, None]
    S[diag, diag, :, :] -= .5 * inputs.S[None]
    first = ids < 76
    result = dict(sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in (path, bank)}, original_products=graph,
                  independent_switches=5 * len(np.unique(ids)),
                  alternative_rows_tested=len(ids),
                  one_body=one_body(M, v[:76], ids[first], u[first], keep),
                  two_body=two_body(S.reshape(5776, 5776), v[76:], ids[~first] - 76,
                                    u[~first], keep, X, inputs.w))
    for key, limit in [("one_body", verify.ERROR_1_THRESHOLD),
                       ("two_body", verify.ERROR_2_THRESHOLD)]:
        r = result[key]
        r["squared_slack"] = limit**2 - r["error"]**2
        assert 0 <= r["squared_slack"] < r["min_squared_error_increase"] - 1e-10
    print(json.dumps(result, indent=2, default=float))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
