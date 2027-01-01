"""Check exact C4 identities for the W and physical X graphs of a fixed circuit.

Run using the official Python verifier and one BLAS thread. Outputs JSON.
"""
import argparse
import json
from math import fsum
from pathlib import Path

import numpy as np

from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m


def rect(mtx):
    """Return signed product sums over unordered distinct row and column pairs.

    Evaluate over the shorter vertex side. A batch axis represents disjoint
    graphs. Compute via both all closed walks and pairs of two-step paths.
    """
    if mtx.shape[-2] < mtx.shape[-1]:
        mtx = mtx.swapaxes(-1, -2)
    squares = mtx**2
    gram = mtx.swapaxes(-1, -2) @ mtx
    walks = (gram**2).sum()
    backtracks = ((squares.sum(-2)**2).sum() + (squares.sum(-1)**2).sum()
                  - (squares**2).sum())
    distinct = np.triu(gram**2 - squares.swapaxes(-1, -2) @ squares, 1).sum() / 2
    np.testing.assert_allclose(walks, backtracks + 4 * distinct, rtol=2e-12)
    return dict(backtracks=float(backtracks), signed_C4=float(distinct),
                closed_walks=float(walks))


def rectangles(mtx):
    signed = rect(mtx)
    un = rect(abs(mtx))['signed_C4']
    net = signed['signed_C4']
    return dict(**signed, positive_C4=(un + net) / 2, negative_C4=(un - net) / 2)


def report(path, arrays, delta_w):
    a = verify.load_inputs(path)
    word, tree = arrays['angle_words'], arrays['tree_edges']
    met = verify.evaluate_words(a, word, tree, 7)
    # A9R2 shape and 7-bit angles. Match normalization and lower-triangle copy.
    w = arrays['W']
    assert w.shape == (9, 127, 45)
    v = m.reconstruct_u_vectors(word / 64., tree)
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    u = v[76:].reshape(9, 127, 76)
    X = m.reconstruct_x(u, a.w)
    X = np.tril(X) + np.tril(X, k=-1).swapaxes(-1, -2)
    h = a.ref['oei'] - .5 * np.einsum('prrq->pq', a.ref['tei'])
    H = m.build_h1_prime(h, a.S, a.beta_1, a.ref['electrons'], a.W, X)
    l1 = float(abs(np.linalg.eigvalsh(H)).sum())
    # Put an extra left vertex in each W graph for the stored identity weight.
    G = np.concatenate([w, arrays['H2_I'][:, None]], axis=1)
    edges_sq = float((G**2).sum())
    row_paths = np.abs(G) @ np.abs(G).swapaxes(1, 2)
    paths = float(np.triu(row_paths, 1).sum())
    l2 = (edges_sq + 2 * paths) / 4
    np.testing.assert_allclose(l1 + l2, met['Lambda'], rtol=1.e-13)
    # X is a *single* graph, allowing rectangles across different rho blocks.
    F = X.reshape(405, 76**2).T
    phy = rectangles(F)
    target = a.ref['tei'].copy()
    i = np.arange(76)
    target[:, :, i, i] += .5 * a.S[:, :, None]
    target[i, i, :, :] += .5 * a.S[None]
    target = target.reshape(76**2, 76**2)
    # Pairwise block sums avoid a single long dot with 33 million terms.
    target_sq = fsum(np.square(block).sum() for block in np.array_split(target, 76))
    TF = target @ F
    cross = float((TF * F).sum())
    # Derivative of ||F F.T - target||^2 / 4 along the actual coefficient move.
    # Evaluate the same directional derivative on both bipartite graphs.
    grad_F = F @ (F.T @ F) - TF
    unit_u = u / np.linalg.norm(u, axis=2, keepdims=True)
    grad_w = np.einsum('rbp,rcpq,rbq->rbc', unit_u,
                       grad_F.T.reshape(X.shape), unit_u, optimize=True)
    delta_F = m.reconstruct_x(u, delta_w).reshape(405, 76**2).T
    deriv_w = float((grad_w * delta_w).sum())
    deriv_F = float((grad_F * delta_F).sum())
    np.testing.assert_allclose(deriv_w, deriv_F, rtol=1e-10, atol=1e-14)
    e2 = target_sq - 2 * cross + phy['backtracks'] + 4 * phy['signed_C4']
    # The expanded expression subtracts terms of order ||target||^2.
    # For official acceptance always use the direct verifier residual.
    np.testing.assert_allclose(e2, met['error_2']**2, atol=2.e-12, rtol=0.)
    counts = rectangles(np.sign(w).astype(np.int64))
    return dict(W_support=int(np.count_nonzero(w)),
                W_counts={key:int(val) for key,val in counts.items()},
                W_weighted=rectangles(w),
                augmented_W=dict(edge_squares=edges_sq, two_step_pairs=paths),
                X_weighted=phy, target_sq=target_sq, target_inner=cross,
                derivative_W=deriv_w, derivative_X=deriv_F,
                expanded_error_2_sq=e2, direct_error_2_sq=met['error_2']**2,
                lambda_1=l1, lambda_2=l2, Lambda=l1+l2,
                gap=met['E_gap'], lambda_eff=met['lambda_eff'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent', type=Path)
    parser.add_argument('candidate', type=Path)
    args = parser.parse_args()
    paths = [args.parent, args.candidate]
    a, b = [dict(np.load(path, allow_pickle=False)) for path in paths]
    assert a.keys() == b.keys()
    for key in set(a) - {'W', 'H2_I'}:
        np.testing.assert_array_equal(a[key], b[key])
    new = (a['W'] == 0) & (b['W'] != 0)
    removed = (a['W'] != 0) & (b['W'] == 0)
    delta_w = b['W'] - a['W']
    print(json.dumps(dict(parent=report(paths[0], a, delta_w),
                          candidate=report(paths[1], b, delta_w),
                          added_edges=int(new.sum()), removed_edges=int(removed.sum())),
                     indent=2, sort_keys=True, allow_nan=False))


if __name__ == '__main__':
    main()
